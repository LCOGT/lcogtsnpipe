import getpass
import io
import json
import os
import sys
from datetime import datetime

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.time import Time
from astropy.visualization import ZScaleInterval
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.figure import Figure
from reproject import reproject_interp
import sep

import lsc

DEFAULT_GROUPIDCODE = 1703768065789
AUTO_UPLOAD_MARKER = os.path.join(lsc.util.workdirectory, 'snex_auto_upload_since')
TRIPLET_SIZE = 1.8 * u.arcmin
COORDINATE_TOLERANCE = 0.1 * u.arcsec
TRIPLET_GAP = 0.02
CANDIDATE_NSIGMA = 5.
CANDIDATE_MINAREA = 5
CANDIDATE_MAX_ELONGATION = 2.
CANDIDATE_DIPOLE_FWHM = 2.
CANDIDATE_MAX = 20
_conn = None
_auth = None
_warned = False


def _query(sql):
    global _conn
    if _conn is None:
        _conn = lsc.mysqldef.dbConnect(*lsc.mysqldef.getconnection('lcogt2'))
    return lsc.mysqldef.query([sql], _conn)


def configured():
    return bool(os.environ.get('SNEX_URL', '') and os.environ.get('SNEX_API_TOKEN', ''))


class SNExAuthError(RuntimeError):
    pass


def _api(method, path, **kwargs):
    global _auth
    url = os.environ['SNEX_URL'].rstrip('/')
    headers = {'Accept': 'application/json'}
    if os.environ.get('SNEX_API_TOKEN', ''):
        headers['Authorization'] = 'Token ' + os.environ['SNEX_API_TOKEN']
        response = requests.request(method, url + path, headers=headers, allow_redirects=False, timeout=(10, 120), **kwargs)
    else:
        if _auth is None:
            _auth = (lsc.util.userinput('SNEx username: '), getpass.getpass('SNEx password: '))
        response = requests.request(method, url + path, auth=_auth, headers=headers, allow_redirects=False,
                                    timeout=(10, 120), **kwargs)
    if response.status_code in (301, 302, 401) or (response.status_code == 403 and (
            'Invalid token' in response.text or 'credentials were not provided' in response.text)):
        raise SNExAuthError('SNEx at {} answered {} {}; check SNEX_URL and SNEX_API_TOKEN'.format(
            url, response.status_code, response.headers.get('Location', '')))
    if not response.ok:
        raise RuntimeError('{} {} returned {}: {}'.format(method, path, response.status_code, response.text[:300]))
    return response.json() if response.content else None


def groups_for(groupidcode):
    groupidcode = int(groupidcode or DEFAULT_GROUPIDCODE)
    return [{'name': g['name']} for g in _query('select name, idcode from `groups`')
            if g['idcode'] and int(g['idcode']) & groupidcode == int(g['idcode'])]


def _with_groups(payload, groups, encode=False):
    if groups is None:
        return payload
    return dict(payload, groups=json.dumps(groups) if encode else groups)


def _post_with_groups(groups, post):
    default_groups = groups_for(None) or None
    try:
        return post(groups or default_groups)
    except RuntimeError as e:
        if 'does not exist' not in str(e):
            raise
        print('{}; using the default groups'.format(e))
        return post(default_groups)


def photometry_groups(row):
    groupidcode = row['groupidcode']
    if not groupidcode:
        raw = _query('select groupidcode from photlcoraw where filename like "{}%"'.format(row['filename'].split('.')[0]))
        groupidcode = raw[0]['groupidcode'] if raw else None
    return groups_for(groupidcode)


def is_standard(targetid):
    return bool(_query('select targets.id from targets join classifications on classifications.id=targets.classificationid '
                       'where targets.id={:d} and classifications.name="Standard"'.format(int(targetid))))


def get_target(targetid, cache=None):
    if cache is not None and targetid in cache:
        return cache[targetid]
    row = _query('select * from targets where id={:d}'.format(int(targetid)))[0]
    standard = is_standard(targetid)
    names = {}
    for n in _query('select name from targetnames where targetid={:d} order by id'.format(int(targetid))):
        names.setdefault(n['name'].replace(' ', '').lower(), n['name'])
    names = list(names.values())
    params = {'name': names[0], 'type': 'SIDEREAL', 'permissions': 'PRIVATE',
              'ra': float(row['ra0']), 'dec': float(row['dec0']),
              'standard': standard, 'aliases': [{'name': n} for n in names[1:]],
              'comment': 'Target created by pipeline'}
    if standard:
        target = _api('POST', '/api/targets/', json=params)
    else:
        target = _post_with_groups(groups_for(row['groupidcode']), lambda groups: _api(
            'POST', '/api/targets/', json=_with_groups(params, groups)))
    target_id = target['id']
    standard = target.get('standard', standard)
    if cache is not None:
        cache[targetid] = (target_id, standard)
    return target_id, standard


def sync_coordinates(since):
    shifted = []
    offset = 0
    while True:
        response = _api('GET', '/api/targets/', params={'modified_after': since.strftime('%Y-%m-%dT%H:%M:%SZ'),
                                                        'limit': 100, 'offset': offset})
        for target in response['results']:
            if target.get('ra') is None or target.get('dec') is None:
                continue
            targetid = ''
            names = [target['name']] + [alias['name'] for alias in target.get('aliases') or []]
            for name in names:
                targetid = lsc.mysqldef.gettargetid(name, '', '', lsc.myloopdef.conn)
                if targetid:
                    break
            if not targetid or is_standard(int(targetid)):
                continue
            targetid = int(targetid)
            row = _query('select ra0, dec0, groupidcode from targets where id={:d}'.format(targetid))[0]
            for name in names:
                name = name.replace(' ', '')
                if not _query('select id from targetnames where name="{}"'.format(name)):
                    lsc.mysqldef.insert_values(_conn, 'targetnames', {'name': name, 'targetid': targetid, 'groupidcode': row['groupidcode']})
                    print('Name sync added {} to pipeline target {}'.format(name, targetid))
            new = SkyCoord(float(target['ra']), float(target['dec']), unit='deg')
            if row['ra0'] is not None and row['dec0'] is not None:
                separation = SkyCoord(float(row['ra0']), float(row['dec0']), unit='deg').separation(new)
                if separation <= COORDINATE_TOLERANCE:
                    continue
                moved = '{:.2f} arcsec'.format(separation.to_value(u.arcsec))
            else:
                moved = 'from no position'
            lsc.mysqldef.updatevalue('targets', ['ra0', 'dec0'], [float(new.ra.deg), float(new.dec.deg)], targetid, filename0='id')
            print('Coordinate sync moved pipeline target {} ({}) {} to {:.7f} {:.7f}'.format(
                targetid, target['name'], moved, new.ra.deg, new.dec.deg))
            shifted.append(targetid)
        offset += len(response['results'])
        if not response['results'] or offset >= response['count']:
            break
    return shifted


def measured(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return None if value >= 9000 else value


def photometry_value(row):
    value = {
        'magnitude': measured(row['mag']),
        'error': measured(row['dmag']),
        'filter': row['filter'],
        'telescope': row['telescope'] or '',
        'instrument': row['instrument'] or '',
        'basename': row['filename'].split('.')[0],
        'exposure_time': row['exptime'],
        'unit': 'mag',
        'fwhm': measured(row['fwhm']),
        'wcs': None if row['wcs'] is None else int(row['wcs']),
        'psfx': measured(row['psfx']),
        'psfy': measured(row['psfy']),
        'psfmag': measured(row['psfmag']),
        'psfdmag': measured(row['psfdmag']),
        'apmag': measured(row['apmag']),
        'dapmag': measured(row['dapmag']),
        'background_subtracted': row['filetype'] == 3,
    }
    if value['background_subtracted'] and value['magnitude'] is None:
        value['limit'] = measured(row['limmag'])
    try:
        response = requests.get('https://archive-api.lco.global/frames/',
                                params={'basename_exact': value['basename'], 'include_related_frames': False},
                                headers={'Authorization': 'Token ' + os.environ['LCO_API_KEY']},
                                timeout=(10, 60))
        response.raise_for_status()
        results = response.json()['results']
        if results:
            value['frame_id'] = results[0]['id']
    except (requests.RequestException, KeyError) as e:
        print('Could not look up the archive frame id for {}: {}'.format(value['basename'], e))
    if value['background_subtracted']:
        value['reduction_type'] = 'manual'
        value['template_source'] = next((source for source in ('SDSS', 'PS1', 'DECam') if source in row['filename']), 'LCO')
        algorithm = {0: 'Hotpants', 1: 'PyZOGY'}.get(row['difftype'])
        if algorithm:
            value['subtraction_algorithm'] = algorithm
        value['difference_image'] = row['filepath'] + row['filename']
        template = _query('select photlco.filepath, photlco.filename from photpairing join photlco '
                          'on photlco.filename=photpairing.nametemplate where photpairing.nameout="{}"'.format(row['filename']))
        if template:
            value['template_image'] = template[0]['filepath'] + template[0]['filename']
    return value


def upload_photometry(filenames, final=True, incremental=True):
    if not os.environ.get('SNEX_URL', ''):
        raise RuntimeError('SNEX_URL must be set to upload to SNEx')
    if not configured() and not sys.stdin.isatty():
        raise RuntimeError('SNEX_API_TOKEN must be set to upload to SNEx without a terminal')
    since = None
    if not final and incremental:
        try:
            with open(AUTO_UPLOAD_MARKER) as f:
                since = datetime.strptime(f.read().strip(), '%Y-%m-%d %H:%M:%S')
        except (IOError, OSError, ValueError):
            pass
    started = _query('select now() as now')[0]['now']
    targets, failed, skipped = {}, [], 0
    results = {'created': 0, 'updated': 0, 'unchanged': 0, 'kept_final': 0}
    for filename in filenames:
        try:
            rows = _query('select * from photlco where filename="{}"'.format(filename))
            if not rows or rows[0]['filetype'] not in (1, 3):
                continue
            row = rows[0]
            if since and row['lastmodified'] < since:
                skipped += 1
                continue
            if row['mjd'] is not None:
                timestamp = Time(row['mjd'], format='mjd').isot + 'Z'
            elif row['dateobs'] is not None:
                timestamp = '{}T{}Z'.format(row['dateobs'], str(row['ut'] or '00:00:00').zfill(8))
            else:
                failed.append(filename)
                print('SNEx upload skipped for {}: no mjd or dateobs'.format(filename))
                continue
            target_id, standard = get_target(row['targetid'], targets)
            value = photometry_value(row)
            if final:
                value['final_reduction'] = True
            datum = {
                'target': target_id,
                'timestamp': timestamp,
                'source_name': 'LCO',
                'source_location': value['basename'],
                'value': value,
            }
            if standard:
                posted = _api('POST', '/api/photometry/', json=dict(datum, groups=[]))
            else:
                posted = _post_with_groups(photometry_groups(row), lambda groups: _api(
                    'POST', '/api/photometry/', json=_with_groups(datum, groups)))
            results[posted['result']] += 1
        except (requests.ConnectionError, requests.Timeout) as e:
            raise RuntimeError('Could not connect to SNEx at {}: {}'.format(os.environ['SNEX_URL'], e))
        except SNExAuthError:
            raise
        except Exception as e:
            failed.append(filename)
            print('SNEx upload failed for {}: {}'.format(filename, e))
    if not final and incremental:
        with open(AUTO_UPLOAD_MARKER, 'w') as f:
            f.write(started.strftime('%Y-%m-%d %H:%M:%S'))
    print('SNEx photometry: {created} created, {updated} updated, {unchanged} unchanged, {kept_final} kept as final, '
          '{skipped} not modified since the last automatic upload, {failed} failed'.format(
              failed=len(failed), skipped=skipped, **results))
    return failed


def _post_image(target_id, path, data_product_type, groups):
    if not os.path.isfile(path):
        path += '.fz'
    product_id = os.path.basename(path).split('.fits')[0]

    def post(groups):
        with open(path, 'rb') as f:
            return _api('POST', '/api/dataproducts/', files={'file': (os.path.basename(path), f, 'image/fits')},
                        data=_with_groups({'target': target_id, 'data_product_type': data_product_type,
                                           'product_id': product_id}, groups, encode=True))
    return _post_with_groups(groups, post)


def _image(path):
    path = path if os.path.isfile(path) else path + '.fz'
    with fits.open(path) as hdulist:
        hdu = hdulist['SCI'] if 'SCI' in hdulist else next(h for h in hdulist if h.data is not None)
        return hdu.data.astype(float), WCS(hdu.header).celestial


def triplet_panels(row, value, size):
    science = _query('select photlco.filepath, photlco.filename from photpairing join photlco '
                     'on photlco.filename=photpairing.namein where photpairing.nameout="{}"'.format(row['filename']))[0]
    target = _query('select ra0, dec0 from targets where id={:d}'.format(int(row['targetid'])))[0]
    data, wcs = _image(science['filepath'] + science['filename'])
    cutout = Cutout2D(data, SkyCoord(float(target['ra0']), float(target['dec0']), unit='deg'), size,
                      wcs=wcs, mode='partial', fill_value=np.nan)
    panels = [cutout.data] + [reproject_interp(_image(value[key]), cutout.wcs, shape_out=cutout.shape, return_footprint=False)
                              for key in ('template_image', 'difference_image')]
    return panels, cutout.wcs


def triplet_png(panels):
    fig = Figure(figsize=(3 * (1 + TRIPLET_GAP) - TRIPLET_GAP, 1), dpi=600, facecolor='white')
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1, wspace=TRIPLET_GAP)
    for ax, panel in zip(fig.subplots(1, 3), panels):
        finite = np.isfinite(panel) & (np.abs(panel) > 1e-20)
        vmin, vmax = ZScaleInterval().get_limits(panel[finite]) if finite.any() else (0, 1)
        ax.imshow(panel, origin='lower', cmap='gray', vmin=vmin, vmax=vmax)
        ax.axis('off')
    buffer = io.BytesIO()
    fig.savefig(buffer, format='png', facecolor='white')
    return buffer.getvalue()


def triplet_layout(size):
    width = 1. / (3 + 2 * TRIPLET_GAP)
    return {'size_arcmin': round(size.to(u.arcmin).value, 3), 'panel_width': width,
            'panel_left': [k * (1 + TRIPLET_GAP) * width for k in range(3)]}


def find_candidates(diff, wcs, row):
    valid = np.isfinite(diff) & (np.abs(diff) > 1e-20)
    if valid.sum() < 100:
        return []
    pixels = diff[valid]
    median = np.median(pixels)
    sigma = 1.4826 * np.median(np.abs(pixels - median))
    if not sigma > 0:
        return []
    data = np.ascontiguousarray(np.where(valid, diff - median, 0.), dtype=np.float64)
    mask = np.ascontiguousarray(~valid)
    pixscale = float(np.mean(np.abs(proj_plane_pixel_scales(wcs))) * 3600.)
    fwhm = measured(row['fwhm'])
    radius = fwhm / pixscale if fwhm else 3.
    zeropoint, exptime = measured(row['zn']), row['exptime']
    sources = sep.extract(data, CANDIDATE_NSIGMA, err=sigma, mask=mask, minarea=CANDIDATE_MINAREA)
    negatives = sep.extract(-data, CANDIDATE_NSIGMA, err=sigma, mask=mask, minarea=CANDIDATE_MINAREA)
    ny, nx = diff.shape
    candidates = []
    for source in sources:
        if source['flag'] & sep.OBJ_TRUNC or not source['b'] > 0 or source['a'] / source['b'] > CANDIDATE_MAX_ELONGATION:
            continue
        if len(negatives) and np.min(np.hypot(negatives['x'] - source['x'], negatives['y'] - source['y'])) < CANDIDATE_DIPOLE_FWHM * radius:
            continue
        flux, fluxerr, _ = sep.sum_circle(data, [source['x']], [source['y']], radius, err=sigma, mask=mask)
        if not flux[0] > 0:
            continue
        ra, dec = wcs.pixel_to_world_values(source['x'], source['y'])
        good_zeropoint = zeropoint is not None and exptime
        candidates.append({
            'ra': round(float(ra), 6),
            'dec': round(float(dec), 6),
            'mag': round(float(-2.5 * np.log10(flux[0] / exptime) + zeropoint), 3) if good_zeropoint else None,
            'error': round(float(1.0857 * fluxerr[0] / flux[0]), 3),
            'snr': round(float(flux[0] / fluxerr[0]), 1),
            'x': round(float((source['x'] + 0.5) / nx), 4),
            'y': round(float(1. - (source['y'] + 0.5) / ny), 4),
        })
    return sorted(candidates, key=lambda c: -c['snr'])[:CANDIDATE_MAX]


def upload_difference_images(filenames, size=TRIPLET_SIZE, extras=None, candidates=False):
    if not configured():
        raise RuntimeError('SNEX_URL and SNEX_API_TOKEN must be set to upload images to SNEx')
    targets, posted, failed = {}, 0, []
    for filename in filenames:
        try:
            rows = _query('select * from photlco where filename="{}"'.format(filename))
            if not rows or rows[0]['filetype'] != 3:
                continue
            row = rows[0]
            target_id, standard = get_target(row['targetid'], targets)
            value = photometry_value(row)
            product_id = os.path.basename(value['difference_image']).split('.fits')[0]
            panels, wcs = triplet_panels(row, value, size)
            png = triplet_png(panels)
            extra_data = dict(triplet_layout(size), template_source=value.get('template_source'), limit=value.get('limit'),
                              **(extras or {}).get(filename, {}))
            if candidates:
                extra_data['candidates'] = find_candidates(panels[2], wcs, row)
            params = {'target': target_id, 'data_product_type': 'difference_image', 'product_id': product_id,
                      'extra_data': json.dumps(extra_data)}

            def post(groups):
                return _api('POST', '/api/dataproducts/', files={'file': (product_id + '.png', png, 'image/png')},
                            data=_with_groups(params, groups, encode=True))
            _post_with_groups(photometry_groups(row), post)
            posted += 1
        except (requests.ConnectionError, requests.Timeout, SNExAuthError):
            raise
        except Exception as e:
            failed.append(filename)
            print('SNEx image upload failed for {}: {}'.format(filename, e))
    print('SNEx difference images: {} triplets posted, {} frames failed'.format(posted, len(failed)))
    return failed


def upload_raw_spectrum(filepath, filename):
    global _warned
    posted_marker = os.path.join(filepath, filename.replace('.fits', '.posted'))
    if os.path.exists(posted_marker):
        return
    if not configured():
        if not _warned:
            print('ERROR: SNEX_URL and SNEX_API_TOKEN must be set to post raw spectra to the SNEx FLOYDS inbox')
            _warned = True
        return
    try:
        rows = _query('select * from speclcoraw where filename="{}"'.format(filename))
        if not rows:
            return
        row = rows[0]
        if row['type'] in ('LAMPFLAT', 'ARC') or 'bad' in (row['filepath'] or ''):
            return
        names = [n['name'] for n in _query('select name from targetnames where targetid={:d}'.format(int(row['targetid'])))]
        if any('test_' in n for n in names):
            return
        if row['propid'] == 'FLOYDS standards' or is_standard(row['targetid']):
            return
        target_id, standard = get_target(row['targetid'])
        if standard:
            return
        params = {
            'target': target_id,
            'data_product_type': 'raw_spectrum',
            'product_id': filename.split('.')[0],
            'extra_data': json.dumps({'path': row['filepath'], 'filename': filename,
                                      'dateobs': str(row['dateobs']), 'propid': row['propid']}),
        }
        def post(groups):
            with open(os.path.join(filepath, filename.replace('.fits', '.png')), 'rb') as f:
                return _api('POST', '/api/dataproducts/', data=_with_groups(params, groups, encode=True), files={'thumbnail': f})
        if not _post_with_groups(groups_for(row['groupidcode']), post).get('already_posted'):
            print('posted {} to the SNEx FLOYDS inbox'.format(filename))
        open(posted_marker, 'w').close()
    except Exception as e:
        print('SNEx FLOYDS inbox post failed for {}: {}'.format(filename, e))
