#!/usr/bin/env python

import os
import shutil
import subprocess
import tempfile
import time
from argparse import ArgumentParser
from datetime import datetime, timedelta

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from matplotlib.path import Path

import lsc
from lsc import format_for_snex
from LCOGTingest import get_metadata

TEMPLATE_ORDER = ['LCO', 'PS1', 'DECam', 'SDSS']
SURVEY_TYPES = {'LCO': 'lco', 'PS1': 'ps1', 'DECam': 'decam', 'SDSS': 'sloan'}
SURVEY_BANDS = {'PS1': 'griz', 'DECam': 'griz', 'SDSS': 'ugriz'}
SURVEY_DEC_LIMITS = {'PS1': (-29.5, 90.), 'DECam': (-90., 34.), 'SDSS': (-90., 90.)}
ARCHIVE_TELESCOPES = {'1m0': 1., '2m0': 4.}
ARCHIVE_INSTRUMENTS = ('fa', 'fl', 'ep', 'fs')
ARCHIVE_START = '2014-01-01'
TEMPDATE = '19900101-20300101'
MIN_COVERAGE = 0.5
COVERAGE_TOLERANCE = 0.05
LIMIT_NSIGMA = 3.
GW_TRIPLET_SIZE = 4. * u.arcmin
UPLOAD_MARKER = os.path.join(lsc.util.workdirectory, 'gwdiff_upload_since')


def run(cmd, timeout, cwd=None):
    print(' '.join(cmd), flush=True)
    try:
        return subprocess.run(cmd, cwd=cwd, timeout=timeout).returncode == 0
    except subprocess.TimeoutExpired:
        print('timed out after {} s: {}'.format(timeout, ' '.join(cmd)), flush=True)
        return False


def query(sql):
    return lsc.mysqldef.query([sql], lsc.myloopdef.conn)


def science_images(start, end, targetids, proposals):
    sql = ('select photlco.targetid, photlco.filter, photlco.filepath, photlco.filename, photlco.exptime, photlco.dec0 '
           'from photlco left join photlcoraw on photlcoraw.filename=photlco.filename where photlco.filetype=1 '
           'and photlco.instrument like "fa%" and photlco.quality!=1 and photlco.dayobs>="{}" and photlco.dayobs<="{}"'.format(start, end))
    if targetids:
        sql += ' and photlco.targetid in ({})'.format(','.join(str(int(t)) for t in targetids))
    if proposals:
        sql += ' and photlcoraw.propid in ({})'.format(','.join('"{}"'.format(p) for p in proposals))
    return query(sql)


def normalized(name):
    return name.replace(' ', '').lower()


def gw_galaxy_id(targetid):
    names = [row['name'] for row in query('select name from targetnames where targetid={:d}'.format(int(targetid)))]
    for name in names:
        response = format_for_snex._api('GET', '/api/targets/', params={'name': name})
        for target in response['results']:
            target_names = [target['name']] + [alias['name'] for alias in target.get('aliases', [])]
            if normalized(name) in [normalized(n) for n in target_names] and target.get('gwfollowupgalaxy_id') is not None:
                return int(target['gwfollowupgalaxy_id'])
    return None


def gw_event_time(galaxy_id):
    event_time = format_for_snex._api('GET', '/api/gwgalaxies/{:d}/'.format(galaxy_id)).get('event_time')
    return Time(event_time) if event_time else None


def science_header(image):
    path = image['filepath'] + image['filename']
    if os.path.isfile(path):
        return fits.getheader(path)
    with fits.open(path + '.fz') as hdulist:
        return hdulist['SCI'].header if 'SCI' in hdulist else hdulist[1].header


def footprint_grid(header, n=20):
    wcs = WCS(header).celestial
    ny, nx = header['NAXIS2'], header['NAXIS1']
    x, y = np.meshgrid(np.linspace(0, nx - 1, n), np.linspace(0, ny - 1, n))
    ra, dec = wcs.pixel_to_world_values(x.ravel(), y.ravel())
    return np.column_stack([ra, dec])


def polygon_coverage(area, grid):
    if not area or area.get('type') != 'Polygon':
        return None
    corners = np.array(area['coordinates'][0], dtype=float)
    center = np.mean(grid[:, 0])
    corners[:, 0] = (corners[:, 0] - center + 180.) % 360. - 180.
    points = grid.copy()
    points[:, 0] = (points[:, 0] - center + 180.) % 360. - 180.
    return float(np.mean(Path(corners).contains_points(points)))


def archive_depth(frame):
    for telescope, area in ARCHIVE_TELESCOPES.items():
        if frame.get('TELID', '').startswith(telescope):
            return float(frame.get('EXPTIME') or 0.) * area
    return 0.


def archive_template(header, filt, event_time, science_depth, depth_factor):
    authtoken = {'Authorization': 'Token ' + os.environ['LCO_API_KEY']} if os.environ.get('LCO_API_KEY') else {}
    center = WCS(header).celestial.pixel_to_world_values(header['NAXIS1'] / 2., header['NAXIS2'] / 2.)
    frames = get_metadata(authtoken, limit=1000, covers='POINT({:.6f} {:.6f})'.format(float(center[0]), float(center[1])),
                          FILTER=filt, RLEVEL=91, OBSTYPE='EXPOSE',
                          start=ARCHIVE_START, end=event_time.isot)
    grid = footprint_grid(header)
    candidates = []
    for frame in frames:
        if not frame.get('INSTRUME', '').startswith(ARCHIVE_INSTRUMENTS) or not frame.get('url'):
            continue
        if not frame.get('DATE_OBS') or Time(frame['DATE_OBS'].rstrip('Z')) >= event_time:
            continue
        depth = archive_depth(frame)
        if depth < depth_factor * science_depth:
            continue
        coverage = polygon_coverage(frame.get('area'), grid)
        if coverage is not None and coverage < MIN_COVERAGE:
            continue
        candidates.append((1. if coverage is None else coverage, depth, frame))
    if not candidates:
        return None
    coverage, depth, frame = max(candidates, key=lambda c: (round(c[0], 2), c[1]))
    print('LCO archive template {}: coverage {:.2f}, depth {:.0f} s (1m equivalent)'.format(frame['filename'], coverage, depth), flush=True)
    return frame


def template_source(filename):
    parts = filename.split('_')
    if filename.startswith('sinistro_') and len(parts) > 2:
        for source in SURVEY_TYPES:
            if parts[1].upper() == source.upper():
                return source
    return None


def existing_templates(targetid, filt):
    rows = query('select filename, dayobs from photlco where filetype=4 and targetid={:d} and filter="{}"'.format(int(targetid), filt))
    templates = {}
    for row in rows:
        source = template_source(row['filename'])
        if source and source not in templates:
            templates[source] = row['dayobs']
    return templates


def survey_available(source, dec, band):
    return band in SURVEY_BANDS[source] and SURVEY_DEC_LIMITS[source][0] < dec < SURVEY_DEC_LIMITS[source][1]


def ingest_template(targetid, filt, band, image, source, timeout, frame=None):
    cmd = ['lscingesttemplate.py', image['filepath'] + image['filename'], '--type', SURVEY_TYPES[source]]
    if frame:
        cmd += ['--frameurl', frame['url']]
    workdir = tempfile.mkdtemp(dir=lsc.util.workdirectory)
    try:
        run(cmd, timeout, workdir)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    dayobs = existing_templates(targetid, filt).get(source)
    if dayobs:
        run(['lscloop.py', '--targetid', str(targetid), '-e', dayobs, '-f', band, '--filetype', '4',
             '-b', 'psf', '-s', 'psf', '--fwhm', '5', '--use-sextractor'], timeout)
        run(['lscloop.py', '--targetid', str(targetid), '-e', dayobs, '-f', band, '--filetype', '4',
             '-s', 'cosmic'], timeout)
    return dayobs


def subtract(targetid, band, source, epoch, timeout):
    run(['lscloop.py', '--targetid', str(targetid), '-T', 'fa', '-e', epoch, '-f', band, '-b', 'diff', '-s', 'diff',
         '--temptel', source, '--tempdate', TEMPDATE, '--normalize', 'i'], timeout)


def ingested_difference(science_filename, source):
    filename = science_filename.replace('.fits', '.{}.diff.fits'.format(source))
    rows = query('select filepath, filename from photlco where filetype=3 and filename="{}"'.format(filename))
    return rows[0]['filepath'] + rows[0]['filename'] if rows else None


def score_difference(path):
    with fits.open(path) as hdulist:
        data = hdulist[0].data.astype(float)
        header = hdulist[0].header
    valid = np.isfinite(data) & (np.abs(data) > 1e-20)
    coverage = float(valid.mean())
    if not valid.any():
        return coverage, np.inf, np.nan
    pixels = data[valid]
    median = np.median(pixels)
    sigma = 1.4826 * np.median(np.abs(pixels - median))
    if coverage < MIN_COVERAGE or not sigma > 0:
        return coverage, np.inf, sigma
    outliers = np.mean(np.abs(pixels - median) > 5. * sigma)
    noise = float(header['DSIGE00']) / float(header['DSIG00']) if header.get('DSIG00') and header.get('DSIGE00') else 1.
    return coverage, noise * (1. + 100. * outliers), sigma


def best_difference(science, sources):
    scores = {}
    for source in sources:
        path = ingested_difference(science['filename'], source)
        if path and os.path.isfile(path):
            scores[source] = score_difference(path) + (path,)
    print('coverage, badness for {}: {}'.format(science['filename'],
          {s: (round(v[0], 3), round(float(v[1]), 3)) for s, v in scores.items()}), flush=True)
    if not scores:
        return None
    usable = {s: v for s, v in scores.items() if np.isfinite(v[1])}
    if usable:
        best_coverage = max(v[0] for v in usable.values())
        eligible = {s: v for s, v in usable.items() if v[0] >= best_coverage - COVERAGE_TOLERANCE}
        source = min(eligible, key=lambda s: eligible[s][1])
        print('best template for {}: {}'.format(science['filename'], source), flush=True)
    else:
        source = max(scores, key=lambda s: scores[s][0])
        print('no good subtraction for {}, using the one with the most coverage: {}'.format(science['filename'], source), flush=True)
    return scores[source]


def difference_limit(path, sigma):
    filename = os.path.basename(path)
    row = query('select zn, fwhm, exptime from photlco where filename="{}"'.format(filename))[0]
    pixscale = fits.getheader(path).get('PIXSCALE')
    if not sigma > 0 or not row['exptime'] or not pixscale or row['zn'] is None or row['zn'] >= 9000 or not row['fwhm'] or row['fwhm'] >= 9000:
        return None
    radius = float(row['fwhm']) / float(pixscale)
    limit = -2.5 * np.log10(LIMIT_NSIGMA * sigma * np.sqrt(np.pi) * radius / float(row['exptime'])) + float(row['zn'])
    lsc.mysqldef.updatevalue('photlco', 'limmag', limit, filename)
    return limit


if __name__ == '__main__':
    parser = ArgumentParser(description='Subtract the template (LCO archive, PS1, DECam, SDSS) that best covers recent Sinistro images of GW follow-up galaxies')
    parser.add_argument('-e', '--epoch', help='dayobs or range of dayobs to process, e.g. 20261201-20261210')
    parser.add_argument('--days', type=float, default=3., help='how many days back to look for new images when -e is not given')
    parser.add_argument('--proposal', nargs='+', help='only process images taken under these LCO proposal ids')
    parser.add_argument('-n', '--name', help='process this target instead of the GW targets found in SNEx')
    parser.add_argument('--event-time', help='GW event time (ISO) to use instead of the one in SNEx, e.g. with -n')
    parser.add_argument('--depth-factor', type=float, default=1., help='minimum LCO archive template depth (exposure x mirror area) relative to the science image')
    parser.add_argument('--uploadtosnex', action='store_true', help='upload the photometry and image triplet of the best difference image to SNEx')
    parser.add_argument('-t', '--timeout', type=float, default=3600., help='maximum time for each pipeline command in seconds')
    args = parser.parse_args()

    targetids = None
    if args.name:
        targetid = lsc.mysqldef.gettargetid(args.name, '', '', lsc.myloopdef.conn)
        if not targetid:
            raise SystemExit('no target named {} in the pipeline database'.format(args.name))
        targetids = [targetid]

    if (not targetids or args.uploadtosnex or not args.event_time) and not format_for_snex.configured():
        raise RuntimeError('SNEX_URL and SNEX_API_TOKEN must be set to find GW targets, event times or upload to SNEx')

    started = time.time()
    try:
        with open(UPLOAD_MARKER) as f:
            uploaded_since = float(f.read().strip())
    except (IOError, OSError, ValueError):
        uploaded_since = 0.

    if args.epoch:
        start, end = args.epoch.split('-')[0], args.epoch.split('-')[-1]
    else:
        now = datetime.utcnow()
        start = (now - timedelta(days=args.days)).strftime('%Y%m%d')
        end = (now + timedelta(days=1)).strftime('%Y%m%d')
    epoch = start + '-' + end

    images = {}
    for image in science_images(start, end, targetids, args.proposal):
        if image['filter'] in lsc.sites.filterst1:
            images.setdefault((image['targetid'], image['filter']), []).append(image)

    galaxies = {}
    best = []
    extras = {}
    for targetid, filt in sorted(images):
        try:
            if targetid not in galaxies:
                galaxies[targetid] = None if targetids and args.event_time else gw_galaxy_id(targetid)
            if not targetids and galaxies[targetid] is None:
                continue
            band = lsc.sites.filterst1[filt]
            group = images[(targetid, filt)]
            first = group[0]
            print('#### target {} filter {}'.format(targetid, filt), flush=True)

            event_time = Time(args.event_time) if args.event_time else gw_event_time(galaxies[targetid]) if galaxies[targetid] else None
            existing = existing_templates(targetid, filt)
            sources = []
            for source in TEMPLATE_ORDER:
                if source in existing:
                    sources.append(source)
                    continue
                frame = None
                if source == 'LCO':
                    if event_time is None:
                        print('no GW event time for target {}, skipping LCO archive templates'.format(targetid), flush=True)
                        continue
                    science_depth = max(float(image['exptime']) for image in group)
                    frame = archive_template(science_header(first), filt, event_time, science_depth, args.depth_factor)
                    if frame is None:
                        print('no pre-event LCO archive frame deep enough for target {} filter {}'.format(targetid, filt), flush=True)
                        continue
                elif not survey_available(source, float(first['dec0']), band):
                    continue
                if ingest_template(targetid, filt, band, first, source, args.timeout, frame):
                    sources.append(source)
                else:
                    print('no {} template available for target {} filter {}'.format(source, targetid, filt), flush=True)
            if not sources:
                print('no template available for target {} filter {}'.format(targetid, filt), flush=True)
                continue

            run(['lscloop.py', '--targetid', str(targetid), '-T', 'fa', '-e', epoch, '-f', band, '-s', 'cosmic'], args.timeout)
            for source in sources:
                subtract(targetid, band, source, epoch, args.timeout)

            for science in group:
                chosen = best_difference(science, sources)
                if chosen:
                    coverage, badness, sigma, path = chosen
                    if args.uploadtosnex and os.path.getmtime(path) < uploaded_since:
                        continue
                    diff = os.path.basename(path)
                    print('{:g} sigma limit for {}: {}'.format(LIMIT_NSIGMA, diff, difference_limit(path, sigma)), flush=True)
                    best.append(diff)
                    extras[diff] = {'coverage': round(coverage, 3), 'badness': round(float(badness), 3) if np.isfinite(badness) else None}
        except format_for_snex.SNExAuthError:
            raise
        except Exception as e:
            print('gwdiff failed for target {} filter {}: {}'.format(targetid, filt, e), flush=True)

    if args.uploadtosnex:
        failed = []
        if best:
            failed = format_for_snex.upload_photometry(best, final=True)
            failed += format_for_snex.upload_difference_images(best, size=GW_TRIPLET_SIZE, extras=extras, candidates=True)
        if not failed:
            with open(UPLOAD_MARKER, 'w') as f:
                f.write(str(started))
