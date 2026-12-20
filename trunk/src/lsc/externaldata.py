from astropy.io import fits
import io
import os
import requests
import time
from urllib.parse import urlencode
import numpy as np
import lsc
import datetime
from astropy.table import Table
from astropy.wcs import WCS

DECAM_PIXSCALE = 0.387
DECAM_TILE_SIZE = 1700
DECAM_TILE_STEP = 0.15
DECAM_SKY_NSIGMA = 10.
PS1_FILENAMES_URL = 'https://ps1images.stsci.edu/cgi-bin/ps1filenames.py'
PS1_CUTOUT_URL = 'https://ps1images.stsci.edu/cgi-bin/fitscut.cgi'
PS1_PIXSCALE = 0.25
PS1_CUTOUT_SIZE = 6400
SDSS_GRID_HALF = 13. / 60.
SDSS_SEARCH_RADIUS = 2.
SDSS_MAX_FIELDS = 12
DOWNLOAD_RETRIES = 4
DOWNLOAD_RETRY_WAIT = 10

def jd2date(inputjd):
 jd0 = 2451544.5 # On Jan 1, 2000 00:00:00
 return datetime.datetime(2000, 1, 1,00,00,00)+datetime.timedelta(days=inputjd-jd0)


def MJDnow(datenow='',verbose=False):
   import time
   _JD0=55927.
   if not datenow:
      datenow=datetime.datetime(time.gmtime().tm_year, time.gmtime().tm_mon, time.gmtime().tm_mday, time.gmtime().tm_hour, time.gmtime().tm_min, time.gmtime().tm_sec)
   _JDtoday=_JD0+(datenow-datetime.datetime(2012,  1, 1,00,00,00)).seconds/(3600.*24)+\
             (datenow-datetime.datetime(2012, 1, 1,00,00,00)).days
   if verbose:
    print('JD= '+str(_JDtoday))
   return _JDtoday


def SDSS_gain_dark(camcol, ugriz, run):
    if camcol == 1:
        if ugriz == 'u':
            gain = 1.62
            dark = 9.61
        elif ugriz == 'g':
            gain = 3.32
            dark = 15.6025
        elif ugriz == 'r':
            gain = 4.71
            dark = 1.8225
        elif ugriz == 'i':
            gain = 5.165
            dark = 7.84
        elif ugriz == 'z':
            gain = 4.745
            dark = 0.81
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    elif camcol == 2:
        if ugriz == 'u':
            if run < 1100:
                gain = 1.595
            elif run > 1100:
                gain = 1.825
            else:
                print('ERROR in SDSS_dark_gain: RUN not set!')
            dark = 12.6025
        elif ugriz == 'g':
                gain = 3.855
                dark = 1.44
        elif ugriz == 'r':
                gain = 4.6
                dark = 1.00
        elif ugriz == 'i':
            gain = 6.565
            if run < 1500:
                dark = 5.76
            elif run > 1500:
                dark = 6.25
            else:
                print('ERROR in SDSS_dark_gain: RUN not set!')
        elif ugriz == 'z':
            gain = 5.155
            dark = 1.0
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    elif camcol == 3:
        if ugriz == 'u':
            gain = 1.59
            dark = 8.7025
        elif ugriz == 'g':
            gain = 3.845
            dark = 1.3225
        elif ugriz == 'r':
            gain =  4.72
            dark = 1.3225
        elif ugriz == 'i':
            gain = 4.86
            dark = 4.6225
        elif ugriz == 'z':
            gain = 4.885
            dark = 1.0
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    elif camcol == 4:
        if ugriz == 'u':
            gain = 1.6
            dark = 12.6025
        elif ugriz == 'g':
            gain = 3.995
            dark = 1.96
        elif ugriz == 'r':
            gain =  4.76
            dark = 1.3225
        elif ugriz == 'i':
            gain = 4.885
            if run < 1500:
                dark = 6.25
            elif run > 1500:
                dark = 7.5625
            else:
                print('ERROR in SDSS_dark_gain: RUN not set!')
        elif ugriz == 'z':
            gain = 4.775
            if run < 1500:
                dark = 9.61
            elif run > 1500:
                dark = 12.6025
            else:
                print('ERROR in SDSS_dark_gain: RUN not set!')
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    elif camcol == 5:
        if ugriz == 'u':
            gain = 1.47
            dark = 9.3025
        elif ugriz == 'g':
            gain = 4.05
            dark = 1.1025
        elif ugriz == 'r':
            gain = 4.725
            dark = 0.81
        elif ugriz == 'i':
            gain = 4.64
            dark = 7.84
        elif ugriz == 'z':
            gain = 3.48
            if run < 1500:
                dark = 1.8225
            elif run > 1500:
                dark = 2.1025
            else:
                print('ERROR in SDSS_dark_gain: RUN not set!')
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    elif camcol == 6:
        if ugriz == 'u':
            gain = 2.17
            dark = 7.0225
        elif ugriz == 'g':
            gain = 4.035
            dark = 1.8225
        elif ugriz == 'r':
            gain = 4.895
            dark = 0.9025
        elif ugriz == 'i':
            gain = 4.76
            dark = 5.0625
        elif ugriz == 'z':
            gain = 4.69
            dark = 1.21
        else:
            print('ERROR in SDSS_dark_gain: UGRIZ not set!')
    else:
        print('ERROR in SDSS_dark_gain: CAMCOL is not set!')
    return gain, dark

def downloadsdss(_ra,_dec,_band,_radius=20, force=False):
    from astroquery.sdss import SDSS
    from astropy import coordinates as coords
    import astropy.units as u
    from scipy import interpolate
    grid = [(float(_ra) + i * SDSS_GRID_HALF / np.cos(np.radians(float(_dec))), float(_dec) + j * SDSS_GRID_HALF)
            for j in [0, -1, 1] for i in [0, -1, 1]]
    used = []
    filevec = []
    while grid and len(used) < SDSS_MAX_FIELDS:
       point = coords.SkyCoord(ra=grid[0][0]*u.deg, dec=grid[0][1]*u.deg)
       print('pos =', point)
       xid = SDSS.query_region(point, spectro=False, radius=SDSS_SEARCH_RADIUS*u.arcmin)
       fields = [] if xid is None else sorted({(int(i['run']), int(i['camcol']), int(i['field'])) for i in xid if i['run'] > 300} - set(used))
       if not fields:
          print('no SDSS field covers', point)
          grid.pop(0)
          continue
       run, camcol, field = fields[0]
       used.append((run, camcol, field))
       output1 = _band+'_SDSS_'+str(run)+'_'+str(camcol)+'_'+str(field)+'.fits'
       output2 = _band+'_SDSS_'+str(run)+'_'+str(camcol)+'_'+str(field)+'c.fits'
       output3 = _band+'_SDSS_'+str(run)+'_'+str(camcol)+'_'+str(field)+'.weight.fits'
       output4 = _band+'_SDSS_'+str(run)+'_'+str(camcol)+'_'+str(field)+'.sky.fits'
       if os.path.isfile(output2) and not force:
          print('already downloaded', output1)
       else:
          im = SDSS.get_images(run=run, camcol=camcol, field=field, band=_band, cache=True)
          im[0].writeto(output1, overwrite=True)
          FITS_file = fits.open(output1)
          new_header = FITS_file[0].header
          camcol     = FITS_file[0].header['CAMCOL']  # camcol
          ugriz      = FITS_file[0].header['FILTER']  # ugriz filter
          run1        = FITS_file[0].header['RUN']     # run
          gain, dark_var = SDSS_gain_dark(camcol, ugriz, run1)
          new_header['gain']  = gain
          new_header['dark']  = dark_var
          new_header['BUNIT']  = 'counts'
          new_header['rdnoise']  = 2
          frame_image = FITS_file[0].data.transpose()
          allsky     = FITS_file[2].data['ALLSKY'].transpose()
          allsky     = allsky[:,:,0]
          xinterp    = FITS_file[2].data['XINTERP'].transpose()
          xinterp    = xinterp[:,0]
          yinterp    = FITS_file[2].data['YINTERP'].transpose()
          yinterp    = yinterp[:,0]
          sky_function = interpolate.RectBivariateSpline(np.arange(allsky.shape[0]), np.arange(allsky.shape[1]), allsky, kx=1, ky=1)
          sky_image    = sky_function(xinterp, yinterp) # in counts
          calib     = FITS_file[1].data #  nanomaggies per count
          calib_image = np.empty_like(frame_image)
          for i in np.arange(calib_image.shape[1]):
             calib_image[:,i] = calib
          # Calculate the error in the frame image for use fitting algorithms later.
          dn_image        = frame_image / calib_image  # + sky_image # counts
          dn_err_image    = np.sqrt((dn_image + sky_image)/ gain + dark_var)
          # frame_image_err = dn_err_image * calib_image  converts to nanomaggies
       
          frame_weight = 1 / ((dn_err_image)**2)
          new_header['SKYLEVEL']  = np.mean(sky_image)
          #  save image in count
          fits.writeto(output2, dn_image.transpose(), new_header,overwrite=True)
          #  save weight image
          fits.writeto(output3, frame_weight.transpose(), new_header,overwrite=True)
          #  save sky image 
          fits.writeto(output4, sky_image.transpose(), new_header,overwrite=True)
       filevec.append(output2)
       filevec.append(output3)
       wcs = WCS(fits.getheader(output2))
       grid = [p for p in grid if not coords.SkyCoord(ra=p[0]*u.deg, dec=p[1]*u.deg).contained_by(wcs)]
    print('SDSS fields used:', used)
    return filevec if filevec else ''

def sdss_swarp(imglist,_telescope='spectral',_ra='',_dec='',output='', objname='',survey='sloan',combine_type='MEDIAN', show=False):
    import re
    import datetime
    import lsc
    import time
    import string

    inst = lsc.instruments.get_instrument(_telescope)
    pixelscale = inst.template_pixel_scale
    _imagesize = inst.template_imagesize
    if pixelscale is None:
        raise ValueError('no template pixel scale for instrument: ' + str(_telescope))

    if survey =='sloan':
       out1 = 'SDSS'
       hdr = fits.getheader(imglist[0])
       _filter = hdr.get('filter')
       _gain   = hdr.get('gain')
       _ron   = hdr.get('rdnoise')
       if not _ra:
          _ra = hdr.get('CRVAL1')
       if not _dec:
          _dec = hdr.get('CRVAL2')
       _saturate = hdr.get('SATURATE')
       if not _saturate:
          _saturate = 61000
       if 'day-obs' in hdr:
          _dayobs = hdr.get('day-obs')
       elif 'date-obs' in hdr:
          _dayobs = re.sub('-','',hdr.get('date-obs'))

       if '/' in _dayobs:
          _dayobs = '19'+''.join(str.split(_dayobs,'/')[::-1])

       try:
          _mjd = MJDnow(datetime.datetime(int(str(_dayobs)[0:4]),int(str(_dayobs)[4:6]),int(str(_dayobs)[6:8])))
       except:
          print('warning, no mjd')
          _mjd = 0
          _dayobs = '19991231'

    elif survey =='ps1':
       out1 = 'PS1'
       hdr = fits.getheader(imglist[0])
       _saturate = hdr.get('HIERARCH CELL.SATURATION')
       _filter = str.split(hdr.get('HIERARCH FPA.FILTER'),'.')[0]
       _gain   = hdr.get('HIERARCH CELL.GAIN')
       _ron   = hdr.get('HIERARCH CELL.READNOISE')
       _mjd = hdr.get('MJD-OBS')
       _dayobs = jd2date(_mjd+2400000.5).strftime('%Y%m%d')
       if not _ra:
          _ra = hdr.get('RA_DEG')
       if not _dec:
          _dec = hdr.get('DEC_DEG')

    elif survey == 'decam':
       out1 = 'DECam'
       for name in imglist:
          with fits.open(name) as hdulist:
             data = np.squeeze(hdulist[0].data).astype(float)
             header = WCS(hdulist[0].header).celestial.to_header()
          fits.writeto(name, data, header, overwrite=True)
       hdr = fits.getheader(imglist[0])
       _filter = os.path.basename(imglist[0]).replace('.fits', '').split('_')[-1]
       _gain = 1
       _ron = 0
       _saturate = 61000
       _dayobs = '20190101'
       _mjd = MJDnow(datetime.datetime(2019, 1, 1))

    elif survey == 'lco':
       out1 = 'LCO'
       hdr = fits.getheader(imglist[0])
       _filter = hdr.get('FILTER')
       _gain = hdr.get('GAIN', 1)
       _ron = hdr.get('RDNOISE', 0)
       _saturate = hdr.get('SATURATE', 61000)
       _dayobs = str(hdr.get('DAY-OBS'))
       _mjd = hdr.get('MJD-OBS')

    #  airmass
    if 'airmass' in hdr:
        _airmass = hdr.get('airmass')
    else:
        _airmass = 1

    #  filters
    filt={'U':'U','B':'B','V':'V','R':'R','I':'I','u':'up','g':'gp','r':'rp','i':'ip','z':'zs'}
    if _filter in filt.keys():
        _filter = filt[_filter]

    if 'date-obs' in hdr:
       _dateobs = hdr.get('date-obs')
    else:
       _dateobs = jd2date(_mjd+2400000.5).strftime('%Y-%m-%dT%H:%M:%S.%f')

    if not output:
       output = _telescope+'_'+str(out1)+'_'+str(_dayobs)+'_'+str(_filter)+'_'+objname.replace(' ', '') +'.fits'

    imgmask = [] 
    skylevel = []
    # if the template is from sloan, use mask and weight image
    if survey =='sloan':
       welist = [i for i in imglist if '.weight.' in i]
       if len(welist):
          # if weight images provided, use them in swarp
          # and take out them from input list image
          imglist = [j for j in imglist if j not in welist]
          imgmask = welist
          for jj in imglist:
             img_data,img_header=fits.getdata(jj, header=True)
             if 'SKYLEVEL' in img_header:
                skylevel.append(img_header['SKYLEVEL'])
    elif survey=='ps1':
       imgmask = [i for i in imglist if i.endswith('.weight.fits')]
       imglist = [i for i in imglist if i not in imgmask]
       for jj in imglist:
          img_data,img_header=fits.getdata(jj, header=True)
          img_data += 6000
          skylevel.append(np.nanmean(img_data))
    elif survey in ['decam', 'lco']:
       imgmask = [i for i in imglist if i.endswith('.weight.fits')]
       imglist = [i for i in imglist if i not in imgmask]
       for jj in imglist:
          img_data = fits.getdata(jj)
          img_data = img_data[np.isfinite(img_data) & (img_data != 0)]
          if survey == 'lco':
             skylevel.append(np.median(img_data))
          else:
             skylevel.append(DECAM_SKY_NSIGMA * 1.4826 * np.median(np.abs(img_data - np.median(img_data))))

#    elif len(welist):
#       imglist = [j for j in imglist if j not in welist]
#       imgmask = welist


    print(imgmask)
    print(skylevel)
    sampling = 'BILINEAR' # LANCZOS3
    line = 'swarp ' + ','.join(imglist) + ' -IMAGEOUT_NAME ' + str(output) + \
            ' -WEIGHTOUT_NAME ' + re.sub('.fits', '', output) + '.weight.fits' + \
            ' -RESAMPLE_DIR ./ -RESAMPLE_SUFFIX .swarptemp.fits -RESAMPLING_TYPE ' +sampling+ \
            ' -COMBINE Y  -COMBINE_TYPE ' + str(combine_type)+ \
            ' -VERBOSE_TYPE NORMAL -SUBTRACT_BACK Y -INTERPOLATE Y' + \
            ' -PIXELSCALE_TYPE MANUAL,MANUAL -PIXEL_SCALE ' + str(pixelscale) + ',' + str(pixelscale) + \
            ' -IMAGE_SIZE ' + str(_imagesize) + ',' + str(_imagesize) + \
            ' -CENTER_TYPE MANUAL,MANUAL -CENTER ' + str(_ra) + ',' + str(_dec) + \
            ' -GAIN_DEFAULT ' + str(_gain)

    if imgmask:
       line += ' -WEIGHT_TYPE MAP_WEIGHT -WEIGHT_IMAGE ' +  ','.join(imgmask)
    print(line)
    os.system(line)

    # the output of swarp give the normalized weight 
    # we want to store the variance image
    # we invert the normalized weight and we "de-normalized" this image
    hd = fits.getheader(output)
    ar = fits.getdata(output)
    hd2 = fits.getheader(re.sub('.fits', '', output) + '.weight.fits')
    ar2 = fits.getdata(re.sub('.fits', '', output) + '.weight.fits')
    variance = 1 / ar2
    #  this is to take in account that the weight is normalized
    variance *= (np.median(np.abs(ar - np.median(ar)))*1.48)**2/np.median(variance)
    varimg = re.sub('.fits', '', output) + '.var.fits'
    fits.writeto(varimg, variance, hd2, overwrite=True)

    # put the saturation all values where the weight is zero 
    ar = np.where(ar2 == 0, _saturate, ar)

    if len(skylevel):
        hd['SKYLEVEL'] = (np.nanmean(skylevel), 'average sky level')
    hd['L1FWHM']   = (9999,       'FHWM (arcsec) - computed with sextractor')
    hd['WCSERR']   = (0,          'error status of WCS fit. 0 for no error')
    hd['MJD-OBS']  = (_mjd,       'MJD')
    hd['RA']       = (_ra,        'RA')
    hd['DEC']      = (_dec,       'DEC')
    hd['RDNOISE']  = (_ron,       'read out noise')
    hd['PIXSCALE'] = (pixelscale, '[arcsec/pixel] Nominal pixel scale on sky')
    hd['FILTER']   = (_filter,    'filter used')
    hd['DAY-OBS']  = (_dayobs,    'day of observation')
    hd['AIRMASS']  = (_airmass,   'airmass')
    hd['DATE-OBS'] = (_dateobs,   'date of observation')
    hd['GAIN']     = (_gain,      'gain')
    hd['SATURATE'] = (_saturate,  'saturation level ')
    if objname:
        hd['OBJECT'] = (objname, 'title of the data set')
    if survey == 'sloan':
        hd['TELESCOP'] = ('SDSS', 'name of the telescope')
        hd['INSTRUME'] = ('SDSS', 'instrument used')
        hd['SITEID'] = ('SDSS', 'ID code of the Observatory site')
    elif survey == 'ps1':
        hd['TELESCOP'] = ('PS1', 'name of the telescope')
        hd['INSTRUME'] = ('PS1', 'instrument used')
        hd['SITEID'] = ('PS1', 'ID code of the Observatory site')
    elif survey == 'decam':
        hd['TELESCOP'] = ('DECam', 'name of the telescope')
        hd['INSTRUME'] = ('DECam', 'instrument used')
        hd['SITEID'] = ('DECam', 'ID code of the Observatory site')
        hd['EXPTIME'] = (1, 'dummy exposure time')
    elif survey == 'lco':
        hd['TELESCOP'] = ('LCO', 'name of the telescope')
        hd['INSTRUME'] = ('LCO', 'instrument used')
        hd['SITEID'] = ('LCO', 'ID code of the Observatory site')

    ar, hdr = northupeastleft(data=ar, header=hd)
    out_fits = fits.PrimaryHDU(header=hd, data=ar)
    out_fits.writeto(output, overwrite=True, output_verify='fix')
    northupeastleft(filename=varimg)
    if show:
       lsc.util.display_image(output,2,True,'','')
    return output, varimg

def northupeastleft(filename='', data=None, header=None):
    if filename:
        data, header = fits.getdata(filename, header=True)
    else:
        header = header.copy()
    if abs(header['cd1_2']) > abs(header['cd1_1']):
        data = data.T
        header['cd1_1'], header['cd1_2'] = header['cd1_2'], header['cd1_1']
        header['cd2_2'], header['cd2_1'] = header['cd2_1'], header['cd2_2']
        header['crpix1'], header['crpix2'] = header['crpix2'], header['crpix1']
        header['naxis1'], header['naxis2'] = header['naxis2'], header['naxis1']
        header['datasec'] = '[' + ','.join(header['datasec'].strip('[]').split(',')[::-1]) + ']'
        print('swapping x and y axes')
    if header['cd1_1'] > 0:
        data = data[:,::-1]
        header['cd1_1'] *= -1
        header['cd2_1'] *= -1
        print('flipping around x')
    if header['cd2_2'] < 0:
        data = data[::-1]
        header['cd2_2'] *= -1
        header['cd1_2'] *= -1
        print('flipping around y')
    if filename:
        fits.writeto(filename, data, header, overwrite=True, output_verify='fix')
    else:
        return data, header

def getimages(ra,dec,size=10000,filters="gri"):
    
    """Query ps1filenames.py service to get a list of images
    
    ra, dec = position in degrees
    size = image size in pixels (0.25 arcsec/pixel)
    filters = string with filters to include
    Returns a table with the results
    """
    
    service = "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py"
    url = ("{service}?ra={ra}&dec={dec}&size={size}&format=fits"
           "&filters={filters}").format(**locals())
    table = Table.read(url, format='ascii')
    return table

def geturl(ra, dec, size=10000, output_size=None, filters="gri", format="fits", color=False):
    
    """Get URL for images in the table
    
    ra, dec = position in degrees
    size = extracted image size in pixels (0.25 arcsec/pixel)
    output_size = output (display) image size in pixels (default = size).
                  output_size has no effect for fits format images.
    filters = string with filters to include
    format = data format (options are "jpg", "png" or "fits")
    color = if True, creates a color image (only for jpg or png format).
            Default is return a list of URLs for single-filter grayscale images.
    Returns a string with the URL
    """
    
    if color and format == "fits":
        raise ValueError("color images are available only for jpg or png formats")
    if format not in ("jpg","png","fits"):
        raise ValueError("format must be one of jpg, png, fits")
    table = getimages(ra,dec,size=size,filters=filters)
    url = ("https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?"
           "ra={ra}&dec={dec}&size={size}&format={format}").format(**locals())
    if output_size:
        url = url + "&output_size={}".format(output_size)
    # sort filters from red to blue
    flist = ["yzirg".find(x) for x in table['filter']]
    table = table[np.argsort(flist)]
    if color:
        if len(table) > 3:
            # pick 3 filters
            table = table[[0,len(table)//2,len(table)-1]]
        for i, param in enumerate(["red","green","blue"]):
            url = url + "&{}={}".format(param,table['filename'][i])
    else:
        urlbase = url + "&red="
        url = []
        for filename in table['filename']:
            url.append(urlbase+filename)
    return url

##################################################################################
def sloanimage(img='',survey='sloan',frames=[], show=False, force=False, targetid=None, tel='', filt=''):
   import sys
   from lsc.util import readhdr, readkey3, display_image
   from lsc.lscabsphotdef import deg2HMS
   from lsc.mysqldef import query
   from lsc.myloopdef import conn
   if img:
      if show:
         display_image(img,1,True,'','')
      hdr = readhdr(img)
      _ra = readkey3(hdr,'RA')
      _dec = readkey3(hdr,'DEC')
      _object = readkey3(hdr,'object')
      _instrume = readkey3(hdr,'instrume')
      _filter = readkey3(hdr,'filter')
   elif targetid:
      target = query(['select ra0, dec0 from targets where id={:d}'.format(int(targetid))], conn)[0]
      _ra = float(target['ra0'])
      _dec = float(target['dec0'])
      _object = query(['select name from targetnames where targetid={:d}'.format(int(targetid))], conn)[0]['name']
      _instrume = tel
      _filter = filt
   else:
      sys.exit('exit, give an image or a targetid')
   _radius = 1100
   filt={'up':'u','gp':'g','rp':'r','ip':'i','zs':'z'}

   if _filter in filt.keys():
      _band = filt[_filter]
   else:
      _band = _filter

   inst = lsc.instruments.get_instrument(_instrume)
   _telescope = inst.template_name

   print(_ra, _dec, _band, _radius)
   if survey == 'sloan':
      frames = downloadsdss(_ra, _dec, _band, _radius, force)
   elif survey == 'ps1':
      frames = download_ps1(_ra, _dec, _band, force=force)
   elif survey == 'decam':
      frames = download_decam(_ra, _dec, _band, force=force)
   elif survey == 'lco':
      frames = download_lco(frames[0], force=force) if len(frames) else []
   if len(frames):
       out, varimg = sdss_swarp(frames,_telescope,_ra,_dec,'',_object, survey, show=show)
   else:
       sys.exit('exit, no {} images have been downloaded'.format(survey))
   return out, varimg
####################################################


def downloadPS1(homedir,filename):
    import sys
    import string
    import os
    import re
    import urllib.request
    parent_dir = os.getcwd()+'/'
    directory=filename+'/'
    os.system('rm '+str(homedir)+'pssindex.txt')
    dataStoreBase = 'http://datastore.ipp.ifa.hawaii.edu/pstampresults/'
    dataStoreProduct = directory
    urlOfFileToDownload = dataStoreBase + dataStoreProduct + 'index.txt'
    print(urlOfFileToDownload)
    localFilename = homedir+'pss' + os.path.basename(urlOfFileToDownload)
    try:
       urllib.request.urlretrieve(urlOfFileToDownload, localFilename)
    except:
        print('req_name found on poststamp datastore')
        sys.exit()
    frames = []
    try:
        f=open(homedir+'pssindex.txt','r')
        _index=f.readlines()
        f.close()
        for i in range(0,len(_index)):
            print(str.split(_index[i],'|')[0],str.count(str.split(_index[i],'|')[0],'results.fits'))
            if  str.count(str.split(_index[i],'|')[0],'.fits') and str.count(str.split(_index[i],'|')[0],'results.fits')==0:

                urlOfFileToDownload3 = dataStoreBase + dataStoreProduct +str.split(_index[i],'|')[0]
                urlOfFileToDownload3=re.sub('.txt','',urlOfFileToDownload3)
                localFilename3 = parent_dir+ os.path.basename(urlOfFileToDownload3)
                if not os.path.isfile(localFilename3):
                    print('downloading file: '+str.split(_index[i],'|')[0])
                    try:
                        urllib.request.urlretrieve(urlOfFileToDownload3, localFilename3)
                    except:
                        print('problem '+str(urlOfFileToDownload3))
                        pass
                else:
                    print('file already downloaded ')

                if not os.path.isdir(os.path.join(homedir,filename)):
                    os.mkdir(os.path.join(homedir, filename))
                os.system('mv '+str.split(localFilename3,'/')[-1]+' '+homedir+filename+'/')
                if 'unconv.fits' in str.split(localFilename3,'/')[-1]:
                           frames.append(os.path.join(homedir,filename,'/'+str.split(localFilename3,'/')[-1]))
    except:
        print('stamp_directory not found ')
        sys.exit()
    os.system('rm '+str(homedir)+'pssindex.txt')
    print('download COMPLETE ')
    return frames

################################################################################################################


def get_with_retries(url):
    for attempt in range(1, DOWNLOAD_RETRIES + 1):
        try:
            return requests.get(url, timeout=600)
        except requests.exceptions.ConnectionError as e:
            if attempt == DOWNLOAD_RETRIES:
                raise
            print('download attempt {} of {} failed ({}), retrying in {} s'.format(attempt, DOWNLOAD_RETRIES, e, DOWNLOAD_RETRY_WAIT))
            time.sleep(DOWNLOAD_RETRY_WAIT)


def legacy_cutout(ra, dec, band, output, force=False):
    weight_output = output.replace('.fits', '.weight.fits')
    if force or not os.path.isfile(output):
        params = {'ra': ra, 'dec': dec, 'pixscale': DECAM_PIXSCALE, 'size': DECAM_TILE_SIZE, 'bands': band, 'layer': 'ls-dr10'}
        response = get_with_retries('https://www.legacysurvey.org/viewer/fits-cutout?' + urlencode(params) + '&invvar')
        if response.status_code != 200 or not response.content.startswith(b'SIMPLE'):
            print('no DECam cutout: HTTP {}'.format(response.status_code))
            return None, None
        with fits.open(io.BytesIO(response.content)) as hdulist:
            fits.writeto(output, hdulist[0].data, hdulist[0].header, overwrite=True)
            if len(hdulist) > 1 and hdulist[1].data is not None:
                fits.writeto(weight_output, hdulist[1].data, hdulist[1].header, overwrite=True)
            else:
                print('no DECam invvar for {}'.format(output))
    return output, (weight_output if os.path.isfile(weight_output) else None)


def download_decam(_ra, _dec, _band, force=False):
    images = []
    weights = []
    for i in [-1, 0, 1]:
        for j in [-1, 0, 1]:
            ra = _ra + i * DECAM_TILE_STEP / np.cos(np.radians(_dec))
            dec = _dec + j * DECAM_TILE_STEP
            name = 'decam_{:.5f}_{:+.5f}_{}'.format(ra, dec, _band)
            image, weight = legacy_cutout(ra, dec, _band, name + '.fits', force)
            if image is None or not np.any(fits.getdata(image)):
                continue
            images.append(image)
            weights.append(weight)
    if not images:
        print('no DECam coverage at {} {} in {}'.format(_ra, _dec, _band))
        return []
    return images + weights if all(weights) else images


def ps1_cutout(ra, dec, filename, output, force=False):
    if force or not os.path.isfile(output):
        params = {'ra': ra, 'dec': dec, 'size': PS1_CUTOUT_SIZE, 'format': 'fits', 'red': filename}
        response = get_with_retries(PS1_CUTOUT_URL + '?' + urlencode(params))
        if response.status_code != 200 or not response.content.startswith(b'SIMPLE'):
            print('no PS1 cutout of {}: HTTP {}'.format(filename, response.status_code))
            return None
        with open(output, 'wb') as f:
            f.write(response.content)
    return output


def download_ps1(_ra, _dec, _band, force=False):
    half = PS1_CUTOUT_SIZE * PS1_PIXSCALE / 3600. / 2.
    skycells = {}
    for i in [-1, 0, 1]:
        for j in [-1, 0, 1]:
            ra = _ra + i * half / np.cos(np.radians(_dec))
            dec = _dec + j * half
            table = Table.read('{}?ra={}&dec={}&filters={}&type=stack,stack.wt&format=fits'.format(PS1_FILENAMES_URL, ra, dec, _band), format='ascii')
            for row in table:
                skycell = skycells.setdefault('{}.{:03d}'.format(row['projcell'], int(row['subcell'])), {'center': (ra, dec)})
                skycell[row['type']] = row['filename']
    images = []
    weights = []
    for skycell, files in sorted(skycells.items()):
        if 'stack' not in files:
            continue
        name = 'ps1_{}_{}'.format(skycell, _band)
        image = ps1_cutout(*files['center'], files['stack'], name + '.fits', force)
        if image is None:
            continue
        with fits.open(image) as hdulist:
            data = hdulist[0].data.astype(float)
            header = hdulist[0].header
        good = np.isfinite(data)
        if not good.any():
            continue
        fits.writeto(image, np.where(good, data, 0.).astype(np.float32), header, overwrite=True)
        images.append(image)
        variance = ps1_cutout(*files['center'], files['stack.wt'], name + '.var.fits', force) if 'stack.wt' in files else None
        if variance is None:
            weights.append(None)
            continue
        variance_data = fits.getdata(variance).astype(float)
        weight = np.where(good & np.isfinite(variance_data) & (variance_data > 0), 1. / np.where(variance_data > 0, variance_data, 1.), 0.).astype(np.float32)
        fits.writeto(name + '.weight.fits', weight, header, overwrite=True)
        weights.append(name + '.weight.fits')
    if not images:
        print('no PS1 coverage at {} {} in {}'.format(_ra, _dec, _band))
        return []
    return images + weights if all(weights) else images


def download_lco(url, force=False):
    import io
    import requests
    name = 'lco_' + os.path.basename(url.split('?')[0]).replace('.fits.fz', '').replace('.fits', '')
    if force or not os.path.isfile(name + '.fits') or not os.path.isfile(name + '.weight.fits'):
        response = requests.get(url, timeout=600)
        if response.status_code != 200:
            print('LCO archive download failed: HTTP {}'.format(response.status_code))
            return []
        with fits.open(io.BytesIO(response.content)) as hdulist:
            header = hdulist['SCI'].header.copy()
            data = hdulist['SCI'].data.astype(float)
            weight = np.ones_like(data)
            if 'ERR' in hdulist:
                error = hdulist['ERR'].data.astype(float)
                weight = np.where(error > 0, 1. / np.where(error > 0, error, 1.) ** 2, 0.)
            if 'BPM' in hdulist:
                weight[hdulist['BPM'].data > 0] = 0.
        fits.writeto(name + '.fits', data, header, overwrite=True)
        fits.writeto(name + '.weight.fits', weight, header, overwrite=True)
    return [name + '.fits', name + '.weight.fits']
