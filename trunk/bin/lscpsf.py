#!/usr/bin/env python
description = ">> New automated psf version"
usage = "%prog image [options] "

import lsc
import time
import sys
import os
from pyraf import iraf
from optparse import OptionParser

DEFAULT_DATAMIN = -100

if __name__ == "__main__":
    start_time = time.time()
    parser = OptionParser(usage=usage, description=description)
    parser.add_option("-f", "--fwhm", dest="fwhm", type=float, help='starting FWHM  \t\t\t %default')
    parser.add_option("-t", "--threshold", dest="threshold", default=10., type='float',
                      help='Source detection threshold \t\t\t %default')
    parser.add_option("-p", "--psfstars", dest="psfstars", default=6, type='int',
                      help='Maximum number of psf stars \t\t\t %default')
    parser.add_option("-d", "--distance", dest="distance", default=5,
                      type='int', help='Minimum star separation (in unit of FWHM) \t\t %default')
    parser.add_option("--function", dest="psffun", default='gauss', type='str',
                      help='psf function (gauss,auto,moffat15,moffat25,penny1,penny2,lorentz) \t\t %default')
    parser.add_option("-r", "--redo", action="store_true", dest='redo', default=False,
                      help='Re-do \t\t\t\t [%default]')
    parser.add_option("-i", "--interactive", action="store_true", dest='interactive', default=False,
                      help='Interactive \t\t\t [%default]')
    parser.add_option("-s", "--show", dest="show", action='store_true',
                      default=False, help='Show PSF output \t\t [%default]')
    parser.add_option("--use-sextractor", action="store_true", help="use souces from sextractor instead of catalog")
    parser.add_option("-c", "--catalog", dest="catalog", default='', type='str',
                      help='use input catalog  \t\t %default')
    parser.add_option("--fix", action="store_true", dest='fixaperture', default=False,
                      help='fixaperture \t\t\t [%default]')
    parser.add_option("--datamin", type=int,
                      help="value below which pixels are considered bad (default = -SKYLEVEL in header if present, otherwise -100)")
    parser.add_option("--datamax", type=int,
                      help="value above which pixels are considered saturated (default = SATURATE in header)")
    parser.add_option("--banzai", action="store_true", help="use souces from sextractor instead of catalog")
    parser.add_option("--b_sigma", type=float, default=3.0,
                      help="value used to sigma-clip BANZAI sources")
    parser.add_option("--b_crlim", type=float, default=3.0,
                      help="lower limit used to reject CRs identified as BANZAI sources")
    parser.add_option("--max_apercorr", type=float, default=0.1, 
                      help="absolute value of the maximum aperture correction (mag) above which a PSF is marked as bad")
    parser.add_option("--field", default='gaia', help='field for choosing catalog (if not specified with --catalog)')

    option, args = parser.parse_args()

    if len(args) < 1: 
        sys.argv.append('--help')
    option, args = parser.parse_args()
    imglist = lsc.util.readlist(args[0])
    fixaperture = option.fixaperture
    psffun = option.psffun
    if psffun not in ['gauss', 'auto', 'lorentz', 'moffat15', 'moffat25', 'penny1', 'penny2']:
        sys.argv.append('--help')
    option, args = parser.parse_args()

    for img in imglist:
        if os.path.exists(img.replace('.fits', '.psf.fits')) and not option.redo:
            print(img + ': psf already calculated')
        else:
            if 'optimal' in img: # PyZOGY difference images
                img_for_psf = img.replace('.fits', '.zogypsf')
                if option.fwhm:
                    fwhm0 = option.fwhm
                else:
                    fwhm0 = 5
                make_sn2 = False
                psfstars = 1
                catalog = lsc.__path__[0] + '/standard/cat/zero.cat'
            else:
                img_for_psf = img.replace('.fits', '')
                fwhm0 = option.fwhm
                make_sn2 = True
                psfstars = option.psfstars
                if option.use_sextractor:
                    catalog = ''
                elif option.banzai:
                    catalog = lsc.banzaicat.make_cat(img,option.datamax,
                        option.b_sigma,option.b_crlim)
                elif option.catalog:
                    catalog = option.catalog
                else:
                    for system in [option.field, 'gaia', 'sloan', 'apass', 'landolt']:
                        catalog = lsc.util.getcatalog(img.split('/')[-1], system)
                        if catalog:
                            break
            datamax = option.datamax
            datamin = option.datamin
            if datamin is None:
                hdr = lsc.util.readhdr(img)
                datamin = -float(hdr['SKYLEVEL']) if 'SKYLEVEL' in hdr else DEFAULT_DATAMIN
            while True:
                result, fwhm, aperture_correction = lsc.lscpsfdef.ecpsf(img_for_psf, fwhm0, option.threshold, psfstars,
                                                   option.distance, option.interactive, psffun, fixaperture,
                                                   catalog, datamin, datamax, option.show, make_sn2, max_apercorr=option.max_apercorr)
                print('\n### ' + str(result))
                if option.show:
#                    lsc.util.marksn2(img + '.fits', img + '.sn2.fits', 1, '')
                    iraf.delete('tmp.psf.fit?', verify=False)
                    iraf.seepsf(img.replace('.fits', '.psf'), '_psf.psf')
                    iraf.surface('_psf.psf')
                    aa = lsc.util.userinput('>>>good psf [[y]/n] ? ')
                    if not aa or aa.lower()[0] == 'y':
                        break
                    if aa.lower()[0] == 'n':
                        result = 0
                        bb = lsc.util.userinput('If you want to try again, type the new FWHM (+) or datamax (-). Otherwise press enter to continue. ')
                        try:
                            bb = float(bb)
                        except ValueError:
                            break
                        if bb > 0:
                            fwhm0 = bb
                        else:
                            datamax = -bb
                else:
                    break

            iraf.delete("tmp.*", verify="no")
            iraf.delete("_psf.*", verify="no")
            print( "********** Completed in ", int(time.time() - start_time), "sec")
            print(result)
            try:
                basename = os.path.basename(img)
                if result == 1:
                    lsc.mysqldef.updatevalue('photlco', 'psf', basename.replace('.fits', '.psf.fits'), basename)
                else:
                    print('psf not good, database not updated ')
                    lsc.mysqldef.updatevalue('photlco', 'psf', 'X', basename)
                lsc.mysqldef.updatevalue('photlco', 'fwhm', fwhm, basename)
                lsc.mysqldef.updatevalue('photlco', 'mag', 9999, basename)
                lsc.mysqldef.updatevalue('photlco', 'psfmag', 9999, basename)
                lsc.mysqldef.updatevalue('photlco', 'apmag', 9999, basename)
            except:
                print('module mysqldef not found')

