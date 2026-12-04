#!/usr/bin/env python

if __name__ == '__main__':
    import lsc
    import argparse
    import os
    import sys
    import numpy as np
    from astropy.io import fits
    from LCOGTingest import db_ingest

    parser = argparse.ArgumentParser(description='Download and ingest SDSS, PS1, DECam or LCO archive templates')
    parser.add_argument('images', nargs='*', help='LCOGT images to use for field of view and filter')
    parser.add_argument('--type', default='sloan', help='Survey to download from', choices=['sloan', 'ps1', 'decam', 'lco'])
    parser.add_argument('--ps1frames', default='')
    parser.add_argument('--frameurl', default='', help='LCO archive url of the frame to use as template with --type lco')
    parser.add_argument('--show', action='store_true', help='show the assembled, swarped SDSS template in DS9')
    parser.add_argument('-F', '--force', action='store_true', help='redownload SDSS images if already present in CWD')
    parser.add_argument('--targetid', type=int, help='use the coordinates of this target instead of an image')
    parser.add_argument('-T', '--tel', default='fa', help='instrument the template is for when using --targetid')
    parser.add_argument('-f', '--filter', default='', help='filter of the template when using --targetid')
    args = parser.parse_args()

    if not args.images and not (args.targetid and args.filter):
        sys.exit('no data selected: give images or --targetid and --filter')
    if args.type == 'lco' and not args.frameurl:
        sys.exit('--type lco needs --frameurl')

    frames = np.genfromtxt(args.ps1frames, str) if args.type == 'ps1' and args.ps1frames else ''
    if args.type == 'lco':
        frames = [args.frameurl]
    for img in args.images or ['']:
        image0, varimg = lsc.externaldata.sloanimage(img, args.type, frames, args.show, args.force,
                                                     args.targetid, args.tel, args.filter)
        hdr = fits.getheader(image0)
        filepath = lsc.util.workdirectory + 'data/extdata/' + hdr['DAY-OBS'] + '/'
        os.system('mkdir -vp ' + filepath)
        os.system('mv -v {} {} {}'.format(image0, varimg, filepath))
        db_ingest(filepath, image0, force=args.force)
        lsc.mysqldef.ingestredu([filepath + image0], 'yes' if args.force else 'no', 'photlco', filetype=4)
