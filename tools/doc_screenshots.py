#!/usr/bin/env python3
"""Retake the screenshots of the documentation (docs/images/rcv_*.png) with the current interface.

    python tools/doc_screenshots.py [--website ../RNAconfViewer_website] [--keep DIR]

Runs the GUI test scenarios that show what each picture shows (tools/viewer_smoketest.py, at twice the screen
resolution), cuts the same region as before and writes docs/images at 1x. With --website the pictures also go
to its images/ folder at 2x (sharp on high-resolution screens; the <img> sizes in site.src.html are the 1x
sizes below). Afterwards: `python packaging/make_docs.py` for the guide, and on the website
`python scripts/make_social_image.py` and `python scripts/build_site.py`.

Not retaken: rcv_transition.png (a frame of an exported video, which does not show the interface).
Needs Pillow and the browser of the smoke test. Do not run while a smoke test is running.
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# picture: (scenario of the smoke test, region at 1x as left, top, right, bottom; None = the whole window 1600 x 1000)
PICTURES = {
    'rcv_viewer': ('switchtab', None),                       # TAR prediction, 2D window, Switch tab
    'rcv_pathway': ('docpathway', None),                     # tRNA prediction, Pathway tab, coloured by mechanism
    'rcv_welcome': ('welcome', (200, 62, 1400, 692)),        # the two cards of the start page
    'rcv_console': ('console1', (260, 72, 1232, 962)),       # the view with the console below it
    'rcv_plots': ('plots', (260, 194, 1341, 805)),           # the plot studio dialog
    'rcv_switch': ('switchtab', (1242, 72, 1600, 950)),      # the Switch tab alone
    'rcv_panels': ('panels', (194, 0, 1406, 1000)),          # the composed figure panels
    'rcv_rnpdock': ('rnppage', (260, 0, 1340, 950)),         # the RNA-protein docking window (0.7.8)
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--website', help='folder of the website repository: also write images/ there at 2x')
    ap.add_argument('--keep', help='keep the full-window screenshots in this folder')
    a = ap.parse_args()
    from PIL import Image
    out = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix='rcv_docshots_'))
    scenarios = sorted({s for s, _ in PICTURES.values()})
    r = subprocess.run([sys.executable, str(ROOT / 'tools' / 'viewer_smoketest.py'), '--only', ','.join(scenarios),
                        '--scale', '2', '--out', str(out)])
    if r.returncode:
        sys.exit('doc_screenshots: the scenarios did not pass; no picture was changed')
    for name, (scenario, box) in PICTURES.items():
        im = Image.open(out / f'{scenario}.png').convert('RGB')
        if im.size != (3200, 2000):
            sys.exit(f'doc_screenshots: {scenario}.png is {im.size}, expected 3200 x 2000')
        if box:
            im = im.crop(tuple(2 * v for v in box))
        small = im.resize((im.width // 2, im.height // 2), Image.LANCZOS)
        small.save(ROOT / 'docs' / 'images' / f'{name}.png', optimize=True)
        if a.website:
            im.save(Path(a.website) / 'images' / f'{name}.png', optimize=True)
        print(f'{name}.png  {small.width} x {small.height}')
    print('written: docs/images' + (f' and {a.website}/images (2x)' if a.website else ''))


if __name__ == '__main__':
    main()
