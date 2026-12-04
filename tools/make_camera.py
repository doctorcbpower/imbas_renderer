#!/usr/bin/env python3
"""Write a looping camera path for layers mode: a turn about the target with a
zoom in and back out.

Output lines are "frame spin[deg] tilt[deg] width".  The last frame leads back
into the first, so the movie loops.  Widths are in the units of -lbox.

    make_camera.py --frames 600 --width 10 --width-min 3 > camera.txt

Needs only the standard library.
"""

import argparse
import math


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--frames", type=int, default=600)
    ap.add_argument("--width", type=float, required=True, help="widest image width")
    ap.add_argument("--width-min", type=float,
                    help="width at the closest approach (default: no zoom)")
    ap.add_argument("--turns", type=float, default=1.0,
                    help="rotations over the movie (whole numbers loop)")
    ap.add_argument("--tilt", type=float, default=20.0, help="tilt amplitude [deg]")
    args = ap.parse_args()
    width_min = args.width if args.width_min is None else args.width_min
    if args.frames < 1 or not 0 < width_min <= args.width:
        ap.error("need frames >= 1 and 0 < width-min <= width")

    print("# frame  spin[deg]  tilt[deg]  width")
    for i in range(args.frames):
        t = i / args.frames
        zoom = 0.5 - 0.5 * math.cos(2 * math.pi * t)     # 0 -> 1 -> 0, smooth
        width = args.width * (width_min / args.width) ** zoom
        print(f"{i} {360.0 * args.turns * t:.4f} "
              f"{args.tilt * math.sin(2 * math.pi * t):.4f} {width:.7g}")


if __name__ == "__main__":
    main()
