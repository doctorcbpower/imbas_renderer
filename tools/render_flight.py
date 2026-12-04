#!/usr/bin/env python3
"""Render a camera path with layers mode and encode it as a movie.

Grid files are large, so the path is rendered in chunks: each chunk is written
by imbas_renderer, coloured to PNG in parallel and then deleted.  Frames whose
PNGs already exist are skipped, so an interrupted run can be resumed (delete
the frames directory after changing the view or the colours).

The camera file has one line per frame:

    frame  spin[deg]  tilt[deg]  width  [density_lo density_hi]

Everything after "--" is passed to imbas_renderer; it needs at least -isHDF5,
-input and the centre (-xc -yc -zc).  Do not pass -layers, -camera or -frames.

Example:

    render_flight.py --renderer ./imbas_renderer --camera camera.txt \\
        --outdir flight --styles density composite --q-range 1.05 1.7 -- \\
        -isHDF5 -dark_matter -units 0 -xc 28.47 -yc 23.90 -zc 23.38 \\
        -image_size 3840,2160 -layer_ngb 24 -input snap_062

Needs numpy, h5py, matplotlib, and ffmpeg on the PATH.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

from matplotlib.image import imsave

from colour_layers import colour


def camera_frames(path):
    """Frame numbers listed in the camera file."""
    frames = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                frames.append(int(line.split()[0]))
    if not frames:
        sys.exit(f"no frames in {path}")
    if frames != sorted(set(frames)):
        sys.exit(f"{path}: frame numbers must be unique and increasing")
    return frames


def png_path(outdir, style, frame):
    return os.path.join(outdir, style, f"frame.{frame:04d}.png")


def colour_frame(job):
    """Worker: colour one grid file in every style, then delete it."""
    grid, frame, opts = job
    q_used = None
    for style in opts["styles"]:
        rgb, _, q = colour(
            grid, opts["layer"], style, opts["density_range"], opts["q_range"],
            None, opts["gamma"], opts["supersample"])
        if style == "composite":
            q_used = q
        # write then rename, so a partial file is never taken as finished
        out = png_path(opts["outdir"], style, frame)
        imsave(out + ".part", rgb, format="png")
        os.replace(out + ".part", out)
    os.remove(grid)
    return q_used


def main():
    argv = sys.argv[1:]
    if "--" in argv:
        split = argv.index("--")
        argv, passthrough = argv[:split], argv[split + 1:]
    else:
        passthrough = []

    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--renderer", required=True, help="imbas_renderer binary")
    ap.add_argument("--camera", required=True, help="camera path file")
    ap.add_argument("--outdir", required=True, help="directory for frames and movies")
    ap.add_argument("--name", default="flight", help="movie file name root")
    ap.add_argument("--layer", default="dm")
    ap.add_argument("--styles", nargs="+", default=["density"],
                    choices=("density", "composite"))
    ap.add_argument("--density-range", nargs=2, type=float, metavar=("LO", "HI"),
                    help="fixed limits (default: per frame from the camera file)")
    ap.add_argument("--q-range", nargs=2, type=float, metavar=("LO", "HI"),
                    help="fixed hue limits (default: from the first frame)")
    ap.add_argument("--gamma", type=float, default=1.05,
                    help="composite brightness exponent")
    ap.add_argument("--supersample", type=int, default=2)
    ap.add_argument("--chunk", type=int, default=24,
                    help="frames rendered per renderer run")
    ap.add_argument("--jobs", type=int, default=4, help="colouring processes")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--crf", type=int, default=17, help="x264 quality")
    ap.add_argument("--no-movie", action="store_true",
                    help="write frames only (no ffmpeg needed)")
    args = ap.parse_args(argv)

    if not passthrough:
        sys.exit("renderer arguments are required after '--'")
    if not args.no_movie and shutil.which("ffmpeg") is None:
        sys.exit("ffmpeg not found on PATH")

    frames = camera_frames(args.camera)
    for style in args.styles:
        os.makedirs(os.path.join(args.outdir, style), exist_ok=True)

    todo = [f for f in frames
            if not all(os.path.exists(png_path(args.outdir, s, f))
                       for s in args.styles)]
    print(f"{len(frames)} frames, {len(todo)} to render")

    opts = dict(outdir=args.outdir, layer=args.layer, styles=args.styles,
                density_range=args.density_range, q_range=args.q_range,
                gamma=args.gamma, supersample=args.supersample)

    # Without fixed limits every frame would choose its own and flicker
    with open(args.camera) as f:
        first = next(l.split() for l in f
                     if l.strip() and not l.lstrip().startswith("#"))
    if len(first) < 6 and args.density_range is None:
        sys.exit("give --density-range, or density limits in the camera file")
    if "composite" in args.styles and args.q_range is None and todo != frames:
        sys.exit("resuming a composite movie needs --q-range")

    with tempfile.TemporaryDirectory(dir=args.outdir) as tmp, \
            ProcessPoolExecutor(max_workers=args.jobs) as pool:
        root = os.path.join(tmp, "grid")
        remaining = list(todo)
        while remaining:
            chunk, remaining = remaining[:args.chunk], remaining[args.chunk:]
            # The renderer takes a frame interval: frames inside it that are
            # already done are simply rendered again
            cmd = [args.renderer, *passthrough, "-layers", root + ".hdf5",
                   "-camera", args.camera,
                   "-frames", f"{chunk[0]},{chunk[-1]}"]
            run = subprocess.run(cmd, capture_output=True, text=True)
            if run.returncode != 0:
                sys.exit(f"renderer failed:\n{run.stdout[-3000:]}{run.stderr[-3000:]}")
            rendered = [f for f in frames if chunk[0] <= f <= chunk[-1]]
            jobs = [(f"{root}.{f:04d}.hdf5", f, opts) for f in rendered]

            if "composite" in args.styles and opts["q_range"] is None:
                q = colour_frame(jobs.pop(0))
                if q is None:
                    sys.exit("first frame is empty: give --q-range")
                opts["q_range"] = [float(q[0]), float(q[1])]
                print(f"hue limits locked: --q-range {q[0]:.3f} {q[1]:.3f}")
                jobs = [(g, f, opts) for g, f, _ in jobs]

            list(pool.map(colour_frame, jobs))
            print(f"frames {chunk[0]}-{chunk[-1]} done "
                  f"({len(todo) - len(remaining)}/{len(todo)})", flush=True)

    if args.no_movie:
        return
    if frames != list(range(frames[0], frames[0] + len(frames))):
        print("frame numbers have gaps: movies not encoded")
        return
    for style in args.styles:
        movie = os.path.join(args.outdir, f"{args.name}_{style}.mp4")
        subprocess.run([
            "ffmpeg", "-v", "error", "-y", "-framerate", str(args.fps),
            "-start_number", str(frames[0]),
            "-i", os.path.join(args.outdir, style, "frame.%04d.png"),
            "-frames:v", str(len(frames)),
            "-c:v", "libx264", "-preset", "slow", "-crf", str(args.crf),
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", movie], check=True)
        print(f"wrote {movie}")


if __name__ == "__main__":
    main()
