#!/usr/bin/env python3
"""Render the time-domain frames of a run as a video, without a display.

frames_movie.py RUN_DIR [-p PLANE] [-q QUANTITY] [-f FIRST:LAST[:STEP]] [-c A0:A1,B0:B1]
                       [--band ORDER -w WAVELENGTH] [--clip PERCENT | --limit V_M] [--log]
                       [--no-outline] [--fps N] [--width PX] [-o FILE]

RUN_DIR is the -o directory of `fdtd simulate`: the frames are read from frames/Efield_<PLANE>_*.h5,
the time step and the frame period from resolved_config.ini, the structure outline from
materials/MaterialIndex_<PLANE>.h5. Frames are read one at a time, except with --band, which holds
the selected frames in memory. Writes an MP4 with ffmpeg, from the PATH or the imageio-ffmpeg
package, else a folder of PNG frames.
"""
import argparse
import configparser
import glob
import math
import os
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

try:
    import scipy.fft as fft  # single precision transforms of single precision frames
except ImportError:
    fft = np.fft

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

EP0 = 8.85418781762e-12
MU0 = 1.2566370614e-06
C0 = 1.0 / math.sqrt(EP0 * MU0)  # the solver's c, core/constants.h


def parse_args():
    a = argparse.ArgumentParser(prog="frames_movie.py", usage=__doc__.split("\n\n")[1], description=__doc__.split("\n\n")[2],
                                add_help=False)
    a.add_argument("run", metavar="RUN_DIR", help="the -o directory of the run")
    a.add_argument("-p", "--plane", metavar="PLANE", default="XZ", type=str.upper, choices=["XY", "XZ", "YZ"], help="XY, XZ or YZ, default XZ")
    a.add_argument("-q", "--quantity", metavar="QUANTITY", default="norm", choices=["x", "y", "z", "norm"], help="x, y, z or norm, default norm")
    a.add_argument("-f", "--frames", metavar="FIRST:LAST[:STEP]", default=None, help="frame numbers, inclusive, default all")
    a.add_argument("-c", "--crop", metavar="A0:A1,B0:B1", default=None, help="cells along the plane's first and second axis")
    a.add_argument("--band", metavar="ORDER", type=int, default=0, help="keep only harmonic ORDER of the pump: 1 the pump, 3 the THG; over whole pulses")
    a.add_argument("-w", "--wavelength", metavar="WAVELENGTH", type=float, default=None, help="pump wavelength [m], with --band")
    a.add_argument("--clip", metavar="PERCENT", type=float, default=99.9, help="colour limit: the largest per-frame percentile of |value|, default 99.9")
    a.add_argument("--limit", metavar="V_M", type=float, default=None, help="colour limit [V/m], instead of --clip")
    a.add_argument("--log", action="store_true", help="logarithmic colours, |E| only, 3 decades")
    a.add_argument("--no-outline", action="store_true", help="no structure outline")
    a.add_argument("--fps", metavar="N", type=int, default=25, help="default 25")
    a.add_argument("--width", metavar="PX", type=int, default=1200, help="video width [px], default 1200")
    a.add_argument("-o", "--output", metavar="FILE", default=None, help="default RUN_DIR/movies/E<QUANTITY>_<PLANE>[_h<ORDER>].mp4")
    a.add_argument("-h", "--help", action="help", help="this help")
    o = a.parse_args()
    if o.band and o.wavelength is None:
        a.error("--band needs --wavelength")
    if o.log and o.quantity != "norm":
        a.error("--log needs -q norm")
    return o


def run_timing(run, plane):
    """dt [s] and the frame period [steps], as the solver computes them."""
    path = os.path.join(run, "resolved_config.ini")
    cfg = configparser.ConfigParser(strict=False, inline_comment_prefixes=(";", "#"), interpolation=None)
    if not cfg.read(path):
        sys.exit(f"frames_movie: no {path}")
    grid = cfg["grid"]
    d = min(float(grid["dx"]), float(grid["dy"]), float(grid["dz"]))
    dt = float(grid["courant"]) * d / C0
    period = int(cfg["output"][f"frames_{plane.lower()}"])
    if period <= 0:
        sys.exit(f"frames_movie: frames_{plane.lower()} is off in {path}")
    cells = {a: float(grid[f"d{a}"]) for a in "xyz"}
    return dt, period, cells


def frame_files(run, plane, selection):
    pattern = os.path.join(run, "frames", f"Efield_{plane}_*.h5")
    found = []
    for path in glob.glob(pattern):
        m = re.search(r"_(\d+)\.h5$", path)
        if m:
            found.append((int(m.group(1)), path))
    found.sort()
    if not found:
        sys.exit(f"frames_movie: no {pattern}")
    if selection:
        parts = [int(p) if p else None for p in selection.split(":")]
        first = parts[0] if parts[0] is not None else found[0][0]
        last = parts[1] if len(parts) > 1 and parts[1] is not None else found[-1][0]
        step = parts[2] if len(parts) > 2 and parts[2] else 1
        wanted = set(range(first, last + 1, step))
        found = [f for f in found if f[0] in wanted]
        if not found:
            sys.exit(f"frames_movie: no frame in {selection}")
    return found


def crop_slices(crop):
    if not crop:
        return (slice(None), slice(None))
    a, b = crop.split(",")
    sa = slice(*[int(v) for v in a.split(":")])
    sb = slice(*[int(v) for v in b.split(":")])
    return (sb, sa)  # arrays are [second axis][first axis]


def read(path, quantity, window):
    with h5py.File(path, "r") as f:
        if quantity == "norm":
            s = sum(np.square(f[c][window].astype(np.float64)) for c in "xyz")
            return np.sqrt(s).astype(np.float32)
        return f[quantity][window].astype(np.float32)


def band_pass(files, quantity, window, sample_time, pump, order):
    """Every pixel's trace filtered to a Gaussian band of half width 0.3 f around order f, f the pump
    frequency [Hz]; |E| is the norm of the filtered components. The traces should start and end near
    zero: the FFT joins their ends."""
    centre = order * pump
    nyquist = 0.5 / sample_time
    if centre > 0.8 * nyquist:
        sys.exit(f"frames_movie: {centre:.3e} Hz is above 0.8 of the frame Nyquist {nyquist:.3e} Hz, write frames more often")
    f = np.fft.rfftfreq(len(files), sample_time)
    gain = np.exp(-0.5 * ((f - centre) / (0.3 * pump)) ** 2)[:, None, None]
    total = None
    for c in ("xyz" if quantity == "norm" else quantity):
        stack = np.stack([read(p, c, window) for _, p in files])
        spectrum = fft.rfft(stack, axis=0)
        del stack
        spectrum *= gain.astype(spectrum.real.dtype)
        filtered = fft.irfft(spectrum, n=len(files), axis=0).astype(np.float32, copy=False)
        del spectrum
        if quantity != "norm":
            return filtered
        total = np.square(filtered) if total is None else total + np.square(filtered)
    return np.sqrt(total)


def colour_limit(frames, o):
    if o.limit is not None:
        return o.limit
    limit = max(float(np.percentile(np.abs(frame), o.clip)) for frame in frames())
    return limit or 1.0


def outlines(run, plane, window):
    """One mask per material other than the host, the most common one, on any Yee component."""
    path = os.path.join(run, "materials", f"MaterialIndex_{plane}.h5")
    if not os.path.exists(path):
        return []
    with h5py.File(path, "r") as f:
        m = np.stack([f[c][window] for c in "xyz"])
    values, counts = np.unique(m, return_counts=True)
    host = values[counts.argmax()]
    return [(m == v).any(axis=0).astype(np.float32) for v in values if v != host]


def ffmpeg_path():
    exe = shutil.which("ffmpeg")
    if exe:
        return exe
    try:
        import imageio_ffmpeg

        return imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        return None


def main():
    o = parse_args()
    dt, period, cells = run_timing(o.run, o.plane)
    files = frame_files(o.run, o.plane, o.frames)
    window = crop_slices(o.crop)
    sample_time = period * dt * (files[1][0] - files[0][0] if len(files) > 1 else 1)

    if o.band:
        data = band_pass(files, o.quantity, window, sample_time, C0 / o.wavelength, o.band)
        frames = lambda: iter(data)  # noqa: E731
    else:
        frames = lambda: (read(p, o.quantity, window) for _, p in files)  # noqa: E731
    first = next(frames())

    with h5py.File(files[0][1], "r") as f:
        position = int(f.attrs["position"][0])
    a, b = o.plane[0].lower(), o.plane[1].lower()
    normal = ({"x", "y", "z"} - {a, b}).pop()
    a0 = (window[1].start or 0) * cells[a]
    b0 = (window[0].start or 0) * cells[b]
    extent = [a0 * 1e9, (a0 + first.shape[1] * cells[a]) * 1e9, b0 * 1e9, (b0 + first.shape[0] * cells[b]) * 1e9]

    limit = colour_limit(frames, o)
    if o.quantity == "norm":
        cmap = "jet"
        norm = matplotlib.colors.LogNorm(limit * 1e-3, limit) if o.log else matplotlib.colors.Normalize(0, limit)
        label = "|E| [V/m]"
    else:
        cmap = "RdBu_r"
        norm = matplotlib.colors.Normalize(-limit, limit)
        label = f"E{o.quantity} [V/m]"
    if o.band:
        label += f", harmonic {o.band}"

    aspect = first.shape[0] / first.shape[1]
    dpi = 100
    fig, ax = plt.subplots(figsize=(o.width / dpi, max(o.width * aspect * 0.85, 300) / dpi), dpi=dpi)
    image = ax.imshow(np.clip(first, limit * 1e-3, None) if o.log else first, origin="lower", extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
    fig.colorbar(image, ax=ax, label=label)
    ax.set_xlabel(f"{a} [nm]")
    ax.set_ylabel(f"{b} [nm]")
    if not o.no_outline:
        for mask in outlines(o.run, o.plane, window):
            if mask.any() and not mask.all():
                ax.contour(mask, levels=[0.5], colors="w" if o.quantity == "norm" else "k", linewidths=0.6, extent=extent, origin="lower")
    title = ax.set_title("")
    fig.tight_layout()
    fig.canvas.draw()
    w, h = fig.canvas.get_width_height()

    stem = f"E{o.quantity}_{o.plane}" + (f"_h{o.band}" if o.band else "")
    out = o.output or os.path.join(o.run, "movies", stem + ".mp4")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    exe = ffmpeg_path()
    if exe:
        cmd = [exe, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", f"{w}x{h}", "-r", str(o.fps), "-i", "-",
               "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", out]
        sink = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    else:
        out = os.path.splitext(out)[0]
        os.makedirs(out, exist_ok=True)

    for n, ((number, _), frame) in enumerate(zip(files, frames())):
        image.set_data(np.clip(frame, limit * 1e-3, None) if o.log else frame)
        title.set_text(f"{normal} = {position * cells[normal] * 1e9:.0f} nm   step {number * period}   t = {number * period * dt * 1e15:.2f} fs")
        fig.canvas.draw()
        if exe:
            sink.stdin.write(fig.canvas.buffer_rgba().tobytes())
        else:
            fig.savefig(os.path.join(out, f"{n:05d}.png"), dpi=dpi)
    if exe:
        sink.stdin.close()
        if sink.wait() != 0:
            sys.exit("frames_movie: ffmpeg failed")
    print(f"movie: file,frames,limit_v_m\nmovie: {out},{len(files)},{limit:.4e}")


if __name__ == "__main__":
    main()
