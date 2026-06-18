#!/usr/bin/env python3
"""
plot_sed.py -- plot one or more generated BT-Settl SED files.

This is the "did it work / what does it look like" companion to
interp_btsettl.py. It reads the 2-column (wavelength_Angstrom, flux) text SEDs
that interp_btsettl.py writes -- '#'-commented provenance header, then bare
'(F16.3,8X,E17.6)' data rows -- and plots flux vs wavelength. Pass several
files to overlay them (e.g. compare a few Teff, or a linear vs log output).

Unlike compare_methods.py (which re-runs the interpolator to contrast the two
blend methods for one target), this tool plots whatever SED files already exist
on disk -- it does NOT touch the grid or the interpolator.

It is forgiving about its input: any line whose first token is not a number is
treated as a comment (matching the loader's contract), so it also reads the
raw SVO BT-Settl files and ExoRT/solar-style SEDs, not only our own output.

The axes are linear by default (wavelength 0-6 um, the band that matters for
RT / photochemistry; major ticks every 1 um, minor every 0.1 um); use --xlim,
--log-x, --log-y to change them. A boxcar-smoothed trace is drawn over each
spectrum (the raw line fades to faint context behind it) so the SED shape is
easy to read through the line noise -- tune with --smooth-window or turn off
with --no-smooth. With --corners it also overlays the corner-model spectra named
in the SED's provenance header as light grey lines, so you can see the envelope
the interpolation sits inside.

Usage:
  python plot_sed.py spectra/interp_out.txt
  python plot_sed.py spectra/interp_out.txt --corners --grid ./grid
  python plot_sed.py spectra/k2-18_linear.txt spectra/k2-18_log.txt --out plots/k2-18.png
  python plot_sed.py spectra/*.txt --log-x --xlim 0.1 5 --out plots/seds.png
"""

import argparse
import os
import sys

import numpy as np


def _is_number(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


def read_sed(path):
    """Read a 2-column (wavelength_Angstrom, flux) SED, skipping any header.

    Mirrors the reader contract used elsewhere in this repo: a line is data
    only if its first whitespace-delimited token parses as a float. Anything
    else (lines starting with '#', ';', '!', '*', or column labels) is a
    comment. Returns (wav, flux) as float arrays sorted by wavelength.
    """
    wav, flux = [], []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2 or not _is_number(parts[0]):
                continue
            try:
                w = float(parts[0])
                f = float(parts[1])
            except ValueError:
                continue
            wav.append(w)
            flux.append(f)
    if not wav:
        raise ValueError(f"No 2-column numeric data found in {path!r}")
    wav = np.asarray(wav, dtype=float)
    flux = np.asarray(flux, dtype=float)
    order = np.argsort(wav)
    return wav[order], flux[order]


def corner_files_from_header(path):
    """Parse the corner-model filenames out of a generated SED's provenance
    header.

    interp_btsettl.py writes one line per corner, e.g.:
        #   Teff=3400 logg=4.5 [M/H]=0.0 alpha=0.0  lte034-4.5-0.0a+0.0...txt
    We pull the trailing 'lte...' basename off each such line. Returns a list of
    basenames (possibly empty if the file has no such header, e.g. a raw SVO
    file or an SED written with provenance=None).
    """
    names = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s.startswith("#"):
                if s and _is_number(s.split()[0]):
                    break  # header is contiguous at the top; stop at data
                continue
            # The corner lines carry "Teff=" and end in the lte... filename.
            if "Teff=" in s and "[M/H]=" in s:
                last = s.split()[-1]
                if last.startswith("lte"):
                    names.append(last)
    return names


def find_corner_spectra(sed_path, grid_dir):
    """Locate and read the corner spectra named in `sed_path`'s header.

    Searches `grid_dir` (recursively) for each corner basename. Returns a list
    of (basename, wav, flux). Corners that can't be found or read are skipped
    with a warning, so a missing/partial grid degrades to "fewer light lines"
    rather than an error.
    """
    import glob

    names = corner_files_from_header(sed_path)
    if not names:
        print(f"[warn] {sed_path}: no corner files listed in header "
              f"(SED written without provenance, or not our format); "
              f"skipping corner overlay", file=sys.stderr)
        return []

    # Index the grid once by basename so repeated corners are cheap.
    index = {}
    for p in glob.glob(os.path.join(grid_dir, "**", "*.dat.txt"), recursive=True):
        index.setdefault(os.path.basename(p), p)

    corners = []
    for name in names:
        p = index.get(name)
        if p is None:
            print(f"[warn] corner file not found under {grid_dir!r}: {name}",
                  file=sys.stderr)
            continue
        try:
            w, f = read_sed(p)
        except (OSError, ValueError) as e:
            print(f"[warn] could not read corner {name}: {e}", file=sys.stderr)
            continue
        corners.append((name, w, f))
    return corners


def label_from_header(path):
    """Build a short legend label from a generated SED's provenance header.

    If the file carries our '# teff = ... # logg = ... # meta = ...' header,
    summarize it as e.g. 'Teff=3457 logg=4.79 [M/H]=0.12 (log)'. Otherwise fall
    back to the bare filename.
    """
    fields = {}
    method = None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s.startswith("#"):
                # Header is contiguous at the top; stop at first data row.
                if s and _is_number(s.split()[0]):
                    break
                continue
            body = s.lstrip("#").strip()
            for key in ("teff", "logg", "meta", "method"):
                prefix = key + " = "
                if body.startswith(prefix):
                    val = body[len(prefix):].split()[0]
                    if key == "method":
                        method = val
                    else:
                        fields[key] = val
    if not fields:
        return os.path.basename(path)
    parts = []
    if "teff" in fields:
        parts.append(f"Teff={fields['teff']}")
    if "logg" in fields:
        parts.append(f"logg={fields['logg']}")
    if "meta" in fields:
        parts.append(f"[M/H]={fields['meta']}")
    label = " ".join(parts)
    if method:
        label += f" ({method})"
    return label


def smooth_spectrum(wav, flux, window_um):
    """Boxcar-average a spectrum onto a uniform `window_um`-wide wavelength grid.

    BT-Settl spectra are densely + irregularly sampled (~390k points), so a
    fixed-N running mean would smooth unevenly in wavelength. Instead we bin the
    flux into uniform bins `window_um` microns wide (across the data's range)
    and take the mean flux per occupied bin. Returns (wav_um, flux) of the bin
    centres -- a clean low-resolution trace the eye can follow through the line
    noise. `flux` is averaged in the same (linear) space the points live in.
    """
    wav_um = wav / 1e4  # Angstrom -> micron
    lo, hi = wav_um.min(), wav_um.max()
    if window_um <= 0 or hi <= lo:
        return wav_um, flux
    nbins = max(1, int(np.ceil((hi - lo) / window_um)))
    edges = np.linspace(lo, hi, nbins + 1)
    # Sum flux and count per bin, then mean = sum/count for occupied bins.
    idx = np.clip(np.digitize(wav_um, edges) - 1, 0, nbins - 1)
    fsum = np.bincount(idx, weights=flux, minlength=nbins)
    count = np.bincount(idx, minlength=nbins)
    occ = count > 0
    centres = 0.5 * (edges[:-1] + edges[1:])
    return centres[occ], (fsum[occ] / count[occ])


def make_plot(seds, out_path, log_x=False, log_y=False, xlim=(0.0, 6.0),
              title=None, corners=None, smooth_um=0.02):
    """Plot a list of (label, wav_Angstrom, flux) tuples and save to out_path.

    `corners`, if given, is a list of (basename, wav, flux) corner-model spectra
    drawn as light thin grey lines behind the SEDs, to show the envelope the
    interpolation sits inside.

    `smooth_um` > 0 adds a boxcar-smoothed trace (bin width in microns) over
    each SED and corner: the raw spectrum is drawn very faint and the smoothed
    line bold on top, so the smoothed shape is easy to read through the line
    noise. `smooth_um = 0` disables smoothing (raw lines drawn at full weight).
    """
    import matplotlib
    matplotlib.use("Agg")  # headless-safe
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    smoothing = smooth_um and smooth_um > 0
    fig, ax = plt.subplots(figsize=(9, 5.5))

    def _draw(wav, flux, **kw):
        wav_um = wav / 1e4  # Angstrom -> micron
        if log_y:
            # Don't let non-positive floor rows break the log axis.
            good = flux > 0
            return ax.plot(wav_um[good], flux[good], **kw)
        return ax.plot(wav_um, flux, **kw)

    def _draw_smooth(wav, flux, **kw):
        sw_um, sf = smooth_spectrum(wav, flux, smooth_um)
        if log_y:
            good = sf > 0
            return ax.plot(sw_um[good], sf[good], **kw)
        return ax.plot(sw_um, sf, **kw)

    # When smoothing, the raw spectrum becomes faint context behind the bold
    # smoothed line; when not, the raw line carries full weight.
    raw_sed_kw = dict(lw=0.4, alpha=0.35) if smoothing else dict(lw=0.9)
    raw_cnr_kw = dict(lw=0.3, alpha=0.25) if smoothing else dict(lw=0.4, alpha=0.7)

    # Draw corner spectra FIRST, as light thin grey lines, so they sit behind
    # the interpolated SEDs and read as background context. Only the first gets
    # a legend entry, to keep the legend from filling with up to 8 near-
    # identical "corner" rows.
    for i, (_, cwav, cflux) in enumerate(corners or []):
        first = i == 0
        _draw(cwav, cflux, color="0.6", zorder=1, **raw_cnr_kw,
              label=(None if smoothing else "corner models") if first else None)
        if smoothing:
            _draw_smooth(cwav, cflux, lw=0.9, color="0.45", alpha=0.9, zorder=2,
                         label="corner models (smoothed)" if first else None)

    # A single interpolated SED is drawn black for contrast against the grey
    # corners; multiple overlaid SEDs keep the colour cycle so they stay
    # distinguishable from each other.
    single_sed = len(seds) == 1
    for label, wav, flux in seds:
        sed_color = "black" if single_sed else None
        line = _draw(wav, flux, zorder=3, color=sed_color, **raw_sed_kw,
                     label=(label if not smoothing else None))
        if smoothing:
            color = sed_color or (line[0].get_color() if line else None)
            _draw_smooth(wav, flux, lw=1.3, color=color, zorder=4,
                         label=(label or "interpolated") + " (smoothed)")

    if log_x:
        ax.set_xscale("log")

    # Scale the y-axis to the SED flux *inside the visible x-window*, not the
    # whole spectrum: matplotlib's autoscale would otherwise fit the full
    # 0-1000 um range. Use the SEDs (not the corners) as the reference.
    in_win = []
    for _, wav, flux in seds:
        wav_um = wav / 1e4
        sel = flux > 0
        if xlim is not None:
            sel &= (wav_um >= xlim[0]) & (wav_um <= xlim[1])
        if np.any(sel):
            in_win.append(flux[sel])
    if log_y:
        ax.set_yscale("log")
        # Floor rows (~1e-98) would otherwise compress the whole spectrum into a
        # thin band at the top. Clamp to a fixed dynamic span below the in-window
        # peak: 8 decades shows molecular bands and the blue/UV falloff without
        # diving into the numerical floor.
        if in_win:
            peak = max(arr.max() for arr in in_win)
            ax.set_ylim(peak * 1e-8, peak * 3.0)
    else:
        # Linear y: floor rows sit at ~0 and are harmless; just frame from 0 to
        # a little above the in-window peak.
        if in_win:
            peak = max(arr.max() for arr in in_win)
            ax.set_ylim(0.0, peak * 1.05)
    if xlim is not None:
        ax.set_xlim(*xlim)
    if not log_x:
        # Major ticks every 1 um, minor every 0.1 um (only meaningful on a
        # linear wavelength axis).
        ax.xaxis.set_major_locator(MultipleLocator(1.0))
        ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.set_xlabel("wavelength  [$\\mu$m]")
    ax.set_ylabel("flux  [erg/cm$^2$/s/$\\AA$, arb.]")
    ax.set_title(title or "BT-Settl interpolated SED")
    if len(seds) > 1 or seds[0][0] or corners or smoothing:
        ax.legend(loc="best", fontsize=9)
    # Major gridlines solid-ish, minor gridlines fainter, to match the ticks.
    ax.grid(alpha=0.3, which="major")
    ax.grid(alpha=0.12, which="minor")

    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    print(f"[done] wrote figure -> {out_path}")


def _parse_args(argv):
    p = argparse.ArgumentParser(
        description="Plot one or more generated BT-Settl SED text files.")
    p.add_argument("seds", nargs="+", metavar="SED",
                   help="2-column SED text file(s) to plot (overlaid)")
    p.add_argument("--out", default="plots/sed.png",
                   help="output figure path (default: plots/sed.png)")
    p.add_argument("--log-x", action="store_true",
                   help="use a log wavelength axis (default: linear)")
    p.add_argument("--log-y", action="store_true",
                   help="use a log flux axis (default: linear)")
    p.add_argument("--xlim", type=float, nargs=2, metavar=("LO", "HI"),
                   default=[0.0, 6.0],
                   help="wavelength axis limits in microns (default: 0 6)")
    p.add_argument("--corners", action="store_true",
                   help="overlay the corner-model spectra named in each SED's "
                        "provenance header (light grey lines) for context on "
                        "the interpolation; needs --grid")
    p.add_argument("--grid", default="./grid",
                   help="grid directory to find corner files in "
                        "(default: ./grid; only used with --corners)")
    p.add_argument("--smooth-window", type=float, default=0.02,
                   dest="smooth_window", metavar="UM",
                   help="boxcar smoothing window in microns for the smoothed "
                        "overlay (default: 0.02 = 200 A)")
    p.add_argument("--no-smooth", action="store_true",
                   help="disable the smoothed overlay (draw only raw spectra)")
    p.add_argument("--title", help="override the plot title")
    return p.parse_args(argv)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    args = _parse_args(argv)

    seds = []
    for path in args.seds:
        try:
            wav, flux = read_sed(path)
        except (OSError, ValueError) as e:
            print(f"[error] {e}", file=sys.stderr)
            return 1
        # Only label with provenance when overlaying; a single SED needs no
        # legend, but the header summary still makes a good title.
        label = label_from_header(path) if len(args.seds) > 1 else ""
        seds.append((label, wav, flux))
        print(f"[read] {path}: {len(wav)} points, "
              f"{wav.min() / 1e4:g}-{wav.max() / 1e4:g} um")

    corners = []
    if args.corners:
        for path in args.seds:
            corners.extend(find_corner_spectra(path, args.grid))
        print(f"[corners] overlaying {len(corners)} corner model(s)")

    title = args.title
    if title is None and len(args.seds) == 1:
        # Use the single file's provenance summary as the title if present.
        summary = label_from_header(args.seds[0])
        if summary != os.path.basename(args.seds[0]):
            title = summary

    make_plot(seds, args.out,
              log_x=args.log_x, log_y=args.log_y,
              xlim=tuple(args.xlim) if args.xlim else None,
              title=title, corners=corners,
              smooth_um=0.0 if args.no_smooth else args.smooth_window)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
