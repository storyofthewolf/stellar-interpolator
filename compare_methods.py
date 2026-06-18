#!/usr/bin/env python3
"""
compare_methods.py -- quantify and plot the difference between the LINEAR and
LOG interpolation methods for a single target (Teff, [M/H], log g).

This is the explicit user comparison goal: BT-Settl flux rises super-linearly
with Teff in the blue/UV (Wien tail), so linear blending overestimates the
intermediate spectrum there. This tool makes that visible and numeric.

Outputs:
  - A figure styled to match plot_sed.py (linear axes, each spectrum a bold
    boxcar-smoothed trace over its faint raw line): top panel overlays the two
    SEDs, bottom panel shows the percent difference 100*(linear-log)/log vs
    wavelength.
  - A short console report of where and how large the differences are.

Usage:
  python compare_methods.py --teff 3457 --feh 0.123 --logg 4.79044 \
      --grid ./grid --out plots/compare_k2-18.png
"""

import argparse
import os
import sys

import numpy as np

from btsettl_io import SpectralGrid
from interp_btsettl import interpolate, normalize_pin, USER_SETTINGS
from plot_sed import smooth_spectrum


def percent_diff(linear, log_, floor=1e-99):
    """100*(linear - log)/log, with the denominator floored to avoid blowups."""
    denom = np.maximum(np.abs(log_), floor)
    return 100.0 * (linear - log_) / denom


def meaningful_mask(linear, log_, rel=1e-6):
    """Mask of points with real flux in both spectra.

    The deep-UV rows sit at the BT-Settl flux floor (~1e-98); their percent
    difference is a divide-by-near-zero artifact, not physics. We keep only
    points whose flux exceeds `rel` times the spectrum peak in BOTH methods, so
    the reported/plotted differences reflect the actual SED shape change.
    """
    peak = max(linear.max(), log_.max())
    thresh = peak * rel
    return (linear > thresh) & (log_ > thresh)


def report(wav, linear, log_):
    """Print a band-by-band summary of the linear-vs-log percent difference."""
    pd = percent_diff(linear, log_)
    # Only summarize where there is real (non-floored) flux in both.
    good = meaningful_mask(linear, log_)
    bands = [
        ("FUV   <0.2um",     0,      2000),
        ("NUV   0.2-0.4um",  2000,   4000),
        ("vis   0.4-0.7um",  4000,   7000),
        ("NIR   0.7-2.5um",  7000,   25000),
        ("MIR   >2.5um",     25000,  np.inf),
    ]
    print("\n[linear vs log]  percent diff 100*(lin-log)/log, |.| stats per band:")
    print(f"  {'band':<16} {'npts':>7} {'mean%':>8} {'median%':>8} {'max%':>9}")
    for name, lo, hi in bands:
        sel = good & (wav >= lo) & (wav < hi)
        if not np.any(sel):
            continue
        a = np.abs(pd[sel])
        print(f"  {name:<16} {sel.sum():>7d} {a.mean():>8.2f} "
              f"{np.median(a):>8.2f} {a.max():>9.2f}")


def make_plot(wav, linear, log_, out_path, title, xlim=(0.0, 6.0),
              smooth_um=0.02):
    """Plot linear vs log SEDs and their percent difference, matching the
    style of plot_sed.py: linear axes, with each spectrum drawn as a bold
    boxcar-smoothed trace over its own faint raw line (the line noise reads as
    light shading behind the smoothed shape). `smooth_um <= 0` disables the
    smoothing and draws the raw spectra at full weight instead.
    """
    import matplotlib
    matplotlib.use("Agg")  # headless-safe
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    wav_um = wav / 1e4  # Angstrom -> micron for a friendlier axis
    pd = percent_diff(linear, log_)
    good = meaningful_mask(linear, log_)
    smoothing = smooth_um and smooth_um > 0

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9, 7), sharex=True,
        gridspec_kw=dict(height_ratios=[2, 1]))

    # When smoothing, the raw spectrum becomes faint context behind the bold
    # smoothed line; when not, the raw line carries full weight.
    raw_kw = dict(lw=0.4, alpha=0.35) if smoothing else dict(lw=0.9)

    def _draw(ax, y, color, label, zorder):
        """Draw one spectrum: faint raw trace, plus a bold smoothed trace on
        top when smoothing. Returns nothing; labels go on the smoothed line so
        the legend describes what the eye actually follows."""
        ax.plot(wav_um[good], y[good], color=color, zorder=zorder,
                label=(None if smoothing else label), **raw_kw)
        if smoothing:
            sw_um, sf = smooth_spectrum(wav[good], y[good], smooth_um)
            ax.plot(sw_um, sf, color=color, lw=1.3, zorder=zorder + 1,
                    label=label)

    # Top panel: the two SEDs overlaid, linear flux axis (matches plot_sed.py).
    _draw(ax1, linear, "C0", "linear (IDL native)", zorder=3)
    _draw(ax1, log_, "C1", "log10 flux", zorder=5)
    ax1.set_ylabel("flux  [erg/cm$^2$/s/$\\AA$, arb.]")
    ax1.set_title(title)
    ax1.legend(loc="best", fontsize=9)
    # Frame the linear y-axis from 0 to a little above the in-window peak.
    in_win = good.copy()
    if xlim is not None:
        in_win &= (wav_um >= xlim[0]) & (wav_um <= xlim[1])
    if np.any(in_win):
        peak = max(linear[in_win].max(), log_[in_win].max())
        ax1.set_ylim(0.0, peak * 1.05)
    ax1.grid(alpha=0.3, which="major")
    ax1.grid(alpha=0.12, which="minor")

    # Bottom panel: percent difference. Same faint-raw / bold-smoothed treatment
    # so the systematic blue/UV bias reads through the line-core scatter.
    ax2.axhline(0, color="k", lw=0.6, zorder=2)
    ax2.plot(wav_um[good], pd[good], color="C3", zorder=3, **raw_kw)
    if smoothing:
        sw_um, spd = smooth_spectrum(wav[good], pd[good], smooth_um)
        ax2.plot(sw_um, spd, color="C3", lw=1.3, zorder=4)
    ax2.set_ylabel("100*(lin-log)/log  [%]")
    ax2.set_xlabel("wavelength  [$\\mu$m]")
    ax2.grid(alpha=0.3, which="major")
    ax2.grid(alpha=0.12, which="minor")
    # Clip the y-axis to a robust range (the 1st/99th percentile of the real
    # differences) so the UV/blue structure is visible instead of being crushed
    # by a few extreme line-core outliers.
    if np.any(good):
        lo_p, hi_p = np.percentile(pd[good], [1, 99])
        pad = 0.1 * max(abs(lo_p), abs(hi_p), 1.0)
        ax2.set_ylim(lo_p - pad, hi_p + pad)

    # Linear wavelength axis: major ticks every 1 um, minor every 0.1 um
    # (shared x, so setting it on ax2 covers both panels).
    if xlim is not None:
        ax2.set_xlim(*xlim)
    else:
        ax2.set_xlim(0, min(6.0, wav_um[good].max()))
    ax2.xaxis.set_major_locator(MultipleLocator(1.0))
    ax2.xaxis.set_minor_locator(MultipleLocator(0.1))

    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    print(f"[done] wrote figure -> {out_path}")


def _parse_args(argv):
    p = argparse.ArgumentParser(
        description="Compare linear vs log BT-Settl interpolation for a target.")
    p.add_argument("--teff", type=float)
    p.add_argument("--feh", type=float)
    p.add_argument("--logg", type=float)
    p.add_argument("--grid")
    p.add_argument("--out", default="plots/compare_methods.png")
    p.add_argument("--flux-floor", type=float, dest="flux_floor")
    p.add_argument("--pin", action="append", metavar="AXIS",
                   help="axis to clamp to nearest node when data is missing "
                        "(Teff|logg|feh|all); repeatable")
    p.add_argument("--xlim", type=float, nargs=2, metavar=("LO", "HI"),
                   default=[0.0, 6.0],
                   help="wavelength axis limits in microns (default: 0 6)")
    p.add_argument("--smooth-window", type=float, default=0.02,
                   dest="smooth_window", metavar="UM",
                   help="boxcar smoothing window in microns for the smoothed "
                        "overlay (default: 0.02 = 200 A)")
    p.add_argument("--no-smooth", action="store_true",
                   help="disable the smoothed overlay (draw only raw spectra)")
    return p.parse_args(argv)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    args = _parse_args(argv)
    cfg = dict(USER_SETTINGS)
    for k in ("teff", "feh", "logg", "grid", "flux_floor"):
        v = getattr(args, k)
        if v is not None:
            cfg[k] = v

    pin = normalize_pin(args.pin) if args.pin else normalize_pin(
        list(cfg.get("pin", ())))
    try:
        grid = SpectralGrid.from_dir(cfg["grid"])
        wav, linear, _ = interpolate(grid, cfg["teff"], cfg["feh"], cfg["logg"],
                                     method="linear", flux_floor=cfg["flux_floor"],
                                     pin=pin, verbose=True)
        _, log_, _ = interpolate(grid, cfg["teff"], cfg["feh"], cfg["logg"],
                                 method="log", flux_floor=cfg["flux_floor"],
                                 pin=pin, verbose=False)
    except (ValueError, FileNotFoundError) as e:
        print(f"[error] {e}", file=sys.stderr)
        return 1

    report(wav, linear, log_)
    title = (f"BT-Settl interp: Teff={cfg['teff']:g} K, "
             f"[M/H]={cfg['feh']:g}, logg={cfg['logg']:g}")
    make_plot(wav, linear, log_, args.out, title,
              xlim=tuple(args.xlim) if args.xlim else None,
              smooth_um=0.0 if args.no_smooth else args.smooth_window)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
