#!/usr/bin/env python3
"""
compare_methods.py -- quantify and plot the difference between the LINEAR and
LOG interpolation methods for a single target (Teff, [M/H], log g).

This is the explicit user comparison goal: BT-Settl flux rises super-linearly
with Teff in the blue/UV (Wien tail), so linear blending overestimates the
intermediate spectrum there. This tool makes that visible and numeric.

Outputs:
  - A figure (top panel: both SEDs overlaid in log-flux; bottom panel: the
    percent difference 100*(linear-log)/log vs wavelength).
  - A short console report of where and how large the differences are.

Usage:
  python compare_methods.py --teff 3457 --feh 0.123 --logg 4.79044 \
      --grid ./grid --out compare_k2-18.png
"""

import argparse
import sys

import numpy as np

from btsettl_io import SpectralGrid
from interp_btsettl import interpolate, normalize_pin, USER_SETTINGS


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


def make_plot(wav, linear, log_, out_path, title):
    import matplotlib
    matplotlib.use("Agg")  # headless-safe
    import matplotlib.pyplot as plt

    wav_um = wav / 1e4  # Angstrom -> micron for a friendlier axis
    pd = percent_diff(linear, log_)
    good = meaningful_mask(linear, log_)

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9, 7), sharex=True,
        gridspec_kw=dict(height_ratios=[2, 1]))

    ax1.plot(wav_um[good], linear[good], lw=0.6, label="linear (IDL native)")
    ax1.plot(wav_um[good], log_[good], lw=0.6, label="log10 flux")
    ax1.set_yscale("log")
    ax1.set_ylabel("flux  [erg/cm$^2$/s/$\\AA$, arb.]")
    ax1.set_title(title)
    ax1.legend(loc="best", fontsize=9)
    ax1.grid(alpha=0.25)

    ax2.axhline(0, color="k", lw=0.6)
    ax2.plot(wav_um[good], pd[good], lw=0.6, color="C3")
    ax2.set_ylabel("100*(lin-log)/log  [%]")
    ax2.set_xlabel("wavelength  [$\\mu$m]")
    ax2.grid(alpha=0.25)
    # Focus the x-axis on the region with meaningful flux.
    ax2.set_xlim(0, min(5.0, wav_um[good].max()))
    # Clip the y-axis to a robust range (the 1st/99th percentile of the real
    # differences) so the UV/blue structure is visible instead of being crushed
    # by a few extreme line-core outliers.
    if np.any(good):
        lo_p, hi_p = np.percentile(pd[good], [1, 99])
        pad = 0.1 * max(abs(lo_p), abs(hi_p), 1.0)
        ax2.set_ylim(lo_p - pad, hi_p + pad)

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
    p.add_argument("--out", default="compare_methods.png")
    p.add_argument("--flux-floor", type=float, dest="flux_floor")
    p.add_argument("--pin", action="append", metavar="AXIS",
                   help="axis to clamp to nearest node when data is missing "
                        "(Teff|logg|feh|all); repeatable")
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
    make_plot(wav, linear, log_, args.out, title)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
