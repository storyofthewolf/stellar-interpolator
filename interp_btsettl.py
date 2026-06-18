#!/usr/bin/env python3
"""
interp_btsettl.py -- interpolate a BT-Settl stellar SED for arbitrary
(Teff, [M/H], log g).

This is a standalone, RT-code-agnostic port + extension of Eric Wolf's IDL
scripts:
  /Users/wolfe/IDLWorkspace/stellar_spectra_tools/make_k218_spectra.pro
      -- full 8-corner trilinear over (Teff x [M/H] x log g), all LINEAR flux.
  /Users/wolfe/IDLWorkspace/stellar_spectra_tools/make_btsettl_TEFFinterp.pro
      -- 1-D Teff-only linear blend of two bracketing files.

What it does (reproducing the IDL "native/linear" method exactly):
  1. Find the (up to) 8 corner spectra bracketing the target in Teff, logg, [M/H].
  2. Resample every corner onto corner-1's wavelength grid with linear interp
     (np.interp == IDL interpol).
  3. Blend pairwise with fac = (target-lo)/(hi-lo), collapsing meta -> logg ->
     Teff. That is standard trilinear; the result is the 8-corner interpolation.

What it adds (an explicit user goal -- compare the two):
  --method linear : the exact native behaviour above (baseline / reference).
  --method log    : identical structure, but blend in log10(flux) space, which
                    is physically better because BT-Settl flux spans many orders
                    of magnitude and rises super-linearly with Teff in the blue/UV.

Output contract: a 2-column text file (wavelength in Angstrom, flux), written in
the IDL format '(F16.3,8X,E17.6)' so it drops straight into ExoRT's
makeStellarSpectrum_fromSED.py (or any other RT code). Absolute flux scale is
arbitrary -- downstream tools renormalize.

Usage (CLI):
  python interp_btsettl.py --teff 3457 --feh 0.123 --logg 4.79044 \
      --method linear --grid ./grid --out spectra/k2-18_linear.txt

There is also a USER SETTINGS block below, mirroring the ExoRT python tools'
dual CLI/settings pattern -- edit it and run with no args if you prefer.
"""

import argparse
import os
import sys

import numpy as np

from btsettl_io import (SpectralGrid, read_spectrum, bracket,
                        pin_or_bracket, nearest)


# ===========================================================================
# USER SETTINGS  (used only when the script is run with NO command-line args)
# ===========================================================================
USER_SETTINGS = dict(
    teff=3457.0,        # K
    feh=0.123,          # [M/H], dex
    logg=4.79044,       # log(cm/s^2)
    method="log",       # "linear" or "log"
    grid="./grid",      # directory holding the BT-Settl files
    out="spectra/interp_out.txt",
    flux_floor=1e-99,   # floor for log-space blending (guards zeros/negatives)
    pin=(),             # axes allowed to clamp to nearest node when data is
                        # missing: any of ("Teff", "logg", "[M/H]")
)
# ===========================================================================


def blend(lo_spec, hi_spec, frac, method, flux_floor):
    """Blend two aligned spectra by upper-node weight `frac`.

    method="linear":  lo*(1-frac) + hi*frac            (IDL native)
    method="log":     10**(log lo*(1-frac) + log hi*frac), with non-positive
                      fluxes floored to `flux_floor` so the log is well-defined.
    """
    if frac == 0.0:
        return lo_spec
    if method == "linear":
        return lo_spec * (1.0 - frac) + hi_spec * frac
    if method == "log":
        lo = np.log10(np.maximum(lo_spec, flux_floor))
        hi = np.log10(np.maximum(hi_spec, flux_floor))
        return np.power(10.0, lo * (1.0 - frac) + hi * frac)
    raise ValueError(f"Unknown method: {method!r} (expected 'linear' or 'log')")


def interpolate(grid, teff, feh, logg, method="linear", flux_floor=1e-99,
                pin=(), verbose=True, list_files=False):
    """Trilinearly interpolate the grid to (teff, feh, logg).

    Returns (wav, flux) with wav in Angstrom on the reference (lowest available
    Teff/logg/[M/H]) corner's wavelength grid -- matching the IDL, which
    resampled everything onto file-1's grid.

    Axes are resolved hierarchically Teff -> logg -> [M/H], each bracketed
    against only the nodes that actually coexist with the coarser choices above
    it. So an irregular / sparse grid is fine: where a slice offers two
    bracketing nodes we interpolate; where it offers only one (e.g. Teff<2500 K
    where the archive may carry only [M/H]=0.0) the axis can be PINNED to the
    nearest available node instead of failing.

    `pin` is a set/tuple of axis names ("Teff","logg","[M/H]") allowed to pin
    when bracketing data is unavailable for a slice. An axis NOT in `pin` that
    cannot be bracketed raises an actionable error naming the nearest available
    nodes. (Pinning a still-bracketable axis has no effect -- it only kicks in
    when data is genuinely missing.)

    `list_files` (implies verbose output) additionally prints the full path of
    every corner file used in the blend.
    """
    pin = set(pin)
    pinned_axes = set()  # which axes actually got pinned (for the report)

    # --- Teff: resolve against the full Teff axis. ---
    t_lo, t_hi, t_f, t_pin = pin_or_bracket(
        grid.teffs, teff, "Teff", "Teff" in pin)
    if t_pin:
        pinned_axes.add("Teff")
    teff_vals = [t_lo] if t_lo == t_hi else [t_lo, t_hi]

    if verbose:
        print(f"[grid]   {grid.summary()}")
        print(f"[target] Teff={teff:g} logg={logg:g} [M/H]={feh:g}  "
              f"method={method}  pin={sorted(pin) or 'none'}")

    # Recursively resolve logg (per Teff) then [M/H] (per Teff,logg), loading and
    # resampling each leaf spectrum onto the reference wavelength grid.
    # logg_bracket / meta_bracket capture the first bracket each axis makes (for
    # the verbose report); they're recorded as (lo, hi, frac).
    state = {"wav_ref": None, "ref_node": None,
             "logg_bracket": None, "meta_bracket": None}
    corners_used = []  # GridNodes actually read, in load order (for provenance)

    def leaf_spectrum(tv, gv, mv):
        node = grid.get(tv, gv, mv)
        if node is None:
            _missing(grid, tv, gv, mv)
        corners_used.append(node)
        w, f = read_spectrum(node.path)
        if state["wav_ref"] is None:
            state["wav_ref"] = w
            state["ref_node"] = node
            return f
        return np.interp(state["wav_ref"], w, f)

    def hole_check(axis, slice_vals, global_vals, target, allow_pin, tv, gv, mv):
        """If this slice collapsed to one node only because a bracketing file is
        missing (the GLOBAL axis would bracket the target), surface the
        actionable missing-corner error -- unless this axis is being pinned.

        Distinguishes a genuine hole (fillable by download) from an axis the
        archive simply doesn't subdivide here (where pinning is the only option).
        """
        if allow_pin or len(slice_vals) != 1:
            return
        lo_g, hi_g = global_vals[0], global_vals[-1]
        within = lo_g - 1e-9 <= target <= hi_g + 1e-9
        off_node = abs(slice_vals[0] - target) > 1e-9
        if within and off_node and len(global_vals) > 1:
            # Globally bracketable but locally single -> a fillable hole. The
            # slice already has slice_vals[0]; name the OTHER global bracket node
            # (the one actually absent here) as the file to download.
            b_lo, b_hi, _ = bracket(global_vals, target, axis)
            here = slice_vals[0]
            want = b_hi if abs(b_lo - here) < abs(b_hi - here) else b_lo
            mv_named = want if axis == "[M/H]" else mv
            gv_named = want if axis == "logg" else gv
            _missing(grid, tv, gv_named, mv_named)

    def resolve_meta(tv, gv):
        metas = grid.axis_values("meta", teff=tv, logg=gv)
        hole_check("[M/H]", metas, grid.metas, feh, "[M/H]" in pin, tv, gv, feh)
        m_lo, m_hi, m_f, m_pin = pin_or_bracket(
            metas, feh, "[M/H]", "[M/H]" in pin)
        if m_pin:
            pinned_axes.add("[M/H]")
        if state["meta_bracket"] is None:
            state["meta_bracket"] = (m_lo, m_hi, m_f)
        lo = leaf_spectrum(tv, gv, m_lo)
        hi = lo if m_lo == m_hi else leaf_spectrum(tv, gv, m_hi)
        return blend(lo, hi, m_f, method, flux_floor)

    def resolve_logg(tv):
        loggs = grid.axis_values("logg", teff=tv)
        hole_check("logg", loggs, grid.loggs, logg, "logg" in pin, tv, logg, feh)
        g_lo, g_hi, g_f, g_pin = pin_or_bracket(
            loggs, logg, "logg", "logg" in pin)
        if g_pin:
            pinned_axes.add("logg")
        if state["logg_bracket"] is None:
            state["logg_bracket"] = (g_lo, g_hi, g_f)
        lo = resolve_meta(tv, g_lo)
        hi = lo if g_lo == g_hi else resolve_meta(tv, g_hi)
        return blend(lo, hi, g_f, method, flux_floor)

    # Resolve the reference (lower-Teff) branch first so wav_ref is established
    # from the IDL's "file-1" corner before anything is resampled onto it.
    lo_spec = resolve_logg(t_lo)
    hi_spec = lo_spec if t_lo == t_hi else resolve_logg(t_hi)
    flux = blend(lo_spec, hi_spec, t_f, method, flux_floor)

    # De-dupe corner nodes (a slice that collapses reuses the same file) while
    # preserving load order, for the provenance header.
    seen = set()
    unique_corners = []
    for node in corners_used:
        if node.key not in seen:
            seen.add(node.key)
            unique_corners.append(node)

    if verbose:
        def _fmt(axis, target, br):
            # br = (lo, hi, frac). The axis effectively lands on a single node
            # when lo==hi (one available node, or a pin) OR when the target sits
            # exactly on a bracket endpoint (f==0 -> lo, f==1 -> hi): in all
            # these cases no blending happens, so show it as a single node.
            lo, hi, f = br
            if lo == hi or f == 0.0:
                return f"{axis} {lo:g} (single node)"
            if f == 1.0:
                return f"{axis} {hi:g} (single node)"
            return f"{axis} {lo:g}->{hi:g} (f={f:.4f})"

        print("[bracket] " + ";  ".join([
            _fmt("Teff", teff, (t_lo, t_hi, t_f)),
            _fmt("logg", logg, state["logg_bracket"]),
            _fmt("[M/H]", feh, state["meta_bracket"]),
        ]))
        # 'ref' is the wavelength-grid reference: the first corner loaded, onto
        # whose wavelength sampling every other corner is resampled (np.interp).
        # It is NOT "the" output spectrum -- the output is the blend of all
        # corners below. Name the corner count so that's unambiguous.
        print(f"[corners] {len(unique_corners)} model(s) blended "
              f"[M/H]->logg->Teff")
        if list_files:
            ref_path = state["ref_node"].path
            for n in unique_corners:
                tag = "  (wav-ref)" if n.path == ref_path else ""
                print(f"[file]    Teff={n.teff:g} logg={n.logg:g} "
                      f"[M/H]={n.meta:g}  {n.path}{tag}")
        print(f"[wav-ref] all corners resampled onto the wavelength grid of "
              f"{os.path.basename(state['ref_node'].path)}")
        if pinned_axes:
            print(f"[pinned]  axes clamped to nearest available node "
                  f"(no bracketing data): {sorted(pinned_axes)}")

    provenance = dict(
        teff=teff, logg=logg, feh=feh, method=method,
        teff_bracket=(t_lo, t_hi), pinned=sorted(pinned_axes),
        corners=unique_corners,
        alpha=unique_corners[0].alpha if unique_corners else 0.0,
    )
    return state["wav_ref"], flux, provenance


def _missing(grid, teff, logg, meta):
    """Raise an actionable error for a missing corner file.

    Shows the exact lte filename to download AND, per axis, the nodes available
    in the grid near the request, so the user can immediately decide whether to
    fetch the file or pin/adjust the request.
    """
    fname = (f"lte{int(round(teff/100)):03d}-{logg:.1f}{meta:+.1f}a+0.0"
             f".BT-NextGen.7.dat.txt")

    def near(axis, axis_vals, target):
        if not axis_vals:
            return f"  {axis:<6}: (no nodes in grid)"
        nn = nearest(axis_vals, target)
        return (f"  {axis:<6}: want {target:g}, nearest available {nn:g}  "
                f"(nodes: {[round(v, 3) for v in axis_vals]})")

    # Report each axis against the grid's full node set near the target. We do
    # NOT over-constrain on the missing coordinates (that would just print
    # "none"); the global axes are what tell the user how far off they are.
    hint = "\n".join([
        near("Teff", grid.teffs, teff),
        near("logg", grid.loggs, logg),
        near("[M/H]", grid.metas, meta),
    ])
    raise ValueError(
        f"Required corner file is missing from the grid:\n"
        f"  Teff={teff:g} K, logg={logg:g}, [M/H]={meta:g}\n"
        f"  expected file: {fname}\n"
        f"Available nodes near the request:\n{hint}\n"
        f"Either download {fname}, or pin the deficient axis "
        f"(e.g. --pin '[M/H]') to clamp to the nearest available node. "
        f"Run `python ingest_grid.py --check` to list all grid holes."
    )


def provenance_header(provenance):
    """Build the '#'-commented provenance header lines for an output SED.

    Every line starts with '#', so ExoRT's makeStellarSpectrum_fromSED.py
    (and any reasonable reader) skips the whole block as comments regardless of
    its length -- confirmed against that tool's detect_nhead/load_sed, which
    treat any line starting with '#', ';' or '!' (or any non-numeric leading
    token) as header.

    Mirrors the native BT-Settl raw-file header style (teff/logg/meta/alpha +
    column labels), then records the full interpolation provenance: that this
    package produced it, the method, the bracketing, any pinned axes, and the
    exact corner files blended.
    """
    p = provenance
    lines = [
        "# BT-Settl interpolated SED",
        "# generated by stellar-interpolator (interp_btsettl.py)",
        f"# teff = {p['teff']:g} K (interpolated effective temperature)",
        f"# logg = {p['logg']:g} log(cm/s2) (interpolated surface gravity)",
        f"# meta = {p['feh']:g} (interpolated metallicity [M/H])",
        f"# alpha = {p['alpha']:g} (alpha enhancement of the corner models)",
        f"# method = {p['method']} "
        f"({'linear flux blend, IDL-native' if p['method'] == 'linear' else 'log10 flux blend'})",
    ]
    if p["pinned"]:
        lines.append(
            f"# pinned = {p['pinned']} (axis/axes clamped to nearest available "
            f"node; no bracketing data existed)")
    lines.append(f"# corner files used ({len(p['corners'])}), blended "
                 f"meta -> logg -> Teff:")
    for n in p["corners"]:
        lines.append(
            f"#   Teff={n.teff:g} logg={n.logg:g} [M/H]={n.meta:g} "
            f"alpha={n.alpha:g}  {os.path.basename(n.path)}")
    lines.append("#")
    lines.append("#     WAVELENGTH\t#            FLUX")
    lines.append("#     (ANGSTROM)\t#   (ERG/CM2/S/A, arbitrary scale)")
    return "\n".join(lines) + "\n"


def write_sed(path, wav, flux, provenance=None):
    """Write a 2-column SED in the IDL '(F16.3,8X,E17.6)' format, optionally
    preceded by a '#'-commented provenance header.

    F16.3 = wavelength right-justified in 16 cols, 3 decimals; then 8 spaces;
    then E17.6 = flux in 17 cols, 6 significant decimals. This matches the
    existing ExoRT/data/solar/raw examples so the data rows look identical.
    """
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w") as fh:
        if provenance is not None:
            fh.write(provenance_header(provenance))
        for w, f in zip(wav, flux):
            fh.write(f"{w:16.3f}        {f:17.6E}\n")


def _parse_args(argv):
    p = argparse.ArgumentParser(
        description="Interpolate a BT-Settl stellar SED for arbitrary "
                    "(Teff, [M/H], log g).")
    p.add_argument("--teff", type=float, help="effective temperature [K]")
    p.add_argument("--feh", type=float, help="metallicity [M/H] [dex]")
    p.add_argument("--logg", type=float, help="surface gravity log(cm/s^2)")
    p.add_argument("--method", choices=("linear", "log"),
                   help="blend in linear flux (IDL native) or log10 flux")
    p.add_argument("--grid", help="directory containing BT-Settl files")
    p.add_argument("--out", help="output 2-column SED text file")
    p.add_argument("--flux-floor", type=float, dest="flux_floor",
                   help="flux floor for log-space blending (default 1e-99)")
    p.add_argument("--pin", action="append", metavar="AXIS",
                   help="axis to clamp to the nearest available node when "
                        "bracketing data is missing for a slice. Repeatable; "
                        "one of Teff|logg|feh|[M/H]|all "
                        "(e.g. --pin feh --pin logg, or --pin all)")
    p.add_argument("--list-files", action="store_true", dest="list_files",
                   help="list the full path of every corner file used in the "
                        "interpolation (forces progress output even with -q)")
    p.add_argument("-q", "--quiet", action="store_true",
                   help="suppress progress output")
    return p.parse_args(argv)


# Canonical axis names used internally, with the aliases a user might type.
_AXIS_ALIASES = {
    "teff": "Teff", "Teff": "Teff", "TEFF": "Teff",
    "logg": "logg", "logG": "logg", "g": "logg",
    "feh": "[M/H]", "FeH": "[M/H]", "meta": "[M/H]", "metallicity": "[M/H]",
    "[m/h]": "[M/H]", "[M/H]": "[M/H]", "m/h": "[M/H]",
}
_ALL_AXES = ("Teff", "logg", "[M/H]")


def normalize_pin(pin_args):
    """Turn a list of user --pin strings into a set of canonical axis names.

    Accepts 'all' to pin every axis. Raises ValueError on an unknown axis.
    """
    if not pin_args:
        return set()
    out = set()
    for raw in pin_args:
        key = raw.strip()
        if key.lower() == "all":
            return set(_ALL_AXES)
        canon = _AXIS_ALIASES.get(key) or _AXIS_ALIASES.get(key.lower())
        if canon is None:
            raise ValueError(
                f"Unknown --pin axis {raw!r}. Use one of: Teff, logg, feh "
                f"(=[M/H]), or 'all'.")
        out.add(canon)
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    args = _parse_args(argv)

    # Dual pattern: with no CLI args, fall back to the USER SETTINGS block.
    if not argv:
        cfg = dict(USER_SETTINGS)
        print("[info] no CLI args -- using USER SETTINGS block.")
    else:
        cfg = dict(USER_SETTINGS)
        for k in ("teff", "feh", "logg", "method", "grid", "out", "flux_floor"):
            v = getattr(args, k)
            if v is not None:
                cfg[k] = v
        if args.pin is not None:
            cfg["pin"] = normalize_pin(args.pin)
        missing = [k for k in ("teff", "feh", "logg") if getattr(args, k) is None]
        if missing:
            print(f"[error] missing required option(s): "
                  f"{', '.join('--' + m for m in missing)}", file=sys.stderr)
            return 2

    try:
        grid = SpectralGrid.from_dir(cfg["grid"])
        # --list-files needs the verbose report block to run even under -q.
        verbose = (not args.quiet) or args.list_files
        wav, flux, prov = interpolate(
            grid, cfg["teff"], cfg["feh"], cfg["logg"],
            method=cfg["method"], flux_floor=cfg["flux_floor"],
            pin=normalize_pin(list(cfg["pin"])), verbose=verbose,
            list_files=args.list_files)
    except (ValueError, FileNotFoundError) as e:
        # Print the actionable message cleanly, without a Python traceback.
        print(f"[error] {e}", file=sys.stderr)
        return 1
    write_sed(cfg["out"], wav, flux, provenance=prov)
    if not args.quiet:
        print(f"[done] wrote {len(wav)} rows -> {cfg['out']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
