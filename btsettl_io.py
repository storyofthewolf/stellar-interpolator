"""
btsettl_io.py -- read + index a local BT-Settl / BT-NextGen spectral grid.

This module is the data layer for the stellar-interpolator tool. It knows two
things:

  1. How to decode a BT-Settl / BT-NextGen filename into (Teff, logg, [M/H]).
  2. How to read the 2-column (wavelength_Angstrom, flux) data out of the
     several on-disk file flavours the SVO archive hands out.

It deliberately has NO knowledge of interpolation -- that lives in
interp_btsettl.py. It also has no ExoRT dependency; this repo stands alone.

Original IDL precedent (read-only reference, not imported):
  /Users/wolfe/IDLWorkspace/stellar_spectra_tools/make_k218_spectra.pro
  /Users/wolfe/IDLWorkspace/stellar_spectra_tools/make_btsettl_TEFFinterp.pro
The IDL hardcoded one regular grid (delteff=100 K, dellogg=0.5, delmeta=0.3);
here we instead AUTO-DETECT the available nodes by scanning filenames, so an
irregular / partial download still works.
"""

import os
import re
import glob
from dataclasses import dataclass

import numpy as np


# ---------------------------------------------------------------------------
# Filename decoding
# ---------------------------------------------------------------------------
#
# BT-Settl / BT-NextGen files from the SVO archive are named like:
#
#   lte034-4.5-0.0a+0.0.BT-NextGen.7.dat.txt   -> Teff=3400, logg=4.5, [M/H]=0.0
#   lte034-4.5+0.3a+0.0.BT-NextGen.7.dat.txt   -> Teff=3400, logg=4.5, [M/H]=+0.3
#   lte025-5.0-0.0.BT-Settl.7.dat.txt          -> Teff=2500, logg=5.0, [M/H]=0.0
#
# Decode:  lteTTT  = Teff / 100  (so lte034 -> 3400 K)
#          -G.G    = logg; the leading "-" is a SEPARATOR, logg is positive
#                    (e.g. "-4.5" -> logg=4.5)
#          SM.M    = [M/H], with its own sign glued on (-0.0, +0.3, ...)
#          a+0.0   = alpha enhancement (BT-NextGen only; ignored here)
#
# The regex below tolerates both the "...a+0.0" (BT-NextGen) and the older
# "...BT-Settl" naming with no alpha token.
_FNAME_RE = re.compile(
    r"""^lte
        (?P<teff>\d+)              # Teff / 100, e.g. 034 -> 3400
        -(?P<logg>\d+(?:\.\d+)?)   # "-" separator then positive logg, e.g. 4.5
        (?P<meta>[+-]\d+(?:\.\d+)?)# [M/H], leading sign, e.g. -0.0 or +0.3
        (?:a(?P<alpha>[+-]\d+(?:\.\d+)?))?  # optional alpha, e.g. a+0.0
        \.                          # then ".BT-Settl" / ".BT-NextGen" / ...
    """,
    re.VERBOSE,
)


@dataclass(frozen=True)
class GridNode:
    """One BT-Settl model on disk, with its decoded stellar parameters."""

    teff: float          # K
    logg: float          # log(cm/s^2)
    meta: float          # [M/H], dex
    path: str            # absolute path to the .dat.txt file
    alpha: float = 0.0   # alpha enhancement, dex (kept for completeness)

    @property
    def key(self):
        """Hashable parameter tuple, used to dedupe nodes."""
        return (round(self.teff, 3), round(self.logg, 3), round(self.meta, 3))


def parse_filename(path):
    """Decode a BT-Settl filename into a GridNode, or return None if it doesn't
    match the BT-Settl naming convention.

    `path` may be a bare filename or a full path; only the basename is parsed.
    """
    name = os.path.basename(path)
    m = _FNAME_RE.match(name)
    if not m:
        return None
    teff = float(m.group("teff")) * 100.0
    logg = float(m.group("logg"))
    meta = float(m.group("meta")) + 0.0  # normalize -0.0 -> 0.0
    alpha = float(m.group("alpha")) if m.group("alpha") is not None else 0.0
    return GridNode(teff=teff, logg=logg, meta=meta, path=os.path.abspath(path),
                    alpha=alpha)


# ---------------------------------------------------------------------------
# Reading the spectral data
# ---------------------------------------------------------------------------
#
# We handle the SVO "newov2" plain export: a few "#"-commented header lines,
# then bare whitespace-separated  "wavelength  flux"  rows to EOF. We keep the
# first two numeric columns (wavelength in Angstrom, flux), matching what the
# IDL `interpol` pipeline consumed.
#
# (The SOCRATES-style structured export -- "*SCALE_DATA / *BEGIN_DATA / *END"
# sections -- is intentionally NOT handled here; that is a separate format we
# will deal with later. Any line beginning with "*" is simply skipped.)

def read_spectrum(path):
    """Read a BT-Settl spectrum file -> (wav, flux) as float64 numpy arrays.

    Wavelength is returned in Angstroms (the archive's native unit) and is
    sorted ascending with duplicate wavelengths removed (keeping the first),
    so it is safe to pass straight to np.interp.
    """
    wav_list = []
    flux_list = []

    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("*"):
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            try:
                w = float(parts[0])
                f = float(parts[1])
            except ValueError:
                # Tolerate stray non-numeric rows rather than crashing.
                continue
            wav_list.append(w)
            flux_list.append(f)

    if not wav_list:
        raise ValueError(f"No 2-column numeric data found in {path}")

    wav = np.asarray(wav_list, dtype=np.float64)
    flux = np.asarray(flux_list, dtype=np.float64)

    # Sort by wavelength and drop duplicate wavelengths (BT-Settl files start
    # with a long run of repeated ~0.0 wavelengths). np.interp requires a
    # strictly increasing x; keep the first occurrence of each wavelength.
    order = np.argsort(wav, kind="stable")
    wav = wav[order]
    flux = flux[order]
    keep = np.ones(wav.size, dtype=bool)
    keep[1:] = np.diff(wav) > 0.0
    return wav[keep], flux[keep]


# ---------------------------------------------------------------------------
# Grid indexing
# ---------------------------------------------------------------------------


class SpectralGrid:
    """An index of all BT-Settl model files found under a directory.

    Discovers nodes by parsing filenames (no assumption of regular spacing),
    exposes the sorted unique values present on each axis, and brackets a
    requested (Teff, logg, [M/H]) by the nearest available nodes per axis.
    """

    def __init__(self, nodes):
        # Dedupe on parameter key; if two files share parameters, keep the first.
        seen = {}
        for n in nodes:
            seen.setdefault(n.key, n)
        self.nodes = list(seen.values())
        self._by_key = {n.key: n for n in self.nodes}
        self.teffs = sorted({n.teff for n in self.nodes})
        self.loggs = sorted({n.logg for n in self.nodes})
        self.metas = sorted({n.meta for n in self.nodes})

    @classmethod
    def from_dir(cls, grid_dir, pattern="lte*.dat.txt"):
        """Scan `grid_dir` (recursively) for BT-Settl files and index them."""
        if not os.path.isdir(grid_dir):
            raise FileNotFoundError(f"Grid directory not found: {grid_dir}")
        paths = glob.glob(os.path.join(grid_dir, "**", pattern), recursive=True)
        nodes = [n for n in (parse_filename(p) for p in paths) if n is not None]
        if not nodes:
            raise ValueError(
                f"No BT-Settl files matching '{pattern}' found under {grid_dir}. "
                "Filenames must look like lte034-4.5-0.0a+0.0.BT-NextGen.7.dat.txt"
            )
        return cls(nodes)

    def get(self, teff, logg, meta):
        """Return the GridNode at exactly these parameters, or None."""
        return self._by_key.get((round(teff, 3), round(logg, 3), round(meta, 3)))

    def axis_values(self, axis, teff=None, logg=None, meta=None):
        """Sorted unique values available on `axis`, optionally restricted to
        nodes that also match the given fixed coordinates on the OTHER axes.

        e.g. axis_values("meta", teff=2400, logg=5.0) -> the [M/H] nodes that
        actually have a file at Teff=2400, logg=5.0. This is what lets us decide
        whether an off-axis interpolation is even possible at a given slice, or
        whether we must pin to a single available node there.
        """
        out = set()
        for n in self.nodes:
            if teff is not None and round(n.teff, 3) != round(teff, 3):
                continue
            if logg is not None and round(n.logg, 3) != round(logg, 3):
                continue
            if meta is not None and round(n.meta, 3) != round(meta, 3):
                continue
            out.add({"teff": n.teff, "logg": n.logg, "meta": n.meta}[axis])
        return sorted(out)

    def __len__(self):
        return len(self.nodes)

    def summary(self):
        """Human-readable one-paragraph description of grid coverage."""
        def rng(vals):
            if len(vals) == 1:
                return f"{vals[0]:g}"
            return f"{vals[0]:g}..{vals[-1]:g} ({len(vals)} nodes)"
        return (
            f"{len(self.nodes)} models | "
            f"Teff {rng(self.teffs)} K | "
            f"logg {rng(self.loggs)} | "
            f"[M/H] {rng(self.metas)}"
        )


def bracket(values, target, axis_name):
    """Return (lo, hi, frac) bracketing `target` within sorted `values`.

    frac is the linear weight of the upper node:
        result = lo*(1-frac) + hi*frac
    If target lands exactly on a node, lo == hi and frac == 0.

    Raises ValueError (LOUD, no silent extrapolation) if target is outside the
    range of available nodes -- naming the axis and the available extent, per
    the handoff's edge-handling requirement.
    """
    vals = list(values)
    lo_edge, hi_edge = vals[0], vals[-1]
    if target < lo_edge - 1e-9 or target > hi_edge + 1e-9:
        raise ValueError(
            f"Requested {axis_name}={target:g} is outside the available grid "
            f"hull [{lo_edge:g}, {hi_edge:g}]. No silent extrapolation -- "
            f"download a node that brackets {axis_name}={target:g}, or pick a "
            f"value inside the hull. Available {axis_name} nodes: {vals}"
        )
    # Exact-or-below first node.
    if target <= lo_edge:
        return lo_edge, lo_edge, 0.0
    if target >= hi_edge:
        return hi_edge, hi_edge, 0.0
    # Find the bracketing pair.
    for i in range(len(vals) - 1):
        lo, hi = vals[i], vals[i + 1]
        if lo <= target <= hi:
            if hi == lo:
                return lo, hi, 0.0
            frac = (target - lo) / (hi - lo)
            return lo, hi, frac
    # Should be unreachable given the hull check above.
    raise ValueError(f"Could not bracket {axis_name}={target:g} in {vals}")


def nearest(values, target):
    """Return the element of `values` closest to `target` (ties -> lower)."""
    return min(values, key=lambda v: (abs(v - target), v))


def pin_or_bracket(values, target, axis_name, allow_pin):
    """Resolve one axis against the nodes available *for this slice*.

    Returns (lo, hi, frac, pinned):
      - If `target` is bracketed by two available nodes -> normal interp.
      - If only one usable node is available near `target` (a single-valued
        slice, common at e.g. Teff<2500 K where only [M/H]=0.0 exists) and
        `allow_pin` is True -> PIN to the nearest available node: lo==hi, the
        axis collapses, and pinned=True so the caller can report it.
      - If the axis can't be resolved (target outside hull, or no usable node
        with pinning disabled) -> raise an actionable ValueError.

    This is what lets an interpolation proceed using only the files that exist,
    rather than demanding off-node data that the BT-Settl archive may not offer.
    """
    vals = list(values)
    if not vals:
        raise ValueError(
            f"No grid node provides any {axis_name} value for this slice.")

    # Single available node on this axis.
    if len(vals) == 1:
        # If the target sits exactly on that node, it's a clean exact hit -- the
        # axis collapses with no interpolation and no pinning needed.
        if abs(vals[0] - target) <= 1e-9:
            return vals[0], vals[0], 0.0, False
        # Otherwise bracketing is impossible; pin to it if the caller allows.
        if allow_pin:
            return vals[0], vals[0], 0.0, True
        raise ValueError(
            f"Only one {axis_name} node ({vals[0]:g}) is available for this "
            f"slice, so {axis_name}={target:g} cannot be interpolated. Re-run "
            f"with this axis pinned (e.g. --pin {axis_name}) to use the nearest "
            f"available node, or download a second {axis_name} node bracketing "
            f"{target:g}.")

    lo_edge, hi_edge = vals[0], vals[-1]
    # Outside the hull for this slice.
    if target < lo_edge - 1e-9 or target > hi_edge + 1e-9:
        if allow_pin:
            nn = nearest(vals, target)
            return nn, nn, 0.0, True
        raise ValueError(
            f"Requested {axis_name}={target:g} is outside the available "
            f"{axis_name} hull [{lo_edge:g}, {hi_edge:g}] for this slice. No "
            f"silent extrapolation -- pin this axis (--pin {axis_name}) to clamp "
            f"to the nearest node {nearest(vals, target):g}, or download a node "
            f"bracketing {axis_name}={target:g}.")

    lo, hi, frac = bracket(vals, target, axis_name)
    return lo, hi, frac, False
