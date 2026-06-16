"""
Tests for the BT-Settl interpolator.

These cover the parts that don't need the (gitignored, multi-hundred-MB) grid:
filename decoding, bracketing / hull edges, and the linear-vs-log blend math.

A separate regression test (test_regression_idl, below) reproduces the IDL
trilinear collapse on synthetic corner spectra and checks the Python port
matches the closed-form expectation bit-for-bit in intent.

Run:  python -m pytest tests/ -q     (or just: python tests/test_interp.py)
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from btsettl_io import (parse_filename, bracket, pin_or_bracket, nearest,  # noqa: E402
                        SpectralGrid, GridNode)
from interp_btsettl import blend, interpolate, normalize_pin  # noqa: E402


# --- filename decoding -----------------------------------------------------

def test_parse_btnextgen():
    n = parse_filename("lte034-4.5-0.0a+0.0.BT-NextGen.7.dat.txt")
    assert n.teff == 3400.0 and n.logg == 4.5 and n.meta == 0.0

def test_parse_positive_meta():
    n = parse_filename("lte034-4.5+0.3a+0.0.BT-NextGen.7.dat.txt")
    assert n.teff == 3400.0 and n.logg == 4.5 and n.meta == 0.3

def test_parse_btsettl_no_alpha():
    n = parse_filename("lte025-5.0-0.0.BT-Settl.7.dat.txt")
    assert n.teff == 2500.0 and n.logg == 5.0 and n.meta == 0.0 and n.alpha == 0.0

def test_parse_rejects_garbage():
    assert parse_filename("readme.txt") is None
    assert parse_filename("adleo_dat.txt") is None


# --- bracketing / hull edges ----------------------------------------------

def test_bracket_interior():
    lo, hi, f = bracket([3400, 3500], 3457, "Teff")
    assert (lo, hi) == (3400, 3500)
    assert abs(f - 0.57) < 1e-9

def test_bracket_exact_node_collapses():
    lo, hi, f = bracket([4.5, 5.0], 4.5, "logg")
    assert lo == hi == 4.5 and f == 0.0

def test_bracket_out_of_hull_raises():
    try:
        bracket([3400, 3500], 9000, "Teff")
    except ValueError as e:
        assert "outside the available grid hull" in str(e)
    else:
        raise AssertionError("expected ValueError for out-of-hull request")


# --- blend math ------------------------------------------------------------

def test_blend_linear():
    lo = np.array([1.0, 10.0])
    hi = np.array([3.0, 30.0])
    out = blend(lo, hi, 0.5, "linear", 1e-99)
    assert np.allclose(out, [2.0, 20.0])

def test_blend_log_is_geometric_mean_at_half():
    lo = np.array([1.0, 100.0])
    hi = np.array([100.0, 1.0])
    out = blend(lo, hi, 0.5, "log", 1e-99)
    # log-space midpoint == geometric mean == 10 for both.
    assert np.allclose(out, [10.0, 10.0])

def test_blend_log_floors_nonpositive():
    lo = np.array([0.0])
    hi = np.array([100.0])
    out = blend(lo, hi, 0.5, "log", 1e-100)
    # geometric mean of floor(1e-100) and 100 -> 10**(-49) ish, finite & >0.
    assert np.isfinite(out[0]) and out[0] > 0


# --- end-to-end trilinear on synthetic corners (IDL regression) ------------

# analytic flux model:  flux = a*Teff + b*logg + c*meta + d  (linear in each
# axis, so linear interp/blend is exact and the result has a closed form).
_A, _B, _C, _D = 1.0, 7.0, 13.0, 2.0
_FULL_CORNERS = [(3400, 4.5, 0.0), (3400, 4.5, 0.3),
                 (3400, 5.0, 0.0), (3400, 5.0, 0.3),
                 (3500, 4.5, 0.0), (3500, 4.5, 0.3),
                 (3500, 5.0, 0.0), (3500, 5.0, 0.3)]

def _write_grid(tmpdir, corners):
    """Write tiny corner files for the given (Teff,logg,meta) list."""
    wav = np.array([1000.0, 5000.0, 20000.0])
    for t, g, m in corners:
        flux = _A * t + _B * g + _C * m + _D + 0.0 * wav
        fn = f"lte{int(t/100):03d}-{g:.1f}{m:+.1f}a+0.0.BT-NextGen.7.dat.txt"
        with open(os.path.join(tmpdir, fn), "w") as fh:
            fh.write("# synthetic\n")
            for w, fl in zip(wav, flux):
                fh.write(f"{w:.3f} {fl:.6e}\n")

def _expected(teff, logg, feh):
    return _A * teff + _B * logg + _C * feh + _D

def test_trilinear_matches_closed_form(tmp_path):
    _write_grid(str(tmp_path), _FULL_CORNERS)
    grid = SpectralGrid.from_dir(str(tmp_path))
    teff, feh, logg = 3457.0, 0.123, 4.79044
    wav, flux, prov = interpolate(grid, teff, feh, logg, method="linear",
                                  flux_floor=1e-99, verbose=False)
    assert np.allclose(flux, _expected(teff, logg, feh), rtol=1e-6)
    # provenance lists exactly the 8 corner files of the bracketing cube.
    assert len(prov["corners"]) == 8
    assert prov["method"] == "linear"


# --- pinning + actionable errors ------------------------------------------

def test_pin_or_bracket_single_node_pins():
    lo, hi, f, pinned = pin_or_bracket([0.0], 0.3, "[M/H]", allow_pin=True)
    assert lo == hi == 0.0 and f == 0.0 and pinned is True

def test_pin_or_bracket_single_node_without_pin_raises():
    try:
        pin_or_bracket([0.0], 0.3, "[M/H]", allow_pin=False)
    except ValueError as e:
        assert "Only one [M/H] node" in str(e)
    else:
        raise AssertionError("expected ValueError without pinning")

def test_missing_meta_axis_pins_to_available(tmp_path):
    # A slice (here the whole grid) that only carries [M/H]=0.0. Requesting
    # feh=0.2 must FAIL without pinning, and PIN to 0.0 with --pin [M/H].
    corners = [(2400, 5.0, 0.0), (2500, 5.0, 0.0)]  # only meta=0.0 exists
    _write_grid(str(tmp_path), corners)
    grid = SpectralGrid.from_dir(str(tmp_path))

    # Without pinning -> loud failure.
    try:
        interpolate(grid, 2450, 0.2, 5.0, method="linear", verbose=False)
    except ValueError as e:
        assert "Only one [M/H] node" in str(e)
    else:
        raise AssertionError("expected ValueError when feh off-node, no pin")

    # With [M/H] pinned -> Teff still interpolates, feh clamps to 0.0.
    _, flux, prov = interpolate(grid, 2450, 0.2, 5.0, method="linear",
                                pin={"[M/H]"}, verbose=False)
    assert prov["pinned"] == ["[M/H]"]
    # Closed form: Teff interpolated at 2450, logg=5.0 exact, feh PINNED to 0.0.
    assert np.allclose(flux, _expected(2450, 5.0, 0.0), rtol=1e-6)

def test_missing_corner_error_lists_nearest(tmp_path):
    # Full Teff/logg product but a single corner hole at (3400,5.0,0.3).
    corners = [c for c in _FULL_CORNERS if c != (3400, 5.0, 0.3)]
    _write_grid(str(tmp_path), corners)
    grid = SpectralGrid.from_dir(str(tmp_path))
    try:
        interpolate(grid, 3457, 0.123, 4.79044, method="linear", verbose=False)
    except ValueError as e:
        msg = str(e)
        assert "missing from the grid" in msg
        assert "lte034-5.0+0.3a+0.0.BT-NextGen.7.dat.txt" in msg
        assert "Available nodes near the request" in msg
    else:
        raise AssertionError("expected actionable missing-corner ValueError")

def test_provenance_header_is_all_comments(tmp_path):
    from interp_btsettl import provenance_header
    _write_grid(str(tmp_path), _FULL_CORNERS)
    grid = SpectralGrid.from_dir(str(tmp_path))
    _, _, prov = interpolate(grid, 3457, 0.123, 4.79044, method="log",
                             flux_floor=1e-99, verbose=False)
    hdr = provenance_header(prov)
    # Every header line must start with '#' so downstream readers skip it.
    for line in hdr.splitlines():
        assert line.startswith("#"), line
    assert "stellar-interpolator" in hdr
    assert "method = log" in hdr
    # All 8 corner filenames should be listed.
    assert hdr.count(".dat.txt") == 8

def test_normalize_pin_aliases():
    assert normalize_pin(["feh"]) == {"[M/H]"}
    assert normalize_pin(["Teff", "logg"]) == {"Teff", "logg"}
    assert normalize_pin(["all"]) == {"Teff", "logg", "[M/H]"}

def test_nearest_ties_pick_lower():
    assert nearest([0.0, 0.6], 0.3) == 0.0


if __name__ == "__main__":
    import tempfile
    # Minimal runner so the file works without pytest installed.
    passed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            if "tmp_path" in fn.__code__.co_varnames[:fn.__code__.co_argcount]:
                with tempfile.TemporaryDirectory() as d:
                    import pathlib
                    fn(pathlib.Path(d))
            else:
                fn()
            passed += 1
            print(f"  ok  {name}")
    print(f"\n{passed} tests passed")
