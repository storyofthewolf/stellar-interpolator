# DEVELOPER_NOTES.md — stellar-interpolator

Implementation reference for code review. CLI, functions, constants, and data
formats. (Architecture/design rationale → CLAUDE.md; usage → README.md.)

## CLI reference

### interp_btsettl.py
```
python interp_btsettl.py --teff T --feh M --logg G [options]
```
| flag | meaning |
|------|---------|
| `--teff` | effective temperature [K] (required unless using USER_SETTINGS) |
| `--feh` | metallicity [M/H] [dex] (required …) |
| `--logg` | surface gravity log(cm/s²) (required …) |
| `--method {linear,log}` | blend in linear flux (IDL-native) or log10 flux |
| `--grid DIR` | grid directory (default ./grid) |
| `--out FILE` | output 2-column SED |
| `--flux-floor F` | floor for log-space blend (default 1e-99) |
| `--pin AXIS` | clamp axis to nearest node when data missing; repeatable; `Teff\|logg\|feh\|[M/H]\|all` |
| `-q/--quiet` | suppress progress output |

Run with **no args** → falls back to the `USER_SETTINGS` dict at the top of the
file (same dual CLI/settings pattern as ExoRT python tools).

### compare_methods.py
```
python compare_methods.py --teff T --feh M --logg G [--grid DIR] [--out PNG] [--flux-floor F] [--pin AXIS]
```
Runs both methods, prints a band-by-band percent-diff report, writes a 2-panel
figure (SEDs overlaid in log flux; percent diff vs wavelength).

### ingest_grid.py
```
python ingest_grid.py SRC [--grid DIR] [--link] [--keep-alpha]
python ingest_grid.py --grid DIR --check        # report only, no ingest
```
| flag | meaning |
|------|---------|
| `SRC` | directory of **already-untarred** BT-Settl files (does NOT untar) |
| `--grid DIR` | destination (default ./grid) |
| `--link` | symlink instead of copy |
| `--keep-alpha` | also ingest alpha≠0.0 models (default keeps alpha=0.0 only) |
| `--check` | only report coverage + holes |

## Modules / functions

### btsettl_io.py (data layer)
- `GridNode` (frozen dataclass): `teff, logg, meta, path, alpha`; `.key` =
  rounded (teff,logg,meta) tuple for dedupe.
- `parse_filename(path)` → GridNode or None. Decodes `lteTTT-G.G±M.Ma±A.A…`:
  `lteTTT`=Teff/100; the `-` before logg is a **separator** (logg always
  positive); `±M.M` is signed [M/H]; optional `a±A.A` alpha. `-0.0`→`0.0`.
- `read_spectrum(path)` → (wav, flux) float64. Reads SVO plain format only
  (skips `#` and `*` lines), sorts ascending, drops duplicate wavelengths.
- `SpectralGrid`:
  - `.from_dir(grid_dir, pattern="lte*.dat.txt")` — recursive scan + index.
  - `.get(teff,logg,meta)` — exact node or None.
  - `.axis_values(axis, teff=,logg=,meta=)` — sorted unique values on `axis`
    restricted to nodes matching the given fixed coords (the per-slice query).
  - `.teffs/.loggs/.metas` — sorted global node values. `.summary()`.
- `bracket(values, target, axis_name)` → (lo, hi, frac); raises if out of hull.
- `nearest(values, target)` → closest value (ties → lower).
- `pin_or_bracket(values, target, axis_name, allow_pin)` → (lo, hi, frac,
  pinned_bool). Single node == target → exact hit (pinned=False). Single node ≠
  target → pin if allowed else raise. Out-of-hull → pin to nearest if allowed
  else raise.

### interp_btsettl.py (core)
- `blend(lo_spec, hi_spec, frac, method, flux_floor)` — linear: `lo(1-f)+hi·f`;
  log: `10**(log lo·(1-f)+log hi·f)` with non-positive flux floored.
- `interpolate(grid, teff, feh, logg, method="linear", flux_floor=1e-99, pin=(),
  verbose=True)` → **(wav, flux, provenance)**. Resolves Teff→logg→[M/H]
  hierarchically via nested `resolve_logg`/`resolve_meta`; `hole_check`
  distinguishes fillable holes from archive gaps; collects `corners_used`.
- `_missing(grid, teff, logg, meta)` — raises actionable ValueError (expected
  filename + nearest nodes per axis + `ingest_grid.py --check` hint).
- `provenance_header(provenance)` → `#`-commented header string.
- `write_sed(path, wav, flux, provenance=None)` — writes optional header + data
  rows in `'(F16.3,8X,E17.6)'` format.
- `normalize_pin(pin_args)` — list of `--pin` strings → canonical axis set;
  accepts aliases (`feh/FeH/meta/[M/H]`, `Teff/teff`, `logg/g`) and `all`.

### compare_methods.py
- `percent_diff(linear, log_, floor)` — `100·(lin−log)/log`, floored denom.
- `meaningful_mask(linear, log_, rel=1e-6)` — keep points above `rel`×peak in
  both (drops deep-UV floor artifacts).
- `report(...)` — per-band (FUV/NUV/vis/NIR/MIR) |percent diff| stats.
- `make_plot(...)` — 2-panel figure; bottom panel y-clipped to 1st–99th pctile.

### ingest_grid.py
- `find_btsettl_files(src, alpha=0.0)` — recursive; alpha=None keeps all.
- `ingest(src, grid_dir, link=False, alpha=0.0)` — copy/symlink + skip-count.
- `check_coverage(grid_dir)` — prints axes + every hole in the Teff×logg×[M/H]
  product.

## Provenance header format

`#`-commented block prepended to output SEDs (all lines start with `#`, so
downstream readers skip it). Contains: package line, `teff/logg/meta/alpha`
(native BT-Settl style), `method`, optional `pinned`, the list of corner files
(with their Teff/logg/[M/H]/alpha), and column labels. A trilinear result lists
8 corners; a pinned/collapsed axis reduces the count (e.g. 4 if [M/H] collapses).

## Constants / formats

- Output row format: `f"{w:16.3f}        {f:17.6E}\n"` (F16.3 + 8 spaces + E17.6).
- Default `flux_floor = 1e-99`. Grid glob: `lte*.dat.txt`.
- Input: SVO plain — `#` header then whitespace `wavelength_Å  flux` rows.
- Filename grammar (regex `_FNAME_RE` in btsettl_io.py): `lte%03d` = Teff/100.

## Tests

`tests/test_interp.py` — 18 tests. Run `python tests/test_interp.py` (standalone
runner, no pytest needed) or `python -m pytest tests/ -q`. Covers filename
decode, bracketing/hull, blend math (incl. log floor), per-slice pinning,
exact-node collapse, fillable-hole error contents, alias normalization,
closed-form trilinear regression on synthetic corners, and provenance-header
all-comments check.
