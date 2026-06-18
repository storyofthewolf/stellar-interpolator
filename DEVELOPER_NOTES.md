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
| `--out FILE` | output 2-column SED (default `spectra/interp_out.txt`; parent dir auto-created) |
| `--flux-floor F` | floor for log-space blend (default 1e-99) |
| `--pin AXIS` | clamp axis to nearest node when data missing; repeatable; `Teff\|logg\|feh\|[M/H]\|all` |
| `--list-files` | list the full path of every corner file used (forces output even under `-q`) |
| `-q/--quiet` | suppress progress output |

Run with **no args** → falls back to the `USER_SETTINGS` dict at the top of the
file (same dual CLI/settings pattern as ExoRT python tools).

### compare_methods.py
```
python compare_methods.py --teff T --feh M --logg G [--grid DIR] [--out PNG] [--flux-floor F] [--pin AXIS]
                          [--xlim LO HI] [--smooth-window UM | --no-smooth]
```
Runs both methods, prints a band-by-band percent-diff report, writes a 2-panel
figure styled like `plot_sed.py` (linear axes; each spectrum a bold smoothed
trace over its faint raw line; SEDs overlaid on top, percent diff below).
`--out` defaults to `plots/compare_methods.png` (parent dir auto-created).

### plot_sed.py
```
python plot_sed.py SED [SED ...] [--out PNG] [--log-x] [--log-y] [--xlim LO HI]
                   [--corners [--grid DIR]] [--smooth-window UM | --no-smooth] [--title T]
```
`--out` defaults to `plots/sed.png` (parent dir auto-created).
Plots one or more **already-generated** SED text files (flux vs wavelength,
overlaid). Reads the same skip-non-numeric-line contract as the loader, so it
also opens raw SVO / solar-style SEDs. A single file uses its provenance header
as the title; multiple files get a legend labelled from each header.

Defaults: **both axes linear**, x 0–6 µm with major ticks every 1 µm + minor
every 0.1 µm (linear-x only). The y-axis is framed `[0, peak·1.05]` from the SED
flux *inside the x-window*. `--log-y` switches to a log flux axis (then framed
to 8 decades below the in-window peak, so the floor rows ~1e-98 don't crush the
SED into a band at the top). `--log-x` / `--xlim LO HI` (microns) override the rest.

A **boxcar-smoothed** trace (default 0.02 µm window) is drawn over each SED and
corner; the raw line fades to faint context behind it so the smoothed shape is
readable through the line noise. `--smooth-window UM` tunes it; `--no-smooth`
draws raw lines only at full weight.

With `--corners` it reads the corner-model basenames out of each SED's
provenance header, finds them under `--grid` (default `./grid`), and overlays
them as light thin grey lines for context on the interpolation. Missing corner
files (partial grid, or SED written without provenance) degrade to a warning +
fewer lines, never an error. Does NOT otherwise touch the grid or interpolator
(unlike `compare_methods.py`).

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
  verbose=True, list_files=False)` → **(wav, flux, provenance)**. Resolves
  Teff→logg→[M/H] hierarchically via nested `resolve_logg`/`resolve_meta`;
  `hole_check` distinguishes fillable holes from archive gaps; collects
  `corners_used`. Verbose prints per-axis brackets + corner count; `list_files`
  additionally prints each corner's full path (marking the wav-ref).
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

### plot_sed.py
- `read_sed(path)` → (wav, flux), sorted by wavelength. Data line = first token
  parses as float; everything else (`#`/`;`/`!`/`*`/labels) skipped.
- `label_from_header(path)` — summarizes our provenance header
  (`teff/logg/meta/method`) into a legend label; falls back to the filename.
- `corner_files_from_header(path)` — pulls the trailing `lte...` basenames off
  the `#   Teff=… [M/H]=… …lte….txt` corner lines; `[]` if no such header.
- `find_corner_spectra(sed_path, grid_dir)` — resolves those basenames against
  a recursive `grid_dir` index and reads them → `[(basename, wav, flux)]`;
  missing/unreadable corners warn + skip.
- `smooth_spectrum(wav, flux, window_um)` → (wav_um, flux): boxcar-bins flux
  onto a uniform `window_um`-wide grid (mean per occupied bin) — grid-spacing-
  agnostic, unlike a fixed-N running mean. `window_um<=0` returns it unchanged.
- `make_plot(seds, out_path, log_x=False, log_y=False, xlim=(0,6), title=None,
  corners=None, smooth_um=0.02)` — overlays `(label, wav, flux)` SEDs; `corners`
  drawn first as light grey background lines. With `smooth_um>0`, raw lines fade
  and a bold smoothed line is drawn over each. Linear-x gets 1 µm major / 0.1 µm
  minor tick locators. Y-range framed from the in-window SED peak:
  `[0, peak·1.05]` linear, `peak·[1e-8, 3]` log; non-positive flux dropped on
  the log-y path.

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
