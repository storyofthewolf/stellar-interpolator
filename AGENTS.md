# AGENTS.md: stellar-interpolator

Working memory for AI coding agents. Architecture, behavior, and design invariants —
not function/flag listings (those live in DEVELOPER_NOTES.md).

## What this is

Standalone, RT-code-agnostic tool that interpolates BT-Settl / BT-NextGen
synthetic stellar spectra to arbitrary (Teff, [M/H], log g) from a locally
downloaded grid. Output is a 2-column (wavelength_Angstrom, flux) text SED that
feeds any downstream RT code (ExoRT, SOCRATES, petitRADTRANS, plotting). It is a
Python port + extension of Eric Wolf's IDL scripts (`make_k218_spectra.pro`,
`make_btsettl_TEFFinterp.pro`). **No ExoRT dependency — this repo stands alone.**

## Architecture

```
btsettl_io.py      data layer: filename decode, file reader, grid index,
                   bracketing + pinning. No interpolation, no ExoRT.
interp_btsettl.py  core: 8-corner trilinear interp, --method {linear,log},
                   --pin, provenance header, CLI. Imports btsettl_io.
compare_methods.py linear-vs-log difference plot + report. Imports
                   btsettl_io + interp_btsettl, and reuses plot_sed.smooth_spectrum
                   so its figure matches plot_sed.py's style (linear axes, bold
                   smoothed trace over faint raw line).
plot_sed.py        plot already-generated SED text files (overlay). Standalone:
                   no grid/interp import; reuses the skip-non-numeric reader.
ingest_grid.py     organize manual SVO downloads into grid/, alpha filter,
                   coverage/holes report. Imports btsettl_io.
tests/             18 tests, run standalone or via pytest.
grid/              the downloaded BT-Settl files (GITIGNORED, ~3.8 GB).
spectra/           generated SED text files (default --out dir, GITIGNORED).
plots/             generated figures (default --out dir, GITIGNORED).
```

## Key design decisions / invariants

- **Auto-detected grid, not regular.** Nodes are discovered by parsing `lte…`
  filenames; the grid need not be regularly spaced. Each axis is bracketed
  against only the files that coexist with the coarser axes already chosen.
- **Axis resolution order: Teff → logg → [M/H]** (hierarchical, per-slice). This
  is what lets a single-valued slice collapse cleanly. The blend collapse order
  (meta → logg → Teff) matches the original IDL.
- **No silent extrapolation.** Out-of-hull or missing-corner requests fail LOUD
  with an actionable message (names the axis, the exact `lte…` file to download,
  and nearest available nodes).
- **Two missing-data cases, distinguished deliberately** (see `hole_check`):
  1. *Fillable hole* — node exists elsewhere in the grid but not at this slice →
     error names the file to download.
  2. *Archive gap* — only one node exists globally on that axis (e.g. Teff<2600 K
     only has [M/H]=0.0) → nothing to download; user must `--pin` that axis.
- **Pinning** (`--pin Teff|logg|feh|all`) clamps an axis to its nearest available
  node ONLY when bracketing data is genuinely missing; where two nodes exist it
  still interpolates. A single node that exactly equals the target is a clean
  exact hit, not a pin.
- **`--method log` is the physically-better default** in USER_SETTINGS; `linear`
  is the IDL-native baseline. Log blends in log10(flux) (geometric), guarded by a
  flux floor; linear is the exact IDL behavior.
- **alpha enhancement ignored.** Loader parses alpha but the grid index dedupes
  on (Teff,logg,[M/H]) only. `ingest_grid.py` keeps alpha=0.0 (scaled-solar) by
  default and skips a+0.2 twins to avoid silent collisions. Alpha is not used in
  the user's field.
- **Output format.** Data rows are IDL `'(F16.3,8X,E17.6)'`. A `#`-commented
  provenance header (package, Teff/logg/meta/alpha, method, corner files, pins)
  precedes them. Every header line starts with `#` so ExoRT's
  `makeStellarSpectrum_fromSED.py` auto-skips it (verified end-to-end).
- **Output goes to `spectra/` (SEDs) and `plots/` (figures) by default.** The
  three writers (`write_sed`, both `make_plot`s) `os.makedirs(parent)` so any
  `--out` with a folder Just Works; a bare filename still writes to CWD.

## File format scope

Loader reads ONLY the SVO "newov2" plain BT-Settl format (`#` header, then bare
2-column rows; `*`-prefixed lines skipped). The structured
`*SCALE_DATA/*BEGIN_DATA/*END` flavor is **SOCRATES formatting**, intentionally
deferred — do NOT add it back unless asked.

## Grid coverage (this user's download)

Teff 1000–10000 K, logg {4.5, 5.0}, [M/H] {−0.5, 0.0, +0.3}, scaled-solar only.
NOT a complete product:
- **2600–10000 K**: full — interpolate freely in all 3 axes.
- **1000–2500 K**: only [M/H]=0.0 exists → use `--pin feh` for non-solar requests.

## Known limitations / not yet implemented

- No SOCRATES `*BEGIN_DATA` input format (deferred by decision).
- No download automation — SVO has no API; grids are fetched manually via web
  form, then organized with `ingest_grid.py` (which does NOT untar; extract
  first).
- Large Teff gaps in a sparse download blend linearly across the gap (coarser
  than native 100 K) without warning — the `ingest_grid.py --check` holes report
  is the way to spot them.
- No regression diff against the original IDL `k2-18.txt` (that reference output
  is gone); correctness is covered by a synthetic closed-form trilinear test.

## Session handoff (last updated 2026-06-18)

**Previous session (2026-06-15):** Core interp + log/linear methods + compare
tool, pinning + actionable errors, provenance header, real grid ingested and
gitignored.

**This session (2026-06-18):**
- Restyled `compare_methods.py`'s figure to match `plot_sed.py`: linear axes,
  each spectrum a bold boxcar-smoothed trace over its faint raw line, matching
  grid alphas. Reuses `plot_sed.smooth_spectrum`. Added `--xlim`,
  `--smooth-window`, `--no-smooth` flags mirroring `plot_sed.py`.
- Reorganized output: figures default to `plots/`, SEDs to `spectra/` (both
  gitignored via `plots/*` + `plots/.gitkeep` so the empty dirs stay tracked).
  All three writers `os.makedirs(parent)`. Moved existing artifacts in. Updated
  README/DEVELOPER_NOTES usage examples and defaults.

**Earlier session (2026-06-17):**
- Added `plot_sed.py`: standalone SED plotter for already-generated files.
  Reads any 2-column SED (raw SVO or our output). Linear axes by default
  (wavelength 0–6 µm with 1/0.1 µm ticks), boxcar-smoothed overlays
  (default 0.02 µm window, tunable or disabled), and optional corner-model
  envelope overlay via `--corners`. Single SED is drawn black for contrast.
- Enhanced `interp_btsettl.py` verbose report: now prints all three axis
  brackets (Teff, logg, [M/H]), collapses endpoint/single-node cases to
  "(single node)" for clarity, reports corner count, and replaces ambiguous
  "ref" with explicit `[wav-ref]` explanation. New `--list-files` flag
  prints full path of every corner used (forced even under `-q`).
- Committed commit `9183449` to `main` (merged from branch, then fast-forward
  merge to main). GitHub remote now exists; repo is public and pushed.

Next likely steps: optionally add SOCRATES input format support; widen
[M/H]/logg coverage if novel targets need it.
