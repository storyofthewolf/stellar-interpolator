# CLAUDE.md — stellar-interpolator

Working memory for Claude Code. Architecture, behavior, and design invariants —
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
compare_methods.py linear-vs-log difference plot + report. Imports both.
plot_sed.py        plot already-generated SED text files (overlay). Standalone:
                   no grid/interp import; reuses the skip-non-numeric reader.
ingest_grid.py     organize manual SVO downloads into grid/, alpha filter,
                   coverage/holes report. Imports btsettl_io.
tests/             18 tests, run standalone or via pytest.
grid/              the downloaded BT-Settl files (GITIGNORED, ~3.8 GB).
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

## Session handoff (last updated 2026-06-15)

Repo built this session from `stellar-spectra-interp-HANDOFF.md`. State:
- Core interp + log/linear methods + compare tool: done, tested.
- Pinning + actionable missing-corner errors: done, tested.
- Provenance header on output SEDs: done, verified ExoRT skips it.
- Real grid ingested and COPIED (not symlinked) into `grid/` — self-contained,
  ~3.8 GB, gitignored. Source download at `~/Downloads/models_1781575945/` can
  be deleted.
- Initial git commit made on `main`. GitHub remote NOT yet created (`gh` CLI not
  installed; user will create a PUBLIC repo and push manually).
- `.gitignore` excludes grid/, output *.txt/*.png, .claude/, and the handoff doc.

Next likely steps: create+push GitHub remote; optionally add SOCRATES input
format support; widen [M/H]/logg coverage if novel targets need it.
