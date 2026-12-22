# AGENTS.md: stellar-interpolator

Standalone, RT-code-agnostic tool that interpolates BT-Settl / BT-NextGen synthetic stellar spectra to arbitrary `(Teff, [M/H], log g)` from a local grid, outputting a 2-column `(wavelength_Angstrom, flux)` text SED. No ExoRT dependency. Function and flag reference lives in `DEVELOPER_NOTES.md`.

## Layout

- `btsettl_io.py`: filename decode, SVO reader, grid index, bracketing, pinning (no interpolation).
- `interp_btsettl.py`: 8-corner trilinear interpolation (`--method {linear,log}`), `--pin`, provenance header, CLI.
- `compare_methods.py`: linear-vs-log comparison plot/report (reuses `plot_sed.smooth_spectrum`).
- `plot_sed.py`: standalone SED overlay plotter (no grid/interp imports).
- `ingest_grid.py`: organizes manual SVO downloads into `grid/`, filters `alpha=0.0`, reports coverage/holes (`--check`).
- `tests/`: unit tests (`pytest`).
- Gitignored dirs: `grid/` (~3.8 GB BT-Settl files), `spectra/` (default SED output), `plots/` (default figure output).

## Design invariants

- **Auto-detected, irregular grid.** Nodes are parsed from `lte*` filenames; axes resolve hierarchically `Teff -> logg -> [M/H]` and blend in reverse (`[M/H] -> logg -> Teff`, matching the original IDL).
- **No silent extrapolation.** Missing corners or out-of-hull requests fail loud, distinguishing a *fillable hole* (names the exact `lte*` file to download) from an *archive gap* (only one node exists globally; tells user to `--pin`).
- **Pinning (`--pin Teff|logg|feh|all`)** clamps an axis only when bracketing data is missing; never overrides two-sided bracketing.
- **Method:** `--method log` (log10 flux with floor) is the physically preferred default; `linear` matches the original IDL.
- **Alpha enhancement ignored:** grid index dedupes on `(Teff, logg, [M/H])`; `ingest_grid.py` keeps `alpha=0.0` (scaled-solar).
- **Input format:** SVO "newov2" plain 2-column format only (`#` header, `*` lines skipped). Do not add SOCRATES `*BEGIN_DATA` parsing unless asked.
- **Output format:** `#`-commented provenance header (auto-skipped by ExoRT's `makeStellarSpectrum_fromSED.py`) followed by IDL `'(F16.3,8X,E17.6)'` rows. Writers auto-create parent directories when `--out` includes a folder.
- **Local grid coverage:** Teff 1000-10000 K, `log g` in `{4.5, 5.0}`, `[M/H]` in `{-0.5, 0.0, +0.3}` (scaled-solar). Below 2600 K, only `[M/H]=0.0` exists (use `--pin feh` for non-solar requests).
