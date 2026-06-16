#!/usr/bin/env python3
"""
ingest_grid.py -- organize manually-downloaded BT-Settl files into ./grid/.

NOTE ON DOWNLOADING: the SVO Theoretical Spectra service has NO download API.
You fetch BT-Settl spectra by hand from the web form:

    https://svo2.cab.inta-csic.es/theory/newov2/index.php?models=bt-settl

  -> choose Teff / logg / [M/H] in the drop-downs, download the tarball, untar
     it somewhere (e.g. ~/Downloads/models_XXXXXX/bt-settl/).

This script then COPIES (or links) the resulting lte*.dat.txt files into the
local ./grid/ directory this tool reads from. It validates each filename decodes
to (Teff, logg, [M/H]) and reports the resulting grid coverage + any holes that
would block trilinear interpolation.

Usage:
  python ingest_grid.py ~/Downloads/models_1771002431/bt-settl   # copy into ./grid
  python ingest_grid.py SRC --grid ./grid --link                 # symlink instead
  python ingest_grid.py --grid ./grid --check                    # just report coverage
"""

import argparse
import os
import shutil
import sys

from btsettl_io import SpectralGrid, parse_filename


def find_btsettl_files(src, alpha=0.0):
    """Yield absolute paths of BT-Settl files under `src` (recursively).

    By default only scaled-solar (alpha == 0.0) models are yielded. BT-Settl
    offers alpha-enhanced variants (e.g. a+0.2) at the metal-poor end; these are
    a second-order detail not used in most exoplanet / climate SED work, and
    they collide with their a+0.0 twins (same Teff/logg/[M/H]). Pass alpha=None
    to keep every alpha value (the index will then dedupe non-deterministically
    on collisions, so only do that if you know your download has no twins).
    """
    for root, _dirs, files in os.walk(src):
        for name in files:
            node = parse_filename(name)
            if node is None:
                continue
            if alpha is not None and abs(node.alpha - alpha) > 1e-9:
                continue
            yield os.path.join(root, name)


def ingest(src, grid_dir, link=False, alpha=0.0):
    """Copy (or symlink) BT-Settl files from `src` into `grid_dir`."""
    os.makedirs(grid_dir, exist_ok=True)
    found = sorted(find_btsettl_files(src, alpha=alpha))
    if not found:
        print(f"[warn] no BT-Settl files found under {src} "
              f"(alpha filter={alpha})", file=sys.stderr)
        return 0
    n = 0
    skipped_alpha = sum(1 for _ in find_btsettl_files(src, alpha=None)) - len(found)
    for path in found:
        dst = os.path.join(grid_dir, os.path.basename(path))
        if os.path.abspath(path) == os.path.abspath(dst):
            continue
        if os.path.lexists(dst):
            os.remove(dst)
        if link:
            os.symlink(os.path.abspath(path), dst)
        else:
            shutil.copy2(path, dst)
        n += 1
    print(f"[ingest] {'linked' if link else 'copied'} {n} files -> {grid_dir}")
    if alpha is not None and skipped_alpha > 0:
        print(f"[ingest] skipped {skipped_alpha} alpha-enhanced file(s) "
              f"(alpha != {alpha:g}); pass --keep-alpha to include them")
    return n


def check_coverage(grid_dir):
    """Report grid axes and flag missing corners that block full trilinear use."""
    grid = SpectralGrid.from_dir(grid_dir)
    print(f"[grid] {grid.summary()}")
    print(f"  Teff  nodes: {grid.teffs}")
    print(f"  logg  nodes: {grid.loggs}")
    print(f"  [M/H] nodes: {grid.metas}")

    # A full trilinear interpolation needs the Cartesian product present. List
    # which (Teff,logg,[M/H]) combinations are absent so the user knows what to
    # download next.
    holes = []
    for t in grid.teffs:
        for g in grid.loggs:
            for m in grid.metas:
                if grid.get(t, g, m) is None:
                    holes.append((t, g, m))
    if holes:
        print(f"[holes] {len(holes)} missing combination(s) in the Teff x logg "
              f"x [M/H] product (interpolating across these axes near a hole "
              f"will fail with a 'missing corner' error):")
        for t, g, m in holes[:40]:
            print(f"    Teff={t:g} logg={g:g} [M/H]={m:g}")
        if len(holes) > 40:
            print(f"    ... and {len(holes) - 40} more")
    else:
        print("[holes] none -- grid is a complete rectangular product.")
    return grid


def _parse_args(argv):
    p = argparse.ArgumentParser(
        description="Organize manually-downloaded BT-Settl files into ./grid/.")
    p.add_argument("src", nargs="?",
                   help="directory of untarred BT-Settl files to ingest")
    p.add_argument("--grid", default="./grid",
                   help="destination grid directory (default ./grid)")
    p.add_argument("--link", action="store_true",
                   help="symlink instead of copy (saves disk; src must persist)")
    p.add_argument("--check", action="store_true",
                   help="only report coverage of --grid; do not ingest")
    p.add_argument("--keep-alpha", action="store_true",
                   help="also ingest alpha-enhanced models (a!=0.0); by default "
                        "only scaled-solar alpha=0.0 files are kept")
    return p.parse_args(argv)


def main(argv=None):
    args = _parse_args(sys.argv[1:] if argv is None else argv)
    if not args.check:
        if not args.src:
            print("[error] provide a source directory to ingest, or use --check",
                  file=sys.stderr)
            return 2
        ingest(args.src, args.grid, link=args.link,
               alpha=None if args.keep_alpha else 0.0)
    check_coverage(args.grid)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
