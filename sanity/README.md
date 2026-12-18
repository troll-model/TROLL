# TROLL regression tests

For developers. These tests check that a change meant to leave results unchanged (refactoring, clean-up, build changes) really does, and make every change of results visible and deliberate.

## Test cases

| Case | What it runs | Time |
| --- | --- | --- |
| `example` | `example/` configuration from bare ground, 200 × 200 m, 100 days | ~1 min |
| `stand` | established 1 ha stand restarted from an inventory (`fixtures/stand_1ha`, 712 trees ≥ 10 cm dbh, 88 t/ha AGB), `example/` parameters and climate, 365 days | ~1 min |
| `lut` | LUT cache reproducibility: bit-identical cache file wherever `TROLL_CACHE_DIR` points, cache reload instead of recomputation, invalidation when `Cair` changes (five 1-day runs) | ~1 min |

The stand fixture comes from a 15-year run of the example configuration, made with the code of `archive/unreviewed-2026-11` (commit a68ea0e); `dev` reads it as it is. Its parameter values are those of `example/global_inputs.txt` (only `cols`, `rows` and `nbiter` are changed by the script). Testing adult trees matters: crown, hydraulics and mortality code are barely exercised by a 100-day run from bare ground.

## Two comparison modes

- **bitwise** (`make check`): every output file must be byte-identical to the reference (`golden/<case>/SHA256SUMS`, all 41 files). Repeated runs, GCC vs clang and different optimisation levels give identical outputs, so this is reliable on a given platform. It is the test run by CI on `ubuntu-24.04`.
- **tolerance** (`make check-tolerance`): stand-level files only (`sumstats`, `water_balance`, `LAIprofile`, `LAIdynamics`, `litterfall`), numbers compared with a relative tolerance of 1e-4 and an absolute floor of 1e-6. Use it on macOS or with another compiler: fused multiply-add (Apple Silicon) changes the last digits, by up to ~5e-5 relative on the stand case over one year. A 1 % model change moves these files by 1e-3 to 1e-1.

Tree-level files (patterns, `state_*`, `LAI`) are only compared bitwise: with FMA they differ by up to 1e-2 even when the stand is the same.

## LUT cache test

`make check-lut` (also run by `make check`) checks the reproducibility of the Look-Up-Table cache (`src/internal/lookup_tables_cache.cpp`, enabled by `CACHE_LUT` in `include/troll_defines.hpp`):

- a 1-day run computes the LUTs and writes a cache file in `$TROLL_CACHE_DIR` (the file name is a hash of the inputs + version, not of the directory);
- a second identical run must *load* the LUTs from the cache instead of recomputing them;
- the same run with **another** `$TROLL_CACHE_DIR` must produce the **same file name** and a **bit-identical** cache file (LUT arrays are value-initialised, so the file no longer depends on heap memory);
- changing one input (`Cair` 375 → 370) must change both the file name and the content.

Inputs are `sed`-derived copies of `example/global_inputs.txt` (1 day, `_NONRANDOM` kept) — originals are never modified. The cache directories live under `build/sanity_runs/lut/`, so nothing is written to the user's OS cache (`~/.cache/troll/...`). Run it with `sanity/lutcache.sh --troll build/TROLL --help` for the options.

## Usage

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
cd build
make check            # both cases (bitwise) + LUT cache test (same as make test)
make check-example    # one regression case
make check-stand
make check-lut        # LUT cache only (bit-identical caches, input invalidation)
make check-tolerance  # on macOS / other compilers
```

Outputs of the last test are kept in `build/sanity_runs/<case>/`. The scripts can also be called directly, e.g. `sanity/check.sh --troll build/TROLL --case stand --mode tolerance --rtol 1e-3` or `sanity/lutcache.sh --troll build/TROLL`.

When the bitwise test fails, the script lists the differing files and prints the size of the differences in the stand-level files, to tell a last-digit difference from a real change.

## When results change on purpose

A pull request that changes results (bug fix, new process, new parameter) must regenerate the references and say so:

```bash
cd build && make golden
git add ../sanity/golden && git commit -m "Update regression references (#<issue>)"
```

State in the PR description why results change, and by how much (the output of `make check` before `make golden` gives the size). Reviewers then see the reference change in the diff. A housekeeping PR must never touch `sanity/golden/`.

The references must match the CI runner bit for bit. They were generated on Ubuntu 24.04 with GCC 13.3 (see `golden/*/README`). If `make golden` on your machine gives references that CI rejects, regenerate them on the runner: *Actions → Test → Run workflow → regenerate*, download the `golden-ubuntu-24.04` artifact and commit its content.

## Files

- `check.sh` – runs a case and compares it with its reference (`--help` for options)
- `lutcache.sh` – LUT cache checks: bit-identical caches wherever `TROLL_CACHE_DIR` points, and invalidation when an input changes (`--help` for options)
- `compare.py` – line-by-line comparison of two output folders, exact or with tolerances
- `fixtures/stand_1ha/` – inventory (`forest.txt.gz`) and soil water (`SWC3D.txt`) of the established stand
- `golden/<case>_n<days>/` – checksums of all outputs, full copies of files up to 128 KB, and how they were produced
