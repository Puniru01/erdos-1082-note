# Reproducing the computations and PDFs

[Overview](README.md) · [What has been checked](VALIDATION.md) · [External sources](THIRD_PARTY.md) · [中文有限阶导航](reproduction/through23/finite/NAVIGATION_zh.md)

Run commands from the repository root unless a different directory is specified. The short checks use only the Python standard library. Use Python 3.10 or newer with assertions enabled. Omit `-O` and `-OO` and unset `PYTHONOPTIMIZE`. The release checks used CPython 3.12.16 on 64-bit Windows. If `python` is not the Python 3 command on your system, substitute `python3` throughout.

## 1. Check the distribution

~~~sh
python -B reproduction/verify.py --files-only
~~~

This checks the files named in [SHA256SUMS](SHA256SUMS) without network access. The manifest excludes itself, downloaded inputs and local outputs. Keep the original bytes and line endings. Checksums detect changes against a given manifest. They cannot establish the provenance of a replacement manifest.

## 2. Supply one external table

The [finite proof](papers/02_finite/Finite.pdf) uses [Amit and Claude's seven-point table](https://github.com/alonamit1729/planar-distance-sets/blob/8c970143bd3ad3daa185e199a86cc5b365028025/seven-distances/certificates/L7.json) to name patterns consistently. Obtain the table once. The following command downloads only this data file from its pinned revision and checks it before installation.

~~~sh
python -B reproduction/prepare.py
~~~

For offline use, transfer an existing copy and replace `PATH_TO_L7.json` with its local path.

~~~sh
python -B reproduction/prepare.py --from-file PATH_TO_L7.json
~~~

The destination is `reproduction/through23/finite/proof18/L7.json`. It is excluded from Git. A correct existing file is reused. On mismatch, the program stops without replacing the file. The expected size is 205,381 bytes and the SHA-256 digest is `20c9ee087b99a82c3ddf145f62c31afb78ffa96cd09128c26c419996574acb6c`. After this step the mathematical checks require no network access.

## 3. Run the short checks

~~~sh
python -B reproduction/verify.py
~~~

Expect `All seven short checks passed.` followed by a reminder about the full searches. The driver first checks the manifest. Each computation below can also be run directly. The four lower-bound checks, the terminal calculation and the rich-circle replay work without the catalogue.

~~~sh
python -B reproduction/through23/finite/replay.py verify
python -B reproduction/last_word.py
python -B reproduction/lower/check_column.py
python -B reproduction/lower/check_long.py
python -B reproduction/lower/check_column_second.py
python -B reproduction/lower/check_long_second.py
python -B reproduction/rich_circle/verify_rich_circle.py --replay
~~~

| Computation | Expected output or invariant |
|---|---|
| Finite inputs | 104 verified files and successful checks on the two decompressed reference tables |
| Terminal nine-point pattern | `1596 77 7 x0^3 = 0` |
| Projection, first algorithm | 24,575 nodes, 12,264 accepted boxes and an upper bound below 0.497 |
| Long columns, first algorithm | 39 rows, 56,329 triangles and lower margin rounded down to 0.001029403 |
| Projection, second algorithm | 23,754 boxes and 11,830 accepted below 0.499 |
| Long columns, second algorithm | 312 endpoints, 108,985 cones and 81,768 accepted leaves |
| Rich circle | Regular grids, 30 nonidentity branches, 48 residual polynomials and `All second-point checks passed` |

The primary programs and [coefficient table](reproduction/lower/long_duals.txt) match the appendices of [ExplicitBounds](papers/03_lower/ExplicitBounds.tex). `ColumnProjection` and `LongColumns` in their docstrings are the earlier names of the two arguments now in that note. The second pair of programs checks the arithmetic by different algorithms. All four share the mathematical reductions in the paper.

## 4. Full finite search through 23 points

Read [Finite §12](papers/02_finite/Finite.pdf) together with [Diameter](papers/06_diameters/Diameter.pdf). Use a 64-bit environment, `python-flint==0.9.0` and Clang with 64-bit integers and `__int128` support. The original computations used Clang 23.1.1 from Lean 4.36.0 as a C compiler. No Lean proof is involved. If needed, install the Python dependency in a dedicated virtual environment.

~~~sh
python -m pip install python-flint==0.9.0
python -c "import flint,sys; print(sys.version,flint.__version__)"
clang --version
python -B reproduction/through23/finite/replay.py all --cc clang --work ../run23
~~~

Use a new directory for each run. The driver refuses an existing directory and preserves its outputs. For the Windows Lean toolchain replace `--cc clang` with `--lean PATH_TO_TOOLCHAIN`, where the specified directory contains `bin/clang.exe`. Choose a short path on Windows. Use a local disk with room for intermediate searches. A full replay can take substantially longer than the short checks.

The [driver](reproduction/through23/finite/replay.py) verifies [its own manifest](reproduction/through23/finite/SOURCES.sha256) relative to `reproduction/through23`. Keep `finite` and `diameters` side by side. The complete run checks coverage from two-point seeds, rebuilds the two algebraic reference tables and generates the diameter endpoint tables. It ends with `Completed all`. For one component substitute a stage name for `all` and a different new working directory.

| Stage | Scope |
|---|---|
| `upstream` | Generate six-point words and seven-point candidates, check coverage, reconstruct algebraic tables and audit specializations |
| `small` | Small sets and extensions of twelve-point sets |
| `fans` | Diameter endpoint ranks and auxiliary counts for the companion paper |
| `inputs` | Only the endpoint inputs for later stages |
| `outer` | Cyclic, dihedral and exceptional nine-colour cases |
| `twenty` | Fourteen points with eight distances and the ten-point endpoint cases |
| `twentytwo` | Sixteen points with nine distances, twelve-point endpoints and the 692 six-point patterns |
| `u9` | Remaining nine-point cases, including the low-colour checks |
| `low` | The terminal 91-pattern calculation and independent rank checks |
| `cross` | Further comparisons of endpoint enumerations |

A single stage can use supplied reference tables. Success of `verify` alone says nothing about the completeness of the search. In particular, `last_word.py` checks only the final algebraic obstruction for one word. See the [evidence record](VALIDATION.md) before interpreting these tests.

## 5. Full rich-circle screen

The [proof](papers/04_circles/AnyRichCircle.pdf) is independent of the finite search. Use Python and a C11 compiler. With Clang run

~~~sh
python -B reproduction/rich_circle/verify_rich_circle.py --cc clang
~~~

The driver compiles the [C filter](reproduction/rich_circle/all_progressions.c) in a local `tmp/grid_verify` directory. For a toolchain requiring an explicit sysroot, append `--sysroot PATH_TO_SYSROOT`. It regenerates the screen from 4 through 120, compares it with the [archived output](reproduction/rich_circle/all_progressions_4_120.txt) and checks the residual cases. The internal filter returns 2 because an identity survives. The Python driver checks that status and should exit with zero. Its `--replay` option skips generation of the main screen. The identity and the remaining real arguments are treated in the text.

## 6. Rebuild the six manuscripts

The build needs pdfLaTeX, Latin Modern and the packages listed at the head of each entry file. It needs no catalogue, search outputs, external bibliography or downloaded papers. The [build script](reproduction/build.py) copies TeX sources into a new directory outside the repository, disables shell escape and runs three passes from each manuscript's own directory.

~~~sh
python -B reproduction/build.py --work ../pdf-rebuild
~~~

Use `--engine PATH_TO_PDFLATEX` to specify an executable. Add `--compare` to require byte identity with the release. The reference build used pdfTeX 1.40.20 (TeX Live 2019), `SOURCE_DATE_EPOCH=1797379200`, `FORCE_SOURCE_DATE=1` and UTC. Other installations can give different fonts, line breaks or metadata. Always check the final log and rendered PDF before interpreting a byte difference.
