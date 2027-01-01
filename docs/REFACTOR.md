# Refactor record: DALAI-GA

When the refactor started, DALAI-GA was its "version 1.0" commit of 2026-04-23: the whole
program in one translation unit, `DGA2.c` (2873 lines), with `DGA2.h` as its only header, and
no makefile or build script of any kind in the repository. It carried no copy of any shared
chaconlab library and no vendored third-party code, so it is the one repository of the family
that shares nothing with `chaconlib`. It is now `main`: the source split into nine
modules under `src/`, one CMake build with the family's compiler and flag guards, a golden-output
harness and a unit-test suite wired into `ctest`, and the ten bugs recorded in `ISSUES.md`
fixed. That last point is the exception in the family: DALAI-GA's bugs were fixed, so its
results differ from the original 2006 program and its golden references were renewed. Every
other repository of the family kept its original numbers and left its bugs in place.

## Baseline

| | |
|---|---|
| Original state | the "version 1.0" commit of 2026-04-23, the last upstream commit before the refactor; the repository's first commit is of 2024-06-19 |
| Build before | none in the repository. No makefile, no build script, no build instructions in the README: `DGA2.c` was compiled by hand |
| Version now | `main`. On 2027-01-01 the history was squashed into a single commit, so the commits this record describes are no longer in git; they are identified below by date and content. |
| chaconlib pin | does not use chaconlib |

## What moved out

Nothing left the repository. DALAI-GA never carried a copy of a shared library, never vendored
a third-party parser, and no program was moved out of it or into it.

| | | |
|---|---|---|
| (nothing) | | no shared code to move: DALAI-GA is self-contained C and is not a chaconlib consumer |

What changed place stayed inside:

All three moves were made by the module split of 2026-12-10.

| From | To |
|---|---|
| `DGA2.c` (2873 lines, root) | `src/main.c`, `engine.c`, `params.c`, `lattice.c`, `mask.c`, `saxs.c`, `operators.c`, `population.c`, `output.c` |
| `DGA2.h` (root) | `src/DGA2.h`, self-contained public API and embedding interface |
| new | `src/dga.h`, the internal header shared by the modules |

## Build system

One `CMakeLists.txt` at the root builds a single program, target `dalai_ga`, from the nine
sources in `src/`. The output name carries the toolchain: `dalai_ga_gcc` by default,
`dalai_ga_intel` with `-DDALAI_INTEL=ON`. It links only `libm`. There are no wrapper scripts.

Options (`DALAI_INTEL` and `DALAI_USE_ENV_FLAGS` are `option()`, `DALAI_BIN_DIR` is a cache
path):

| Option | Default | Effect |
|---|---|---|
| `DALAI_USE_ENV_FLAGS` | `OFF` | with `OFF`, `CFLAGS`, `CXXFLAGS`, `CPPFLAGS` and `LDFLAGS` are unset before `project()`, so a conda environment cannot leak `-march=native` into the build |
| `DALAI_INTEL` | `OFF` | `ON` selects Intel oneAPI `icx` via `find_program` before `project()` |
| `DALAI_BIN_DIR` | `${CMAKE_SOURCE_DIR}/bin` | where the executable is written; the default is the tracked `bin/` |

The guards that exist to protect the numbers:

- `DALAI_USE_ENV_FLAGS` is off by default and the `unset()` is above `project()`, because
  `project()` reads the environment during compiler detection.
- `DALAI_INTEL` chooses the compiler before `project()` and is re-checked after it:
  `if(DALAI_INTEL AND NOT CMAKE_C_COMPILER_ID MATCHES "Intel")` is a fatal error. Without the
  second check, `-DDALAI_INTEL=ON -DCMAKE_C_COMPILER=<gcc>` would configure, print the Intel
  toolchain and apply Intel-only flags while compiling with gcc.
- The Intel flavor compiles with `-fp-model=precise`. `icx` defaults to `-fp-model=fast`, which
  reorders floating-point arithmetic and would move the results away from the gcc build.
- `CMAKE_C_FLAGS_RELEASE` is set to the empty string and optimisation is given directly
  (`-O2 -g -Wall`), so the inherited `-O3 -DNDEBUG` cannot be appended. `-O0` and `-O2` gcc
  builds give byte-identical golden output.
- No `CMAKE_C_STANDARD` is set on purpose. A strict `-std=c99`/`-std=c11` hides `M_PI` in
  glibc's `<math.h>`; the code then falls back to `M_PI = 3.141592` and every result changes.

`enable_testing()` registers 15 tests: the golden harness plus the 14 regression tests of
`tests/unit` (6 from the `test_issues` program, 8 from `tests/unit/cli.sh`). See
`VERIFICATION.md` and the Tests section of the README.

## Code changes

Only what this repository's own history shows.

**Split into modules** (2026-12-10). `DGA2.c` became one module per concern:
`params` (the ini file), `lattice` (the bead search space), `mask` (refinement to a smaller
radius), `saxs` (data, form factor, fitness), `operators`, `population`, `output`, `engine`
(the generation loop) and `main`. Within that split, duplicated code was replaced by one
helper: shared global loop counters became locals and parents are returned by `select_parents()`
instead of through globals; one lattice-site helper replaced five copies of the ABC packing
loops; one bounding-box helper replaced six min/max blocks; `score()` and `prune_and_score()`
replaced ten copies of "compute fitness, copy the fields"; `refine_population()`,
`seed_newpop_from_pop()` and `set_init_mass_window()` replaced three copies of the population
re-initialisation; crossover's two mirrored halves share `cross_toward()`; `fitness()` computes
the model profile once for all `FITN` modes; the fitness statistics became private to `saxs.c`.
Behaviour was unchanged: golden byte-identical at `-O0` and `-O2`, ASan and UBSan clean.

**Memory safety, no change of result** (2026-12-10). `opga[]` had 7 slots but was
indexed by OGA codes up to 9; `dalai_nextGeneration` read `newpop[-1]` when the first child of a
generation was a parent duplicate; input parsing was bounded (`fgets` sizes, `%s` widths,
`SMAX` points, `MAXBOL` beads, an `int` read with `%f`, `jumplines` spinning at EOF); output
file-name buffers were too small for radii of 10 A and above; `target natom` printed an unsigned
with `%f`; the `dalai_chromosome` typedef had no type.

**Wording** (2026-12-28). The loop variable `kk` in `init_pop()` became `kidx`.

**Bug fixes plus function splits** (2026-12-30). Alongside the fixes below, the long
functions were split into file-local helpers: `apply_operator()` and `breed_children()` in
`engine.c`; `classify_pair_distances()`, `sort_distance_types()`, `find_neighbours()`,
`center_beads()` in `lattice.c`; `translate()`, `bisect_inclusion()`, `grid_dimensions()`,
`align_grid()`, `select_sites()`, `center_space()`, `seed_from_mask()` in `mask.c`;
`surface_mask()` and `set_random_site()` in `operators.c`.

**Dead code kept, and marked.** The unreachable operators and writers (`boxcrossover`,
`mutation`, `save_con`, `save_xyz`, `Listopa`, `NvsDIST`) were not deleted; each carries a
`DEAD CODE` comment naming why it is unreachable, as do the dead parameters `W_MUT`,
`MUT_RATE`, `W_BOXCRO`, `NORM_POINT` and `fileinput0`.

## Behaviour changes

The memory-safety commit of 2026-12-10 fixed out-of-bounds reads and unchecked input parsing,
and the golden harness was unchanged by it: no valid result moved.

The bug-fix commit of 2026-12-30 is the change of behaviour, and it is deliberate. The owner asked for
the ten bugs recorded in `ISSUES.md` to be fixed. They are the parent-duplicate check that
ignored the second parent, `remove_dupl()` testing `pop[j]` instead of `pop[i]`, the
`init_pop()` skipped under `DISPLAY 0`, the mask centre bead taken from the old search space,
`FITN 2` adding every point twice to `Rf`, the normal end of a run exiting with status 1, the
ini file parsed by line position with unchecked `fscanf`/`fgets` results, the absence of a way
to choose the seed, `crossover()` returning an unscored child, and `flipflop()` drawing from
the counts of the two site kinds crossed. The tenth (`flipflop`) was found after `ISSUES.md`
was first written and was added in the same commit.

The golden references were regenerated in that commit: 85 of the 100 hashes in
`tests/golden/expected.sha256` changed, 15 stayed the same. Each fix has a regression test in
`tests/unit`. Consequences a user can see:

- Results differ from the original 2006 program, in every case, by design.
- `dalai_ga.ini` is read by keyword instead of by line position, in any order, and bad or
  missing values stop the run with a message instead of being read as something else.
- Malformed SAXS or PDB lines stop the run. Extra columns in the SAXS file are now ignored;
  before, they shifted the data.
- A normal run ends with exit status 0. Errors exit with 1.
- The optional `SEED` keyword makes a run repeatable without an `LD_PRELOAD` shim.

The tracked `bin/dalai_ga_gcc` was committed on 2026-12-23, and the bug-fix commit of 2026-12-30
states that it was not rebuilt. It is therefore the pre-fix program: it still exits with status 1 and
it does not reproduce the current `tests/golden/expected.sha256`. Rebuild it before use.

## Bugs left in place

`ISSUES.md` no longer lists bugs that survive: all ten are recorded there as fixed, each with
the test that covers it. Two things are still open and are not design choices. The `FITN 2`
definition was corrected to count each point once, but that corrected definition was never
checked against Chacón et al. 1998/2000, so the intended `Rf` for `FITN 2` is still unconfirmed.
And input files that used to run by accident can now be rejected: a text header or a comment
line in the SAXS file, or an ini file missing one of the required keywords. The `DEAD CODE`
blocks described above are deliberate, and are labelled as such in the source.

## How the refactor was verified

See `VERIFICATION.md`. In short: the original was `DGA2.c` from the git main branch built with
`gcc -O2 -lm`, and the refactored branch as of the wording commit of 2026-12-28 reproduced all 100 file hashes of
the 7 golden cases (each run through a `time()` shim so the seed is fixed). The working tree after
the bug fixes of 2026-12-30 differs from the original in every case, 15 of 100 files equal, which is the point of
the fixes. Not covered: the Intel flavor has never been built (no `icx` available), and the
golden hashes are for gcc on x86-64 Linux with glibc.

## Records elsewhere

- `ISSUES.md`: the ten bugs, what each one was and what fixed it.
- `VERIFICATION.md`: the comparison against the original program.
- `chaconlib/REPO_DESIGN.md` and `chaconlib/DIVERGENCES.md`: the layout rules and the verdicts
  for the shared code of the rest of the family. Neither concerns this repository, which shares
  no code with `chaconlib`.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote after the bug fixes of 2026-12-30, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 2 executables, overwriting the tracked `bin/dalai_ga_gcc`. The quick-start job (`tests/golden/cases/hex_fit0.ini` on `assets/2bb2.int`) exits 0 in a scratch directory and writes `best.pdb` and `best.dat`. This is the rebuilt program, which is the one that matches `tests/golden/expected.sha256`; the binary that ships in `bin/` predates the fixes of 2026-12-30 (see Behaviour changes).
