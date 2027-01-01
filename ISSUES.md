# Known issues

The refactor on branch `refactor/dga2` left these bugs in place so that `tests/golden` stayed byte-identical to the original code. All of them are fixed now, so **results differ from the original 2006 program** and `tests/golden/expected.sha256` was regenerated. Each fix has a regression test in `tests/unit`.

| # | Was | Now | Test |
|---|---|---|---|
| 1 | `is_parent_copy()` compared only one stray gene with the second parent | children of two-parent operators are compared with both parents | `parent_copy` |
| 2 | `remove_dupl()` tested `pop[j]` instead of `pop[i]` | tests `pop[i]` | `remove_dupl_parent` |
| 3 | with `DISPLAY 0`, one `init_pop()` after each mask was skipped | `DISPLAY` no longer changes the models | `display_parity` |
| 4 | `mask()` picked the centre bead from the old search space | picks it from the centred best model | `mask_centre` |
| 5 | `FITN 2` added every point twice to `Rf` | once, as for the other `FITN` values. The definition was not checked against Chacón et al. 1998/2000 | `rf_once` |
| 6 | a normal run ended with status 1 | status 0 | `exit_status` |
| 7 | `dalai_ga.ini` was read by line position and bad input went unnoticed | read by keyword; bad or missing values, and bad SAXS or PDB lines, stop with a message | `ini_*`, `int_bad_line`, `pdb_bad_line` |
| 8 | no way to choose the seed | optional `SEED` keyword | `seed` |
| 9 | `crossover()` could return an unscored child (and printed `hala`) | the child is always scored; the print is gone | `crossover_scored` |
| 10 | `flipflop()` used the counts of the two site kinds crossed | each draw uses the count of its own candidates | `flipflop_draws` |

Input files that used to run by accident can now be rejected: a text header or a comment line in the SAXS file, or an `ini` file without one of the required keywords. Extra columns in the SAXS file are now ignored; before, they shifted the data.
