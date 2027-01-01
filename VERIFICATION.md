# Verification against the original programs

Checked on 2026-12-29 (rcd, FRODOCK and IMOD also on 2026-12-28). "Original" means the program built from the git main branch of this repository (or its shipped binary where the source cannot be built alone). The owner considers the refactor correct.

Verification against the original (2026-12-29): original = git main DGA2.c built with gcc -O2 -lm. The committed branch refactor/dga2 (as of the wording commit of 2026-12-28) reproduces all 100 file hashes of the 7 golden cases (tests/golden/run.sh with the time() shim) of the original program. The uncommitted working tree (10 bug fixes of 2026-12-28) differs from the original in every case (only 15 of 100 files equal), by design. The owner considers the refactor correct.
