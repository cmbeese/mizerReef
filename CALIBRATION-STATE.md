# caribbean_3 calibration: where we are

Rewrite this file at the end of each session; don't append to it. Keep it
short, and delete it before `calibrate-caribbean-3` merges into `main`. Standing
rules and decisions are in `CLAUDE.md`, and the to-do list is issue #12. The
full history is in `ignore/calibration-log-archive.md` (local, gitignored).

Updated 2026-12-03, after #14 merged. Next: reviews of #15 and #16.

## What the model must do

- Hit the targets:
  - biomass above 3.125 g of 107 g/m² (predators) and 34 g/m² (herbivores);
  - about 10 herbivore juveniles per m²;
  - adult predator diet about 33/17/50 (predators/herbivores/inverts);
  - maturity at age 2.
- Have a realistic predator size structure. Survey biomass shares
  (< 100 g / 100 g–1 kg / > 1 kg) are 37/41/22.
- Have contested holes: refuge density-dependent, not pinned at the 98% cap.
- Make the complex reef more productive than the flat one.

## Status

- **T5** (the tutorial's October output) meets the targets, with
  complex/flat 5.2. It is **rejected** (user, 2026-12-02):
  - predators are 3/94/3;
  - almost no fish of 1–100 g;
  - holes uncontested (39–47 holes per fish below 10 cm).

  The diagnosis is the "predator pit"
  (`ignore/reports/Caribbean reef model size gap fixes.md`).
- **The thesis model** (first bundled caribbean_3, Dec 2025) had many fish of
  1–100 g (3.2/m² at 1–10 g), but its predators were 76/24/0. It had:
  - plankton up to 1 g;
  - predator gamma 0.87 (about 10 now);
  - a fixed 60% refuge from 0.1 g (no hole competition).
- **Tested 2026-12-01/02**, in `ignore/calibration-sweeps-2026-12-01-invert-slope/`
  (`contest.R` measures hole contest):
  - **Invert slope** (`w_inf` 50 cm):
    - big predators grow;
    - diet about 20% off target;
    - small predators vanish;
    - flat reef cycles.
  - **Inverts with `w_inf` 10 g**, 40 g/m² counted from 10^-4 g (S10g):
    - all targets within 1%, and stable;
    - still the pit (2/87/11).

    Inverts with `w_inf` 1 g crash at Step 6.
  - **The same with refuge from 1.1 cm** (S10w), before Step 10:
    - 0–5 cm holes contested;
    - 41% of predator biomass above 1 kg;
    - few small predators;
    - herbivores short.

    Step 10 breaks it.
  - Runs with plankton to 1 g (`pp1`) were started on mizer master and
    stopped, because of the diet bug. No results. Their diet numbers were
    wrong, so rerun them after the merge below.
- **The committed tutorial doesn't run end to end** (commit 5847beb). It
  dropped the unsourced invert target, but `R_inv` is still a solver knob
  (8 knobs, 7 targets). Choose an invert anchor first; the sweeps use `kr`
  (14 g/m² from 10^-4 g, Kramer et al. 2014).
- **Algae capacity** is now literature-based. `setURcapacity()` defaults to 5×
  standing algae (`ignore/reports/algae-capacity-sources.md`), and tutorial
  Step 9 uses it.

## Pending merges (the old blocker)

The diet bug under mizer master is fixed in three PRs off `main`:

- **#14**, mizer master compatibility: `getEncounterByPrey.mizerReef()`,
  no `getDiet()` methods, `convolve_pred_kernel()`, mizer >= 3.4.0.9003, and
  the bundled models restamped for it. **Merged 2026-12-03 as 00ab700**,
  after six `/code-review` rounds (385 tests, 0 failures, 1 skip);
- **#15**: no senescence deaths in detritus when senescence is off. Open,
  not yet reviewed;
- **#16**: `ext_decomp` default back to 0.8. Open, not yet reviewed.

PRs #15 and #16 are one commit each, based on the `main` from before #14. Each
conflicts with today's `main` only in `NEWS.md`, and with each other only
in `NEWS.md` (checked with `git merge-tree`, 2026-12-03). Merge `main` into
each before its review (new commit, no force-push), and again into the
second after the first one merges.

**Rehearsal** (local branch `tmp/merge-rehearsal`, not pushed): this branch
with all three merged in passes the full suite (404 tests, 0 failures), and
the diet target reads **33.0 / 16.9 / 50.1**. The rehearsal used #14 as it
was before review rounds 2–6. Those rounds changed argument handling, a
helper and the legacy `reefEncounter()`, not the diet calculation, so the
target should read the same (not re-run; the target test will tell). Test
counts will differ. A trial merge on
2026-12-03 gave the same conflicting files as below. Merging `main` into this
branch will hit these conflicts; resolve them as in the rehearsal:

1. `data/caribbean_3_model.rda`: keep this branch's model
   (`git checkout --ours`), then restamp it: `validParams()` and save with
   gzip. Without that, mizer warns on every use, and testthat crashes in
   `test-getDiet.R`. Rates and projections are bit-identical (checked).
2. `tests/testthat/test-getDiet.R`: take `main`'s (`--theirs`). It already
   has this branch's 100 g `plotDiet()` fix.
3. `NEWS.md`: keep both sides' entries. `main`'s `getDiet()` entry replaces
   the old wording.
4. `R/detritus_components.R`: keep this branch's `reefSenMort()` (for speed)
   inside `main`'s `include_sen_mort` check.
5. `R/reef-setParams.R`, `tests/testthat/test-setDetritusParams.R`,
   `vignettes/tuning-diet-composition.Rmd`: keep this branch's
   `feces_decomp` and `main`'s `ext_decomp` 0.8, then `devtools::document()`.
6. Not a conflict, but a test failure: pin `ext_decomp = 0.2` in
   `inst/scripts/caribbean-3-calibration-clean.r` and in the rebuild test of
   `test-caribbean_3_model.R`. The bundled model was built with the old
   default.

## Next

1. `/code-review` #15, then #16. Merge `main` in first (above). The user
   decides when to merge; fix findings with new commits.
2. After #16 merges, update the Key Model Changes doc for Alice
   (`ext_decomp` is 0.8 again).
3. Once both are merged, merge `main` into this branch (recipe above), run
   the full suite, and check that the 33/17/50 target test passes.
4. Back to calibrating the model objects. Only when the user says: rerun
   with plankton up to 1 g (thesis value; tokens `pp1`, `pp1+ws01`,
   `pp1+ws11`) and an arm with predator beta 30. Use 10 g inverts and the new algae capacity. Judge each run on:
   - predator size shares;
   - small predators (about 10/m²);
   - contested holes;
   - complex/flat.

## Decisions in force (calibration-specific; general ones are in CLAUDE.md)

- Calibrate and publish on defaults edition 1.
- Constant recruitment is fine.
- `sigma` stays 1 (2.3 can't be calibrated).
- The 40 g/m² invert target above 3.125 g is dropped (it had no source).
  Sourced alternatives:
  - 14 g/m² from 10^-4 g (Kramer et al. 2014);
  - about 40 g/m² up to 10 g (Opitz 1996).
- Rogers' inverts reach 50 cm. Smaller inverts (1 g, 10 g) are under test at
  the user's request.
- The plankton ceiling has been 10^-1.5 g (Rogers) since 2026-10-10. It is
  under review: the thesis used 1 g.
- Algae capacity is 5× standing algae (`cap = 4`). Detritus gets no capacity
  (`detritus_cap = Inf`, now the default).
- `ext_decomp` is 0.8 (Rogers; the default again with #16). The tutorial
  already passes it.

## How to run

From the repo root (`.Renviron` loads `ignore/rlib-mizer-3.4`, which holds
mizer 6216e56 and mizerExperimental dcfe076, both GitHub master as of
2026-12-02):

    Rscript ignore/calibration-sweeps-2026-12-01-invert-slope/run_tutorial.R \
      <label> zero 1 0.25 4 x <step5 rounds> <step5 factor> <tokens joined by +>

Then run `contest.R` or `evaluate.R` on `<label>/final.rds`. Under zsh, write
the arguments out in full; don't split a string into them in a loop.
