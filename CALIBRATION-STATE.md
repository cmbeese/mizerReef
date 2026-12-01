# caribbean_3 calibration: where we are

Rewrite this file at the end of each session; don't append to it. Keep it
short, and delete it before `calibrate-caribbean-3` merges into `main`. Standing
rules and decisions are in `CLAUDE.md`, and the to-do list is issue #12. The
full history is in `ignore/calibration-log-archive.md` (local, gitignored).

Updated 2026-12-02, at the end of the session.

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
    stopped, because of the diet bug below. No results.
- **The committed tutorial doesn't run end to end** (commit 5847beb). It
  dropped the unsourced invert target, but `R_inv` is still a solver knob
  (8 knobs, 7 targets). Choose an invert anchor first; the sweeps use `kr`
  (14 g/m² from 10^-4 g, Kramer et al. 2014).
- **Algae capacity** is now literature-based. `setURcapacity()` defaults to 5×
  standing algae (`ignore/reports/algae-capacity-sources.md`), and tutorial
  Step 9 uses it.

## Blocker (fresh session)

mizer master (3.4.0.9003) fixed our sizespectrum/mizer#613, and now mizerReef's
`getDiet()` applies the refuge twice. 20 tests fail and 1 errors, all diet
tests, so the calibration's diet target is wrong. The fix is in issue #12,
section "mizer master compatibility", PR A:

- `getEncounterByPrey.mizerReef()`;
- remove our `getDiet()` methods;
- `convolve_pred_kernel()`.

Also must fix: senescence deaths counted in detritus when senescence is off
(#12, small fixes). Don't calibrate until PR A is merged into this branch.

## Next

1. PR A off `main`, then the senescence detritus fix; merge `main` into this
   branch.
2. Rerun with plankton up to 1 g (thesis value; tokens `pp1`, `pp1+ws01`,
   `pp1+ws11`) and an arm with predator beta 30. Use 10 g inverts and the new
   algae capacity. Judge each run on:
   - predator size shares;
   - small predators (about 10/m²);
   - contested holes;
   - complex/flat.
3. Decide two detritus defaults (both in #12):
   - **`ext_decomp`:** the default of 0.2 was a documentation slip. The thesis
     code used 0.8, as Rogers does. The recommendation is to put 0.8 back.
   - **Detritus capacity vs. a decay term:** the recommendation is no
     capacity, and perhaps a decay rate like mizerShelf's carrion `decompose`.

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
  (`detritus_cap = Inf`).

## How to run

From the repo root (`.Renviron` loads `ignore/rlib-mizer-3.4`):

    Rscript ignore/calibration-sweeps-2026-12-01-invert-slope/run_tutorial.R \
      <label> zero 1 0.25 4 x <step5 rounds> <step5 factor> <tokens joined by +>

Then run `contest.R` or `evaluate.R` on `<label>/final.rds`. Under zsh, write
the arguments out in full; don't split a string into them in a loop.
