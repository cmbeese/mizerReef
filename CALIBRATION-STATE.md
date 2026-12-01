# caribbean_3 calibration: where we are

Rewrite this file at the end of each session; don't append to it. Keep it
under about 3 KB, and delete it before `calibrate-caribbean-3` merges into
`main`. The full history is in `ignore/calibration-log-archive.md` (local,
gitignored).

Updated 2026-12-02.

## What the model must do

- Hit the targets:
  - biomass above 3.125 g of 107 g/m² (predators) and 34 g/m² (herbivores)
  - about 10 herbivore juveniles per m²
  - adult predator diet about 33/17/50 (predators/herbivores/inverts)
  - maturity at age 2
- Have a realistic predator size structure. Survey biomass shares
  (<100 g / 100 g–1 kg / >1 kg) are 37/41/22.
- Have contested holes: refuge density-dependent, not pinned at the 98% cap.
- Make the complex reef more productive than the flat one.

## Status

- **T5** (the tutorial's October output) meets the targets, with
  complex/flat 5.2. It is **rejected**:
  - predators are 4/88/8;
  - almost no fish of 1–100 g;
  - holes uncontested.

  The diagnosis is the "predator pit"
  (`ignore/reports/Caribbean reef model size gap fixes.md`).
- **The thesis model** (first bundled caribbean_3, Dec 2025) had many fish of
  1–100 g, but its predators were 76/24/0. It had:
  - plankton up to 1 g;
  - predator gamma 0.87 (about 10 now);
  - a fixed 60% refuge from 0.1 g (no hole competition).
- **Tested 2026-12-01/02**, in `ignore/calibration-sweeps-2026-12-01-invert-slope/`:
  - **Invert slope** (w_inf 50 cm, eggs 1e-4 g):
    - big predators grow;
    - diet about 20% off target;
    - small predators vanish;
    - flat reef cycles.
  - **Inverts w_inf 10 g at 40 g/m²** (S10g):
    - all targets within 1%, and stable;
    - still in the pit.

    Inverts with w_inf 1 g crash at Step 6.
  - **Plus refuge from 1.1 cm** (S10w), before Step 10:
    - 0–5 cm holes contested;
    - 41% of predator biomass above 1 kg;
    - few small predators;
    - herbivores short.

    Step 10 (metabolism) breaks it.

## Blocker

mizer master (3.4.0.9003, installed in `ignore/rlib-mizer-3.4` on
2026-12-02) rewrote `getDiet()`. mizerReef's diets are now wrong (20 tests
fail), and so are the calibration's diet targets.

The fix is a `getEncounterByPrey()` method for mizerReef, on its own
branch off `main`. The full checklist is in issue #12, section "mizer master
compatibility". Don't calibrate until it's merged.

## Next

1. Fix mizerReef for mizer master.
2. Rerun with plankton up to 1 g (tokens `pp1`, `pp1+ws01`, `pp1+ws11`), plus
   an arm with predator beta at 30. Judge each run on:
   - predator size shares;
   - small predators (Rogers: about 10/m²);
   - contested holes (`contest.R`);
   - complex/flat (`evaluate.R`).

## Decisions in force

- Calibrate and publish on mizer's defaults edition 1 (2026-12-02). Edition 3
  waits until Gustav finishes it (sizespectrum/mizer#684).
- No fishing: the reef is a marine reserve.
- Constant recruitment is fine.
- No branching coral.
- Rogers' predator intake isn't reduced by prey refuge. mizerReef keeps mass
  balance, so we don't reproduce that.
- The plankton ceiling has been 10^-1.5 g (Rogers) since 2026-10-10. It is
  under review: the thesis used 1 g.
- Rogers' inverts reach 50 cm. Smaller inverts (1 g, 10 g) are under test.

## How to run

From the repo root (`.Renviron` loads `ignore/rlib-mizer-3.4`):

    Rscript ignore/calibration-sweeps-2026-12-01-invert-slope/run_tutorial.R \
      <label> zero 1 0.25 4 x <step5 rounds> <step5 factor> <tokens joined by +>

Then run `contest.R` or `evaluate.R` on `<label>/final.rds`.
