# mizerReef: notes for working on this repo

mizerReef extends mizer with predation refuge, algae and detritus for coral
reef size-spectrum models. It is being prepared for a package paper. The
calibrated bundled models (`caribbean_3_model`, `caribbean_10_model`) are the
paper's evidence, so calibration is the bottleneck. Release 2.1.0 follows both
recalibrations.

## Where things are recorded

- **To-do list: GitHub issue #12.** Its sections cover the mizer fix,
  caribbean_3, tools, features, docs, caribbean_10, release and small fixes.
  Read it at the start of a session. Update it at the end of EVERY session:
  tick items, add new ones, and keep one dated "Status after ... (read this
  first)" block at the top of the caribbean_3 section.
- **Calibration state: `CALIBRATION-STATE.md`** (on `calibrate-caribbean-3`).
  It holds the current status, the next steps and the decisions in force.
  Rewrite it at the end of each calibration session; don't append to it.
- **Local and gitignored, under `ignore/`:**
  - `calibration-log-archive.md`: the full session log to 2026-12-01;
  - `reports/`: the research report, and `algae-capacity-sources.md`;
  - `references/`: PDFs named Author-Year-use;
  - `calibration-sweeps-*/`: run scripts, with tokens documented in
    `run_tutorial.R`;
  - `test-*.log`.
- **For Alice Rogers:** a Claude Docs summary of the changes since the thesis,
  "mizerReef: Key Model Changes".

## R environment

- mizerReef needs mizer >= 3.4. Another local project pins mizer 3.2.1 in the
  shared user library, so never install or upgrade packages there.
- A gitignored `.Renviron` at the repo root sets
  `R_LIBS=<repo>/ignore/rlib-mizer-3.4`. Any R session started in the repo root
  loads the private library first. It holds:
  - mizer master (3.4.0.9003 since 2026-12-02);
  - mizerExperimental 3.3.1.

  therMizer is not in it.
- Keep mizerReef on the latest mizer from GitHub master, and require it. Don't
  keep code for older mizer versions.
- Calibrate and publish on mizer's defaults edition 1. Edition 3 support waits
  until Gustav Delius (mizer's maintainer) finishes it: see
  sizespectrum/mizer#684.
- Watch mizer's extension contract, sizespectrum/mizer#670. It is planned for
  one coordinated mizer release, and mizerReef will probably need a migration
  PR. sizespectrum/mizer#684 asks Gustav about this.
- Verify R changes by running them: `devtools::load_all()` or install, then the
  tests. Static review alone has missed real bugs.

## Working rules

- Never commit to `main`; branch first. Commit or push only when asked.
- One purpose per PR. Don't pile new work onto an open PR.
- The user reviews PRs with repeated `/code-review` and decides when to merge.
  Fix findings with new commits.
- Don't force-push a contributor's PR. Open a fresh branch or PR instead.
- Alice Rogers (first author of Rogers et al. 2018) uses she/her.

## Data rules

- The Bonaire fish-size survey (fish >= 5 cm, 7 sites including Karpata) is
  not the user's data and must not be shared. Use it for checks only.
- In the repo, vignettes and shared PDFs, the only approved summary is the six
  biomass shares of fish >= 5 cm by weight class (< 100 g / 100 g-1 kg /
  > 1 kg):
  - herbivores 5.2 / 52.5 / 42.3%;
  - predators 37.1 / 41.1 / 21.8%.

  Nothing finer: no site, species, count or record-level data.
- Planktivores (for example *Chromis*) belong in the predator group, so survey
  comparisons use the full predator group.

## Model design decisions (don't "fix" these)

- **Not scaled by any scaling function:** algae production (2000 g/m²/yr) and
  the competitive refuge density are absolute reef properties. A negative
  external detritus flux (export) is fine.
- **Algae carrying capacity** defaults to about 5× the standing algae
  (`setURcapacity()`, `cap = 4`), from Caribbean herbivore-loss data. Algae
  should take over when herbivores disappear.
- **Detritus has no capacity by default** (`detritus_cap = Inf`; user,
  2026-12-02). No source supports one: see
  `ignore/reports/detritus-capacity-search.md`. The linear pool matches Rogers
  and mizerShelf. A decay term (like mizerShelf's carrion `decompose`) only if a
  source turns up.
- **Mass-balanced feeding:** prey vulnerability sits inside the feeding
  integral, so hidden prey don't feed predators. Rogers' code doesn't reduce
  predator intake when prey hide. We don't reproduce that, and how to discuss
  it in the paper is the user's call.
- **Standard inputs only:** example models may only use parameters users
  normally provide. Species tables and tutorials must not set `h`, `ks`,
  `gamma`, `erepro`, `R_max`, `alpha` or `w_repro_max`; those come from
  defaults or calibration steps.
- **caribbean_3 constraints:**
  - `max_protect` stays 0.98;
  - herbivores use refuge;
  - no extra herbivore mortality;
  - no fishing (the reef is a marine reserve);
  - no branching coral.

  Rogers 2018 values win over thesis values, but cite the source of any new
  value.
- **therMizer composes with mizerReef** (verified 2026-09-25 under mizer 3.4).
  Don't reintroduce the old "can't combine" claim.

## Local git housekeeping

- Old branches are kept as hidden refs. List them with
  `git for-each-ref refs/archive`; restore one with
  `git branch <name> refs/archive/branches/<name>`.
- `backup/large-local-5d4a924` is the only branch whose content exists nowhere
  else. Don't delete it.
- The repo moved out of OneDrive on 2026-09-25. Any OneDrive copies are stale.
