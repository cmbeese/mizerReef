# Package index

## Setting up a mizerReef model

These functions are for setting up a new mizerReef model and finding a
steady state for the dynamical system.

- [`newReefParams()`](https://cmbeese.github.io/mizerReef/reference/newReefParams.md)
  : Set up parameters for a mizerReef model
- [`steady(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/reef-steady-methods.md)
  [`tuneSteadyState(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/reef-steady-methods.md)
  [`findSteadyState(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/reef-steady-methods.md)
  : Steady state methods for mizerReef models
- [`reefSteady()`](https://cmbeese.github.io/mizerReef/reference/reefSteady.md)
  : Project a mizerReef model to steady state
- [`upgradeReefParams()`](https://cmbeese.github.io/mizerReef/reference/upgradeReefParams.md)
  : Upgrade a mizerReef 1.x params object to the current (2.0.0+) layout

## Tuning a mizerReef model

These functions are for calibrating mizerReef models to match empirical
observations.

- [`calibrateReefBiomass()`](https://cmbeese.github.io/mizerReef/reference/calibrateReefBiomass.md)
  : Calibrate the scale of a mizerReef model to match total observed
  biomass
- [`calibrateReefNumber()`](https://cmbeese.github.io/mizerReef/reference/calibrateReefNumber.md)
  : Calibrate the model scale to match total observed number
- [`matchReefGrowth()`](https://cmbeese.github.io/mizerReef/reference/matchReefGrowth.md)
  : Match observed growth rates
- [`scaleDownPlankton()`](https://cmbeese.github.io/mizerReef/reference/scaleDownPlankton.md)
  : Scale down the plankton resource by a factor
- [`scaleReefAbundance()`](https://cmbeese.github.io/mizerReef/reference/scaleReefAbundance.md)
  : Scale reef abundances
- [`scaleReefModel()`](https://cmbeese.github.io/mizerReef/reference/scaleReefModel.md)
  [`scaleModel(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/scaleReefModel.md)
  : Scale model parameters
- [`tuning_profile`](https://cmbeese.github.io/mizerReef/reference/tuning_profile.md)
  : Constant refuge profile for tuning steady states

### Tuning Profiles

These refuge profiles are useful for tuning mizerReef models to steady
state.

- [`tuning_profile`](https://cmbeese.github.io/mizerReef/reference/tuning_profile.md)
  : Constant refuge profile for tuning steady states

## Predation Refuge

These functions set up the mediation of predation with refuge.

### Setting the refuge parameters

These functions allow users to set or change the refuge profile.

- [`aquarius_refuge`](https://cmbeese.github.io/mizerReef/reference/aquarius_refuge.md)
  : Competitive method refuge parameters for Aquarius reef research
  station

- [`getRefuge()`](https://cmbeese.github.io/mizerReef/reference/getRefuge.md)
  :

  This function is designed to be used after refuge parameters are set
  by the
  [`setRefuge()`](https://cmbeese.github.io/mizerReef/reference/setRefuge.md)
  function. It calculates the proportion of fish that are in predation
  refuge for the density-independent sigmoidal and binned methods. For
  the competitive method, it finds the indices of fish within the
  prescribed size bins. These values are used by
  [`reefVulnerable()`](https://cmbeese.github.io/mizerReef/reference/reefVulnerable.md)
  to set the vulnerability to predation at each time step.

- [`karpata_refuge`](https://cmbeese.github.io/mizerReef/reference/karpata_refuge.md)
  : Competitive method refuge parameters for Karpata reef in Bonaire

- [`newRefuge()`](https://cmbeese.github.io/mizerReef/reference/newRefuge.md)
  : Change the refuge parameters for a model

- [`setRefuge()`](https://cmbeese.github.io/mizerReef/reference/setRefuge.md)
  : Set the refuge profile parameters

### New Rate Functions

These functions supplement or replace mizer’s default rate functions so
that refuge impacts simulations.

- [`getVulnerable()`](https://cmbeese.github.io/mizerReef/reference/getVulnerable.md)
  : Get vulnerability level at in time range t
- [`reefEncounter()`](https://cmbeese.github.io/mizerReef/reference/reefEncounter.md)
  : Get encounter rate needed to project a mizerReef model
- [`reefPredMort()`](https://cmbeese.github.io/mizerReef/reference/reefPredMort.md)
  : Get total predation mortality rate needed to project mizer reef
  model
- [`reefRates()`](https://cmbeese.github.io/mizerReef/reference/reefRates.md)
  : Get all rates needed to project a mizerReef model
- [`reefVulnerable()`](https://cmbeese.github.io/mizerReef/reference/reefVulnerable.md)
  : Find the proportion of fish vulnerable to being encountered by
  predators at each time step

### Degradation

These functions prepare a mizer model for projections with degradation.

- [`algae_scale`](https://cmbeese.github.io/mizerReef/reference/algae_scale.md)
  : Degradation scaling matrix for the algae trajectory
- [`getDegrade()`](https://cmbeese.github.io/mizerReef/reference/getDegrade.md)
  : Get vulnerability level at in time range t
- [`recovery_scale`](https://cmbeese.github.io/mizerReef/reference/recovery_scale.md)
  : Degradation scaling matrix for the recovery trajectory
- [`reefDegrade()`](https://cmbeese.github.io/mizerReef/reference/reefDegrade.md)
  : Scales the refuge density by a given value at set times
- [`rubble_scale`](https://cmbeese.github.io/mizerReef/reference/rubble_scale.md)
  : Degradation scaling matrix for the rubble trajectory
- [`setDegradation()`](https://cmbeese.github.io/mizerReef/reference/setDegradation.md)
  : Prepare a steady state model for projections with degradation

### Plotting the refuge profile

These functions allow users visualize the refuge profile for different
functional groups in terms of their body length.

- [`plotDegScale()`](https://cmbeese.github.io/mizerReef/reference/plotDegScale.md)
  : Compare built-in degradation trajectories as faceted heatmaps
- [`plotDegradationScale()`](https://cmbeese.github.io/mizerReef/reference/plotDegradationScale.md)
  : Plot heatmap of degradation scaling parameters
- [`plotRefugeDensity()`](https://cmbeese.github.io/mizerReef/reference/plotRefugeDensity.md)
  [`plotlyRefugeDensity()`](https://cmbeese.github.io/mizerReef/reference/plotRefugeDensity.md)
  : Plot refuge density through time
- [`plotRefugeProfile()`](https://cmbeese.github.io/mizerReef/reference/plotRefugeProfile.md)
  [`plotlyRefugeProfile()`](https://cmbeese.github.io/mizerReef/reference/plotRefugeProfile.md)
  : Plot the refuge profile, species by length
- [`plotVulnerable()`](https://cmbeese.github.io/mizerReef/reference/plotVulnerable.md)
  [`plotlyVulnerable()`](https://cmbeese.github.io/mizerReef/reference/plotVulnerable.md)
  : Plot the vulnerability to predation of species by weight
- [`plotlyDegradationScale()`](https://cmbeese.github.io/mizerReef/reference/plotlyDegradationScale.md)
  : Interactive Plotly version of plotDegradationScale

## Unstructured Resources

These functions set up the production and consumption dynamics for the
algae and detritus resources and provide some plotting abilities to
assess these dynamics.

### Algae

- [`algae_biomass()`](https://cmbeese.github.io/mizerReef/reference/algae_biomass.md)
  : algae Biomass
- [`algae_consumption()`](https://cmbeese.github.io/mizerReef/reference/algae_consumption.md)
  : Mass-specific algae consumption rate
- [`algae_dynamics()`](https://cmbeese.github.io/mizerReef/reference/algae_dynamics.md)
  : Algae dynamics
- [`algae_dynamics_cc()`](https://cmbeese.github.io/mizerReef/reference/algae_dynamics_cc.md)
  : Algae dynamics with carrying capacity
- [`getAlgaeBoost()`](https://cmbeese.github.io/mizerReef/reference/getAlgaeBoost.md)
  : Post-bleaching boost multiplier for algae growth or capacity
- [`getAlgaeConsumption()`](https://cmbeese.github.io/mizerReef/reference/getAlgaeConsumption.md)
  : Get algae consumption rates
- [`getAlgaeProduction()`](https://cmbeese.github.io/mizerReef/reference/getAlgaeProduction.md)
  : Algae production rate
- [`plotAlgaeConsumption()`](https://cmbeese.github.io/mizerReef/reference/plotAlgaeConsumption.md)
  : Plot algae consumption rates
- [`rescale_algae()`](https://cmbeese.github.io/mizerReef/reference/rescale_algae.md)
  : Rescale algae biomass without changing anything else
- [`setAlgaeParams()`](https://cmbeese.github.io/mizerReef/reference/setAlgaeParams.md)
  : Set algae parameters for mizerReef

### Detritus

- [`detritus_biomass()`](https://cmbeese.github.io/mizerReef/reference/detritus_biomass.md)
  : Detritus Biomass
- [`detritus_consumption()`](https://cmbeese.github.io/mizerReef/reference/detritus_consumption.md)
  : Mass-specific detritus consumption rate
- [`detritus_dynamics()`](https://cmbeese.github.io/mizerReef/reference/detritus_dynamics.md)
  : Detritus dynamics
- [`detritus_dynamics_cc()`](https://cmbeese.github.io/mizerReef/reference/detritus_dynamics_cc.md)
  : Detritus dynamics with carrying capacity
- [`detritus_lifetime()`](https://cmbeese.github.io/mizerReef/reference/detritus_lifetime.md)
  [`` `detritus_lifetime<-`() ``](https://cmbeese.github.io/mizerReef/reference/detritus_lifetime.md)
  : Expected detritus lifetime
- [`getDetritusConsumption()`](https://cmbeese.github.io/mizerReef/reference/getDetritusConsumption.md)
  : Get detritus consumption rates
- [`getDetritusProduction()`](https://cmbeese.github.io/mizerReef/reference/getDetritusProduction.md)
  : Detritus production rate
- [`plotDetritusConsumption()`](https://cmbeese.github.io/mizerReef/reference/plotDetritusConsumption.md)
  : Plot detritus consumption rates by species
- [`plotDetritusProduction()`](https://cmbeese.github.io/mizerReef/reference/plotDetritusProduction.md)
  : Plot detritus production rates from each source
- [`rescale_detritus()`](https://cmbeese.github.io/mizerReef/reference/rescale_detritus.md)
  : Rescale detritus biomass without changing anything else
- [`setDetritusParams()`](https://cmbeese.github.io/mizerReef/reference/setDetritusParams.md)
  : Set detritus parameters for mizerReef

### Other Components

- [`constant_dynamics()`](https://cmbeese.github.io/mizerReef/reference/constant_dynamics.md)
  : Hold resource dynamics constant
- [`encounter_contribution()`](https://cmbeese.github.io/mizerReef/reference/encounter_contribution.md)
  : Contribution of unstructured components to the encounter rate
- [`rescaleComponents()`](https://cmbeese.github.io/mizerReef/reference/rescaleComponents.md)
  : Rescale algae and detritus biomass without changing anything else
- [`scaleReefBackground()`](https://cmbeese.github.io/mizerReef/reference/scaleReefBackground.md)
  **\[superseded\]** : Scale background down by a factor
- [`setURcapacity()`](https://cmbeese.github.io/mizerReef/reference/setURcapacity.md)
  : Switch to unstructured resource dynamics with carrying capacities
- [`tuneUR()`](https://cmbeese.github.io/mizerReef/reference/tuneUR.md)
  : Tune unstructured resources (algae and detritus) to steady state
- [`tuneUR_cc()`](https://cmbeese.github.io/mizerReef/reference/tuneUR_cc.md)
  : Tune unstructured resources with carrying capacities (algae and
  detritus) to steady state

## External Mortality

These functions add size-dependent senescence mortality to mizerReef
models.

- [`getSenMort()`](https://cmbeese.github.io/mizerReef/reference/getSenMort.md)
  : Get the size specific senescence mortality rate
- [`reefFeedingLevel()`](https://cmbeese.github.io/mizerReef/reference/reefFeedingLevel.md)
  : Reef feeding level
- [`reefMort()`](https://cmbeese.github.io/mizerReef/reference/reefMort.md)
  : Total mortality rate in the reef ecosystem model
- [`reefSenMort()`](https://cmbeese.github.io/mizerReef/reference/reefSenMort.md)
  : Expanding external mortality rate to include senescence
- [`setExtMortParams()`](https://cmbeese.github.io/mizerReef/reference/setExtMortParams.md)
  : Set the parameters for external mortality

## Summary Functions

- [`getEGrowthTime()`](https://cmbeese.github.io/mizerReef/reference/getEGrowthTime.md)
  : Get energy rate available for growth through time
- [`getProductivity()`](https://cmbeese.github.io/mizerReef/reference/getProductivity.md)
  : Calculate fisheries productivity for each species group

## Summary Plots

These functions calculate and plot summary statistics and allow for the
comparison of results between different models.

- [`reef_plots`](https://cmbeese.github.io/mizerReef/reference/reef_plots.md)
  : Description of mizerReef plotting functions
- [`plot2Productivity()`](https://cmbeese.github.io/mizerReef/reference/plot2Productivity.md)
  [`plotly2Productivity()`](https://cmbeese.github.io/mizerReef/reference/plot2Productivity.md)
  : Plot the fisheries productivity of two models or two different size
  ranges in the same plot
- [`plot2TotalBiomass()`](https://cmbeese.github.io/mizerReef/reference/plot2TotalBiomass.md)
  [`plotly2TotalBiomass()`](https://cmbeese.github.io/mizerReef/reference/plot2TotalBiomass.md)
  : Plot the total biomass of two models or of two different size ranges
  in the same plot
- [`plotProductivity()`](https://cmbeese.github.io/mizerReef/reference/plotProductivity.md)
  [`plotlyProductivity()`](https://cmbeese.github.io/mizerReef/reference/plotProductivity.md)
  : Plot the total productivity for each species Group
- [`plotProductivityRelative()`](https://cmbeese.github.io/mizerReef/reference/plotProductivityRelative.md)
  [`plotlyProductivityRelative()`](https://cmbeese.github.io/mizerReef/reference/plotProductivityRelative.md)
  : Plot the relative difference between the potential fisheries
  productivity rates of two models or two different size ranges in the
  same plot
- [`plotRelativeContribution()`](https://cmbeese.github.io/mizerReef/reference/plotRelativeContribution.md)
  [`plotlyRelativeContribution()`](https://cmbeese.github.io/mizerReef/reference/plotRelativeContribution.md)
  : Plot the relative contribution of each species group to total
  abundance, total biomass, and total productivity
- [`plotSpectraChange()`](https://cmbeese.github.io/mizerReef/reference/plotSpectraChange.md)
  [`plotlySpectraChange()`](https://cmbeese.github.io/mizerReef/reference/plotSpectraChange.md)
  : Plot the change between two spectra
- [`plotTotalAbundance()`](https://cmbeese.github.io/mizerReef/reference/plotTotalAbundance.md)
  [`plotlyTotalAbundance()`](https://cmbeese.github.io/mizerReef/reference/plotTotalAbundance.md)
  : Plot the total abundance for each species in a size range
- [`plotTotalBiomass()`](https://cmbeese.github.io/mizerReef/reference/plotTotalBiomass.md)
  [`plotlyTotalBiomass()`](https://cmbeese.github.io/mizerReef/reference/plotTotalBiomass.md)
  : Plot the total biomass for each species in a size range
- [`plotTotalBiomassRelative()`](https://cmbeese.github.io/mizerReef/reference/plotTotalBiomassRelative.md)
  [`plotlyTotalBiomassRelative()`](https://cmbeese.github.io/mizerReef/reference/plotTotalBiomassRelative.md)
  : Plot the relative difference in between the total biomasses of each
  each species within a size range at steady state

## Helper Functions

- [`removeSpecies(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/removeSpecies.mizerReef.md)
  : Remove some species from the model

## Extension Mechanism

The S4 marker classes and S3 methods that let mizerReef participate in
mizer’s extension mechanism. See
[`vignette("extension_mechanism")`](https://cmbeese.github.io/mizerReef/articles/extension_mechanism.md)
for details.

- [`mizerReef-class`](https://cmbeese.github.io/mizerReef/reference/mizerReef-class.md)
  : mizerReef extension classes
- [`getBiomass(`*`<mizerReefSim>`*`)`](https://cmbeese.github.io/mizerReef/reference/getBiomass.mizerReefSim.md)
  : Get the biomass of species and unstructured components through time
- [`getEncounterByPrey(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/getEncounterByPrey.mizerReef.md)
  : Encounter rate by food source in a mizerReef model
- [`getDiet(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/getDiet.mizerReef.md)
  [`getTrophicLevel(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/getDiet.mizerReef.md)
  [`getTrophicLevelBySpecies(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/getDiet.mizerReef.md)
  : Diet and trophic level of a mizerReef model at one time
- [`upgrade(`*`<mizerReef>`*`)`](https://cmbeese.github.io/mizerReef/reference/upgrade.mizerReef.md)
  : Upgrade a mizerReef params object to the current layout

## Deprecated

- [`MizerReefParams()`](https://cmbeese.github.io/mizerReef/reference/MizerReefParams.md)
  :

  Deprecated: Use
  [`newReefParams()`](https://cmbeese.github.io/mizerReef/reference/newReefParams.md)
  instead

## Example Models

These files hold example parameters and mizerReef params objects for
generic Caribbean coral reef ecosystems.

### Simple 3-group model

A simple trait-based model with three functional groups (predators,
herbivores, invertebrates) for a generic Caribbean reef.

- [`caribbean_3_species`](https://cmbeese.github.io/mizerReef/reference/caribbean_3_species.md)
  : species_params dataframe for a simple, generic Caribbean reef with 3
  species groups
- [`caribbean_3_interaction`](https://cmbeese.github.io/mizerReef/reference/caribbean_3_interaction.md)
  : interaction matrix for a simple, generic Caribbean reef with 3
  species groups
- [`caribbean_3_model`](https://cmbeese.github.io/mizerReef/reference/caribbean_3_model.md)
  : mizerParams object for a simple, generic Caribbean reef with 3
  species groups

### 10-group model (Karpata Reef, Bonaire)

A 10-functional-group model parameterised from field data at Karpata
Reef in Bonaire, including competitive predation refuge.

- [`caribbean_10_species`](https://cmbeese.github.io/mizerReef/reference/caribbean_10_species.md)
  : Species parameters for a generic Caribbean reef (10 functional
  groups)
- [`caribbean_10_interaction`](https://cmbeese.github.io/mizerReef/reference/caribbean_10_interaction.md)
  : Interaction matrix for a generic Caribbean reef (10 functional
  groups)
- [`caribbean_10_model`](https://cmbeese.github.io/mizerReef/reference/caribbean_10_model.md)
  : mizerReef model for a generic Caribbean reef (10 functional groups)

### Empirical refuge profiles

Refuge density profiles from field data, reusable across any mizerReef
model - not tied to a particular example model.

- [`karpata_refuge`](https://cmbeese.github.io/mizerReef/reference/karpata_refuge.md)
  : Competitive method refuge parameters for Karpata reef in Bonaire
- [`aquarius_refuge`](https://cmbeese.github.io/mizerReef/reference/aquarius_refuge.md)
  : Competitive method refuge parameters for Aquarius reef research
  station

### Degradation trajectories

Matrices of refuge-density scaling factors (multipliers) for three
built-in habitat disturbance trajectories. Use with \[setDegradation()\]
and \[reefDegrade()\].

- [`rubble_scale`](https://cmbeese.github.io/mizerReef/reference/rubble_scale.md)
  : Degradation scaling matrix for the rubble trajectory
- [`algae_scale`](https://cmbeese.github.io/mizerReef/reference/algae_scale.md)
  : Degradation scaling matrix for the algae trajectory
- [`recovery_scale`](https://cmbeese.github.io/mizerReef/reference/recovery_scale.md)
  : Degradation scaling matrix for the recovery trajectory
