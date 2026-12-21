module DEBtool_J

using ModelParameters
using Unitful
using Unitful: °C, K, d, g, cm, mol, J
using Statistics
using Random
using SpecialFunctions
using QuadGK
using SciMLBase
using OrdinaryDiffEqTsit5
using Roots
using ModelParameters.Flatten
using StaticArrays
using DataInterpolations
using ComponentArrays
using DelimitedFiles

import ModelParameters.ConstructionBase

export Estimator, DEBNelderMead, DEBMultimodalEvolutionaryAlgorithm
export Simulator
export DEBAnimal
export ArrheniusResponse, LowTorporResponse, HighTorporResponse, LowAndHighTorporResponse
export LifeCycle, LifeStages, Transitions, Dimorphic
export Fertilization, Hatch, Oviposition, Birth, Weaning, Puberty, Settlement, Maturity, Ultimate, Death, Moult, Pupation, Emergence, Onset, Metamorphosis
export AbstractEmbryo, Embryo, FreeEmbryo, Foetus, Baby, Juvenile, Larva, Shrinking, MaturityLevel, FixedDuration, Adult, Instar, Pupa, Imago
export Gestation
export Female, Male
export AbstractForcing, LinearSeries, Seasonal
export AtTemperature, AtFood, WithShapeCoefficient, TimeOffset, Weighted
export EstimationData, Univariate, Multivariate, Time, TimeSince, Temperature, Length, FunctionalResponse, Food, DryWeight, WetWeight, OxygenConsumption, GonadoSomaticIndex, ReproductionRate, CumulativeReproduction, Duration, Period, After, Change
export AbstractEnvironment, Environment, ConstantEnvironment
export Isomorph, V1Morph, NoGrowth, Accelerated, Feeding, NoFeeding, Maturing, Reproducing, BufferDensity, MaximumBufferFraction
export Consistent, MatlabCompatible, DevelopmentDelay, NoDevelopmentDelay
export BufferReproduction, Spawning, NoBatch, BatchPreparation, ScaledBatchSize, ClutchBatchSize
export OverheadOnAllocation, OverheadOnConversion, reproduction_overhead
export Oviparity, InternalDevelopment, EggRetention, Ovoviviparity, Viviparity, NoSupply, MaternalSupply
export MaternalReserveDensity, FoodReserveDensity, FixedEggEnergy
export BufferTrigger, ExternalTrigger
export egg_energy, reproductive_energy, ovulate, update_state!
export ScaledFood, FoodDensity, NoStomach, Stomach, NoCrowding, ReproductiveCrowding
export NoGape, Gape, Prey, can_ingest, ingest, gape_width
export NoStarvationRule, BufferFirst, Shrink, StarvationDeath, ReproductionFirst, BatchFirst
export functional_response, stomach_capacity, metabolic_powers
export std_animal, stf_animal, stx_animal, ssj_animal, sbp_animal,
    abj_animal, abp_animal, asj_animal, 
    hep_animal, hex_animal, hax_animal

export estimate, simulate, Unreachable
export DEBSolution, times, states, stage_at, transition_times, time_of_death
export outputs, powers, mass_fluxes, body_weights, water_fluxes, thermodynamics
export plot_powers, plot_weights, plot_outputs, plot_powers!, plot_weights!, plot_output!
export AbstractNitrogenWaste, Ammonoletic, Ureotelic, Uricotelic

export defaultpseudodata, defaultweights, defaultchemistry, default_d_V

include("simulation/environment.jl")
include("simulation/behavior.jl")
include("sex.jl")
include("estimation/data.jl")
include("estimation/estimation.jl")

include("organism.jl")
include("const.jl")
include("chemistry.jl")
include("synthesizing_units.jl")
include("temperature.jl")
include("estimation/forcing.jl")

# TODO rethink how estimation/simulation are separated in animals folder
include("animals/lifestages.jl")
include("animals/spawning.jl")
include("animals/feeding.jl")
include("animals/modes.jl")
include("animals/ode/utils.jl")
include("animals/transition_state.jl")
include("animals/reproduction.jl")
include("animals/scaled_age.jl")
include("animals/length.jl")
include("animals/parameters.jl")
include("animals/init.jl")
include("animals/ode/rates.jl")
include("animals/ode/scaled.jl")
include("animals/ode/unscaled.jl")
include("animals/powers.jl")

include("estimation/loss.jl")
include("estimation/solvers.jl")
include("estimation/weights.jl")
include("estimation/pseudodata.jl")
include("estimation/predict.jl")
include("estimation/reachable.jl")

include("simulation/simulate.jl")
include("simulation/outputs.jl")
include("simulation/traits.jl")

end # module DEBtool_J

