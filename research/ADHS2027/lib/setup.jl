# Packages, aliases, SDP solver and output switches; included first by every experiment.
#
#   FIGURES=0         skip the figures and animations
#   ANIMATIONS=0      skip the animations only
#   RESULTS_DIR=path  output folder (default results/)

using StaticArrays
using Random
using Symbolics
using Printf: @printf, @sprintf
import Clarabel
import DataStructures
import Dionysos
import LazySets
import LinearAlgebra as LA
import MathOptInterface as MOI
import MathematicalSystems as MS
import Plots
import Statistics

const DI = Dionysos
const UT = DI.Utils
const ST = DI.System
const PR = DI.Problem
const MP = DI.Mapping
const SY = DI.Symbolic
const AB = DI.Optim.Abstraction
const EB = AB.EllipsoidalTrajectoryCertifier
const MPPI = AB.MPPITrajectoryGenerator

const PROBLEMS = joinpath(dirname(dirname(pathof(Dionysos))), "problems")
const SDP = MOI.OptimizerWithAttributes(Clarabel.Optimizer, "verbose" => false)
const RESULTS = get(ENV, "RESULTS_DIR", joinpath(@__DIR__, "..", "results"))
const FIGURES = get(ENV, "FIGURES", "1") == "1"
const ANIMATIONS = FIGURES && get(ENV, "ANIMATIONS", "1") == "1"
mkpath(RESULTS)
