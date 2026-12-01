# Shared setup of the experiments: the running example of the paper, the certificate search, the
# construction of a quotient, the solution of the specification on it, and the output of numbers.
# Included by every script in `experiments/` and, through `figures/figure_utils.jl`, by the figures.
import LinearAlgebra
import HiGHS
import LazySets
import Printf
import Spot
import JLD2
import Statistics
import HybridSystems
import MathOptInterface as MOI
import Dionysos

const DI = Dionysos
const UT = DI.Utils
const ST = DI.System
const PR = DI.Problem
const PCQ = DI.Optim.Abstraction.PCLFBisimulationQuotient
const PCLF = UT.PathCompleteFramework
const OPDS = DI.Optim.DiscreteSystems
@isdefined(PCLFProducer) || include(joinpath(@__DIR__, "pclf_producer.jl"))

const RESULTS = joinpath(@__DIR__, "results")
# The numbers and the rows of the tables go into the paper's numbers/ when the paper lies beside the
# capsule, and into results/ otherwise; NUMBERS_OUT=<dir> chooses another folder.
const PAPER_DIR = joinpath(dirname(@__DIR__), "HSCC2027_journal_paper_v2")
const NUMBERS_DIR =
    get(ENV, "NUMBERS_OUT", isdir(PAPER_DIR) ? joinpath(PAPER_DIR, "numbers") : RESULTS)
const CACHE_DIR = joinpath(@__DIR__, "cache")
const USE_CACHE = get(ENV, "CACHE", "1") == "1"
# Build times, in every experiment: once all its quotients exist, each is rebuilt, after a garbage
# collection, until SAMPLES builds are timed, and the median is reported, or the first build alone when
# it takes more than SINGLE_ABOVE seconds. A first build that pays the compilation is the slowest of the
# samples, which the median leaves out. TIMING=0 skips the timing.
const TIMING = get(ENV, "TIMING", "1") == "1"
const SAMPLES = parse(Int, get(ENV, "SAMPLES", "3"))
const SINGLE_ABOVE = 10.0
mkpath(RESULTS)
mkpath(NUMBERS_DIR)

# Conventions of the conference experiments, kept so that the example of Gol et al. reproduces their
# counts: the template of seven cones, the inset of every set difference, and the scaling of the
# certificate that puts every region inside the level SCALE, which is then the outer level τ_𝒳.
const ATOL = 1e-3
const SCALE = 6.0
const RAYS_DEG = [0.0, 32.6, 65.8, 91.5, 112.6, 131.4, 152.0, 180.0]
const CONES = let a = deg2rad.(RAYS_DEG)
    [hcat([cos(a[i]), sin(a[i])], [cos(a[i + 1]), sin(a[i + 1])]) for i in 1:(length(a) - 1)]
end

# ── the running example: Gol, Ding, Lazar and Belta, Example 3.1 ────────────────────────────────────
const A1 = [-0.65 0.32; -0.42 -0.92]
const A2 = [0.65 0.32; -0.42 -0.92]

"The switched system of `As`, with the modes owned by the controller or by the environment."
function switched(As; controlled::Bool)
    owner =
        controlled ? HybridSystems.ControlledSwitching() :
        HybridSystems.AutonomousSwitching()
    return ST.with_switching(HybridSystems.discreteswitchedsystem(As), owner)
end

# The domain of the quotient problem. The optimizer uses it only to choose the outer level, which every
# experiment gives instead.
const XBOX = 5.9
const X = LazySets.HPolytope([
    LazySets.HalfSpace([1.0, 0.0], XBOX),
    LazySets.HalfSpace([-1.0, 0.0], XBOX),
    LazySets.HalfSpace([0.0, 1.0], XBOX),
    LazySets.HalfSpace([0.0, -1.0], XBOX),
])
const R1 = LazySets.HPolytope(
    [-0.9869 -0.1615; -0.0931 0.9957; 0.9659 0.2587; 0.0825 -0.9966],
    [6.6767, 9.2315, 2.3700, -5.9038],
)
const R2 = LazySets.HPolytope(
    [0.9993 0.0363; -0.7743 -0.6329; 0.5463 0.8376],
    [-2.1809, 6.3754, -4.8983],
)
const R3 = LazySets.HPolytope(
    [-0.9946 -0.1041; 0.5277 0.8494; 0.9999 0.0146; -0.1191 -0.9929],
    [-5.5771, 5.3510, 9.1600, 6.2406],
)
const REGIONS = [("R1", R1), ("R2", R2), ("R3", R3)]
# The solver takes co-safe formulas in which the terminal set D is observed. On the behaviours of the
# construction, which are eventually region-free, this formula is equivalent to
# G !R2 & F R1 & G(R3 -> X !R1), eq. (7) of the paper (Remark 6.4).
const PHI = Spot.@ltl_str "((!R2 U D) & F(R1) & ((R3 -> X(!R1)) U D))"
const AP_TO_OBS = Dict(:D => -1, :R1 => 1, :R2 => 2, :R3 => 3)
const X0 = [-3.8, -7.25]

# ── certificate, quotient, specification ────────────────────────────────────────────────────────────
"""
    certificate(f, graph; with_iclf = false, cones = CONES, optimizer = HiGHS.Optimizer)

A polyhedral GLF `glf` on `graph` with the conic template `cones`, by default the seven cones of the
conference experiments (the LP of Corollary 2.17), scaled so that the level `SCALE` contains every
region; with its contraction rate `γ`, its outer level `τX` (= `SCALE`, the smallest level whose
sublevel sets contain every region) and the paper's number of slices `N`, eq. (10): the levels are
τ_𝒳 γ^k for k = 0, …, N, and the terminal level Γ = τ_𝒳 γ^N is the largest whose sublevel sets meet
no region. With `with_iclf`, also the iCLF `iclf` of the GLF, and `N` clears the regions for both,
so that both constructions share their levels. The LP `optimizer` matters beyond its tolerances: the
template admits many optimal certificates, and each solver returns its own.
"""
function certificate(
    f,
    graph;
    with_iclf::Bool = false,
    cones = CONES,
    optimizer = HiGHS.Optimizer,
)
    nodes = collect(graph.verts)
    glf = PCLFProducer.compute_polyhedral_pieces_pclf(
        f,
        graph,
        optimizer,
        Dict(nd => cones for nd in nodes);
        MLF = true,
    )
    isinf(glf.JSRapprox) && error("no certificate for this graph and template")
    level(p) = maximum(
        PCQ.gamma_cover_set(p.pieces[nd], UT._as_hpolytope(R)) for nd in nodes for
        (_, R) in REGIONS
    )
    α = level(glf) / SCALE
    for nd in nodes
        glf.pieces[nd].G = glf.pieces[nd].G / α
    end
    iclf = with_iclf ? PCLF.build_common_lyapunov(glf) : nothing
    γ = glf.JSRapprox
    τX = level(glf)
    regions_h = [UT._as_hpolytope(R) for (_, R) in REGIONS]
    certs = with_iclf ? (glf, iclf) : (glf,)
    clears(j) = all(
        c -> PCQ.all_nodes_clear_regions(c, τX * γ^(j - 1), regions_h; tol = 1e-2),
        certs,
    )
    j = findfirst(clears, 1:80)
    j === nothing && error("no region-free terminal level among the first 80")
    return (; glf, iclf, γ, τX, N = j - 1, graph)
end

"""
    build(name, problem, cert, pieces; atol = ATOL)

The quotient of `problem` on `pieces`, with the levels of `cert`, or its cached copy. `atol` is the
inset of every set difference: the cells leave uncovered strips of that width between them, whose
total area grows with the number of cells.
"""
function build(name, problem, cert, pieces; atol::Float64 = ATOL)
    path = joinpath(CACHE_DIR, "$(name)_N$(cert.N).jld2")
    if USE_CACHE && isfile(path)
        return JLD2.jldopen(path, "r") do file
            return (; quotient = file["quotient"], D = file["D"], seconds = file["seconds"])
        end
    end
    built = construct(problem, cert, pieces; atol)
    if USE_CACHE
        mkpath(CACHE_DIR)
        JLD2.jldopen(path, "w") do file
            file["quotient"] = built.quotient
            file["D"] = built.D
            return file["seconds"] = built.seconds
        end
    end
    return built
end

"""
    timed_construct(problem, cert, pieces; atol = ATOL)

One build of the quotient of `problem` on `pieces`, without the cache, and its build time by the
protocol of every experiment: the median of `SAMPLES` builds, each after a garbage collection, or the
first build alone when it takes more than `SINGLE_ABOVE` seconds. The time is `NaN` when `TIMING=0`.
"""
function timed_construct(problem, cert, pieces; atol::Float64 = ATOL)
    GC.gc()
    built = construct(problem, cert, pieces; atol)
    TIMING || return (; built, seconds = NaN)
    times = [built.seconds]
    while times[1] <= SINGLE_ABOVE && length(times) < SAMPLES
        GC.gc()
        push!(times, construct(problem, cert, pieces; atol).seconds)
    end
    return (; built, seconds = Statistics.median(times))
end

"""
    build_seconds(problem, cert, pieces; atol = ATOL)

The build time of [`timed_construct`](@ref), `NaN` without building when `TIMING=0`. Call it once
every quotient of the experiment exists, since a timed build pays garbage collection in proportion
to the live heap.
"""
build_seconds(problem, cert, pieces; atol::Float64 = ATOL) =
    TIMING ? timed_construct(problem, cert, pieces; atol).seconds : NaN

"Build the quotient without the cache, timing the construction alone."
function construct(problem, cert, pieces; atol::Float64 = ATOL)
    opt = MOI.instantiate(PCQ.OptimizerBisimulationQuotient)
    MOI.set(opt, MOI.RawOptimizerAttribute("bisimulation_quotient_problem"), problem)
    MOI.set(opt, MOI.RawOptimizerAttribute("pclf"), pieces)
    MOI.set(opt, MOI.RawOptimizerAttribute("print_level"), 0)
    MOI.set(opt, MOI.RawOptimizerAttribute("atol"), atol)
    # the optimizer counts the levels, N + 1 of them, and calls the outer level ΓX
    MOI.set(opt, MOI.RawOptimizerAttribute("nb_levels"), cert.N + 1)
    MOI.set(opt, MOI.RawOptimizerAttribute("max_slices"), cert.N + 1)
    MOI.set(opt, MOI.RawOptimizerAttribute("ΓX"), cert.τX)
    seconds = @elapsed MOI.optimize!(opt)
    return (;
        quotient = MOI.get(opt, MOI.RawOptimizerAttribute("bisimulation_quotient")),
        D = MOI.get(opt, MOI.RawOptimizerAttribute("D")),
        seconds,
    )
end

"""
    solve(system, built; semantics = :language)

The cells of `built` from which the specification holds: for some switching signal when `system`
owns its modes (synthesis), for every one when the environment owns them (verification). The
adversary of verification plays the edges of the certificate graph, which is the augmented system
of the paper; a mode a node does not enable is a move it cannot make.
"""
function solve(system, built; semantics::Symbol = :language)
    opt = solve_optimizer(system, built; semantics)
    return Set(MOI.get(opt, MOI.RawOptimizerAttribute("controllable_set")))
end

"The solved optimizer behind [`solve`](@ref), from which a synthesis run also yields a controller."
function solve_optimizer(system, built; semantics::Symbol = :language)
    regions = Dict{Symbol, Any}(:D => built.D, :R1 => R1, :R2 => R2, :R3 => R3)
    problem = PR.CoSafeLTLProblem(
        system,
        LazySets.Hyperrectangle(; low = X0, high = X0),
        DI.spot_stepper(PHI),
        regions,
        Dict{Symbol, Any}(ap => DI.Mapping.INNER for ap in keys(regions)),
    )
    opt = MOI.instantiate(PCQ.OptimizerCoSafeLTLOnQuotient)
    MOI.set(opt, MOI.RawOptimizerAttribute("concrete_problem"), problem)
    MOI.set(opt, MOI.RawOptimizerAttribute("bisimulation_quotient"), built.quotient)
    MOI.set(opt, MOI.RawOptimizerAttribute("ap_to_obs"), AP_TO_OBS)
    MOI.set(opt, MOI.RawOptimizerAttribute("print_level"), 0)
    MOI.set(opt, MOI.RawOptimizerAttribute("switching_semantics"), semantics)
    # The default stops once the initial state is decided and certifies a handful of cells only.
    MOI.set(opt, MOI.RawOptimizerAttribute("early_stop"), false)
    MOI.optimize!(opt)
    return opt
end

"Number of cells, polytopes and facets of a quotient."
function cell_stats(quotient)
    parts, faces = PCQ.cell_complexities(quotient)
    return (;
        cells = length(parts),
        polytopes = sum(parts),
        mean_facets = Statistics.mean(faces),
        max_facets = maximum(faces),
    )
end

"Write `pairs` as LaTeX macros `\\name{value}` to `<NUMBERS_DIR>/<name>.tex`, which the paper inputs."
function write_numbers(name, pairs)
    open(joinpath(NUMBERS_DIR, "$name.tex"), "w") do io
        println(
            io,
            "% Written by research/HSCC2027_journal/experiments/$name.jl. Do not edit.",
        )
        for (key, value) in pairs
            println(io, "\\newcommand{\\", key, "}{", value, "}")
        end
    end
    return nothing
end

"Write the rows of a table of the paper, and its closing `\\hline` (which cannot follow an `\\input` in a
tabular), to `<NUMBERS_DIR>/<name>_table.tex`, which the paper inputs."
function write_table_body(name, rows)
    open(joinpath(NUMBERS_DIR, "$(name)_table.tex"), "w") do io
        println(
            io,
            "% Written by research/HSCC2027_journal/experiments/$name.jl. Do not edit.",
        )
        for row in rows
            println(io, row)
        end
        return println(io, "\\hline")
    end
    return nothing
end

fmt(x::Integer) = string(x)
fmt(x::Real; digits = 1) = Printf.@sprintf("%.*f", digits, x)
"A contraction rate, rounded up to three decimals: a certificate with rate γ has every larger rate."
fmt_rate(γ::Real) = Printf.@sprintf("%.3f", ceil(γ * 1000) / 1000)
"A build time in seconds with three significant digits, whole seconds from 100 s, `--` when untimed."
function fmt_seconds(t::Real)
    isnan(t) && return "--"
    t >= 100 && return string(round(Int, t))
    return Printf.@sprintf("%.*f", max(0, 2 - floor(Int, log10(t))), t)
end

# ── the running example: controller memory, constraint graph, witness words, raised level ────────────
"""
    initial_memory_b(opt, x)

The controller memory from `x` at the initial node b of the constraint graph (node 0), as
`PCQ.initial_controller_memory` restricted to that node.
"""
function initial_memory_b(opt, x)
    Q = opt.quotient_automaton
    P = opt.abstract_optimizer.product_automaton_optimizer.problem.system
    W = opt.abstract_optimizer.product_automaton_optimizer.controllable_set
    absprob = opt.abstract_problem
    labeling =
        absprob.labeling isa Function ? absprob.labeling :
        OPDS.labeling_function_from_state_sets(absprob.labeling)
    spec = absprob.spec
    for (qs, qid) in enumerate(Q.qids)
        (Q.quotient.states[qid].node == 0 && x ∈ Q.quotient.states[qid].set) || continue
        qa = OPDS.step(spec, OPDS.init_state(spec), labeling(qs))
        p0 = get(P.pid, (qs, qa), nothing)
        p0 !== nothing && p0 in W && return (qa, qid)
    end
    return error("no winning cell at node b contains x0")
end

# The constraint graph of the running example: node 0 is b (initial, mode 1 allowed), node 1 is a (mode 1
# just applied), edges (source, target, mode).
const CONSTRAINT_EDGES = [(0, 0, 2), (0, 1, 1), (1, 0, 2)]

"""
    witness_words(f, cert, x0, node; edges = CONSTRAINT_EDGES, nmax = 12)

Every admissible word from `x0` at `node` of the deterministic graph `edges`, each extended until the
automaton of `PHI` accepts: the words after which the specification holds whatever the continuation,
with their trajectories, shortest first. The terminal sets are the sublevel sets of the pieces of
`cert` at its terminal level. Throws if a word does not satisfy `PHI` within `nmax` steps.
"""
function witness_words(f, cert, x0, node; edges = CONSTRAINT_EDGES, nmax::Int = 12)
    Γ = cert.τX * cert.γ^cert.N
    terminal = Dict(
        nd => UT._as_hpolytope(PCLF.get_sublevel_set(cert.glf.pieces[nd], Γ)) for
        nd in unique(first.(edges))
    )
    spec = DI.spot_stepper(PHI)
    accepting = Set(OPDS.accepting_states(spec))
    A = UT.mode_matrices(f)
    function succ(nd, m)
        k = findfirst(edge -> edge[1] == nd && edge[3] == m, edges)
        return k === nothing ? nothing : edges[k][2]
    end
    function labels_at(z, nd)
        ls = Symbol[]
        z ∈ terminal[nd] && push!(ls, :D)
        for (nm, R) in REGIONS
            z ∈ R && push!(ls, Symbol(nm))
        end
        return Tuple(ls)
    end
    branches = NamedTuple[]
    function walk(path, word, nd, qa, k)
        if qa in accepting
            push!(branches, (; X = copy(path), word = copy(word)))
            return true
        end
        k == nmax && return false
        for m in eachindex(A)
            nd2 = succ(nd, m)
            nd2 === nothing && continue
            y = A[m] * path[end]
            push!(path, y)
            push!(word, m)
            ok = walk(path, word, nd2, OPDS.step(spec, qa, labels_at(y, nd2)), k + 1)
            pop!(path)
            pop!(word)
            ok || return false
        end
        return true
    end
    start = OPDS.step(spec, OPDS.init_state(spec), labels_at(x0, node))
    walk([x0], Int[], node, start, 0) ||
        error("a word from x0 does not satisfy the specification within $nmax steps")
    sort!(branches; by = br -> length(br.word))
    return branches
end

"""
    raised_outer_level(cert, Y)

`cert` with its outer level raised until the sublevel set of every piece contains `Y`, up to the
factor 1.01, and its levels recounted as in [`certificate`](@ref).
"""
function raised_outer_level(cert, Y)
    nodes = collect(cert.graph.verts)
    τX = 1.01 * maximum(PCQ.gamma_cover_set(cert.glf.pieces[nd], Y) for nd in nodes)
    regions_h = [UT._as_hpolytope(R) for (_, R) in REGIONS]
    clears(j) =
        PCQ.all_nodes_clear_regions(cert.glf, τX * cert.γ^(j - 1), regions_h; tol = 1e-2)
    j = findfirst(clears, 1:80)
    j === nothing && error("no region-free terminal level among the first 80")
    return (; cert..., τX, N = j - 1)
end

"The quotient that an experiment cached as `name` on the levels of `cert`; throws if it is missing."
function load_cached(name, cert)
    path = joinpath(CACHE_DIR, "$(name)_N$(cert.N).jld2")
    isfile(path) ||
        error("$(basename(path)) is missing: run the experiment that builds it first")
    return JLD2.jldopen(path, "r") do file
        return (; quotient = file["quotient"], D = file["D"])
    end
end
