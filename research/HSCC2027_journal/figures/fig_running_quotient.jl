# Figures 3(b) and 3(c) of the journal paper: (b) the quotient of the running example, one layer per node of the
# constraint graph, one colour per cell; (c) the cells of W^exists (green) and the others (red), with the closed
# loop from x0, which moves between the layers as the graph node changes. From the cached quotient of
# experiments/E1_running_example.jl. Writes Figures/running_quotient_3d.png and Figures/running_won_3d.png.
include(joinpath(@__DIR__, "figure_utils.jl"))
import CairoMakie
import CairoMakie: @L_str

latinmodern = latin_modern()
println("font: ", something(latinmodern, "Makie default"))

f = switched([A1, A2]; controlled = true)
built = load_cached(
    "E1_constraint_graph",
    certificate(f, PCLF.edgeList_to_LabDigraph(CONSTRAINT_EDGES)),
)
q = built.quotient
syn = solve_optimizer(f, built)
Wexists = Set(MOI.get(syn, MOI.RawOptimizerAttribute("controllable_set")))
ids_won = [i for i in keys(q.states) if i in Wexists]
ids_lost = [i for i in keys(q.states) if !(i in Wexists)]
println("cells ", length(q.states), ", Wexists ", length(ids_won))

x0 = collect(Float64, X0)
controller = PCQ.solve_concrete_problem(syn)
run = PCQ.simulate_closed_loop(f, controller, x0, initial_memory_b(syn, x0); N = 40)
println("word ", join(run.U))

# node 1 = a below, node 0 = b above, as in the conference figure
node_z = Dict(1 => 0.0, 0 => 1.0)
function layered(; ids = nothing, traj = nothing)
    mk = CairoMakie.Figure(;
        size = (900, 700),
        fonts = isnothing(latinmodern) ? NamedTuple() : (; regular = latinmodern),
    )
    ax = CairoMakie.Axis3(
        mk[1, 1];
        xlabel = L"x_1",
        ylabel = L"x_2",
        zlabel = "",
        zticks = ([0.0, 1.0], ["node a", "node b"]),
        azimuth = 1.2π,
        elevation = 0.16π,
        xlabelsize = 34,
        ylabelsize = 34,
        zlabelsize = 34,
        xticklabelsize = 28,
        yticklabelsize = 28,
        zticklabelsize = 28,
    )
    if ids === nothing
        DI.plot_augmented_bisimulation!(
            ax,
            q;
            node_z = node_z,
            color_by = :state,
            alpha = 0.55,
            show_contours = false,
        )
    else
        DI.plot_augmented_bisimulation!(
            ax,
            q;
            state_ids = ids.lost,
            node_z = node_z,
            color_by = LOST,
            alpha = 0.65,
            show_contours = false,
        )
        DI.plot_augmented_bisimulation!(
            ax,
            q;
            state_ids = ids.Wexists,
            node_z = node_z,
            color_by = WON,
            alpha = 0.85,
            show_contours = false,
        )
    end
    for (_, R) in REGIONS
        V = ring(R)
        push!(V, V[1])
        for z in values(node_z)
            CairoMakie.lines!(
                ax,
                first.(V),
                last.(V),
                fill(z + 0.005, length(V));
                color = :black,
                linewidth = 2.5,
            )
        end
    end
    if traj !== nothing
        DI.plot_augmented_trajectory!(
            ax,
            q,
            traj.X,
            traj.M;
            node_z = node_z,
            show_start_end = false,
            traj_linewidth = 3,
            markersize = 8,
        )
        # the initial state as a white dot on the layer of the initial node b, as in the planar figures
        CairoMakie.scatter!(
            ax,
            [traj.X[1][1]],
            [traj.X[1][2]],
            [node_z[0]];
            color = :white,
            strokecolor = :black,
            strokewidth = 2,
            markersize = 16,
        )
    end
    return mk
end
function save_panel(mk, name)
    out = joinpath(FIGDIR, name)
    CairoMakie.save(out, mk; px_per_unit = 3)
    crop_png!(out)
    return println("wrote ", out)
end
save_panel(layered(), "running_quotient_3d.png")
save_panel(
    layered(; ids = (; Wexists = ids_won, lost = ids_lost), traj = (; run.X, run.M)),
    "running_won_3d.png",
)
