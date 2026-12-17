# Weak scaling of ex45 on Daint (GH200) at 705³ unknowns per node, as native C, PETSc.jl on a
# local PETSc build and PETSc.jl on PETSc_jll, on CPUs (64 ranks per node) and GPUs (one rank per GPU).
# (a) fastest steady solve (solves 2..K of each repetition; the first also factors the coarse
# grid), with the CG iteration count of each point; (b) efficiency per iteration, (t₁/k₁)/(tₙ/kₙ):
# the coarsest grid must span the ranks along each direction, which changes the level count and so
# the iteration count, and t₁/tₙ alone would mislead; (c) fastest create, setup and steady solve
# on 1 and 512 nodes.
# Reads weak_scaling.csv (parse_rep.jl); writes weak_scaling.pdf next to this script and the PNG
# shown in the HPC manual page into docs/src/assets/img.
# Usage: julia --project=.. fig_weak_scaling.jl
using CairoMakie, DelimitedFiles

const NODES    = [1, 8, 64, 512]
const VARIANTS = ["nat", "loc", "jll"]


"""
    read_csv(file)

Rows of a CSV written by parse_rep.jl, as named tuples.
"""
function read_csv(file)
    raw, hdr = readdlm(file, ',', String; header = true)
    col(c) = raw[:, findfirst(==(c), vec(hdr))]

    return [(; hw, variant, nodes = parse(Int, n), kind, solve = parse(Int, s), time = parse(Float64, t),
               its = parse(Int, k))
            for (hw, variant, n, kind, s, t, k) in
                zip(col("hw"), col("variant"), col("nodes"), col("kind"), col("solve"), col("time"), col("its"))]
end


const ROWS = read_csv(joinpath(@__DIR__, "weak_scaling.csv"))

# Steady solves: every solve after the first of its repetition
steady(rows) = filter(r -> r.kind == "solve" && r.solve > 1, rows)
select(hw, v, n) = [r for r in ROWS if r.hw == hw && r.variant == v && r.nodes == n]


"""
    fastest(hw, v)

`(nodes, time, its)` of the fastest steady solve of variant `v` on `hw` at every node count.
"""
function fastest(hw, v)
    pts = Tuple{Int, Float64, Int}[]
    for n in NODES
        best = argmin(r -> r.time, steady(select(hw, v, n)))
        push!(pts, (n, best.time, best.its))
    end

    return pts
end


"""
    phases(hw, v, n)

Fastest create, setup and steady solve [s] of variant `v` on `hw` at `n` nodes.
"""
function phases(hw, v, n)
    sel    = select(hw, v, n)
    create = minimum(r.time for r in sel if r.kind == "create")
    setup  = minimum(r.time for r in sel if r.kind == "setup")

    return [create, setup, minimum(r.time for r in steady(sel))]
end


vname   = Dict("nat" => "native PETSc (C)", "loc" => "PETSc.jl, own PETSc build", "jll" => "PETSc.jl, PETSc_jll")
vcolor  = Dict(zip(VARIANTS, Makie.wong_colors()[1:3]))
vmarker = Dict("nat" => :circle, "loc" => :diamond, "jll" => :rect)
hwstyle = Dict("cpu" => (; linestyle = :dash, filled = false), "gpu" => (; linestyle = :solid, filled = true))

set_theme!(theme_latexfonts(); fontsize = 9, Axis = (; xgridvisible = false, ygridvisible = false))
fig = Figure(size = (504, 440), figure_padding = (2, 14, 2, 2))

# Tick: node count and global grid, which doubles per direction from 705³
grid(n) = 704round(Int, cbrt(n)) + 1
ticks   = ["$n node$(n == 1 ? "" : "s")\n($(grid(n))³)" for n in NODES]
axis    = (; titlealign = :left, titlefont = :bold, xscale = log10, xticks = (NODES, ticks), xticklabelsize = 8,
           limits = ((0.7, 750), nothing))
ax_t    = Axis(fig[1, 1]; axis..., title = "(a)", yscale = log10, ylabel = "time per solve [s]", yticks = [0.5, 1, 2, 5])
ax_e    = Axis(fig[1, 2]; axis..., title = "(b)", ylabel = "efficiency per iteration [%]", yticks = 0:20:100)
for hw in ("cpu", "gpu"), v in VARIANTS
    pts   = fastest(hw, v)
    n, t, k = getindex.(pts, 1), getindex.(pts, 2), getindex.(pts, 3)
    s     = hwstyle[hw]
    style = (; color = vcolor[v], linestyle = s.linestyle, marker = vmarker[v], markersize = 7,
        markercolor = s.filled ? vcolor[v] : :white, strokecolor = vcolor[v], strokewidth = 1, linewidth = 1.2)
    scatterlines!(ax_t, n, t; style...)

    # E = (t₁/k₁) / (tₙ/kₙ), against this variant's own 1-node point
    scatterlines!(ax_e, n, 100 .* (t[1] / k[1]) ./ (t ./ k); style...)

    # Iteration counts are the same for all variants: label them once, above the points
    v == first(VARIANTS) && text!(ax_t, n, 1.18 .* t; text = string.(k), align = (:center, :bottom), fontsize = 8)
end
text!(ax_t, 1, 2.9; text = "CPU", fontsize = 8)
text!(ax_t, 1, 0.42; text = "GPU", fontsize = 8)
ylims!(ax_t, 0.35, 9)
hlines!(ax_e, [100]; color = :gray60, linestyle = :dot, linewidth = 1)
ylims!(ax_e, 0, 105)

# (c): one group of three variant bars per hardware and node count; lightness marks the phase
groups = [(hw, n) for hw in ("cpu", "gpu") for n in (1, 512)]
shade  = (0.3, 0.6, 1.0)
ax_b   = Axis(fig[2, 1:2]; title = "(c)", titlealign = :left, titlefont = :bold, ylabel = "time [s]",
    xticks = (4 .* (1:length(groups)) .- 2, ["$(uppercase(hw)), $n node$(n == 1 ? "" : "s")" for (hw, n) in groups]))
for (g, (hw, n)) in enumerate(groups), (j, v) in enumerate(VARIANTS)
    x = 4g - 3 + (j - 1)
    p = phases(hw, v, n)
    for (k, a) in enumerate(shade)
        barplot!(ax_b, [x], [sum(p[1:k])]; fillto = sum(p[1:k-1]), color = (vcolor[v], a), strokecolor = vcolor[v],
            strokewidth = 0.5, gap = 0.15)
    end
    text!(ax_b, x, sum(p); text = string(round(sum(p); digits = 1)), align = (:center, :bottom), fontsize = 7,
        offset = (0, 1))
end
ylims!(ax_b, 0, 70)
axislegend(ax_b, [PolyElement(color = (:gray30, a), strokecolor = :gray30, strokewidth = 0.5) for a in shade],
    ["create", "setup", "steady solve"]; position = :lt, framevisible = false, patchsize = (10, 8))

Legend(fig[3, 1:2],
    [[MarkerElement(marker = vmarker[v], color = vcolor[v], markersize = 7) for v in VARIANTS];
     [LineElement(color = :gray30, linestyle = hwstyle[hw].linestyle, linewidth = 1.2) for hw in ("gpu", "cpu")]],
    [[vname[v] for v in VARIANTS]; ["GPU", "CPU"]];
    orientation = :horizontal, framevisible = false, patchsize = (22, 8), colgap = 8, labelsize = 8, padding = (0, 0, 0, 0))
rowgap!(fig.layout, 6)
rowsize!(fig.layout, 2, Relative(0.42))
save(joinpath(@__DIR__, "weak_scaling.pdf"), fig; pt_per_unit = 1)
save(joinpath(@__DIR__, "..", "..", "..", "docs", "src", "assets", "img", "weak_scaling_ex45_daint.png"), fig; px_per_unit = 4)
