# Timings of rep_point.sh runs as CSV: one row per create, setup and solve of every repetition.
# The log names give hardware, variant and node count (rep_<hw>_<variant>_n<nodes>_<job>.<k>.out);
# a variant may appear once per hardware and node count, so pass only the logs of one job per point.
# Usage: julia parse_rep.jl LOG... > weak_scaling.csv

const NAME = r"^rep_(cpu|gpu)_(nat|loc|jll)(?:_nothp)?_n(\d+)_\d+\.\d+\.out$"


"""
    parse_rep_log(path)

Rows `(kind, rep, solve, time, its)` of one log (`its` is 0 for create and setup) and the fine
grid `NxxNyxNz`. Throws if the run did not finish.
"""
function parse_rep_log(path)
    rows     = Tuple{String, Int, Int, Float64, Int}[]
    complete = false
    grid     = nothing
    for line in eachline(path)
        if (m = match(r"^Fine grid resolution: (\d+) × (\d+) × (\d+)", line)) !== nothing
            grid = join(m.captures, 'x')
        elseif (m = match(r"^rep (\d+) create ([\d.]+) setup ([\d.]+)", line)) !== nothing
            rep = parse(Int, m[1])
            push!(rows, ("create", rep, 0, parse(Float64, m[2]), 0), ("setup", rep, 0, parse(Float64, m[3]), 0))
        elseif (m = match(r"^rep (\d+) solve (\d+) ([\d.]+) its (\d+)", line)) !== nothing
            push!(rows, ("solve", parse(Int, m[1]), parse(Int, m[2]), parse(Float64, m[3]), parse(Int, m[4])))
        elseif startswith(line, "Outer KSP iterations:")
            complete = true
        end
    end
    grid === nothing && error("$path: no fine-grid line")
    complete || error("$path: the run did not finish")

    return rows, grid
end


seen = Set{Tuple{String, String, String}}()
println("hw,variant,nodes,grid,kind,rep,solve,time,its")
for path in ARGS
    m = match(NAME, basename(path))
    m === nothing && error("$path: not a rep_<hw>_<variant>_n<nodes>_<job>.<k>.out log")
    key = (m[1], m[2], m[3])
    key in seen && error("$path: a second log of $(join(key, ' ')) nodes")
    push!(seen, key)

    rows, grid = parse_rep_log(path)
    for (kind, rep, s, t, its) in rows
        println(join((m[1], m[2], m[3], grid, kind, rep, s, t, its), ','))
    end
end
