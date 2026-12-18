using FFTW
using Random
# using GLMakie
using StatsBase
using SparseArrays
using IterativeSolvers
using AlgebraicMultigrid

"""
    compute_doob_h(m)

Computes the probability h(x,y) that a simple random
walk started at (x,y) hits (1,1) before the axes, for
each (x,y) ∈ [[1,m]]^2.

# Arguments
- `m`: positive integer size of the grid on 
    which to compute h(x,y).

# Returns
- An m×m matrix h such that h[x,y]=h(x,y).
"""
function compute_doob_h(m)
    f = zeros(m,m)
    f[1,1] = -3*pi/(6*pi-16)
    for ix in 1:m
        bdry = 6/(3*pi-8) * (float(m)+1)*float(ix)/((float(m)+1)^2+float(ix)^2)^2
        f[ix,m] -= bdry
        f[m,ix] -= bdry
    end

    FFTW.r2r!(f, FFTW.RODFT00, (1,2))

    λ = -[2 - 2*cos(pi*k/(m+1)) for k in 1:m]
    for j in 1:m
        for i in 1:m
            f[i,j] /= (λ[i] + λ[j])
        end
    end

    FFTW.r2r!(f, FFTW.RODFT00, (1,2))
    f /= (2*(float(m)+1))^2

    return f
end

"""
    sample_cond_walk(h,l;max_steps)

Samples a SRW started at (l+1,1), conditioned to exit
the first quadrant through (1,1), with exiting step omitted.
Throws an error if at least max_steps steps are sampled.

# Arguments
- `h`: Square matrix such that h[x,y] is the probability
    that a SRW started at (x,y) hits (1,1) before the axes.
    Result is more precise if h is bigger.
- `l`: A positive integer representing the starting position.
- `max_steps`: A positive integer representing the maximum
        allowable number of steps to be sampled.

# Returns
- A vector of tuples representing the sampled sequence of steps.
"""
function sample_cond_walk(h, l; max_steps=typemax(Int))
    m, n = size(h)
    @assert m == n
    directions = [(0,1),(0,-1),(-1,0),(1,0)]

    x, y = l+1, 1
    path = [(x, y)]
    for _ in 1:max_steps
        (x,y) == (1,1) && rand() >= (h[2,1] + h[1,2])/4 && return path
        if x < m && y < m
            nbr_weights = [checkbounds(Bool, h, x+dx, y+dy) ? h[x+dx, y+dy] : 0 for (dx,dy) in directions]
        else
            nbr_weights = [(float(x)+dx)*(float(y)+dy)/((float(x)+dx)^2+(float(y)+dy)^2)^2 for (dx,dy) in directions]
        end
        dx, dy = sample(directions, Weights(nbr_weights))
        x += dx
        y += dy
        push!(path, (x,y))
    end

    error("You walked too long and became tired.")
end

"""
    sew_mullin_graph(path)

Computes the graph with boundary which results from applying 
the sewing procedure of the Mullin bijection to a path from (l+1,1)
to (1,1) which never hits the axes.

# Arguments
- `path`: Vector of tuples starting at (l+1,1) representing the 
path to be sewn into a graph.

# Returns
- A tuple `(edges, n)` consisting of 
    -`n`: number of vertices in the graph
    -`edges`: a vector of tuples of the form (u,v), where u and v 
        are vertices of the graph, numbered from 1 to n. Counted
        according to multiplicity, with no guarantee on their ordering.
        Vertex labels are such that 1:l+1 are the boundary vertices.
"""
function sew_mullin_graph(path)
    # start at (1,0), then l right steps,
    # 1 up step, path, one down step
    l = path[1][1] - 1
    right_steps = [(x,0) for x in 1:l+1]
    ext_path = [right_steps; path; (1,0)]
    steps = [ext_path[t+1].-ext_path[t] for t in 1:length(ext_path)-1]

    edges = Tuple{Int,Int}[]
    next_vtx = 2
    L_stack = [1]
    R_stack = [1]

    for step in steps
        if step == (1,0)
            push!(L_stack, next_vtx)
            push!(edges, (L_stack[end-1], next_vtx)) # spanning tree edge
            next_vtx += 1
        end
        if step == (-1,0)
            _ = pop!(L_stack)
        end
        if step == (0,1)
            push!(R_stack, L_stack[end])
        end
        if step == (0,-1)
            L = pop!(R_stack)
            push!(edges, (L, L_stack[end])) # dual tree edge
        end
    end

    return edges, next_vtx - 1
end

"""
    construct_lap(edges, n)

Constructs an n×n sparse graph laplacian matrix for the multigraph
with edges `edges`.

# Arguments
- `n`: number of vertices in the graph.
- `edges`: vector of tuples of the form (u,v), where u and v 
        are vertices of the graph, numbered from 1 to n,
        included with multiplicity.

# Returns
- A sparse n×n non-normalized negative definite graph laplacian matrix,
    such ith row/col corresponds to the ith vertex.
"""
function construct_lap(edges, n)
    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for (u,v) in edges
        if u != v
            append!(rows, (u,u,v,v))
            append!(cols, (u,v,u,v))
            append!(vals, (-1,1,1,-1))
        end
    end

    return sparse(rows, cols, vals, n, n)
end

"""
    tutte_embed(lap, n, l)

Samples a tutte embedding of a graph.

# Arguments
-`lap`: Laplacian matrix of the graph, with ith row
    corresponding to the ith vertex.
-`n`: number of vertices in the graph.
-`l`: number of boundary vertices in the graph minus 1.

# Returns
- A tuple `(bdry, bulk)` where
    -`bdry`: a vector of complex numbers corresponding
        to the positions of the boundary vertices in
        the Tutte embedding, ending in 1 + 0im
    -`bulk`: a vector of complex numbers corresponding
        to the positions of the rest of the vertices
        in the Tutte embedding.
    such that [bdry, bulk] corresponds to 1:n in that order.
"""
function tutte_embed(lap, n, l)
    n_interior = n - (l+1)
    Lib = lap[l+2:end, 1:l+1]
    Lii = lap[l+2:end, l+2:end]
    ml = ruge_stuben(Lii)
    p = aspreconditioner(ml)

    center_vtx = rand(l+2:n)
    center_vec = zeros(n_interior)
    center_vec[center_vtx - (l+1)] = 1
    center_inv = cg(Lii, center_vec, Pl = p)
    harm_msr = -Lib' * center_inv
    tutte_bdry = exp.(2*pi*im*cumsum(harm_msr))

    tutte_bulk_real = cg(Lii, -Lib * real.(tutte_bdry), Pl = p)
    tutte_bulk_im = cg(Lii, -Lib * imag.(tutte_bdry), Pl = p)
    tutte_bulk = tutte_bulk_real + tutte_bulk_im * im
    return tutte_bdry, tutte_bulk, center_vtx
end

"""
    to_adj_list(edges, n)

Converts a multigraph represented by its edges
to the same multigraph represented by its adjacency list.

# Arguments
-`n`: number of vertices in the graph.
-`edges`: vector of tuples of the form (u,v), where u and v 
        are vertices of the graph, numbered from 1 to n,
        included with multiplicity.

# Returns
- An adjacency list representing the same graph.
"""
function to_adj_list(edges, n)
    adj = [Int[] for _ in 1:n]
    for (i,j) in edges
        push!(adj[i], j)
        i != j && push!(adj[j], i)
    end
    return adj
end

#= Original GLMakie visualizer
```
Visualizer
```
function animal(bdry, bulk, edges, adj, start; slowness=.1, tol=1e-8)
    tutte = [bdry; bulk]
    l = length(bdry) - 1
    n = length(tutte)
    
    fig = Figure(size = (800, 800))
    ax = Axis(fig[1, 1], aspect = 1, title = "Tutte Embedding")
    
    # circle
    θ = range(0, 2*pi; length=n)
    lines!(ax, cos.(θ), sin.(θ), color=:black, linewidth=1)
    
    # boundary vertices
    scatter!(ax, real.(bdry), imag.(bdry), color=:red, markersize=8)
    
    # edges
    edges_vis = filter(e->abs(tutte[e[1]]-tutte[e[2]])>tol, edges)
    m_vis = length(edges_vis)
    println(m_vis)
    println(length(edges))
    x_lines = Vector{Float32}(undef, 3*m_vis)
    y_lines = Vector{Float32}(undef, 3*m_vis)
    for (k, (i,j)) in enumerate(edges_vis)
        idx = 3*(k-1) + 1
        x_lines[idx]     = real(tutte[i])
        x_lines[idx + 1] = real(tutte[j])
        x_lines[idx + 2] = NaN
        y_lines[idx]     = imag(tutte[i])
        y_lines[idx + 1] = imag(tutte[j])
        y_lines[idx + 2] = NaN
    end
    lines!(ax, x_lines, y_lines, color=:blue, linewidth=.15)
    
    # walker and trail
    walker = Observable(Point2f(real(tutte[start]), imag(tutte[start])))
    scatter!(ax, walker, color=:orange, markersize=12)
    trail = Observable(Point2f[])
    lines!(ax, trail, color=:orange, linewidth=2)

    # zoom controls
    smoothed = Observable((-1.0, 1.0, -1.0, 1.0))
    min_zoom = 1e-8
    max_zoom = 1.05
    zoom = Observable(max_zoom)
    zoom_slider = Slider(fig[2, 1], range = 0:0.01:1, startvalue = 0, width = 400)
    on(zoom_slider.value) do v
        zoom[] = min_zoom * (max_zoom/min_zoom)^(1-v)
    end
    function update_limits!(p)
        z = zoom[]
        target = z == max_zoom ? (-z,z,-z,z) : (p[1]-z, p[1]+z, p[2]-z, p[2]+z)
        alpha = 0.1  # smoothing factor
        smoothed[] = (
            smoothed[][1] + alpha*(target[1]-smoothed[][1]),
            smoothed[][2] + alpha*(target[2]-smoothed[][2]),
            smoothed[][3] + alpha*(target[3]-smoothed[][3]),
            smoothed[][4] + alpha*(target[4]-smoothed[][4]),
        )
        ax.limits[] = smoothed[]
    end

    # speed controls
    min_spf = 1 # steps per frame
    max_spf = 10000
    spf = Observable(min_spf)
    speed_slider = Slider(fig[3, 1], range = 0:0.01:1, startvalue = 0, width = 400)
    on(speed_slider.value) do v
        spf[] = round(min_spf * (max_spf/min_spf)^v)
    end

    # animate walker
    # current = rand(l+2:n)
    current = start
    steps_per_frame = 1
    @async begin
        while true
            point = (0,0)
            for _ in 1:steps_per_frame
                current = rand(adj[current])
                point = Point2f(real(tutte[current]), imag(tutte[current]))
                push!(trail[], point)
                if current <= l+1
                    break
                end
            end
            walker[] = point
            notify(trail)
            update_limits!(point)
            steps_per_frame = spf[]
            if current <= l+1
                sleep(1)
                trail[] = Point2f[]
                # current = rand(l+2:n)
                current = start
            end
            sleep(slowness)
        end
    end

    display(fig)
    return fig
end

=#
include("export_map.jl")

m = 500
l = 3000

Random.seed!(38)
println("computing Doob h-transform...")
h = compute_doob_h(m)
println("sampling conditioned walk...")
path = sample_cond_walk(h, l)
println("sewing graph...")
edges, n = sew_mullin_graph(path)
@assert n > l+1 "Map has no interior vertices"
simple_edges = unique([minmax(u,v) for (u,v) in edges if u != v])
println("constructing graph Laplacian...")
lap = construct_lap(simple_edges, n)
println("computing Tutte embedding...")
bdry, bulk, center = tutte_embed(lap, n, l)
println("converting to adjacency list...")
adj = to_adj_list(simple_edges, n)

# println("plotting...")
# fig = animal(bdry, bulk, simple_edges, adj, center)
export_map(path, bdry, bulk, simple_edges, adj, center)

# xs = first.(path)
# ys = last.(path)
# lines(xs, ys)
# Bug: breaks when there are no interior vertices