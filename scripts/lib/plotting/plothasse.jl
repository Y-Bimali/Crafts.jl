### Drawing of the designability Hasse diagram of planar rules of unit squares, as `rules_hasse` in
### ../hasse.jl computes it: one node per designable set, the smallest sets on top and the set of all
### structures at the bottom, each node showing the structures it is the first to contain.
###
### Needs Oscar as well as CairoMakie and GLMakie, which the scripts environment has: run with
### `julia --project=scripts` from Crafts.jl.

include(joinpath(@__DIR__, "plotbindingrules.jl"))
include(joinpath(@__DIR__, "..", "hasse.jl"))

# Colors of the nodes' backgrounds and of the lines between nodes, and the marking of the target: a
# background paler than a node's, the thin black outline, in points, of it and of the sets within the
# target's set, and the black lines, as thin, between those sets.
const HASSE_NODE_COLOR = RGBf(0.88, 0.88, 0.88)
const HASSE_EDGE_COLOR = RGBf(0.6, 0.6, 0.6)
const HASSE_TARGET_COLOR = RGBf(0.97, 0.97, 0.97)
const HASSE_TARGET_STROKE = RGBf(0, 0, 0)
const HASSE_TARGET_STROKEWIDTH = 0.75
const HASSE_TARGET_EDGEWIDTH = HASSE_TARGET_STROKEWIDTH

# Geometry, in units of the side of a square: the room around the structures in a node, the radius of its
# corners, the radius of a node without structures, the gap between structures in one node, and the gap
# left between neighboring squares, as a fraction of their side, so that a structure reads as particles.
const HASSE_NODE_PAD = 0.35
const HASSE_NODE_CORNER = 0.3
const HASSE_EMPTY_RADIUS = 0.3
const HASSE_STRUCTURE_GAP = 0.6
const HASSE_SQUARE_GAP = 0.1

# The room, in units of the side of a square, around the target where it shares its node with other
# structures, under half the gap between structures so that the marking stays clear of its neighbors.
const HASSE_TARGET_PAD = 0.2

# The arrow marking which way up a square is, in units of its inradius along its up direction: where its
# tip and its base sit relative to the middle of the square, the tip twice as far out as the base so that
# the arrow is centered on the middle, and the half width of its base.
const HASSE_ARROW_TIP = 0.5
const HASSE_ARROW_BASE = -0.25
const HASSE_ARROW_HALFWIDTH = 0.38

# The gap, in units of the side of a square, between the rules inset and the nodes beside it, and the
# segments of each quarter circle of a rounded node.
const HASSE_INSET_GAP = 1.0
const HASSE_ARC_SEGMENTS = 6

# The squares of `p` in its own frame, each `(corners, color)` with the color of its site 4, and the arrows
# centered on them, each `(corners, color)` with the color of site 1: the darkest and the palest of the
# species' palette, as `render` colors bonding sites. An arrow points the way the species' number reads up
# in `plot_polygonrules!`, the species' own y axis turned with the particle, which for `UnitSquare` is
# towards site 3, so that a square here is turned as its numbered species is there.
function _hasse_structureshapes(p, rules)
    squares, arrows = Tuple{Vector{Point2f},RGBf}[], Tuple{Vector{Point2f},RGBf}[]
    for part in p.particles
        spcs = species(rules, part.speciesindex)
        palette = _ROLY_MAKIE.species_palette(part.speciesindex, nsites(spcs))
        pose = part.pose
        c = SVector{2,Float64}(pose.x...)
        corners = [pose * SVector{2,Float64}(q...) for q in spcs.corners]
        push!(squares, ([Point2f((c + (1 - HASSE_SQUARE_GAP) * (q - c))...) for q in corners], RGBf(palette[4])))

        n = pose.psi * SVector(0.0, 1.0)
        t = SVector(-n[2], n[1])
        r = spcs.rmin
        tip = c + HASSE_ARROW_TIP * r * n
        base = c + HASSE_ARROW_BASE * r * n
        push!(arrows, ([Point2f(x...) for x in (tip, base + HASSE_ARROW_HALFWIDTH * r * t,
                                                     base - HASSE_ARROW_HALFWIDTH * r * t)], RGBf(palette[1])))
    end
    return squares, arrows
end

# The bounding box of the corners of `shapes`, as its lower left corner and its size.
function _hasse_bounds(shapes)
    pts = reduce(vcat, first.(shapes))
    lo = Point2f(minimum(first, pts), minimum(last, pts))
    hi = Point2f(maximum(first, pts), maximum(last, pts))
    return lo, hi - lo
end

# The outline of a rectangle about `c` of size `(w, h)` whose corners are rounded with radius `ρ`.
function _hasse_roundedrect(c, w, h, ρ)
    ρ = min(ρ, w / 2, h / 2)
    pts = Point2f[]
    for (cx, cy, θ0) in ((w / 2 - ρ, h / 2 - ρ, 0.0), (-w / 2 + ρ, h / 2 - ρ, π / 2),
                         (-w / 2 + ρ, -h / 2 + ρ, π), (w / 2 - ρ, -h / 2 + ρ, 3π / 2))
        for θ in range(θ0, θ0 + π / 2; length=HASSE_ARC_SEGMENTS + 1)
            push!(pts, c + Point2f(cx + ρ * cos(θ), cy + ρ * sin(θ)))
        end
    end
    return pts
end

_hasse_circle(c, r) = [c + Point2f(r * cos(θ), r * sin(θ)) for θ in range(0, 2π; length=4HASSE_ARC_SEGMENTS + 1)[1:(end - 1)]]

# The nodes of each level of `levels` reordered in place so that nodes sit near the nodes they are joined
# to, by the barycenter heuristic: alternately down the levels, ordering each by the mean position of the
# nodes it covers in the level above, and up them, by the mean position of those covering it from below.
function _hasse_order!(levels, up, down; sweeps)
    pos = Dict{Int,Float64}()
    place!(level) = for (k, j) in enumerate(level)
        pos[j] = length(level) == 1 ? 0.5 : (k - 1) / (length(level) - 1)
    end
    foreach(place!, levels)
    barycenter(j, nbrs) = isempty(nbrs[j]) ? pos[j] : sum(pos[i] for i in nbrs[j]) / length(nbrs[j])
    for _ in 1:sweeps
        for l in 2:length(levels)
            sort!(levels[l]; by=j -> barycenter(j, up))
            place!(levels[l])
        end
        for l in (length(levels) - 1):-1:1
            sort!(levels[l]; by=j -> barycenter(j, down))
            place!(levels[l])
        end
    end
    return levels
end

# The nodes `starts` and every set within them: the nodes above them joined to them by lines going up,
# along `up`, and on up.
function _hasse_within(starts, up)
    within = Set{Int}()
    stack = collect(starts)
    while !isempty(stack)
        j = pop!(stack)
        j in within && continue
        push!(within, j)
        append!(stack, up[j])
    end
    return within
end

# The width and the height, in units of length, that `plot_polygonrules!` with `kwargs` draws `rules` in,
# with the margin `plot_polygonrules` leaves around it.
function _hasse_rulesextent(rules; kwargs...)
    ax = Axis(Figure())
    plot_polygonrules!(ax, rules; kwargs...)
    return Vec2f(widths(Makie.data_limits(ax.scene))[1:2]) .+ 2RULES_PLOT_MARGIN
end

# The position of `target` in `strs`: itself if an index, else the structure isomorphic to it, species
# included. Graphs are compared rather than the polyforms, which are only equal when built from the very
# same rules object.
_hasse_targetindex(target::Integer, strs) =
    checkbounds(Bool, strs, target) ? Int(target) :
    throw(ArgumentError("target $target is not among the $(length(strs)) structures"))
function _hasse_targetindex(target, strs)
    s = findfirst(p -> Roly.graphrep(p) == Roly.graphrep(target), strs)
    isnothing(s) && throw(ArgumentError("target is not among the structures of the rules"))
    return s
end

"""
    plot_hasse_diagram(rules::BindingRules; inset=true, maxsize=Inf, unitsize=16, rulesunitsize=48,
                       levelgap=2.5, nodegap=0.6, sweeps=8, fontsize=12, title=nothing, filename=nothing,
                       ruleskwargs=(;), target=nothing, compact=false)

Draw the Hasse diagram of the designable sets of `rules`, whose species must all be squares, as
`rules_hasse` gives them for the structures of at most `maxsize` particles.

Each node is a designable set: those of a single structure in the top level, every level down one rank
larger, and the set of all structures alone in the bottom one. The empty set is left out. A line joins each
set to those just below it that contain it. Each node shows the structures in it that are in none of the
sets above it it is joined to, the first set they appear in, on a light gray rounded rectangle. A node
without any is a light gray disk. To the left of each level is the number of sets in it.

Every particle is a square without outline, in the color `render` gives its site 4, the darkest of its
species, with an arrow in its middle in the color of site 1, the palest, pointing the way its species'
number reads up in `plot_polygonrules!` (towards site 3 of a `UnitSquare`), so that both the colors and
the turn of each particle match the rules inset. Squares are drawn a little apart so that a structure reads as its particles.

A `target`, a structure of the rules or its index in `structures`, or a vector of them, is marked where it
appears, in the smallest designable set containing it, on a paler gray outlined in black: the whole node if
it is the only structure there, else a rounded rectangle just around it. Each target is marked on its own,
where it first appears. The designable hull of the targets, the smallest designable set containing all of
them, and every set within it, the nodes above it joined to it by lines going up, are outlined too, and the
lines between them are black; the sets containing the hull are left as they are. For a single target, the
hull is the set it first appears in. For several, it is one set holding them all, so the outlined sets
include where each one first appears.

With `compact`, a node is drawn only if it lies in the designable hull of some single structure, a set
within the set that structure first appears in, or in the designable hull of the targets. The empty nodes
that are neither go, so all that remain are the first sets of all structures and the sets within them, with
the lines between them, every one a line of the full diagram. Levels left without nodes go too, and the
count to the left of each level reads the number of its sets drawn over the number of them all.

With `inset`, the rules are drawn as `plot_polygonrules!` does with `ruleskwargs` in the lower right corner,
and the lower levels are moved left to leave room for them. `unitsize` and `rulesunitsize` are the side of
a square, in pixels, in the diagram and in the inset.

`levelgap` and `nodegap` are the gaps between levels and between the nodes of a level, in units of the side
of a square. The nodes of each level are ordered to keep the lines short with `sweeps` passes of the
barycenter heuristic.

Returns the figure, sized to the drawing, after saving it to `filename` with CairoMakie if given. The REPL
shows it in a GLMakie window unless the call ends in `;`, elsewhere `display` it to get one.
"""
function plot_hasse_diagram(rules::BindingRules; inset=true, maxsize=Inf, unitsize=16, rulesunitsize=48,
                            levelgap=2.5, nodegap=0.6, sweeps=8, fontsize=12, title=nothing,
                            filename=nothing, ruleskwargs=(;), target=nothing, compact=false)
    dimension(rules) == 2 && all(s -> s isa PolygonParticleSpecies && nsites(s) == 4, species(rules)) ||
        throw(ArgumentError("plot_hasse_diagram draws rules of squares only"))

    strs, H, designable, ranks = rules_hasse(rules; maxsize)
    targets = isnothing(target) ? [] : target isa AbstractVector ? target : [target]
    tis = [_hasse_targetindex(t, strs) for t in targets]
    nodes = [j for j in Graphs.vertices(H) if ranks[j] > 0]
    up = Dict(j => [i for i in Graphs.inneighbors(H, j) if ranks[i] > 0] for j in nodes)
    down = Dict(j => collect(Graphs.outneighbors(H, j)) for j in nodes)
    new = Dict(j => setdiff(designable[j], reduce(union, (designable[i] for i in Graphs.inneighbors(H, j)); init=Int[]))
               for j in nodes)

    # The designable hull of the targets, the node of lowest rank holding them all, which is unique, being
    # the meet of the faces they first appear in, and the sets within it: those above it it is joined to by
    # lines going up, the faces of its face.
    hull = isempty(tis) ? nothing : argmin(j -> ranks[j], [j for j in nodes if issubset(tis, designable[j])])
    within = _hasse_within(isnothing(hull) ? Int[] : [hull], up)

    # The number of sets of each rank, before `compact` drops any. Compact keeps the sets within the first
    # set of every structure, the nodes with new structures, and within the targets' hull. Every set within
    # a kept one is kept, so the lines between kept nodes are the lines of the full diagram between them.
    totals = [count(j -> ranks[j] == r, nodes) for r in 1:maximum(ranks)]
    if compact
        keep = union(_hasse_within([j for j in nodes if !isempty(new[j])], up), within)
        filter!(in(keep), nodes)
        up = Dict(j => filter(in(keep), up[j]) for j in nodes)
        down = Dict(j => filter(in(keep), down[j]) for j in nodes)
    end

    # The levels, the singletons first in the order of their structures, without those left empty.
    levelranks = [r for r in 1:maximum(ranks) if any(j -> ranks[j] == r, nodes)]
    levels = [filter(j -> ranks[j] == r, nodes) for r in levelranks]
    sort!(levels[1]; by=j -> minimum(designable[j]))
    _hasse_order!(levels, up, down; sweeps)
    nlevels = length(levels)

    # Each node's structures, as squares and arrows about the origin, side by side, and its size.
    shapes = Dict(s => _hasse_structureshapes(strs[s], rules) for j in nodes for s in new[j])
    bounds = Dict(s => _hasse_bounds(first(shapes[s])) for s in keys(shapes))
    nodesize = Dict(map(nodes) do j
        isempty(new[j]) && return j => Vec2f(2HASSE_EMPTY_RADIUS, 2HASSE_EMPTY_RADIUS)
        w = sum(s -> bounds[s][2][1], new[j]) + HASSE_STRUCTURE_GAP * (length(new[j]) - 1)
        h = maximum(s -> bounds[s][2][2], new[j])
        return j => Vec2f(w + 2HASSE_NODE_PAD, h + 2HASSE_NODE_PAD)
    end)

    # The middle height of each level, each as high as its highest node, and each level's width.
    heights = [maximum(j -> nodesize[j][2], level) for level in levels]
    ys = zeros(nlevels)
    for k in 2:nlevels
        ys[k] = ys[k - 1] - heights[k - 1] / 2 - levelgap - heights[k] / 2
    end
    levelwidths = [sum(j -> nodesize[j][1], level) + nodegap * (length(level) - 1) for level in levels]
    ybottom = ys[end] - heights[end] / 2

    # The inset sits in the lower right corner. The levels beside it fit to its left, centered in the room
    # there, and the levels above them shift left by degrees, so that the diagram funnels into the corner.
    insetsize = inset ? _hasse_rulesextent(rules; ruleskwargs...) .* (rulesunitsize / unitsize) : Vec2f(0, 0)
    beside = inset ? [k for k in 1:nlevels if ys[k] - heights[k] / 2 < ybottom + insetsize[2] + HASSE_INSET_GAP] : Int[]
    room = inset ? insetsize[1] + HASSE_INSET_GAP : 0.0
    W = maximum(levelwidths)
    isempty(beside) || (W = max(W, maximum(levelwidths[beside]) + room, insetsize[1]))
    centers = fill(W / 2, nlevels)
    if !isempty(beside)
        kb = first(beside)
        cb = (W - room) / 2
        for k in 1:nlevels
            t = k >= kb ? 1.0 : kb == 1 ? 1.0 : (k - 1) / (kb - 1)
            centers[k] = clamp(W / 2 + t * (cb - W / 2), levelwidths[k] / 2, W - levelwidths[k] / 2)
        end
    end
    xy = Dict{Int,Point2f}()
    for (k, level) in enumerate(levels)
        x = centers[k] - levelwidths[k] / 2
        for j in level
            xy[j] = Point2f(x + nodesize[j][1] / 2, ys[k])
            x += nodesize[j][1] + nodegap
        end
    end

    # The figure, one pixel per `1/unitsize` of length, with room on the left for the counts.
    counts = [compact ? "$(length(level))/$(totals[r])" : string(length(level)) for (level, r) in zip(levels, levelranks)]
    labelx = -0.6
    left = labelx - max(3.5, 0.65maximum(length, counts)) * fontsize / unitsize
    top = ys[1] + heights[1] / 2 + 1.5fontsize / unitsize + 0.5
    bottom = ybottom - 0.5
    right = W + 0.5
    fig = Figure()
    ax = Axis(fig[1, 1]; aspect=DataAspect(), limits=(left, right, bottom, top), title=something(title, ""))
    hidedecorations!(ax)
    hidespines!(ax)
    colsize!(fig.layout, 1, Fixed(round(Int, unitsize * (right - left))))
    rowsize!(fig.layout, 1, Fixed(round(Int, unitsize * (top - bottom))))

    # Lines from the bottom of each node to the top of those below it, under the nodes.
    # Those between the sets within the targets' hull are black, and drawn over the others.
    segment(i, j) = Point2f(xy[i] - Point2f(0, nodesize[i][2] / 2)) => Point2f(xy[j] + Point2f(0, nodesize[j][2] / 2))
    segments = [segment(i, j) for i in nodes for j in down[i] if !(i in within && j in within)]
    marked = [segment(i, j) for i in nodes for j in down[i] if i in within && j in within]
    isempty(segments) || linesegments!(ax, segments; color=HASSE_EDGE_COLOR, linewidth=0.75)
    isempty(marked) || linesegments!(ax, marked; color=HASSE_TARGET_STROKE, linewidth=HASSE_TARGET_EDGEWIDTH)

    background(j) = Makie.Polygon(isempty(new[j]) ? _hasse_circle(xy[j], HASSE_EMPTY_RADIUS) :
                                                    _hasse_roundedrect(xy[j], nodesize[j]..., HASSE_NODE_CORNER))
    plain = [background(j) for j in nodes if !(j in within)]
    isempty(plain) || poly!(ax, plain; color=HASSE_NODE_COLOR, strokewidth=0)
    isempty(within) || poly!(ax, [background(j) for j in nodes if j in within]; color=HASSE_NODE_COLOR,
                             strokecolor=HASSE_TARGET_STROKE, strokewidth=HASSE_TARGET_STROKEWIDTH)

    # The structures of each node, side by side, centered in it. Each target is in the new structures of
    # exactly one node, the smallest face containing it, and is marked under its structure: the whole node
    # if it is alone there, else just around it.
    squares, arrows = Tuple{Vector{Point2f},RGBf}[], Tuple{Vector{Point2f},RGBf}[]
    for j in nodes
        isempty(new[j]) && continue
        x = xy[j][1] - nodesize[j][1] / 2 + HASSE_NODE_PAD
        for s in new[j]
            lo, sz = bounds[s]
            if s in tis
                mark = length(new[j]) == 1 ? _hasse_roundedrect(xy[j], nodesize[j]..., HASSE_NODE_CORNER) :
                       _hasse_roundedrect(Point2f(x + sz[1] / 2, xy[j][2]), (sz .+ 2HASSE_TARGET_PAD)...,
                                          HASSE_NODE_CORNER)
                poly!(ax, Makie.Polygon(mark); color=HASSE_TARGET_COLOR, strokecolor=HASSE_TARGET_STROKE,
                      strokewidth=HASSE_TARGET_STROKEWIDTH)
            end
            shift = Point2f(x, xy[j][2]) - lo + Point2f(0, -sz[2] / 2)
            for (pts, col) in shapes[s][1]
                push!(squares, (pts .+ Ref(shift), col))
            end
            for (pts, col) in shapes[s][2]
                push!(arrows, (pts .+ Ref(shift), col))
            end
            x += sz[1] + HASSE_STRUCTURE_GAP
        end
    end
    for shapes_ in (squares, arrows)
        isempty(shapes_) || poly!(ax, [Makie.Polygon(first(s)) for s in shapes_]; color=last.(shapes_), strokewidth=0)
    end

    text!(ax, [Point2f(labelx, y) for y in ys]; text=counts, align=(:right, :center), fontsize)
    text!(ax, Point2f(labelx, ys[1] + heights[1] / 2 + 0.5); text="faces", align=(:right, :bottom), fontsize,
          font=:bold)

    if inset
        box = Rect2f(W - insetsize[1], ybottom, insetsize...)
        bbox = lift(ax.scene.viewport, ax.finallimits) do viewport, lims
            scale = viewport.widths ./ lims.widths
            return Rect2f(viewport.origin .+ scale .* (box.origin .- lims.origin), scale .* box.widths)
        end
        rulesax = Axis(fig; bbox, aspect=DataAspect(), backgroundcolor=:transparent)
        hidedecorations!(rulesax)
        hidespines!(rulesax)
        plot_polygonrules!(rulesax, rules; ruleskwargs...)
        drawn = Makie.data_limits(rulesax.scene)
        lo, hi = minimum(drawn)[1:2] .- RULES_PLOT_MARGIN, maximum(drawn)[1:2] .+ RULES_PLOT_MARGIN
        limits!(rulesax, lo[1], hi[1], lo[2], hi[2])
    end

    resize_to_layout!(fig)
    isnothing(filename) || _hasse_save(filename, fig)
    return fig
end

# Cairo draws no image wider or higher than this many pixels, and saves a blank one instead.
const CAIRO_MAX_PIXELS = 32767

# Save `fig` with CairoMakie, at its usual 2 pixels per unit unless that would make a bitmap too large for
# Cairo, when at as many as fit, with a warning. Vector formats are saved as they are.
function _hasse_save(filename, fig)
    px_per_unit = 2.0
    if lowercase(splitext(filename)[2]) in (".png", ".jpg", ".jpeg")
        fit = (CAIRO_MAX_PIXELS - 1) / maximum(size(fig.scene))
        if fit < px_per_unit
            px_per_unit = fit
            @warn "The diagram is too large for a bitmap at 2 pixels per unit, saving it at $(round(fit; digits=2)); " *
                  "save it as .pdf or .svg to keep it sharp."
        end
    end
    Makie.save(filename, fig; backend=CairoMakie, px_per_unit)
end
