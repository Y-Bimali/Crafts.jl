### Drawing of target sets as a table by species count: one band per species count of the sets' searches,
### the count on the left and the sets on the right, each set drawn as its structures side by side in a
### box, each structure a block of unit squares colored by the species count of its own search.
###
### Needs CairoMakie in the active environment, which the scripts environment has.

using CairoMakie

"""
    system_nspecies(r)

The species count of each system of a search output in the compact form of run/polyomino_searches.jl,
`compact_output`'s: the seed's `nseed`, and every other system's one less than its parents', which are
one level up; or, in the form saved before 2026-11-20, the largest seed vertex of each system, rows 1, 3,
... of its `placements` column, the species being numbered 1 to the system's species count.
"""
function system_nspecies(r)
    hasproperty(r, :placements) && return [Int(maximum(@view r.placements[1:2:end, j])) for j in axes(r.placements, 2)]
    nspecies = zeros(Int, length(r.expanded))
    nspecies[1] = r.nseed
    # Every system comes after its parents.
    for (parent, child) in sort!(collect(eachcol(r.edges)); by=last)
        nspecies[child] = nspecies[parent] - 1
    end
    return nspecies
end

"""
    lowest_species(r)

The species count of the lowest level of a search, the fewest species of any rule set it found: `r`
itself if it is already a count, or, for a search output in the compact form of run/polyomino_searches.jl,
the least of `system_nspecies`.
"""
lowest_species(r::Integer) = Int(r)
lowest_species(r) = minimum(system_nspecies(r))

# The cells of a 0/1 matrix, a 1 for each cell and row 1 at the top, as (row, column) pairs.
_matrixcells(m) = [(r, c) for r in axes(m, 1), c in axes(m, 2) if m[r, c] != 0]

"""
    plot_species_table(sets, singles; shape=identity, species=lowest_species, kwargs...)

Draw the target sets of `sets` as a table by species count, and return the figure, after saving it to
`filename` if given.

`sets` maps each target set, a tuple or vector of the keys of its structures, to its search's result, and
`singles` maps the key of each structure to the result of the search of that structure alone, every
structure of `sets` among them; others are ignored. `species` reads a result's species count, `n_t` for a
set, `n_{t_i}` for a structure alone, see `lowest_species`, which also takes counts as they are. `shape`
gives a structure's cells from its key, as a 0/1 matrix, a 1 for each cell and row 1 at the top, so that
the structures are planar and made of unit squares; by default the keys are the matrices themselves.

The table has a band per `n_t`, smallest at the top, its count on the left. The sets of a band fill lines
of at most `linewidth` cells, left to right, each line but the band's last spread to the full width when
`justify`. They are ordered by the `n_{t_i}` of their structures, largest first, compared in turn: the
set whose largest `n_{t_i}` is smallest comes first, ties going to the next largest and so on, then to the
keys. So of sets with `n_{t_i}` {1, 3, 5}, {5, 4, 2} and {2, 2, 4}, the last comes first and the second
last. Each set is a box of its structures, ordered the same way, largest `n_{t_i}` first, ties going to
the structure of more cells, then to their order in the set. Each structure is colored by its `n_{t_i}` on
a discrete `colormap`, a color per count from `colorlimits[1]` to `colorlimits[2]`, by default the least
and largest `n_{t_i}` drawn, spread over the part `colorrange` of the colormap and shown in the bar under
the title. So figures given the same `colorlimits` give a count the same color.

Keywords, the sizes in cells, a cell `cellpx` pixels across:
- `partgap`, `setgap`: the space between two structures of a set and between two sets,
- `pad`: the box's margin around its structures, `linegap`, `bandgap`: the space between two lines of a
  band and between two bands, `labelwidth`: the width of the label column,
- `title`, `subtitle`, `setname`: the heading and what to call the sets in the band labels, "sets",
- `filename`, `px_per_unit`: where to save the figure, if anywhere, and at what resolution.
"""
function plot_species_table(sets, singles; shape=identity, species=lowest_species, colormap=:batlow,
                            colorlimits=nothing, colorrange=(0.0, 0.84), linewidth=150, cellpx=6, partgap=1, setgap=2, pad=0.6,
                            linegap=1.2, bandgap=3.0, labelwidth=11, justify=true, title="", subtitle="",
                            setname="sets", filename=nothing, px_per_unit=2)
    ink, muted, rule, boxfill, boxline = "#0b0b0b", "#52514e", "#d9d7d1", "#f7f6f4", "#b9b6ae"
    nt = Dict(k => species(r) for (k, r) in sets)
    members = unique(s for k in keys(sets) for s in k)
    missing_ = [s for s in members if !haskey(singles, s)]
    isempty(missing_) || throw(ArgumentError("no search alone for structures $(missing_)"))
    ns = Dict(s => species(singles[s]) for s in members)
    mats = Dict(s => shape(s) for s in members)

    # The discrete colormap, a color per count from the least n_{t_i} to the largest.
    lo, hi = isnothing(colorlimits) ? extrema(values(ns)) : colorlimits
    lo <= minimum(values(ns)) && maximum(values(ns)) <= hi ||
        throw(ArgumentError("colorlimits $((lo, hi)) leave out counts $(extrema(values(ns)))"))
    grad = cgrad(colormap)
    at(v) = hi == lo ? sum(colorrange) / 2 : colorrange[1] + (v - lo) / (hi - lo) * (colorrange[2] - colorrange[1])
    colors = [grad[at(v)] for v in lo:hi]
    colorof(s) = colors[ns[s] - lo + 1]

    # The structures of a set as drawn: most species first, then most cells, then as in the set.
    _drawnorder(k) = sort(collect(k); by=s -> (-ns[s], -count(!=(0), mats[s])), alg=Base.Sort.DEFAULT_STABLE)

    # The sets of each band in order, their widths and the common height of a line.
    order(k) = (sort([ns[s] for s in k]; rev=true), k)
    width(k) = sum(size(mats[s], 2) for s in k) + partgap * (length(k) - 1) + 2pad
    height = maximum(size(mats[s], 1) for s in members) + 2pad
    bands = sort!(unique(values(nt)))

    cells, cellcolors, boxes, labels, rules = Rect2f[], eltype(colors)[], Rect2f[], [], Float64[]
    y = 0.0  # the top of the next line, going down
    labelheight = 56 / cellpx  # of a band's label, the count and two lines under it, so that it fits
    for (b, n) in enumerate(bands)
        ks = sort!([k for k in keys(nt) if nt[k] == n]; by=order)
        # Lines of sets, filled left to right.
        lines_ = [Any[]]
        used = 0.0
        for k in ks
            w = width(k)
            if !isempty(lines_[end]) && used + setgap + w > linewidth
                push!(lines_, Any[])
                used = 0.0
            end
            used += (isempty(lines_[end]) ? 0 : setgap) + w
            push!(lines_[end], k)
        end
        b > 1 && (push!(rules, y - bandgap / 2); y -= bandgap)
        push!(labels, (n, length(ks), y))
        bandtop = y
        for (li, line) in enumerate(lines_)
            total = sum(width, line) + setgap * (length(line) - 1)
            gap = justify && li < length(lines_) && length(line) > 1 ?
                  setgap + (linewidth - total) / (length(line) - 1) : setgap
            x = 0.0
            for k in line
                w = width(k)
                push!(boxes, Rect2f(x, y - height, w, height))
                cx = x + pad
                for s in _drawnorder(k)
                    m = mats[s]
                    top = y - (height - size(m, 1)) / 2  # centered in the box
                    for (r, c) in _matrixcells(m)
                        push!(cells, Rect2f(cx + c - 1, top - r, 1, 1))
                        push!(cellcolors, colorof(s))
                    end
                    cx += size(m, 2) + partgap
                end
                x += w + gap
            end
            y -= height + (li < length(lines_) ? linegap : 0)
        end
        y = min(y, bandtop - labelheight)
    end
    ybottom = y

    fig = Figure(backgroundcolor=:white, figure_padding=(12, 12, 12, 12))
    row = 1
    if !isempty(title)
        Label(fig[row, 1], title; fontsize=20, font=:bold, color=ink, halign=:left, tellwidth=false)
        row += 1
    end
    if !isempty(subtitle)
        Label(fig[row, 1], subtitle; fontsize=13, color=muted, halign=:left, justification=:left,
              tellwidth=false)
        row += 1
    end
    bar = fig[row, 1] = GridLayout(; halign=:left, tellwidth=false)
    Colorbar(bar[1, 1]; colormap=cgrad(colors; categorical=true), limits=(lo - 0.5, hi + 0.5), ticks=lo:hi,
             vertical=false, flipaxis=false, width=Fixed(44 * (hi - lo + 1)), height=Fixed(12),
             ticklabelcolor=muted, ticklabelsize=12)
    Label(bar[1, 2], "species of each structure searched alone"; fontsize=13, color=muted, valign=:top)
    row += 1

    xlo, xhi = -labelwidth, linewidth + 0.5
    ytop = 0.5
    ax = Axis(fig[row, 1]; width=Fixed((xhi - xlo) * cellpx), height=Fixed((ytop - ybottom + 0.5) * cellpx),
              limits=(xlo, xhi, ybottom - 0.5, ytop), backgroundcolor=:white)
    hidedecorations!(ax)
    hidespines!(ax)
    for r in rules
        lines!(ax, [xlo, xhi], [r, r]; color=rule, linewidth=1)
    end
    poly!(ax, boxes; color=boxfill, strokecolor=boxline, strokewidth=0.75)
    poly!(ax, cells; color=cellcolors, strokecolor=:white, strokewidth=0.6)
    for (n, count, ytop_) in labels
        text!(ax, -2, ytop_; text="$n", fontsize=22, font=:bold, color=ink, align=(:right, :top))
        text!(ax, -2, ytop_ - 4.2; text="species\n$count $setname", fontsize=11, color=muted,
              align=(:right, :top), justification=:right)
    end
    rowgap!(fig.layout, 6)
    resize_to_layout!(fig)
    isnothing(filename) || (save(filename, fig; px_per_unit); println("saved ", filename))
    return fig
end
