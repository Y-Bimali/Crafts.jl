### Drawing of several sets of points as a grid of scatter plots, one per set, sharing their axes, each
### distinct point drawn once and colored by its multiplicity, the number of times it occurs in its set,
### on one color scale for the whole grid.
###
### Needs CairoMakie in the active environment, which the scripts environment has.

using CairoMakie

# Ticks as given, a vector of numbers labeled as they print, or anything else Makie takes.
_ticks(t::AbstractVector{<:Real}) = (t, string.(t))
_ticks(t) = t

"""
    plot_multiplicity_grid(panels; ncols=4, kwargs...)

Draw each panel of `panels`, a vector of `title => points`, its points a vector of `(x, y)`, as a scatter
plot in a grid of `ncols` columns, filled row by row, and return the figure, after saving it to `filename`
if given. Each distinct point of a panel is drawn once, colored by how many times it occurs there, on a
`colormap` shared by all panels, under `colorscale`, its most frequent points on top. The colorbar runs
across the top, right of the title.

All panels share both axes, so the axis labels and tick labels are on the left column and on the bottom
panel of each column alone, which is the second to last row for the columns the last row leaves empty.

Keywords:
- `xlabel`, `ylabel`, `xscale`, `yscale`, `xticks`, `yticks`: of the shared axes; ticks a vector of
  numbers are labeled as they print, the default leaving them to Makie,
- `xpad`: the margin beyond the points along x, in its data units, 0.6 by default for integer x, so that
  each value has room; `nothing` leaves the limits to Makie,
- `title`, `subtitle`, `colorlabel`: the heading, and what to call a point's multiplicity,
- `ntitle`: whether each panel's title gives its number of points, as "title (n=…)",
- `markersize`, `panelsize`, `fontsize`, `filename`, `px_per_unit`.
"""
function plot_multiplicity_grid(panels; ncols=4, xlabel="", ylabel="", xscale=identity, yscale=identity,
                                xticks=Makie.automatic, yticks=Makie.automatic, xpad=0.6, colormap=:batlow,
                                colorscale=log10, title="", subtitle="", colorlabel="points here",
                                ntitle=true, markersize=11, panelsize=(340, 250), fontsize=13,
                                filename=nothing, px_per_unit=1.5)
    muted = "#52514e"
    counts = map(panels) do (_, pts)
        d = Dict{eltype(pts),Int}()
        foreach(p -> d[p] = get(d, p, 0) + 1, pts)
        d
    end
    mmax = max(2, maximum(maximum(values(d); init=1) for d in counts))
    crange = (1, mmax)

    fig = Figure(; fontsize, backgroundcolor=:white)
    head = fig[1, 1:ncols] = GridLayout()
    Label(head[1, 1], title; fontsize=fontsize + 4, font=:bold, halign=:left, tellwidth=false)
    isempty(subtitle) || Label(head[2, 1], subtitle; color=muted, halign=:left, justification=:left,
                               tellwidth=false)
    bar = head[1:(isempty(subtitle) ? 1 : 2), 2] = GridLayout(; valign=:center)
    Label(bar[1, 1], colorlabel; color=muted, halign=:right)
    cticks = [t for t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if t <= mmax]
    Colorbar(bar[1, 2]; colormap, scale=colorscale, limits=crange, vertical=false, width=Fixed(220),
             height=Fixed(10), ticks=_ticks(cticks), ticklabelcolor=muted)

    n = length(panels)
    axes = map(enumerate(zip(panels, counts))) do (i, ((name, pts), d))
        r, c = fldmod1(i, ncols)
        ks = sort!(collect(keys(d)); by=k -> d[k])
        ax = Axis(fig[r + 1, c]; width=panelsize[1], height=panelsize[2], xscale, yscale,
                  xticks=_ticks(xticks), yticks=_ticks(yticks), xlabel, ylabel,
                  title=ntitle ? "$name  (n=$(length(pts)))" : string(name))
        isempty(ks) || scatter!(ax, first.(ks), last.(ks); color=[d[k] for k in ks], colormap, colorscale,
                                colorrange=crange, markersize, strokecolor=:white, strokewidth=0.6)
        # Labels only on the left column and on the lowest panel of each column.
        i + ncols <= n && hidexdecorations!(ax; grid=false, ticks=false, minorgrid=false, minorticks=false)
        c > 1 && hideydecorations!(ax; grid=false, ticks=false, minorgrid=false, minorticks=false)
        ax
    end
    linkaxes!(axes...)
    xs = [p[1] for (_, pts) in panels for p in pts]
    if !isnothing(xpad) && !isempty(xs) && all(isinteger, xs)
        xlims!(axes[1], minimum(xs) - xpad, maximum(xs) + xpad)
    end
    resize_to_layout!(fig)
    isnothing(filename) || (save(filename, fig; px_per_unit); println("saved ", filename))
    return fig
end
