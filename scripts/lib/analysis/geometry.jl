### Geometry of a polyomino: its bonds, how its cells are bonded, its loops, its symmetry. A polyomino is a
### matrix as `SQMATS` has them, a 1 for each cell, and two cells sharing an edge are bonded. Needs
### ../targets.jl loaded, for `_cells`.
###
### Everything is worked out from the list of cells and the neighbors of each, in O(n log n) for n cells,
### except `diameter`, a breadth-first search from each cell, and `bridges`, a search for each bond, both
### in O(n²).

"""
    polyomino_geometry(m::AbstractMatrix{<:Integer})

Return a `NamedTuple` describing polyomino `m`:
- `n` cells and `bonds`, and `perimeter`, the cell edges with no bond, `4n - 2bonds`,
- `degrees`, how many cells have 1, 2, 3 and 4 bonds, and `corners`, how many of those with 2 have them
  on adjacent sides rather than opposite ones,
- `bulkiness`, `bonds / (n - 1)`, 1 for a tree, and 1 for the monomino,
- `loops`, the independent cycles of bonds, `bonds - n + 1`, split into `squares`, 2×2 blocks, and
  `holes`, the rest, one for each hole, empty cells touching at a corner making one hole,
- `diameter`, the most bonds between two cells along the shortest way through the polyomino,
- `bridges`, the bonds whose removal would split the polyomino, those on no loop, all of them in a tree,
- `symmetry`, the name of the group of turns and mirror images taking `m` to itself (see
  `symmetry_group`), and whether `m` is `chiral`, not its own mirror image,
- `cellorbits` and `bondorbits`, the cells and bonds that are distinct up to those symmetries.
A vector of these is a table, as for a `DataFrame`. Throws an `ArgumentError` if the cells of `m` are
not connected.
"""
function polyomino_geometry(m::AbstractMatrix{<:Integer})
    cells = _cells(m)
    nbrs = _neighbors(cells)
    n, deg = length(cells), length.(nbrs)
    bonds = sum(deg) ÷ 2
    loops, squares = bonds - n + 1, nsquares(cells)
    G = symmetries(cells)
    cellorbits, bondorbits = orbits(cells, nbrs, G)
    return (; n, bonds, perimeter=4n - 2bonds, degrees=[count(==(k), deg) for k in 1:4],
              corners=ncorners(cells, nbrs), bulkiness=n == 1 ? 1.0 : bonds / (n - 1), loops, squares,
              holes=loops - squares, diameter=diameter(nbrs), bridges=nbridges(nbrs), symmetry=symmetry_group(G),
              chiral=all(g -> _det(g) == 1, G), cellorbits, bondorbits)
end

# For each cell, the positions in `cells` of the cells it is bonded to.
function _neighbors(cells)
    index = Dict(c => i for (i, c) in enumerate(cells))
    steps = ((1, 0), (-1, 0), (0, 1), (0, -1))
    return [[index[(r + dr, c + dc)] for (dr, dc) in steps if haskey(index, (r + dr, c + dc))] for (r, c) in cells]
end

# The bonds, as pairs of positions in `cells`, each once.
_bondpairs(nbrs) = [(i, j) for (i, js) in enumerate(nbrs) for j in js if i < j]

# The cells with two bonds on adjacent sides: their two neighbors share neither a row nor a column.
ncorners(cells, nbrs) = count(js -> length(js) == 2 && all(cells[js[1]] .!= cells[js[2]]), nbrs)

# The 2×2 blocks of cells, each counted at its top left cell.
nsquares(cells) = (s = Set(cells); count(((r, c),) -> (r + 1, c) in s && (r, c + 1) in s && (r + 1, c + 1) in s, cells))

"""
    diameter(nbrs)

The greatest distance, in bonds, between two cells, given the neighbors of each, from a breadth-first
search from each cell. Throws an `ArgumentError` if some cell cannot be reached.
"""
function diameter(nbrs)
    n = length(nbrs)
    return maximum(1:n) do start
        dist = fill(-1, n)
        dist[start] = 0
        queue, head = [start], 1
        while head <= length(queue)
            i = queue[head]
            head += 1
            for j in nbrs[i]
                dist[j] < 0 || continue
                dist[j] = dist[i] + 1
                push!(queue, j)
            end
        end
        length(queue) == n || throw(ArgumentError("the cells are not connected"))
        dist[queue[end]]
    end
end

# The bonds whose two cells no longer reach each other once the bond is gone.
nbridges(nbrs) = count(((i, j),) -> !_reaches_without(nbrs, i, j), _bondpairs(nbrs))

# Whether cell `j` can be reached from cell `i` without the bond between them, by a depth-first search.
function _reaches_without(nbrs, i, j)
    seen, stack = falses(length(nbrs)), [i]
    seen[i] = true
    while !isempty(stack)
        k = pop!(stack)
        for l in nbrs[k]
            k == i && l == j && continue
            l == j && return true
            seen[l] || (seen[l] = true; push!(stack, l))
        end
    end
    return false
end

# ---------- Symmetry

# The eight turns and mirror images of the square, as (r, c) ↦ (a r + b c, d r + e c): the identity and
# the turns, then the mirror images about the two axes and the two diagonals.
const _D4 = ((1, 0, 0, 1), (0, 1, -1, 0), (-1, 0, 0, -1), (0, -1, 1, 0),
             (1, 0, 0, -1), (-1, 0, 0, 1), (0, 1, 1, 0), (0, -1, -1, 0))
_det((a, b, d, e)) = a * e - b * d

# The cells moved by `g`, in their own order, then moved back to start at row and column 0.
function _image(g, cells)
    t = [(g[1] * r + g[2] * c, g[3] * r + g[4] * c) for (r, c) in cells]
    r0, c0 = minimum(first, t), minimum(last, t)
    return [(r - r0, c - c0) for (r, c) in t]
end

"""
    symmetries(cells)

The elements of `_D4` taking the normalized `cells` of a polyomino, as `_cells` gives them, to
themselves, the identity first.
"""
symmetries(cells) = [g for g in _D4 if sort!(_image(g, cells)) == cells]

"""
    symmetry_group(G)

The name of the group of symmetries `G`, a subgroup of the symmetries of the square: `:C1`, none; `:C2`
and `:C4`, the half or quarter turns only; `:D1` and `:D1d`, a mirror image about an axis or a diagonal;
`:D2` and `:D2d`, those about both axes or both diagonals, with the half turn; `:D4`, all eight.
"""
function symmetry_group(G)
    turns = count(g -> _det(g) == 1, G)
    length(G) == turns && return (:C1, :C2, :C4)[turns ÷ 2 + 1]
    turns == 4 && return :D4
    diagonal = any(g -> _det(g) == -1 && g[1] == 0, G)
    return Symbol(turns == 1 ? "D1" : "D2", diagonal ? "d" : "")
end

"""
    orbits(cells, nbrs, G)

How many cells and how many bonds are distinct up to the symmetries `G`, two being the same when one of
`G` takes the one to the other. Each cell, or bond, stands for its orbit by the least of its images.
"""
function orbits(cells, nbrs, G)
    images = [_image(g, cells) for g in G]
    cellorbits = length(unique(minimum(im[i] for im in images) for i in eachindex(cells)))
    bondorbits = length(unique(minimum(minmax(im[i], im[j]) for im in images) for (i, j) in _bondpairs(nbrs)))
    return cellorbits, bondorbits
end

# ---------- A simple design for trees

# The four directions from a cell, counterclockwise as drawn, row 1 at the top: right, up, left, down.
const _DIRS = ((0, 1), (-1, 0), (0, -1), (1, 0))

"""
    simple_tree_species(m::AbstractMatrix{<:Integer})

Return a matrix the size of tree polyomino `m`, holding for each cell its species in a simple design, and 0
off the polyomino. Working inwards from the caps, a cell is reached once all but one of its neighbors are,
the one left being its way out; two cells are the same species when what hangs off them, seen from their
way out, is the same, turned but not mirrored. So the caps are one species, the cells after them one per
kind of pipe or corner, and so on. In each wave, every cell that can be reached is, those with the fewest
bonds only: caps, then cells of two bonds, of three when none of two can be, of four when neither can. The
last cell reached, reached from every side, is a species of its own, unless the last wave reaches two
cells, each the other's way out.

Throws an `ArgumentError` if `m` is not a tree.
"""
function simple_tree_species(m::AbstractMatrix{<:Integer})
    cells = [Tuple(i) for i in findall(isone, m)]
    nbrs = _neighbors(cells)
    sum(length, nbrs) == 2 * (length(cells) - 1) || throw(ArgumentError("the polyomino is not a tree"))
    index = Dict(c => i for (i, c) in enumerate(cells))
    kind = zeros(Int, length(cells))   # each cell's species, 0 until it is reached
    types = Dict{Any,Int}()            # each species, by what hangs off it, numbered as found
    while any(iszero, kind)
        ready = [i for i in eachindex(cells) if kind[i] == 0 && count(j -> kind[j] == 0, nbrs[i]) <= 1]
        isempty(ready) && throw(ArgumentError("the polyomino is not a tree"))
        d = minimum(i -> length(nbrs[i]), ready)
        wave = filter(i -> length(nbrs[i]) == d, ready)
        keys = [_hangingkey(cells[i], index, kind) for i in wave]   # all before any is set: one wave
        kind[wave] .= [get!(types, k, length(types) + 1) for k in keys]
    end
    species = zeros(Int, size(m))
    foreach((c, k) -> species[c...] = k, cells, kind)
    return species
end

"""
    simple_tree_nspcs(m::AbstractMatrix{<:Integer})

The number of species of the design of `simple_tree_species` for tree polyomino `m`.
"""
simple_tree_nspcs(m::AbstractMatrix{<:Integer}) = maximum(simple_tree_species(m))

# What hangs off a cell, in its own frame: the species on its other three sides, 0 for none, counterclockwise
# from its way out, the one neighbor not yet reached. The last cell, with no way out, is keyed by the least
# of its four turns.
function _hangingkey((r, c), index, kind)
    around = [get(index, (r + dr, c + dc), 0) for (dr, dc) in _DIRS]
    t = [j == 0 ? 0 : kind[j] for j in around]
    out = findfirst(j -> j != 0 && kind[j] == 0, around)
    isnothing(out) && return (:last, minimum(circshift(t, -k) for k in 0:3))
    return Tuple(t[mod1(out + k, 4)] for k in 1:3)
end
