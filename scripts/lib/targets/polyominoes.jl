### All the one-sided polyominoes of a size, and which is the mirror image of which.

"""
    one_sided_polyominoes(n::Integer)

Return the matrices of all the one-sided polyominoes of `n` cells, those distinct up to turning but not
up to mirroring, so that a chiral polyomino and its mirror image are both there. They are as the matrices
of `SQMATS` are, a 1 for each cell, row 1 at the top, and always the same for a given `n`:
- each polyomino in the turn with the fewest rows, and of those the one whose cells, read row by row, come
  earliest, so that the T tetromino is `[1 1 1; 0 1 0]`,
- the polyominoes in that same order, the flattest first.
There are 1, 1, 2, 7, 18, 60, 196 and 704 of them for `n` from 1 to 8. See `chiral_partners` for which is
the mirror image of which.

Grown a cell at a time from the monomino: every polyomino of `n` cells has a cell whose removal leaves one
of `n - 1` cells, so adding a cell next to each of those, in the turn that stands for it, in every way,
reaches all of them. Each number of cells takes about as long as there are polyominoes of one side times
`n`, which is fast to around `n` = 12.
"""
function one_sided_polyominoes(n::Integer)
    n >= 1 || throw(ArgumentError("a polyomino has at least one cell, got n = $n"))
    level = Set([_onesided([(0, 0)])])
    for _ in 2:n
        grown = Set{Matrix{Int}}()
        for m in level
            cells = _cells(m)
            occupied = Set(cells)
            for (r, c) in cells, (dr, dc) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                cell = (r + dr, c + dc)
                cell in occupied || push!(grown, _onesided([cells; cell]))
            end
        end
        level = grown
    end
    return sort!(collect(level); by=_matrixkey)
end

"""
    chiral_partners(polys::AbstractVector{<:AbstractMatrix})

Return, for each matrix of `polys`, as `one_sided_polyominoes` gives them, the position in `polys` of its
mirror image: its own position for a polyomino that is its own mirror image, achiral, and that of the
other of the pair for a chiral one. So `partners[partners[i]] == i`, and `i == partners[i]` exactly when
polyomino `i` is achiral.

Each polyomino is mirrored and turned to the matrix that stands for it, as `one_sided_polyominoes` turns
them, and looked up. Throws if a mirror image is missing, as when `polys` is not all the polyominoes of
one side of their size.
"""
function chiral_partners(polys::AbstractVector{<:AbstractMatrix})
    index = Dict(Matrix{Int}(m) => i for (i, m) in enumerate(polys))
    return map(polys) do m
        image = _onesided(_mirror(_cells(m)))
        get(index, image) do
            throw(ArgumentError("the mirror image of $m is not among the polyominoes"))
        end
    end
end
