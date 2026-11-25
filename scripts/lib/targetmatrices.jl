# a nested-Dict "filesystem" of instantiating matrices

module TargetInstantiators

export SQMATS, TRMATS # dicts for square and triangle formations
export one_sided_polyominoes, chiral_partners

# ---------- Squares
const DIGITS = Dict(
    "0" => [1 1 1; 1 0 1; 1 0 1; 1 0 1; 1 1 1], #12
    "1" => [0 1 0; 1 1 0; 0 1 0; 0 1 0; 1 1 1], #8
    "2" => [1 1 1; 0 0 1; 1 1 1; 1 0 0; 1 1 1], #11, same as 5
    "3" => [1 1 1; 0 0 1; 1 1 1; 0 0 1; 1 1 1], #11
    "4" => [1 0 1; 1 0 1; 1 1 1; 0 0 1; 0 0 1], #9
    "5" => [1 1 1; 1 0 0; 1 1 1; 0 0 1; 1 1 1], #11, same as 2
    "6" => [1 1 1; 1 0 0; 1 1 1; 1 0 1; 1 1 1], #12, same as 9
    "7" => [1 1 1; 0 0 1; 0 0 1; 0 0 1; 0 0 1], #7
    "8" => [1 1 1; 1 0 1; 1 1 1; 1 0 1; 1 1 1], #13
    "9" => [1 1 1; 1 0 1; 1 1 1; 0 0 1; 1 1 1], #12, same as 6
)

const TETROMINOES = Dict(
    "I" => [1 1 1 1],
    "O" => [1 1; 1 1],
    "T" => [1 1 1; 0 1 0],
    "J" => [1 1 1; 0 0 1],
    "L" => [0 0 1; 1 1 1],
    "S" => [0 1 1; 1 1 0],
    "Z" => [1 1 0; 0 1 1]
)

const PENTOMINOES = Dict( # Conway naming; "P1" is oriented like the letter P, "P2" is its mirror image
    "O" => [1 1 1 1 1],
    "P1" => [1 1; 1 1; 1 0], "P2" => [1 1; 1 1; 0 1],
    "Q1" => [1 0; 1 0; 1 0; 1 1], "Q2" => [0 1; 0 1; 0 1; 1 1], # Q1 is Golomb's L
    "R1" => [0 1 1; 1 1 0; 0 1 0], "R2" => [1 1 0; 0 1 1; 0 1 0], # R1 is the Game of Life R-pentomino
    "S1" => [0 0 1 1; 1 1 1 0], "S2" => [1 1 0 0; 0 1 1 1],
    "T" => [1 1 1; 0 1 0; 0 1 0],
    "U" => [1 0 1; 1 1 1],
    "V" => [1 0 0; 1 0 0; 1 1 1],
    "W" => [1 0 0; 1 1 0; 0 1 1],
    "X" => [0 1 0; 1 1 1; 0 1 0],
    "Y1" => [0 1; 1 1; 0 1; 0 1], "Y2" => [1 0; 1 1; 1 0; 1 0], # Y1 has its arm on the left
    "Z1" => [1 1 0; 0 1 0; 0 1 1], "Z2" => [0 1 1; 0 1 0; 1 1 0]
)

const SQMATS = Dict(
    "digits" => DIGITS,
    "tetrominoes" => TETROMINOES,
    "pentominoes" => PENTOMINOES
)

# ---------- Triangles
const TRMATS = Dict(
    "hexagon" => [1 1 1; 1 1 1]
)

# ---------- Generated polyominoes

# A polyomino as the set of its cells, (row, column), row 1 at the top as in the matrices, moved to start
# at row and column 0 and sorted, so that equal shapes in the same orientation are equal vectors.
_normalize(cells) = (r0 = minimum(first, cells); c0 = minimum(last, cells); sort!([(r - r0, c - c0) for (r, c) in cells]))

# A quarter turn and a mirror image, about the vertical axis, of a set of cells.
_turn(cells) = _normalize([(c, -r) for (r, c) in cells])
_mirror(cells) = _normalize([(r, -c) for (r, c) in cells])

# The cells of a matrix, and the matrix of cells.
_cells(m) = _normalize([(i[1] - 1, i[2] - 1) for i in findall(isone, m)])

function _matrix(cells)
    m = zeros(Int, maximum(first, cells) + 1, maximum(last, cells) + 1)
    foreach(((r, c),) -> m[r + 1, c + 1] = 1, cells)
    return m
end

# The order in which matrices are compared: fewer rows first, then, read row by row, the one with its
# cells earlier, as `[1 1 1; 0 1 0]` before `[0 1 0; 1 1 1]`.
_matrixkey(m) = (size(m, 1), -vec(permutedims(m)))

# The matrix that stands for a polyomino of one side: of its four turns, the first in `_matrixkey`'s order,
# so lying flat, with its cells as early as they can be.
function _onesided(cells)
    first_ = _normalize(cells)
    turns = accumulate((t, _) -> _turn(t), 1:3; init=first_)
    return argmin(_matrixkey, _matrix.([first_, turns...]))
end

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

end
