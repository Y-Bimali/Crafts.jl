### Sets of cells of the square lattice, as (row, column) pairs: normalizing, turning, mirroring, and
### converting to and from matrices.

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
