function v = eigenvector_back_substitution(U, tolerance)
    if nargin < 2 || isempty(tolerance)
        tolerance = 1e-12;
    end
    [numberOfRows, numberOfColumns] = size(U);
    if numberOfRows ~= numberOfColumns
        error('eigenvector_back_substitution:NonSquareMatrix', 'U must be square.');
    end

    v = zeros(numberOfRows, 1);
    v(end) = 1;
    for row = numberOfRows-1:-1:1
        rightSide = -U(row, row+1:numberOfRows) * v(row+1:numberOfRows);
        if abs(U(row, row)) > tolerance
            v(row) = rightSide / U(row, row);
        elseif abs(rightSide) <= tolerance && v(row) == 0
            v(row) = 1;
        end
    end

    vectorNorm = norm(v);
    if vectorNorm == 0
        error('eigenvector_back_substitution:ZeroVector', 'Could not construct a nonzero null vector.');
    end
    v = v / vectorNorm;
end
