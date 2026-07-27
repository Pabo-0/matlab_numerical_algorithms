function isDominant = diagonal_dominance_check(A, strict)
    if nargin < 2 || isempty(strict)
        strict = true;
    end

    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('diagonal_dominance_check:NonSquareMatrix', 'A must be square.');
    end

    diagonalMagnitude = abs(diag(A));
    offDiagonalRowSums = sum(abs(A), 2) - diagonalMagnitude;
    if strict
        isDominant = all(diagonalMagnitude > offDiagonalRowSums);
    else
        isDominant = all(diagonalMagnitude >= offDiagonalRowSums);
    end
end
