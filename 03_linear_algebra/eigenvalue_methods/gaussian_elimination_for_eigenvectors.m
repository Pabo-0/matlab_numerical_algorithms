function U = gaussian_elimination_for_eigenvectors(A, tolerance)
    if nargin < 2 || isempty(tolerance)
        tolerance = 1e-12;
    end
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('gaussian_elimination_for_eigenvectors:NonSquareMatrix', 'A must be square.');
    end

    U = A;
    for pivotColumn = 1:numberOfColumns-1
        [pivotMagnitude, relativePivotRow] = max(abs(U(pivotColumn:end, pivotColumn)));
        if pivotMagnitude <= tolerance
            continue
        end

        pivotRow = pivotColumn + relativePivotRow - 1;
        if pivotRow ~= pivotColumn
            U([pivotColumn, pivotRow], :) = U([pivotRow, pivotColumn], :);
        end

        for row = pivotColumn+1:numberOfRows
            multiplier = U(row, pivotColumn) / U(pivotColumn, pivotColumn);
            U(row, pivotColumn:numberOfColumns) = U(row, pivotColumn:numberOfColumns) - ...
                multiplier * U(pivotColumn, pivotColumn:numberOfColumns);
        end
    end
end
