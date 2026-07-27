function x = forward_elimination(A, b)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('forward_elimination:NonSquareMatrix', 'A must be square.');
    end
    if size(b, 1) ~= numberOfRows
        error('forward_elimination:DimensionMismatch', 'b must have the same number of rows as A.');
    end

    for pivotColumn = 1:numberOfColumns-1
        [pivotMagnitude, relativePivotRow] = max(abs(A(pivotColumn:end, pivotColumn)));
        pivotRow = pivotColumn + relativePivotRow - 1;
        if pivotMagnitude <= eps
            error('forward_elimination:ZeroPivot', 'A zero pivot was found during elimination.');
        end

        if pivotRow ~= pivotColumn
            A([pivotColumn, pivotRow], :) = A([pivotRow, pivotColumn], :);
            b([pivotColumn, pivotRow], :) = b([pivotRow, pivotColumn], :);
        end

        for row = pivotColumn+1:numberOfRows
            multiplier = A(row, pivotColumn) / A(pivotColumn, pivotColumn);
            A(row, pivotColumn:numberOfColumns) = A(row, pivotColumn:numberOfColumns) - ...
                multiplier * A(pivotColumn, pivotColumn:numberOfColumns);
            b(row, :) = b(row, :) - multiplier * b(pivotColumn, :);
        end
    end

    x = back_substitution(A, b);
end
