function [L, U, p, permutationSign] = lu_decomposition_with_pivoting(A)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('lu_decomposition_with_pivoting:NonSquareMatrix', 'A must be square.');
    end

    U = A;
    L = eye(numberOfRows);
    p = 1:numberOfRows;
    permutationSign = 1;

    for pivotColumn = 1:numberOfRows-1
        [pivotMagnitude, relativePivotRow] = max(abs(U(pivotColumn:end, pivotColumn)));
        pivotRow = pivotColumn + relativePivotRow - 1;
        if pivotMagnitude <= eps
            error('lu_decomposition_with_pivoting:SingularMatrix', 'A is singular.');
        end

        if pivotRow ~= pivotColumn
            U([pivotColumn, pivotRow], pivotColumn:numberOfRows) = U([pivotRow, pivotColumn], pivotColumn:numberOfRows);
            L([pivotColumn, pivotRow], 1:pivotColumn-1) = L([pivotRow, pivotColumn], 1:pivotColumn-1);
            p([pivotColumn, pivotRow]) = p([pivotRow, pivotColumn]);
            permutationSign = -permutationSign;
        end

        for row = pivotColumn+1:numberOfRows
            multiplier = U(row, pivotColumn) / U(pivotColumn, pivotColumn);
            L(row, pivotColumn) = multiplier;
            U(row, pivotColumn:numberOfRows) = U(row, pivotColumn:numberOfRows) - ...
                multiplier * U(pivotColumn, pivotColumn:numberOfRows);
        end
    end

    if abs(U(numberOfRows, numberOfRows)) <= eps
        error('lu_decomposition_with_pivoting:SingularMatrix', 'A is singular.');
    end
end
