function [L, isPositiveDefinite] = cholesky_factorization(A)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('cholesky_factorization:NonSquareMatrix', 'A must be square.');
    end
    if norm(A - A.', 'fro') > sqrt(eps) * max(1, norm(A, 'fro'))
        error('cholesky_factorization:NonSymmetricMatrix', 'A must be symmetric.');
    end

    L = zeros(numberOfRows);
    isPositiveDefinite = true;
    for column = 1:numberOfRows
        diagonalValue = A(column, column) - L(column, 1:column-1) * L(column, 1:column-1).';
        if diagonalValue <= 0
            L = [];
            isPositiveDefinite = false;
            return
        end

        L(column, column) = sqrt(diagonalValue);
        for row = column+1:numberOfRows
            L(row, column) = (A(row, column) - L(row, 1:column-1) * L(column, 1:column-1).') / ...
                L(column, column);
        end
    end
end
