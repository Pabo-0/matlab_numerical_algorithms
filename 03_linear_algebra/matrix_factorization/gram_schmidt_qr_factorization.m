function [Q, R] = gram_schmidt_qr_factorization(A)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows < numberOfColumns
        error('gram_schmidt_qr_factorization:TooManyColumns', ...
            'A must have at least as many rows as columns.');
    end

    Q = zeros(numberOfRows, numberOfColumns);
    R = zeros(numberOfColumns, numberOfColumns);

    for column = 1:numberOfColumns
        vector = A(:, column);
        for previousColumn = 1:column-1
            R(previousColumn, column) = Q(:, previousColumn)' * vector;
            vector = vector - Q(:, previousColumn) * R(previousColumn, column);
        end

        R(column, column) = norm(vector);
        if R(column, column) <= eps
            error('gram_schmidt_qr_factorization:RankDeficientMatrix', ...
                'The columns of A must be linearly independent.');
        end
        Q(:, column) = vector / R(column, column);
    end
end
