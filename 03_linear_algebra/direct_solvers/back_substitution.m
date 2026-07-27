function x = back_substitution(U, b)
    [numberOfRows, numberOfColumns] = size(U);
    if numberOfRows ~= numberOfColumns
        error('back_substitution:NonSquareMatrix', 'U must be square.');
    end
    if size(b, 1) ~= numberOfRows
        error('back_substitution:DimensionMismatch', 'b must have the same number of rows as U.');
    end

    x = zeros(size(b));
    for row = numberOfRows:-1:1
        pivot = U(row, row);
        if abs(pivot) <= eps
            error('back_substitution:ZeroPivot', 'A zero pivot was found on the diagonal of U.');
        end
        knownTerms = U(row, row+1:numberOfRows) * x(row+1:numberOfRows, :);
        x(row, :) = (b(row, :) - knownTerms) / pivot;
    end
end
