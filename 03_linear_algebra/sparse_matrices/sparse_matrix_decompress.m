function A = sparse_matrix_decompress(values, rowIndices, columnPointers, numberOfRows)
    if nargin < 4 || isempty(numberOfRows)
        if isempty(rowIndices)
            numberOfRows = 0;
        else
            numberOfRows = max(rowIndices);
        end
    end

    numberOfColumns = numel(columnPointers) - 1;
    A = zeros(numberOfRows, numberOfColumns);
    for column = 1:numberOfColumns
        entryRange = columnPointers(column):(columnPointers(column + 1) - 1);
        if isempty(entryRange)
            continue
        end
        rows = rowIndices(entryRange);
        A(rows, column) = values(entryRange);
    end
end
