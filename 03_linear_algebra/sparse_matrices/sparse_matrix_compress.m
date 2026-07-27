function [values, rowIndices, columnPointers, numberOfRows] = sparse_matrix_compress(A)
    [numberOfRows, numberOfColumns] = size(A);
    values = [];
    rowIndices = [];
    columnPointers = zeros(1, numberOfColumns + 1);
    nextEntry = 1;

    for column = 1:numberOfColumns
        columnPointers(column) = nextEntry;
        nonzeroRows = find(A(:, column) ~= 0);
        nonzeroCount = numel(nonzeroRows);

        if nonzeroCount > 0
            values(nextEntry:nextEntry + nonzeroCount - 1) = A(nonzeroRows, column).';
            rowIndices(nextEntry:nextEntry + nonzeroCount - 1) = nonzeroRows.';
            nextEntry = nextEntry + nonzeroCount;
        end
    end

    columnPointers(numberOfColumns + 1) = nextEntry;
end
