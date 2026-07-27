function [L, U, p, permutationSign] = lup_decomposition(A)
    [L, U, p, permutationSign] = lu_decomposition_with_pivoting(A);
end
