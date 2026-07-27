function [root, iterations] = fixed_point_iteration(g, initialGuess, relativeTolerance, maxIterations)
    if nargin < 3 || isempty(relativeTolerance)
        relativeTolerance = eps;
    end
    if nargin < 4 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('fixed_point_iteration:InvalidTolerance', 'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('fixed_point_iteration:InvalidMaxIterations', 'maxIterations must be a positive integer.');
    end

    root = initialGuess;
    for iterations = 1:maxIterations
        previousRoot = root;
        root = g(previousRoot);

        if ~isfinite(root)
            error('fixed_point_iteration:NonFiniteValue', 'The iteration produced a non-finite value.');
        end

        stepIsSmall = abs(root - previousRoot) <= max(1, abs(root)) * relativeTolerance;
        if stepIsSmall
            return
        end
    end

    warning('fixed_point_iteration:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
