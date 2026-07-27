function [root, iterations] = secant_method(f, firstGuess, secondGuess, relativeTolerance, maxIterations)
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = eps;
    end
    if nargin < 5 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('secant_method:InvalidTolerance', 'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('secant_method:InvalidMaxIterations', 'maxIterations must be a positive integer.');
    end

    previousRoot = firstGuess;
    root = secondGuess;
    previousValue = f(previousRoot);
    rootValue = f(root);

    for iterations = 1:maxIterations
        denominator = rootValue - previousValue;
        if denominator == 0
            error('secant_method:ZeroDenominator', 'The secant denominator became zero.');
        end

        step = -rootValue * (root - previousRoot) / denominator;
        nextRoot = root + step;

        previousRoot = root;
        previousValue = rootValue;
        root = nextRoot;
        rootValue = f(root);

        residualIsSmall = abs(rootValue) <= relativeTolerance;
        stepIsSmall = abs(step) <= max(1, abs(root)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end
    end

    warning('secant_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
