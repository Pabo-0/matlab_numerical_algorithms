function [root, iterations] = newton_raphson_method(f, initialGuess, derivativeFunction, relativeTolerance, maxIterations)
    if nargin < 3
        derivativeFunction = [];
    end
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = eps;
    end
    if nargin < 5 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('newton_raphson_method:InvalidTolerance', 'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('newton_raphson_method:InvalidMaxIterations', 'maxIterations must be a positive integer.');
    end
    if isempty(derivativeFunction)
        derivativeFunction = @(x) local_centered_derivative(f, x);
    end

    root = initialGuess;
    for iterations = 1:maxIterations
        functionValue = f(root);
        derivativeValue = derivativeFunction(root);

        if derivativeValue == 0
            error('newton_raphson_method:ZeroDerivative', ...
                'The derivative is zero at the current approximation.');
        end

        step = -functionValue / derivativeValue;
        root = root + step;

        residualIsSmall = abs(f(root)) <= relativeTolerance;
        stepIsSmall = abs(step) <= max(1, abs(root)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end
    end

    warning('newton_raphson_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end

function derivative = local_centered_derivative(f, x)
    stepSize = sqrt(eps) * max(1, abs(x));
    derivative = (f(x + stepSize) - f(x - stepSize)) / (2 * stepSize);
end
