function J = numerical_jacobian(f, x, stepSize)
    if nargin < 3 || isempty(stepSize)
        stepSize = sqrt(eps);
    end
    if stepSize <= 0
        error('numerical_jacobian:InvalidStepSize', 'stepSize must be positive.');
    end

    x = x(:);
    baseValue = f(x);
    baseValue = baseValue(:);

    numberOfVariables = numel(x);
    numberOfEquations = numel(baseValue);
    J = zeros(numberOfEquations, numberOfVariables);

    for column = 1:numberOfVariables
        perturbation = zeros(numberOfVariables, 1);
        perturbation(column) = stepSize * max(1, abs(x(column)));

        forwardValue = f(x + perturbation);
        backwardValue = f(x - perturbation);

        J(:, column) = (forwardValue(:) - backwardValue(:)) / (2 * perturbation(column));
    end
end
