function [root, iterations] = newton_raphson_system_solver(f, initialGuess, relativeTolerance, maxIterations)
    if nargin < 3 || isempty(relativeTolerance)
        relativeTolerance = 1e-6;
    end
    if nargin < 4 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('newton_raphson_system_solver:InvalidTolerance', ...
            'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('newton_raphson_system_solver:InvalidMaxIterations', ...
            'maxIterations must be a positive integer.');
    end

    root = initialGuess(:);
    for iterations = 1:maxIterations
        residual = f(root);
        residual = residual(:);

        if norm(residual, inf) <= relativeTolerance
            return
        end

        jacobianMatrix = numerical_jacobian(f, root);
        if size(jacobianMatrix, 1) ~= numel(residual) || size(jacobianMatrix, 2) ~= numel(root)
            error('newton_raphson_system_solver:InvalidJacobianSize', ...
                'The Jacobian size must match the residual and unknown vector sizes.');
        end
        if size(jacobianMatrix, 1) ~= size(jacobianMatrix, 2)
            error('newton_raphson_system_solver:NonSquareSystem', ...
                'Newton-Raphson requires the same number of equations and unknowns.');
        end
        if rcond(jacobianMatrix) < eps
            error('newton_raphson_system_solver:SingularJacobian', ...
                'The Jacobian is singular or too ill-conditioned at the current approximation.');
        end

        correction = -jacobianMatrix \ residual;
        root = root + correction;

        stepIsSmall = norm(correction, inf) <= max(1, norm(root, inf)) * relativeTolerance;
        if stepIsSmall
            return
        end
    end

    warning('newton_raphson_system_solver:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
