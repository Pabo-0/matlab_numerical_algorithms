function [t, y] = implicit_heun_method(f, timeSpan, initialState, stepSize, nonlinearTolerance, maxNonlinearIterations)
    if nargin < 5 || isempty(nonlinearTolerance)
        nonlinearTolerance = 1e-10;
    end
    if nargin < 6 || isempty(maxNonlinearIterations)
        maxNonlinearIterations = 50;
    end

    [t, y] = local_initialize_solution(timeSpan, initialState, stepSize);

    for step = 1:numel(t)-1
        h = t(step + 1) - t(step);
        currentTime = t(step);
        nextTime = t(step + 1);
        currentState = y(:, step);
        currentSlope = local_column(f(currentTime, currentState));

        nextState = currentState + h * currentSlope;
        for iteration = 1:maxNonlinearIterations
            previousState = nextState;
            nextSlope = local_column(f(nextTime, previousState));
            nextState = currentState + (h / 2) * (currentSlope + nextSlope);

            if norm(nextState - previousState, inf) <= max(1, norm(nextState, inf)) * nonlinearTolerance
                break
            end
        end

        if iteration == maxNonlinearIterations
            warning('implicit_heun_method:NonlinearIterationLimit', ...
                'The fixed-point iteration did not converge at t = %.6g.', nextTime);
        end
        y(:, step + 1) = nextState;
    end
end

function [t, y] = local_initialize_solution(timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('implicit_heun_method:InvalidTimeSpan', 'timeSpan must have the form [t0 tf].');
    end
    if stepSize <= 0
        error('implicit_heun_method:InvalidStepSize', 'stepSize must be positive.');
    end
    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('implicit_heun_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
    end

    t = t0:stepSize:tf;
    if t(end) < tf
        t = [t, tf];
    end

    initialState = initialState(:);
    y = zeros(numel(initialState), numel(t));
    y(:, 1) = initialState;
end

function value = local_column(value)
    value = value(:);
end
