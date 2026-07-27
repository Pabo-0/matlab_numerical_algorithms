function [t, y] = adams_bashforth_moulton_4_method(f, timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('adams_bashforth_moulton_4_method:InvalidTimeSpan', ...
            'timeSpan must have the form [t0 tf].');
    end
    if stepSize <= 0
        error('adams_bashforth_moulton_4_method:InvalidStepSize', 'stepSize must be positive.');
    end

    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('adams_bashforth_moulton_4_method:InvalidTimeSpan', ...
            'The final time must be greater than the initial time.');
    end

    numberOfSteps = round((tf - t0) / stepSize);
    if abs(t0 + numberOfSteps * stepSize - tf) > 100 * eps(max(1, abs(tf)))
        error('adams_bashforth_moulton_4_method:NonUniformFinalStep', ...
            'The interval length must be divisible by stepSize for this fixed-step method.');
    end
    if numberOfSteps < 3
        error('adams_bashforth_moulton_4_method:TooFewSteps', ...
            'At least three steps are required to start the fourth-order method.');
    end

    t = linspace(t0, tf, numberOfSteps + 1);
    initialState = initialState(:);
    y = zeros(numel(initialState), numel(t));
    y(:, 1) = initialState;

    for step = 1:3
        y(:, step + 1) = local_rk4_step(f, t(step), y(:, step), stepSize);
    end

    slopes = zeros(numel(initialState), numel(t));
    for step = 1:4
        slopes(:, step) = local_column(f(t(step), y(:, step)));
    end

    for step = 4:numberOfSteps
        predictor = y(:, step) + (stepSize / 24) * ...
            (55 * slopes(:, step) - 59 * slopes(:, step - 1) + ...
             37 * slopes(:, step - 2) - 9 * slopes(:, step - 3));

        predictedSlope = local_column(f(t(step + 1), predictor));
        y(:, step + 1) = y(:, step) + (stepSize / 24) * ...
            (9 * predictedSlope + 19 * slopes(:, step) - ...
             5 * slopes(:, step - 1) + slopes(:, step - 2));

        slopes(:, step + 1) = local_column(f(t(step + 1), y(:, step + 1)));
    end
end

function nextState = local_rk4_step(f, currentTime, currentState, stepSize)
    k1 = local_column(f(currentTime, currentState));
    k2 = local_column(f(currentTime + stepSize / 2, currentState + (stepSize / 2) * k1));
    k3 = local_column(f(currentTime + stepSize / 2, currentState + (stepSize / 2) * k2));
    k4 = local_column(f(currentTime + stepSize, currentState + stepSize * k3));

    nextState = currentState + (stepSize / 6) * (k1 + 2*k2 + 2*k3 + k4);
end

function value = local_column(value)
    value = value(:);
end
