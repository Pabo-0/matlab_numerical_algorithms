function [rightBoundaryValue, t, y] = shooting_method(systemFunction, timeSpan, leftBoundaryValue, initialSlope, stepSize)
    [t, y] = local_initialize_solution(timeSpan, [leftBoundaryValue; initialSlope], stepSize);

    for step = 1:numel(t)-1
        h = t(step + 1) - t(step);
        y(:, step + 1) = local_rk4_step(systemFunction, t(step), y(:, step), h);
    end

    rightBoundaryValue = y(1, end);
end

function [t, y] = local_initialize_solution(timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('shooting_method:InvalidTimeSpan', 'timeSpan must have the form [a b].');
    end
    if stepSize <= 0
        error('shooting_method:InvalidStepSize', 'stepSize must be positive.');
    end

    startTime = timeSpan(1);
    finalTime = timeSpan(2);
    if finalTime <= startTime
        error('shooting_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
    end

    t = startTime:stepSize:finalTime;
    if t(end) < finalTime
        t = [t, finalTime];
    end

    y = zeros(2, numel(t));
    y(:, 1) = initialState(:);
end

function nextState = local_rk4_step(systemFunction, currentTime, currentState, stepSize)
    k1 = local_column(systemFunction(currentTime, currentState));
    k2 = local_column(systemFunction(currentTime + stepSize/2, currentState + stepSize*k1/2));
    k3 = local_column(systemFunction(currentTime + stepSize/2, currentState + stepSize*k2/2));
    k4 = local_column(systemFunction(currentTime + stepSize, currentState + stepSize*k3));

    nextState = currentState + (stepSize/6) * (k1 + 2*k2 + 2*k3 + k4);
end

function value = local_column(value)
    value = value(:);
    if numel(value) ~= 2
        error('shooting_method:InvalidSystemSize', ...
            'systemFunction must return a two-element column vector.');
    end
end
