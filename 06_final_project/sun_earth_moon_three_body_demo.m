%SUN_EARTH_MOON_THREE_BODY_DEMO Lightweight final project smoke test.
% This script runs a short Sun-Earth-Moon three-body simulation with RK4.

clear; clc;

projectDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(projectDir);
addpath(fullfile(repoDir, '04_ode_initial_value_problems', 'methods'));

secondsPerDay = 86400;
simulationDays = 10;
stepSize = 6 * 3600;
timeSpan = [0, simulationDays * secondsPerDay];

% Standard gravitational parameters in km^3/s^2.
muSun = 1.32712440018e11;
muEarth = 3.986004418e5;
muMoon = 4.902800066e3;
mu = [muSun; muEarth; muMoon];

astronomicalUnit = 149597870.7;
earthMoonDistance = 384400;

% Approximate circular initial conditions in a heliocentric frame.
sunPosition = [0; 0];
sunVelocity = [0; 0];
earthPosition = [astronomicalUnit; 0];
earthVelocity = [0; 29.78];
moonPosition = earthPosition + [earthMoonDistance; 0];
moonVelocity = earthVelocity + [0; 1.022];

initialState = [
    sunPosition;
    earthPosition;
    moonPosition;
    sunVelocity;
    earthVelocity;
    moonVelocity
];

threeBodySystem = @(t, state) local_three_body_system(state, mu);
[t, y] = runge_kutta_4_method(threeBodySystem, timeSpan, initialState, stepSize);

earthPositions = y(3:4, :);
moonPositions = y(5:6, :);
earthMoonDistances = sqrt(sum((moonPositions - earthPositions).^2, 1));

assert(all(isfinite(y(:))));
assert(min(earthMoonDistances) > 300000);
assert(max(earthMoonDistances) < 500000);
assert(abs(t(end) - timeSpan(2)) < 10*eps(timeSpan(2)));

fprintf('Simulated days: %.1f\n', simulationDays);
fprintf('Time steps: %d\n', numel(t) - 1);
fprintf('Minimum Earth-Moon distance: %.2f km\n', min(earthMoonDistances));
fprintf('Maximum Earth-Moon distance: %.2f km\n', max(earthMoonDistances));
fprintf('Sun-Earth-Moon project smoke test passed.\n');

function derivative = local_three_body_system(state, mu)
    positions = reshape(state(1:6), 2, 3);
    velocities = reshape(state(7:12), 2, 3);
    accelerations = zeros(2, 3);

    for body = 1:3
        for source = 1:3
            if source == body
                continue
            end

            displacement = positions(:, source) - positions(:, body);
            distance = norm(displacement);
            accelerations(:, body) = accelerations(:, body) + ...
                mu(source) * displacement / distance^3;
        end
    end

    derivative = [velocities(:); accelerations(:)];
end
