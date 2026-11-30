
clear;
clc;
close all;

%% Load parameters
p = static_parameters();

%% Initial conditions
w0 = static_initial_conditions(p);

%% Simulation time
tspan = [0; logspace(0, log10(p.t_end), 500)'];

%% Solver settings
options = odeset('RelTol', 1e-7, ...
                 'AbsTol', 1e-9);

%% Solve the model
[t, w] = ode15s( ...
    @(t,w) static_diffusion_model(t,w,p), ...
    tspan, w0, options);

%% Calculate average composition
w_mean = mean(w, 2);

%% Calculate homogeneity
sigma_initial = std(w0, 1);
sigma_t = std(w, 1, 2);

homogeneity = 1 - sigma_t / sigma_initial;

%% Determine mixing time
idx = find(homogeneity >= ...
    p.homogeneity_target, 1, 'first');

if ~isempty(idx)

    t_mix = t(idx);

    fprintf('95%% mixing time: %.2f days\n', ...
        t_mix / 86400);

else

    fprintf('95%% homogeneity not reached.\n');

end

%% Mass conservation check
conservation_error = max(abs(w_mean - w_mean(1)));

fprintf('Initial mean fraction: %.6f\n', w_mean(1));
fprintf('Final mean fraction: %.6f\n', w_mean(end));
fprintf('Conservation error: %.3e\n', conservation_error);

%% Plot concentration profiles
figure;

plot(w(1,:), p.z, 'LineWidth', 2);
hold on;

days = [30, 180, 365, 1095, 3650];

for k = 1:length(days)

    [~, j] = min(abs(t - days(k)*86400));

    plot(w(j,:), p.z, 'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [m]');
title('Static mixing: concentration profiles');

legend('Initial', '30 days', '180 days', ...
       '1 year', '3 years', '10 years', ...
       'Location', 'best');

xlim([0 1]);
grid on;

%% Plot homogeneity
figure;

plot(t/86400, homogeneity*100, 'LineWidth', 2);
hold on;

yline(95, '--', '95% homogeneity');

xlabel('Time [days]');
ylabel('Homogeneity [%]');
title('Static mixing: degree of homogeneity');
ylim([0 100]);

grid on;
