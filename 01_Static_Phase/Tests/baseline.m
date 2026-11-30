clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));

%% 1. Load parameters
p = static_parameters();

%% Initial conditions
w0 = static_initial_conditions(p, 'methanol_top');

%% 3. Simulation time
tspan = [0; logspace(0, log10(p.t_end), 500)'];

%% 4. Solver settings
options = odeset('RelTol', 1e-7, ...
                 'AbsTol', 1e-9);

%% 5. Solve the diffusion model
[t, w] = ode15s( ...
    @(t,w) static_diffusion_model(t,w,p), ...
    tspan, w0, options);

%% 6. Calculate average composition
w_mean = mean(w, 2);

%% 7. Calculate homogeneity
sigma_initial = std(w0, 1);
sigma_t = std(w, 1, 2);

homogeneity = 1 - sigma_t / sigma_initial;

%% 8. Determine mixing time
idx = find(homogeneity >= ...
    p.homogeneity_target, 1, 'first');

t_mix = NaN;

if ~isempty(idx)

    t_mix = interp1( ...
        homogeneity(idx-1:idx), ...
        t(idx-1:idx), ...
        p.homogeneity_target);

    fprintf('95%% mixing time: %.2f days\n', ...
        t_mix / 86400);

else

    fprintf('95%% homogeneity not reached.\n');

end

%% 9. Conservation check
conservation_error = max(abs(w_mean - w_mean(1)));

fprintf('Initial mean fraction: %.6f\n', w_mean(1));
fprintf('Final mean fraction: %.6f\n', w_mean(end));
fprintf('Conservation error: %.3e\n', conservation_error);

%% 10. Plot concentration profiles
figure(1);

plot(w(1,:), p.z*100, 'LineWidth', 2);
hold on;

days = [1, 7, 30, 90, 180];

for k = 1:length(days)

    [~, j] = min(abs(t - days(k)*86400));

    plot(w(j,:), p.z*100, 'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');
title('Static mixing: concentration profiles');

legend('Initial', '1 day', '7 days', ...
       '30 days', '90 days', '180 days', ...
       'Location', 'best');

xlim([0 1]);
ylim([0 p.H*100]);

grid on;

%% 11. Plot homogeneity versus time
figure(2);

plot(t/86400, homogeneity*100, ...
    'b', 'LineWidth', 2);

hold on;

yline(p.homogeneity_target*100, ...
    'r--', '95% homogeneity', ...
    'LineWidth', 1.5);

% Mark the mixing time
if ~isnan(t_mix)

    xline(t_mix/86400, 'k--', ...
        sprintf('%.2f days', t_mix/86400));

    plot(t_mix/86400, ...
        p.homogeneity_target*100, ...
        'ko', 'MarkerFaceColor', 'k');

end

xlabel('Time [days]');
ylabel('Homogeneity [%]');
title('Static mixing: degree of homogeneity');

xlim([0 p.t_end/86400]);
ylim([0 100]);

grid on;
