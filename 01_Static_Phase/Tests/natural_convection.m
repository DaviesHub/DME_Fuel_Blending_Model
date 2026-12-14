clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));

%% Load parameters
p = static_parameters();

%% Initial conditions
w0_top = static_initial_conditions(p, 'methanol top');
w0_bottom = static_initial_conditions(p, 'methanol bottom');

%% Diffiusion-only parameter structure
p_diff = p;
p_diff.C_m = 0;

%% Simulation time
t_end = 180 * 24 * 3600;
tspan = [0; logspace(0, log10(t_end), 1000)'];

%% Solver settings
options = odeset('RelTol', 1e-6, ...
                 'AbsTol', 1e-8);

%% Molecular diffusion only

[t, w_top_diff] = ode15s( ...
    @(t,w) static_convection_model(t,w,p_diff), ...
    tspan, w0_top, options);

[~, w_bottom_diff] = ode15s( ...
    @(t,w) static_convection_model(t,w,p_diff), ...
    tspan, w0_bottom, options);

%% Diffusion and natural convection

[~, w_top_conv] = ode15s( ...
    @(t,w) static_convection_model(t,w,p), ...
    tspan, w0_top, options);

[~, w_bottom_conv] = ode15s( ...
    @(t,w) static_convection_model(t,w,p), ...
    tspan, w0_bottom, options);

%% Calculate homogeneity

HI_top_diff = 100 * (1 - ...
    (max(w_top_diff,[],2) - min(w_top_diff,[],2)));

HI_bottom_diff = 100 * (1 - ...
    (max(w_bottom_diff,[],2) - min(w_bottom_diff,[],2)));

HI_top_conv = 100 * (1 - ...
    (max(w_top_conv,[],2) - min(w_top_conv,[],2)));

HI_bottom_conv = 100 * (1 - ...
    (max(w_bottom_conv,[],2) - min(w_bottom_conv,[],2)));

%% Plot homogeneity comparison

figure;
hold on;

idx = t > 0;

semilogx(t(idx)/86400, HI_top_diff(idx), ...
         'b--', 'LineWidth', 1.5);

semilogx(t(idx)/86400, HI_bottom_diff(idx), ...
         'r--', 'LineWidth', 1.5);

semilogx(t(idx)/86400, HI_top_conv(idx), ...
         'b-', 'LineWidth', 2);

semilogx(t(idx)/86400, HI_bottom_conv(idx), ...
         'r-', 'LineWidth', 2);

yline(95, 'k:', '95% homogeneity');

xlabel('Time [days]');
ylabel('Homogeneity [%]');

title('Effect of natural convection on static mixing');

legend('Methanol top - diffusion', ...
       'Methanol bottom - diffusion', ...
       'Methanol top - convection', ...
       'Methanol bottom - convection', ...
       'Location', 'best');

set(gca, 'XScale', 'log');

ylim([0 105]);

grid on;

%% Plot concentration profiles

times = [0, 60, 3600, 86400, ...
         7*86400, 30*86400, 180*86400];

time_labels = {'Initial', '1 minute', ...
               '1 hour', '1 day', ...
               '7 days', '30 days', '180 days'};

figure;
tiledlayout(1,2);

%% Methanol top - diffusion only

nexttile;
hold on;

for k = 1:length(times)

    [~, j] = min(abs(t - times(k)));

    plot(w_top_diff(j,:), p.z*100, ...
         'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');

title('Molecular diffusion');

legend(time_labels, 'Location', 'best');

xlim([0 1]);
ylim([0 p.H*100]);

grid on;

%% Methanol top - natural convection

nexttile;
hold on;

for k = 1:length(times)

    [~, j] = min(abs(t - times(k)));

    plot(w_top_conv(j,:), p.z*100, ...
         'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');

title('Diffusion and natural convection');

legend(time_labels, 'Location', 'best');

xlim([0 1]);
ylim([0 p.H*100]);

grid on;

%% Calculate 95% mixing times

HI_all = [HI_top_diff, HI_bottom_diff, ...
          HI_top_conv, HI_bottom_conv];

case_names = {'Methanol top - diffusion', ...
              'Methanol bottom - diffusion', ...
              'Methanol top - convection', ...
              'Methanol bottom - convection'};

t95 = NaN(4,1);

fprintf('\n95%% HOMOGENEITY MIXING TIMES\n');

for k = 1:4

    j = find(HI_all(:,k) >= 95, 1, 'first');

    if ~isempty(j)

        t95(k) = t(j) / 86400;

        fprintf('%s: %.6f days (%.4f hours)\n', ...
                case_names{k}, t95(k), ...
                t95(k)*24);

    else

        fprintf('%s: Not reached\n', ...
                case_names{k});

    end

end

%% Verify mass conservation

solutions = {w_top_diff, w_bottom_diff, ...
             w_top_conv, w_bottom_conv};

fprintf('\nMASS CONSERVATION CHECK\n');

for k = 1:4

    w_mean = mean(solutions{k}, 2);

    conservation_error = ...
        max(abs(w_mean - w_mean(1)));

    fprintf('%s: %.3e\n', ...
            case_names{k}, conservation_error);

end

%% Verify stable configuration

stable_error = max(abs( ...
    w_bottom_conv(:) - w_bottom_diff(:)));

fprintf('\nStable configuration error: %.3e\n', ...
        stable_error);

%% Verify diffusion symmetry

symmetry_error = max(abs( ...
    w_top_diff - fliplr(w_bottom_diff)), [], 'all');

fprintf('Diffusion symmetry error: %.3e\n', ...
        symmetry_error);

%% Verify concentration bounds

fprintf('\nCONCENTRATION BOUNDS\n');

for k = 1:4

    fprintf('%s: min = %.6f, max = %.6f\n', ...
            case_names{k}, ...
            min(solutions{k}(:)), ...
            max(solutions{k}(:)));

end