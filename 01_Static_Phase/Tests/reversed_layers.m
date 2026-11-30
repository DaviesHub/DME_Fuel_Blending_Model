clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));

%% Load parameters

p = static_parameters();

%% Initial conditions

w0_top = static_initial_conditions(p, ...
                                  'methanol_top');

w0_bottom = static_initial_conditions(p, ...
                                     'methanol_bottom');

%% Simulation time

tspan = linspace(0, 180*86400, 1000);

%% Solve diffusion equation

[t, w_top] = ode15s( ...
    @(t,w) static_diffusion_model(t,w,p), ...
    tspan, w0_top);

[~, w_bottom] = ode15s( ...
    @(t,w) static_diffusion_model(t,w,p), ...
    tspan, w0_bottom);

%% Plot concentration profiles

days = [0, 1, 7, 30, 90, 180];

figure;
tiledlayout(1,2);

% Methanol at top

nexttile;
hold on;

for k = 1:length(days)

    [~, j] = min(abs(t-days(k)*86400));

    plot(w_top(j,:), p.z*100, ...
        'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');
title('Methanol initially at top');

legend('Initial','1 day','7 days', ...
       '30 days','90 days','180 days', ...
       'Location','best');

xlim([0 1]);
ylim([0 p.H*100]);
grid on;

% Methanol at bottom

nexttile;
hold on;

for k = 1:length(days)

    [~, j] = min(abs(t-days(k)*86400));

    plot(w_bottom(j,:), p.z*100, ...
        'LineWidth', 1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');
title('Methanol initially at bottom');

legend('Initial','1 day','7 days', ...
       '30 days','90 days','180 days', ...
       'Location','best');

xlim([0 1]);
ylim([0 p.H*100]);
grid on;

sgtitle('Effect of initial fuel layering');

%% Calculate homogeneity

sigma_top = std(w_top,1,2);
sigma_bottom = std(w_bottom,1,2);

HI_top = 100*(1-sigma_top/sigma_top(1));

HI_bottom = 100*(1-sigma_bottom/ ...
                   sigma_bottom(1));

%% Plot homogeneity

figure;

plot(t/86400, HI_top, ...
    'b-', 'LineWidth',2);

hold on;

plot(t/86400, HI_bottom, ...
    'r--', 'LineWidth',2);

yline(95,'k--','95% homogeneity');

xlabel('Time [days]');
ylabel('Homogeneity [%]');
title('Effect of initial layering on mixing time');

legend('Methanol at top', ...
       'Methanol at bottom', ...
       'Location','best');

ylim([0 100]);
grid on;

%% Calculate mixing times

j_top = find(HI_top >= 95,1);
j_bottom = find(HI_bottom >= 95,1);

if ~isempty(j_top)

    fprintf('Methanol at top: %.2f days\n', ...
        t(j_top)/86400);

end

if ~isempty(j_bottom)

    fprintf('Methanol at bottom: %.2f days\n', ...
        t(j_bottom)/86400);

end