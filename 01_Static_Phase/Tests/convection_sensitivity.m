clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));

%% Load parameters

p = static_parameters();

%% Spatial grid

N = 100;

p.dz = p.H / N;
p.z = ((1:N)' - 0.5) * p.dz;

%% Initial condition

w0 = static_initial_conditions(p, ...
                               'methanol_top');

%% Simulation time

t_end = 180 * 86400;

tspan = [0; logspace(0, log10(t_end), 1000)'];

options = odeset('RelTol', 1e-6, ...
                 'AbsTol', 1e-8);

%% Mixing coefficient values

C_values = [0, 0.001, 0.01, 0.1, 1];

t95 = NaN(length(C_values), 1);

%% Run sensitivity analysis

figure;
hold on;

for k = 1:length(C_values)

    p_test = p;

    p_test.C_m = C_values(k);

    [t, w] = ode15s( ...
        @(t,w) static_convection_model(t,w,p_test), ...
        tspan, w0, options);

    HI = 100 * (1 - ...
        (max(w,[],2) - min(w,[],2)));

    idx = t > 0;

    semilogx(t(idx)/86400, HI(idx), ...
             'LineWidth', 1.5);

    j = find(HI >= 95, 1, 'first');

    if ~isempty(j)

        t95(k) = t(j) / 86400;

    end

end

%% Format plot

yline(95, 'k:', '95% homogeneity');

xlabel('Time [days]');
ylabel('Homogeneity [%]');

title('Sensitivity to convection mixing coefficient');

legend('C_m = 0', ...
       'C_m = 0.001', ...
       'C_m = 0.01', ...
       'C_m = 0.1', ...
       'C_m = 1', ...
       'Location', 'best');

set(gca, 'XScale', 'log');

ylim([0 105]);

grid on;

%% Display results

results = table(C_values(:), t95, t95*24, ...
    'VariableNames', ...
    {'MixingCoefficient', ...
     'MixingTime_days', ...
     'MixingTime_hours'});

disp(results);