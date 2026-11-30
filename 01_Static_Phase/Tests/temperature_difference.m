clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));

%% Load parameters

p = static_parameters();

N = length(p.z);

%% Initial concentration profile

w0 = static_initial_conditions(p, ...
                              'methanol_bottom');

%% Temperature scenarios [deg C]

% Column 1: Methanol temperature
% Column 2: Ethanol temperature

T_cases = [
    20 20;
    30 20;
    20 30;
    40 20;
    20 40
];

case_names = {
    'MeOH 20C / EtOH 20C'
    'MeOH 30C / EtOH 20C'
    'MeOH 20C / EtOH 30C'
    'MeOH 40C / EtOH 20C'
    'MeOH 20C / EtOH 40C'
};

%% Simulation time

% Fine resolution initially to capture heat transfer

tspan = unique([ ...
    0, ...
    logspace(0,log10(180*86400),1500)]);

%% Storage

results = struct([]);

%% Run all temperature cases

for k = 1:size(T_cases,1)

    % Convert temperatures to Kelvin

    T_M = T_cases(k,1) + 273.15;
    T_E = T_cases(k,2) + 273.15;

    %% Initial temperature profile

    T0 = T_E*ones(N,1);

    T0(w0 == 1) = T_M;

    %% Combined initial state

    y0 = [w0; T0];

    %% Solve coupled equations

    [t,y] = ode15s( ...
        @(t,y) static_thermal_model(t,y,p), ...
        tspan,y0);

    %% Extract concentration and temperature

    w = y(:,1:N);
    T = y(:,N+1:2*N);

    %% Spatial integration weights

    weights = ones(N,1);
    weights([1 end]) = 0.5;
    weights = weights/sum(weights);

    %% Homogeneity calculation

    w_mean = w*weights;

    sigma = sqrt(((w-w_mean).^2)*weights);

    HI = 100*(1-sigma/sigma(1));

    %% Calculate 95% mixing time

    j = find(HI >= 95,1);

    if isempty(j)

        t95 = NaN;

    else

        t95 = t(j)/86400;

    end

    %% Save results

    results(k).t = t;
    results(k).w = w;
    results(k).T = T;
    results(k).HI = HI;
    results(k).t95 = t95;

    fprintf('%s: t95 = %.2f days\n', ...
        case_names{k},t95);

end

%% Figure 1: Homogeneity comparison

figure;
hold on;

for k = 1:length(results)

    plot(results(k).t/86400, ...
         results(k).HI, ...
         'LineWidth',1.8);

end

yline(95,'k--','95% homogeneity');

xlabel('Time [days]');
ylabel('Homogeneity [%]');
title('Effect of initial temperature on mixing');

legend(case_names,'Location','best');

ylim([0 100]);
grid on;

%% Figure 2: Temperature profiles

% Select warm methanol case

k = 2;

hours = [0, 1, 6, 12, 24, 48];

figure;
hold on;

for j = 1:length(hours)

    [~,idx] = min(abs( ...
        results(k).t-hours(j)*3600));

    plot(results(k).T(idx,:)-273.15, ...
         p.z*100, ...
         'LineWidth',1.5);

end

xlabel('Temperature [deg C]');
ylabel('Vertical position [cm]');
title('Temperature profiles: warm methanol');

legend('Initial','1 hour','6 hours', ...
       '12 hours','24 hours','48 hours', ...
       'Location','best');

grid on;

%% Figure 3: Concentration profiles

days = [0, 1, 7, 30, 90, 180];

figure;
hold on;

for j = 1:length(days)

    [~,idx] = min(abs( ...
        results(k).t-days(j)*86400));

    plot(results(k).w(idx,:), ...
         p.z*100, ...
         'LineWidth',1.5);

end

xlabel('Methanol mass fraction');
ylabel('Vertical position [cm]');
title('Concentration profiles: warm methanol');

legend('Initial','1 day','7 days', ...
       '30 days','90 days','180 days', ...
       'Location','best');

xlim([0 1]);
ylim([0 p.H*100]);
grid on;

%% Figure 4: Mixing time comparison

figure;

bar([results.t95]);

xticks(1:length(results));
xticklabels(case_names);
xtickangle(25);

ylabel('95% mixing time [days]');
title('Mixing time for different temperatures');

grid on;