clear;
clc;
close all;

%% Add parent folder to MATLAB path

test_folder = fileparts(mfilename('fullpath'));
addpath(fileparts(test_folder));


%% Figure formatting

set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');

set(groot, 'defaultAxesXColor', 'k');
set(groot, 'defaultAxesYColor', 'k');
set(groot, 'defaultTextColor', 'k');

set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultAxesFontName', 'Arial');

set(groot, 'defaultLineLineWidth', 1.8);

set(groot, 'defaultLegendColor', 'w');
set(groot, 'defaultLegendTextColor', 'k');
set(groot, 'defaultLegendEdgeColor', 'k');

set(groot, 'defaultAxesGridColor', [0.7 0.7 0.7]);
set(groot, 'defaultAxesGridAlpha', 0.3);


%% Load parameters

p = static_parameters();


%% Initial conditions

w0_top = static_initial_conditions(p, 'methanol top');

w0_bottom = static_initial_conditions(p, 'methanol bottom');


%% Diffusion-only parameter structure

p_diff = p;
p_diff.C_m = 0;


%% Simulation time

t_end = 180 * 24 * 3600;

tspan = [0; logspace(0, log10(t_end), 1000)'];

% Ensure exact final simulation time
tspan(end) = t_end;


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


%% Organise simulation results

HI_all = [HI_top_diff, HI_bottom_diff, ...
          HI_top_conv, HI_bottom_conv];

solutions = {w_top_diff, w_bottom_diff, ...
             w_top_conv, w_bottom_conv};

case_names = {'Methanol top - diffusion', ...
              'Methanol bottom - diffusion', ...
              'Methanol top - convection', ...
              'Methanol bottom - convection'};


%% Define plot colours

blue   = [0.0000 0.4470 0.7410];
orange = [0.8500 0.3250 0.0980];
green  = [0.4660 0.6740 0.1880];
purple = [0.4940 0.1840 0.5560];

colors = [blue;
          orange;
          green;
          purple];

line_styles = {'--', ':', '-', '-.'};


%% FIGURE 1: Homogeneity comparison

fig1 = figure('Color', 'w', ...
              'Name', 'Homogeneity comparison', ...
              'NumberTitle', 'off', ...
              'Position', [100 100 1200 500]);

tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');


%% Short-term mixing

ax1 = nexttile;
hold on;

for k = 1:4

    plot(t/60, HI_all(:,k), ...
         'Color', colors(k,:), ...
         'LineStyle', line_styles{k}, ...
         'LineWidth', 2);

end

yline(95, 'k:', '95% homogeneity', ...
      'HandleVisibility', 'off');

xlabel('Time [minutes]');
ylabel('Homogeneity [%]');

title('Short-term mixing');

xlim([0 120]);
xticks(0:15:120);

ylim([0 105]);
yticks(0:10:100);

legend(case_names, 'Location', 'southeast');

grid on;
box on;

hold off;


%% Long-term mixing

ax2 = nexttile;
hold on;

for k = 1:4

    plot(t/86400, HI_all(:,k), ...
         'Color', colors(k,:), ...
         'LineStyle', line_styles{k}, ...
         'LineWidth', 2);

end

yline(95, 'k:', '95% homogeneity', ...
      'HandleVisibility', 'off');

xlabel('Time [days]');
ylabel('Homogeneity [%]');

title('Long-term mixing');

xlim([0 180]);
xticks(0:30:180);

ylim([0 105]);
yticks(0:10:100);

legend(case_names, 'Location', 'southeast');

grid on;
box on;

hold off;

sgtitle('Effect of natural convection on static mixing', ...
        'Color', 'k', ...
        'FontWeight', 'bold');


%% FIGURE 2: Concentration profiles

fig2 = figure('Color', 'w', ...
              'Name', 'Concentration profiles', ...
              'NumberTitle', 'off', ...
              'Position', [100 100 1200 600]);

tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');


%% Observation times

% Molecular diffusion [seconds]

times_diff = [0, 1, 7, 15, 30, 90, 180] ...
             * 86400;

labels_diff = {'Initial', ...
               '1 day', ...
               '7 days', ...
               '15 days', ...
               '30 days', ...
               '90 days', ...
               '180 days'};


% Natural convection [seconds]

times_conv = [0, 10, 30, 60, ...
              5*60, 15*60, 60*60];

labels_conv = {'Initial', ...
               '10 seconds', ...
               '30 seconds', ...
               '1 minute', ...
               '5 minutes', ...
               '15 minutes', ...
               '60 minutes'};


%% Concentration profile colours

profile_colors = lines(7);

profile_styles = {'--', '-', '-', '-', '-', '-', '-'};


%% Methanol top - molecular diffusion

ax3 = nexttile;
hold on;

for k = 1:length(times_diff)

    w_profile = interp1(t, w_top_diff, ...
                        times_diff(k), 'linear');

    plot(w_profile, p.z*100, ...
         'Color', profile_colors(k,:), ...
         'LineStyle', profile_styles{k}, ...
         'LineWidth', 1.8);

end

xlabel('Methanol mass fraction [-]');
ylabel('Vertical position [cm]');

title('Molecular diffusion');

legend(labels_diff, 'Location', 'southeast');

xlim([0 1]);
xticks(0:0.1:1);

ylim([0 p.H*100]);
yticks(linspace(0, p.H*100, 8));

grid on;
box on;

hold off;


%% Methanol top - diffusion and natural convection

ax4 = nexttile;
hold on;

for k = 1:length(times_conv)

    w_profile = interp1(t, w_top_conv, ...
                        times_conv(k), 'linear');

    plot(w_profile, p.z*100, ...
         'Color', profile_colors(k,:), ...
         'LineStyle', profile_styles{k}, ...
         'LineWidth', 1.8);

end

xlabel('Methanol mass fraction [-]');
ylabel('Vertical position [cm]');

title('Diffusion and natural convection');

legend(labels_conv, 'Location', 'southeast');

xlim([0 1]);
xticks(0:0.1:1);

ylim([0 p.H*100]);
yticks(linspace(0, p.H*100, 8));

grid on;
box on;

hold off;

sgtitle('Evolution of methanol concentration profiles', ...
        'Color', 'k', ...
        'FontWeight', 'bold');


%% Calculate 95% mixing times

t95 = NaN(4,1);

fprintf('\n95%% HOMOGENEITY MIXING TIMES\n');
fprintf('----------------------------------------\n');

for k = 1:4

    j = find(HI_all(:,k) >= 95, 1, 'first');

    if ~isempty(j)

        if j == 1

            t_cross = t(1);

        else

            % Homogeneity immediately before and after 95%

            HI1 = HI_all(j-1,k);
            HI2 = HI_all(j,k);

            % Corresponding simulation times

            t1 = t(j-1);
            t2 = t(j);

            % Linear interpolation to estimate crossing time

            t_cross = t1 + ...
                (95 - HI1)/(HI2 - HI1) * (t2 - t1);

        end

        % Store mixing time in days

        t95(k) = t_cross / 86400;

        fprintf('\n%s\n', case_names{k});

        fprintf('  Days:    %.6f\n', t_cross/86400);
        fprintf('  Hours:   %.4f\n', t_cross/3600);
        fprintf('  Minutes: %.4f\n', t_cross/60);

    else

        fprintf('\n%s: Not reached\n', case_names{k});

    end

end


%% Calculate mixing acceleration factor

fprintf('\nMIXING ACCELERATION\n');
fprintf('----------------------------------------\n');

if isfinite(t95(1)) && isfinite(t95(3)) && t95(3) > 0

    acceleration_factor = t95(1) / t95(3);

    fprintf('Methanol top configuration: %.2f times faster\n', ...
            acceleration_factor);

end


%% Verify mass conservation

fprintf('\nMASS CONSERVATION CHECK\n');
fprintf('----------------------------------------\n');

for k = 1:4

    w_mean = mean(solutions{k}, 2);

    conservation_error = ...
        max(abs(w_mean - w_mean(1)));

    fprintf('%s\n', case_names{k});

    fprintf('  Initial mean: %.8f\n', w_mean(1));

    fprintf('  Final mean:   %.8f\n', w_mean(end));

    fprintf('  Maximum error: %.3e\n\n', ...
            conservation_error);

end


%% Verify stable configuration

stable_error = max(abs( ...
    w_bottom_conv(:) - w_bottom_diff(:)));

fprintf('\nSTABLE CONFIGURATION CHECK\n');
fprintf('----------------------------------------\n');

fprintf('Maximum concentration difference: %.3e\n', ...
        stable_error);


%% Verify diffusion symmetry

symmetry_error = max(abs( ...
    w_top_diff - fliplr(w_bottom_diff)), [], 'all');

fprintf('\nDIFFUSION SYMMETRY CHECK\n');
fprintf('----------------------------------------\n');

fprintf('Maximum symmetry error: %.3e\n', ...
        symmetry_error);


%% Verify concentration bounds

fprintf('\nCONCENTRATION BOUNDS\n');
fprintf('----------------------------------------\n');

for k = 1:4

    fprintf('%s\n', case_names{k});

    fprintf('  Minimum: %.8f\n', ...
            min(solutions{k}(:)));

    fprintf('  Maximum: %.8f\n\n', ...
            max(solutions{k}(:)));

end


%% Disable figure interactions

figures = [fig1, fig2];

for k = 1:numel(figures)

    fig = figures(k);

    % Disable interactive figure modes

    zoom(fig, 'off');
    pan(fig, 'off');
    rotate3d(fig, 'off');
    datacursormode(fig, 'off');
    brush(fig, 'off');
    plotedit(fig, 'off');

    % Disable axes interactions

    axes_handles = findall(fig, 'Type', 'axes');

    for j = 1:numel(axes_handles)

        ax = axes_handles(j);

        disableDefaultInteractivity(ax);

        ax.Toolbar.Visible = 'off';

        ax.XLimMode = 'manual';
        ax.YLimMode = 'manual';

    end

    % Prevent selection of plotted lines

    line_handles = findall(fig, 'Type', 'line');

    set(line_handles, ...
        'HitTest', 'off', ...
        'PickableParts', 'none');

    % Prevent accidental legend movement

    legend_handles = findall(fig, 'Type', 'legend');

    set(legend_handles, ...
        'HitTest', 'off', ...
        'PickableParts', 'none');

end