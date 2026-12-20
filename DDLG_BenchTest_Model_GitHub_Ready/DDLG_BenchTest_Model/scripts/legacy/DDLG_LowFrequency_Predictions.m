
%% DDLG LOW-FREQUENCY PREDICTION STUDY
% Fixed calibrated Kf and Bfric
% Frequencies: 2, 3, 4, 5 rad/s
% Loads: 1, 1.5, 2.2, 3.3, 4.7 Ohm
%
% Uses existing DDLG_run_case.m

clearvars;
clc;

%% 1. OPERATING CONDITIONS

omega_list = [2 3 4 5];          % [rad/s]
loads = [1 1.5 2.2 3.3 4.7];   % [Ohm]

outputFolder = 'DDLG_LowFrequency_Results';

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%% 2. RUN ALL SIMULATIONS

simRows = cell(numel(omega_list)*numel(loads),1);

n = 0;

for i = 1:numel(omega_list)

    omega = omega_list(i);

    for j = 1:numel(loads)

        Rload = loads(j);
        n = n + 1;

        fprintf('\nRunning %d/%d: omega = %.2f rad/s, R = %.2f Ohm\n', ...
            n,numel(simRows),omega,Rload);

        simRows{n} = DDLG_run_case(Rload,omega);

    end
end

Sim = vertcat(simRows{:});

%% 3. DISPLAY AND SAVE RESULTS

disp('--- LOW-FREQUENCY DDLG PREDICTIONS ---');
disp(Sim);

writetable(Sim,fullfile(outputFolder, ...
    'DDLG_LowFrequency_Predictions.csv'));


%% 4. PLOT RESULTS

% Five plots, with load resistance on the x-axis.
% Each line represents a different angular frequency.

fig = figure( ...
    'Color','w', ...
    'Name','DDLG Low-Frequency Predictions', ...
    'Position',[100 100 1500 800]);

tiledlayout(2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

plotNames = {'P_mech','P_res','Eta_gen_pct', ...
             'B_PTO','B_PTOel'};

plotTitles = {'Mechanical power', ...
              'Electrical power', ...
              'Mechanical-to-load efficiency', ...
              'Total PTO damping', ...
              'Electrical PTO damping'};

yLabels = {'Absorbed mechanical power (W)', ...
           'Load electrical power (W)', ...
           'Generator efficiency (%)', ...
           'Total PTO damping (N s/m)', ...
           'Electrical PTO damping (N s/m)'};

% One color for each frequency
colors = lines(numel(omega_list));

for p = 1:numel(plotNames)

    nexttile;
    hold on;

    for i = 1:numel(omega_list)

        % Select all loads for the current frequency
        idx = abs(Sim.Omega - omega_list(i)) < 0.001;

        x = Sim.Rload(idx);
        y = Sim.(plotNames{p})(idx);

        % Sort load resistance for connecting lines
        [x,order] = sort(x);
        y = y(order);

        plot(x,y,'-o', ...
            'Color',colors(i,:), ...
            'LineWidth',1.4, ...
            'MarkerSize',6, ...
            'DisplayName',sprintf('\\omega = %.0f rad/s', ...
            omega_list(i)));

    end

    grid on;

    xlabel('Load resistance R_L (\Omega)');
    ylabel(yLabels{p});
    title(plotTitles{p});

    xlim([min(loads)-0.15 max(loads)+0.15]);

    if p == 1
        legend('Location','best','FontSize',8);
    end

end

sgtitle('DDLG Low-Frequency Predictions | Fixed K_f and B_{fric}', ...
    'FontWeight','bold');

drawnow;

%% 5. SAVE FIGURE

savefig(fig,fullfile(outputFolder, ...
    'DDLG_LowFrequency_Predictions.fig'));

fprintf('\nCompleted %d simulations.\n',height(Sim));
fprintf('Results saved in: %s\n',outputFolder);
