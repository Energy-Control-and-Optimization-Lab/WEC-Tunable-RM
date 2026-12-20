
%% DDLG BATCH COMPARISON
% Fixed calibrated generator parameters, multiple frequencies and loads.
%
% Required:
% DDLG_run_case.m
% DDLG_BenchTest_Input.m
% DDLG_BenchTest.slx
% results_pto_20261120_151251(Trials).csv

clearvars;
clc;

%% 0. SIMULATION SETTINGS

% %%% CHANGED: Test all four experimental frequencies
omega_list = [3.5605 6.7021 9.6342 12.5660];

% Same five experimental load resistances
loads = [1 1.5 2.2 3.3 4.7];

% %%% NEW: Engineering acceptance tolerances
tol_Pmech = 0.10;    % 10% relative
tol_Pres  = 0.10;    % 10% relative
tol_eta   = 0.10;    % 10% relative
tol_Bpto  = 0.10;    % 10% relative
tol_Bel   = 0.10;    % 10% relative

% %%% NEW: Output folder
outputFolder = 'DDLG_Batch_FourFrequencies';

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%% 1. READ EXPERIMENTAL DATA

% %%% CHANGED: Read the CSV once, before simulations

csvFile = 'results_pto_20261120_151251(Trials).csv';

opts = detectImportOptions(csvFile);
opts.DataLines = [3 Inf];

numVars = {'R_ohm','Omega','Vrms','Irms','P_mech', ...
           'P_res','P_coil','P_loss','B_PTO', ...
           'B_PTOel','B_PTOloss','eta_gen'};

opts = setvartype(opts,numVars,'double');

ExpRaw = readtable(csvFile,opts);

%% 2. RUN ALL FREQUENCIES AND LOADS

% %%% NEW: Collect data across all 20 operating conditions

AllResults = table();
AllSim = table();

for i = 1:numel(omega_list)

    omega = omega_list(i);

    fprintf('\n====================================\n');
    fprintf('FREQUENCY = %.4f rad/s\n',omega);
    fprintf('====================================\n');

    %% 2.1 RUN SIMULINK MODEL

    simRows = cell(numel(loads),1);

    for k = 1:numel(loads)

        fprintf('\nRunning %d/%d: omega=%.4f, Rload=%.2f\n', ...
            k,numel(loads),omega,loads(k));

        simRows{k} = DDLG_run_case(loads(k),omega);

    end

    Sim = vertcat(simRows{:});

    %% 2.2 EXTRACT EXPERIMENTAL DATA

    Exp = table('Size',[numel(loads) 12], ...
        'VariableTypes',repmat({'double'},1,12), ...
        'VariableNames', ...
        {'Rload','Omega','Vrms','Irms', ...
         'P_mech','P_res','P_coil','P_loss', ...
         'B_PTO','B_PTOel','B_PTOloss','Eta_gen_pct'});

    for k = 1:numel(loads)

        idx = isfinite(ExpRaw.R_ohm) & ...
              abs(ExpRaw.R_ohm-loads(k)) < 0.001 & ...
              isfinite(ExpRaw.Omega) & ...
              abs(ExpRaw.Omega-omega) < 0.15 & ...
              isfinite(ExpRaw.P_res);

        assert(any(idx), ...
            'No experimental data for omega=%.3f, Rload=%.2f', ...
            omega,loads(k));

        E = ExpRaw(idx,:);

        Exp.Rload(k) = loads(k);
        Exp.Omega(k) = mean(E.Omega,'omitnan');
        Exp.Vrms(k) = mean(E.Vrms,'omitnan');
        Exp.Irms(k) = mean(E.Irms,'omitnan');
        Exp.P_mech(k) = mean(E.P_mech,'omitnan');
        Exp.P_res(k) = mean(E.P_res,'omitnan');
        Exp.P_coil(k) = mean(E.P_coil,'omitnan');
        Exp.P_loss(k) = mean(E.P_loss,'omitnan');
        Exp.B_PTO(k) = mean(E.B_PTO,'omitnan');
        Exp.B_PTOel(k) = mean(E.B_PTOel,'omitnan');
        Exp.B_PTOloss(k) = mean(E.B_PTOloss,'omitnan');

        % CSV efficiency stored as a decimal fraction
        Exp.Eta_gen_pct(k) = ...
            100*mean(E.eta_gen,'omitnan');

    end

    %% 3. COMPARE MODEL WITH EXPERIMENT

    % %%% NEW: RMS velocity benchmark
    % Sinusoidal stroke is prescribed at 0.15 m peak-to-peak.
    % This is NOT independently measured experimental velocity.

    stroke = 0.15;
    A = stroke/2;

    Vrel_ref_RMS = ...
        (A*omega/sqrt(2))*ones(numel(loads),1);

    % %%% CHANGED: Include frequency, velocity and efficiency errors

    Results = table( ...
        repmat(omega,numel(loads),1), ...
        loads(:), ...
        Sim.Kf, ...
        Sim.Bfric, ...
        Exp.P_mech,Sim.P_mech, ...
        Exp.P_res,Sim.P_res, ...
        Exp.Eta_gen_pct,Sim.Eta_gen_pct, ...
        Exp.B_PTO,Sim.B_PTO, ...
        Exp.B_PTOel,Sim.B_PTOel, ...
        Vrel_ref_RMS,Sim.Vrel_RMS, ...
        Exp.B_PTOloss,Sim.B_PTOloss, ...
        Exp.Vrms,Sim.Veq_RMS, ...
        'VariableNames', ...
        {'Omega','Rload','Kf_model','Bfric_model', ...
         'Pmech_exp','Pmech_sim', ...
         'Pload_exp','Pload_sim', ...
         'Eta_exp_pct','Eta_sim_pct', ...
         'Bpto_exp','Bpto_sim', ...
         'Bel_exp','Bel_sim', ...
         'Vrel_ref_RMS','Vrel_sim_RMS', ...
         'Bloss_exp','Bloss_sim', ...
         'Vrms_exp','Veq_sim'});

    % %%% NEW: Prediction errors

    Results.Pmech_error_W = ...
        Sim.P_mech - Exp.P_mech;

    Results.Pload_error_W = ...
        Sim.P_res - Exp.P_res;

    Results.Pload_error_pct = ...
        100*(Sim.P_res-Exp.P_res)./Exp.P_res;

    Results.Eta_error_pp = ...
        Sim.Eta_gen_pct-Exp.Eta_gen_pct;

    Results.Bpto_error_pct = ...
        100*(Sim.B_PTO-Exp.B_PTO)./Exp.B_PTO;

    Results.Bel_error_pct = ...
        100*(Sim.B_PTOel-Exp.B_PTOel)./Exp.B_PTOel;

    %% 3.1 CHECK ACCEPTANCE TOLERANCES

    % %%% NEW: Logical pass/fail checks

    pass_Pmech = ...
    abs(Results.Pmech_error_W) <= ...
    tol_Pmech * abs(Exp.P_mech);

    pass_Pres = ...
    abs(Results.Pload_error_W) <= ...
    tol_Pres * abs(Exp.P_res);

    pass_eta = ...
        abs(Results.Eta_error_pp) <= ...
        tol_eta*abs(Exp.Eta_gen_pct);

    pass_Bpto = ...
        abs(Sim.B_PTO-Exp.B_PTO) <= ...
        tol_Bpto*abs(Exp.B_PTO);

    pass_Bel = ...
        abs(Sim.B_PTOel-Exp.B_PTOel) <= ...
        tol_Bel*abs(Exp.B_PTOel);

    Results.Pass_Pmech = pass_Pmech;
    Results.Pass_Pload = pass_Pres;
    Results.Pass_Eta = pass_eta;
    Results.Pass_Bpto = pass_Bpto;
    Results.Pass_Bel = pass_Bel;

    %% 3.2 STORE RESULTS

    AllResults = [AllResults; Results];
    AllSim = [AllSim; Sim];

    disp(Results);

    %% 4. PLOTTING

    % %%% CHANGED: Six-panel figure

    fig = figure( ...
        'Color','w', ...
        'Name',sprintf('DDLG Comparison - %.2f rad/s',omega), ...
        'Position',[100 100 1500 800]);

    tiledlayout(2,3, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    % Plot 1: Mechanical power
    nexttile;

    plotComparison(loads,Exp.P_mech,Sim.P_mech, ...
        tol_Pmech,'relative', ...
        'Absorbed mechanical power (W)', ...
        'Mechanical power');

    % Plot 2: Load electrical power
    nexttile;

    plotComparison(loads,Exp.P_res,Sim.P_res, ...
        tol_Pres,'relative', ...
        'Load electrical power (W)', ...
        'Electrical power');

    % Plot 3: Generator efficiency
    nexttile;

    plotComparison(loads,Exp.Eta_gen_pct,Sim.Eta_gen_pct, ...
        tol_eta,'relative', ...
        'Generator efficiency (%)', ...
        'Mechanical-to-load efficiency');

    % Plot 4: Total PTO damping
    nexttile;

    plotComparison(loads,Exp.B_PTO,Sim.B_PTO, ...
        tol_Bpto,'relative', ...
        'Total PTO damping (N s/m)', ...
        'Total PTO damping');

    % Plot 5: Electrical PTO damping
    nexttile;

    plotComparison(loads,Exp.B_PTOel,Sim.B_PTOel, ...
        tol_Bel,'relative', ...
        'Electrical PTO damping (N s/m)', ...
        'Electrical PTO damping');

    % %%% NEW: Figure title
    sgtitle(sprintf( ...
        'DDLG Experimental vs Simulated | \\omega = %.2f rad/s', ...
        omega),'FontWeight','bold');

    drawnow;

    %% 5. SAVE FIGURE

    % %%% NEW: Save an editable MATLAB figure
    % PNG exporting deliberately excluded.

    figName = sprintf('DDLG_Comparison_omega_%.2f.fig',omega);

    savefig(fig,fullfile(outputFolder,figName));

    %% 6. PRINT TOLERANCE SUMMARY

    % %%% NEW

    fprintf('\n--- TOLERANCE SUMMARY: %.2f rad/s ---\n',omega);

    fprintf('Mechanical power:     %d/%d within tolerance\n', ...
        sum(pass_Pmech),numel(loads));

    fprintf('Electrical power:     %d/%d within tolerance\n', ...
        sum(pass_Pres),numel(loads));

    fprintf('Generator efficiency: %d/%d within tolerance\n', ...
        sum(pass_eta),numel(loads));

    fprintf('Total PTO damping:    %d/%d within tolerance\n', ...
        sum(pass_Bpto),numel(loads));

    fprintf('Electrical damping:   %d/%d within tolerance\n', ...
        sum(pass_Bel),numel(loads));

end

%% 7. SAVE ALL EXPERIMENTAL COMPARISONS

% %%% CHANGED: One combined CSV across all frequencies

writetable(AllResults, ...
    fullfile(outputFolder,'DDLG_Batch_Comparison.csv'));

writetable(AllSim, ...
    fullfile(outputFolder,'DDLG_Batch_Simulation_All_Quantities.csv'));

fprintf('\nAll 20 operating conditions completed.\n');
fprintf('Results saved in: %s\n',outputFolder);

fprintf(['NOTE: Kf and Bfric remain fixed across ', ...
         'all frequencies and loads.\n']);

fprintf(['NOTE: Velocity reference assumes sinusoidal ', ...
         'motion with 0.15 m stroke.\n']);

fprintf(['NOTE: Veq_RMS is a three-phase power-equivalent ', ...
         'voltage, not physical single-coil RMS voltage.\n']);

%% 8. LOCAL PLOTTING FUNCTION


function plotComparison(x,y_exp,y_sim,tol,tolType,yLabel,plotTitle)

    x = x(:)';
    y_exp = y_exp(:)';
    y_sim = y_sim(:)';

    hold on;

    % Calculate tolerance boundaries and legend label
    if strcmp(tolType,'absolute')

        y_upper = y_exp + tol;
        y_lower = y_exp - tol;

        % Label absolute tolerance in the plot's units
        tolLabel = sprintf('Tolerance: +/- %.3g',tol);

    elseif strcmp(tolType,'relative')

        y_upper = y_exp + tol*abs(y_exp);
        y_lower = y_exp - tol*abs(y_exp);

        % Label relative tolerance as percentage
        tolLabel = sprintf('Tolerance: +/- %.0f%%',100*tol);

    else
        error('Unknown tolerance type');
    end

    % Lightly shaded experimental tolerance band
    hBand = fill([x fliplr(x)], ...
         [y_upper fliplr(y_lower)], ...
         [0.65 0.78 0.95], ...
         'FaceAlpha',0.20, ...
         'EdgeColor','none');

    % Experimental measurements
    hExp = plot(x,y_exp,'ko-', ...
        'LineWidth',1.4, ...
        'MarkerSize',6);

    % Simulation results
    hSim = plot(x,y_sim,'s-', ...
        'LineWidth',1.4, ...
        'MarkerSize',6, ...
        'Color',[0.85 0.33 0.10]);

    grid on;

    xlabel('Load resistance (\Omega)');
    ylabel(yLabel);
    title(plotTitle);

    % Explicit legend with tolerance explanation
    legend([hExp hSim hBand], ...
        {'Measured','Simulated',tolLabel}, ...
        'Location','best', ...
        'FontSize',8);

    xlim([min(x)-0.15 max(x)+0.15]);

end
