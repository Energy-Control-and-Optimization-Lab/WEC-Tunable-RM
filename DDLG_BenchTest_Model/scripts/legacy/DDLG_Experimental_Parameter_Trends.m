%% DDLG EXPERIMENTAL PARAMETER TRENDS
% Reads the trial-level CSV, averages repeated trials, and computes
% effective K_f and residual loss damping for each load and frequency.
% This is a descriptive calibration study, NOT predictive validation.

clearvars -except out ptoSim simu
clc

%% 1. SETTINGS
csvFile = 'results_pto_20261120_151251(Trials).csv';
Rs = 1.1;             % [ohm] one physical coil, nominal
TauPole = 0.0531;     % [m] magnetic pole pitch, for equivalent lambda_fd

%% 2. IMPORT EXPERIMENTAL TRIALS
% Row 1 = column names; row 2 = units, not experimental data.
opts = detectImportOptions(csvFile, 'Delimiter', ',');
opts.DataLines = [3 Inf];
opts = setvartype(opts, ...
    {'R_ohm','Omega','B_PTO','B_PTOel','B_PTOloss', ...
     'P_mech','P_res','P_coil','P_loss'}, 'double');
T = readtable(csvFile, opts);

% Exclude rotor-only and open-circuit runs; analyze finite resistive loads.
valid = isfinite(T.R_ohm) & T.R_ohm > 0 & T.R_ohm < 100 & ...
        isfinite(T.Omega) & isfinite(T.B_PTO) & ...
        isfinite(T.B_PTOel) & isfinite(T.B_PTOloss);
T = T(valid, :);

% Group repeated trials by load and nominal frequency; the speed label
% W0-W3 is used because it is consistent across all experimental trials.
[G, speed, Rload] = findgroups(string(T.Speed), T.R_ohm);

%% 3. MEAN OF TRIALS FOR EACH OPERATING CONDITION
nTrials = splitapply(@numel, T.R_ohm, G);
omega   = splitapply(@mean, T.Omega, G);
Bmech   = splitapply(@mean, T.B_PTO, G);
Bel     = splitapply(@mean, T.B_PTOel, G);
Bfric   = splitapply(@mean, T.B_PTOloss, G);
Pmech   = splitapply(@mean, T.P_mech, G);
Pres    = splitapply(@mean, T.P_res, G);
Pcoil   = splitapply(@mean, T.P_coil, G);
Ploss   = splitapply(@mean, T.P_loss, G);

% Alternative consistency check from measured mean PTO damping.
Bfric_check = Bmech - Bel;

%% 4. DERIVED EFFECTIVE PARAMETERS
Rtotal = Rs + Rload;
Keff = sqrt(max(Bel,0) .* Rtotal);     % [N/A] quasi-static model-equivalent
lambda_equiv = Keff .* TauPole / pi;  % [Wb] model-equivalent linkage
eta_resistive = 100 * Rload ./ Rtotal; % [%] copper/load split ONLY
eta_mech_to_load = 100 * Pres ./ Pmech;

%% 5. RESULT TABLE
Results = table(speed, omega, Rload, nTrials, Bmech, Bel, Bfric, ...
    Keff, lambda_equiv, Pmech, Pres, Pcoil, Ploss, ...
    eta_resistive, eta_mech_to_load, Bfric_check, ...
    'VariableNames', {'Speed','Omega_rad_s','Rload_Ohm','N_trials', ...
    'B_PTO_mech','B_PTO_el','B_fric_residual', ...
    'K_eff_N_per_A','Lambda_equiv_Wb', ...
    'P_mech_W','P_load_W','P_copper_W','P_loss_W', ...
    'Eta_resistive_pct','Eta_mech_load_pct','B_fric_balance_check'});
Results = sortrows(Results, {'Omega_rad_s','Rload_Ohm'});

disp('--- DDLG EXPERIMENTAL PARAMETERS BY FREQUENCY AND LOAD ---');
disp(Results(:, {'Speed','Omega_rad_s','Rload_Ohm','N_trials', ...
    'B_PTO_mech','B_PTO_el','B_fric_residual','K_eff_N_per_A'}));

fprintf('Max damping balance residual: %.3g N*s/m\n', ...
    max(abs(Results.B_fric_residual - Results.B_fric_balance_check)));

writetable(Results, 'DDLG_Experimental_Parameter_Table.csv');

%% 6. PLOTS
figure('Name','DDLG experimental parameter trends', 'Color','w');
tiledlayout(2,1,'TileSpacing','compact');
speeds = unique(Results.Speed, 'stable');

nexttile;
hold on;
for k = 1:numel(speeds)
    rows = Results.Speed == speeds(k);
    plot(Results.Rload_Ohm(rows), Results.K_eff_N_per_A(rows), ...
         '-o', 'LineWidth',1.5, ...
         'DisplayName',sprintf('%.2f rad/s',mean(Results.Omega_rad_s(rows))));
end
hold off;
grid on;
xlabel('External load resistance R_L (ohm)');
ylabel('Inferred K_{eff} (N/A)');
title('Effective force constant from measured electromagnetic damping');
legend('Location','best');

nexttile;
hold on;
for k = 1:numel(speeds)
    rows = Results.Speed == speeds(k);
    plot(Results.Rload_Ohm(rows), Results.B_fric_residual(rows), ...
         '-o', 'LineWidth',1.5, ...
         'DisplayName',sprintf('%.2f rad/s',mean(Results.Omega_rad_s(rows))));
end
hold off;
grid on;
xlabel('External load resistance R_L (ohm)');
ylabel('Residual damping B_{PTO,loss} (N s/m)');
title('Experimentally inferred residual loss damping');
legend('Location','best');

% exportgraphics(gcf, 'DDLG_Experimental_Parameter_Trends.png', 'Resolution', 200);

fprintf('\nSaved: DDLG_Experimental_Parameter_Table.csv\n');
fprintf('Saved: DDLG_Experimental_Parameter_Trends.png\n');
fprintf(['NOTE: K_eff is inferred from the quasi-static damping model. ', ...
         'B_fric is residual loss damping, not separately measured friction.\n']);
