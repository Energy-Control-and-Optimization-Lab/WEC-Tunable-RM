%% DDLG bench model quick start (run from project root)
% Requirements: MATLAB, Simulink, WEC-Sim/PTO-Sim on MATLAB path.
% Core calibration valid for 1.6 <= omega <= 4.0 rad/s.

omega = 4.0;     % rad/s
Rload = 1.0;     % Ohm
result = DDLG_run_case(Rload,omega);
disp(result(:,{'Omega','Rload','Kf','Bfric','P_mech', ...
    'P_res','P_coil','P_loss','Eta_gen_pct','Power_balance_residual'}));
