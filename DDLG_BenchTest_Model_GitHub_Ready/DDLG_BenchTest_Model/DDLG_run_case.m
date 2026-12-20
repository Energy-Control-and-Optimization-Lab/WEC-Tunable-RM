function row = DDLG_run_case(Rload_test, omega_test_value, modelName)
% DDLG_RUN_CASE  Run the standalone DDLG for one load and frequency.
%
% row = DDLG_run_case(2.2, 3.56)
% row = DDLG_run_case(1.0, 3.56, 'DDLG_BenchTest')
%
% PREPARATION:
%  1) Keep DDLG_BenchTest_Input.m in the MATLAB current folder/path.
%  2) Its calibrated K_f and B_fric should be FIXED values, independent
%     of current Rload and omega_test (e.g., K_f=3.7501, B_fric=35.432).
%  3) Existing To Workspace blocks must log vel_sim, force_sim,
%     Vabc_sim, Iabc_sim as Timeseries, inside SimulationOutput 'out'.
%  4) Sine Wave amplitude=v_amp, frequency=omega_test, phase=pi/2.
%
% The routine reuses the original initialization script, then OVERRIDES
% the test-specific variables in this function's simulation workspace.
% It does NOT modify the input .m file or .slx model on disk.

    if nargin < 3 || isempty(modelName)
        modelName = 'DDLG_BenchTest';
    end
    validateattributes(Rload_test, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(omega_test_value, {'numeric'}, {'scalar','real','finite','positive'});

    % Existing initialization, including geometry, ptoSim class and simu.dtOut.
    run('DDLG_BenchTest_Input.m');

    % Override ONLY test conditions; preserve calibrated K_f and B_fric.
    Rload = Rload_test;
    omega_test = omega_test_value;
    % NEW: Select calibration using the requested frequency
    [K_f, B_fric, B_PTO_ref] = DDLG_get_calibration(omega_test);
    A = stroke / 2;               % bench: 15 cm end-to-end motion
    v_amp = A * omega_test;
    T_test = 2*pi / omega_test;
    R_total = R_wind + Rload;
    tau_e = L_wind / R_total;
    B_em = K_f^2 / R_total;       % quasi-static estimate for reference
    B_PTO_pred = B_em + B_fric;
    eta_ideal = Rload / R_total;

    % Update fields actually read by the generator and its load.
    ptoSim(1).directLinearGenerator.Rload = -Rload;
    ptoSim(1).directLinearGenerator.Bfric = -B_fric;
    ptoSim(1).directLinearGenerator.lambda_fd = K_f*tau_p/pi;
    ptoSim(1).directLinearGenerator.lambda_sd_0 = K_f*tau_p/pi;

    fprintf('\n--- ACTUAL SIMULATION PARAMETERS ---\n');
    fprintf('Omega  = %.2f rad/s\n', omega_test);
    fprintf('Rload  = %.2f Ohm\n', Rload);
    fprintf('Kf     = %.4f N/A\n', K_f);
    fprintf('Bfric  = %.4f N*s/m\n', B_fric);
    fprintf('Lambda = %.6f Wb\n', K_f*tau_p/pi);

    % Keep identical initialization and numeric settings for each run.
    simIn = Simulink.SimulationInput(modelName);
    simIn = simIn.setVariable('ptoSim', ptoSim);
    simIn = simIn.setVariable('simu', simu);
    simIn = simIn.setVariable('omega_test', omega_test);
    simIn = simIn.setVariable('v_amp', v_amp);
    simIn = simIn.setVariable('Rload', Rload);
    simIn = simIn.setVariable('K_f', K_f);
    simIn = simIn.setVariable('B_fric', B_fric);
    simIn = simIn.setVariable('sim_time', sim_time);
    simIn = simIn.setModelParameter('StopTime',num2str(sim_time));

    simOut = sim(simIn);
    vTs = simOut.get('vel_sim');
    fTs = simOut.get('force_sim');
    vabcTs = simOut.get('Vabc_sim');
    iabcTs = simOut.get('Iabc_sim');

    % Align signals to common timestamps to avoid treating unequal logged
    % sample rates as simultaneous measurements.
    t = double(vTs.Time(:));
    v = double(vTs.Data(:));
    F = interp1(double(fTs.Time(:)), double(fTs.Data(:)), t, 'linear');
    Vabc = interp1(double(vabcTs.Time(:)), double(squeeze(vabcTs.Data)), t, 'linear');
    Iabc = interp1(double(iabcTs.Time(:)), double(squeeze(iabcTs.Data)), t, 'linear');
    if size(Vabc,1) ~= numel(t), Vabc = Vabc.'; end
    if size(Iabc,1) ~= numel(t), Iabc = Iabc.'; end
    assert(size(Vabc,2) == 3 && size(Iabc,2) == 3, ...
      'Expected 3-column Vabc_sim and Iabc_sim signals.');

    % Exclude first 2 seconds (same window as our earlier analyses).
    idx = t >= 2 & isfinite(v) & isfinite(F) & ...
          all(isfinite(Vabc),2) & all(isfinite(Iabc),2);
    assert(nnz(idx) >= 10, 'Insufficient valid samples after t = 2 s.');
    v=v(idx); F=F(idx); Vabc=Vabc(idx,:); Iabc=Iabc(idx,:);

    v2 = mean(v.^2);
    Vrms = sqrt(mean(Vabc.^2,1));
    Irms = sqrt(mean(Iabc.^2,1));
    Pload = Rload * mean(sum(Iabc.^2,2));
    Pcoil = R_wind * mean(sum(Iabc.^2,2));
    Ploss = B_fric * v2;
    Pmech = mean(-F.*v);
    Pelec = Pload + Pcoil;
    Bmech = Pmech/v2;
    Bel = Pelec/v2;
    Bloss = Ploss/v2;

    % Total 3-phase equivalent RMS voltage: power-equivalent only.
    Veq = sqrt(sum(Vrms.^2));

    row = table(omega_test,Rload,K_f,B_fric,A,sqrt(v2),max(abs(v)), ...
        Vrms(1),Vrms(2),Vrms(3),Veq, ...
        Irms(1),Irms(2),Irms(3), ...
        Pmech,Pload,Pcoil,Ploss, ...
        Bmech,Bel,Bloss,100*Pload/Pmech, ...
        Pmech-(Pload+Pcoil+Ploss), ...
        'VariableNames', {'Omega','Rload','Kf','Bfric','Amplitude', ...
        'Vrel_RMS','Vrel_Peak','Va_RMS','Vb_RMS','Vc_RMS','Veq_RMS', ...
        'Ia_RMS','Ib_RMS','Ic_RMS','P_mech','P_res','P_coil','P_loss', ...
        'B_PTO','B_PTOel','B_PTOloss','Eta_gen_pct','Power_balance_residual'});
end
