
%% =========================================================
% DDLG BENCH TEST — SIMULATION ANALYSIS
% Frequency: 3.56 rad/s | Load: 1 Ohm
% =========================================================

%% 1. EXTRACT SIMULATION DATA

t = out.vel_sim.Time;

v = out.vel_sim.Data;
F = out.force_sim.Data;

Vabc = out.Vabc_sim.Data;
Iabc = out.Iabc_sim.Data;

% Ensure correct dimensions
v = v(:);
F = F(:);

%% 2. SELECT STEADY-STATE DATA

idx = t >= 2;

v = v(idx);
F = F(idx);
Vabc = Vabc(idx,:);
Iabc = Iabc(idx,:);

%% 3. VOLTAGE AND CURRENT

V_rms_phase = sqrt(mean(Vabc.^2, 1));
I_rms_phase = sqrt(mean(Iabc.^2, 1));

%% 4. POWER CALCULATIONS

% Mechanical power absorbed by the generator
P_mech = mean(-F .* v);

% Electrical power delivered to external load
P_res = mean(Rload * sum(Iabc.^2, 2));

% Copper losses in winding resistance
P_coil = mean(R_wind * sum(Iabc.^2, 2));

% Mechanical/friction losses
P_loss = mean(B_fric * v.^2);

%% 5. PTO DAMPING COEFFICIENTS

v2_mean = mean(v.^2);

B_PTO      = P_mech / v2_mean;
B_PTOres   = P_res / v2_mean;
B_PTOcoil  = P_coil / v2_mean;

B_PTOel    = B_PTOres + B_PTOcoil;
B_PTOloss  = P_loss / v2_mean;

%% 6. GENERATOR EFFICIENCY

eta_gen = 100 * P_res / P_mech;

%% 7. DISPLAY RESULTS

fprintf('\n--- SIMULATION RESULTS ---\n');

fprintf('Vrms phase A  = %.4f V\n', V_rms_phase(1));
fprintf('Irms phase A  = %.4f A\n', I_rms_phase(1));

fprintf('P_mech        = %.4f W\n', P_mech);
fprintf('P_res         = %.4f W\n', P_res);
fprintf('P_coil        = %.4f W\n', P_coil);
fprintf('P_loss        = %.4f W\n', P_loss);

fprintf('B_PTO         = %.4f N*s/m\n', B_PTO);
fprintf('B_PTOel       = %.4f N*s/m\n', B_PTOel);
fprintf('B_PTOloss     = %.4f N*s/m\n', B_PTOloss);

fprintf('eta_gen       = %.2f %%\n', eta_gen);


%% 8. THREE-PHASE VOLTAGE AND POWER COMPARISON

% RMS voltage and current for each phase
V_rms = sqrt(mean(Vabc.^2, 1));
I_rms = sqrt(mean(Iabc.^2, 1));

% Average load power for each phase
P_phase = Rload * mean(Iabc.^2, 1);

% Total three-phase power
P_total = sum(P_phase);

fprintf('\n--- THREE-PHASE COMPARISON ---\n');

for k = 1:3
    fprintf('Phase %d: Vrms = %.4f V, Irms = %.4f A, Power = %.4f W\n', ...
        k, V_rms(k), I_rms(k), P_phase(k));
end

fprintf('\nTotal three-phase power = %.4f W\n', P_total);

%% 9. COMPARE WITH EXPERIMENTAL SINGLE COIL

V_exp = 0.3107;   % [V] experimental RMS voltage
P_exp = 0.0966;   % [W] experimental load power

fprintf('\n--- EXPERIMENTAL COMPARISON ---\n');

fprintf('Experimental single-coil Vrms = %.4f V\n', V_exp);
fprintf('Experimental single-coil power = %.4f W\n', P_exp);

fprintf('Simulated three-phase total power = %.4f W\n', P_total);

fprintf('Voltage error phase A = %.2f %%\n', ...
    100 * (V_rms(1) - V_exp) / V_exp);

fprintf('Total power error = %.2f %%\n', ...
    100 * (P_total - P_exp) / P_exp);
