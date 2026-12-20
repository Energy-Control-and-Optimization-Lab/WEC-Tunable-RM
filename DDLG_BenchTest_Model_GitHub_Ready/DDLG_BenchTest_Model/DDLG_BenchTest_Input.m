
%% =========================================================
% DDLG BENCH TEST — INPUT PARAMETERS
% Standalone direct-drive linear generator model
% ==========================================================

%% 1. BENCH TEST CONDITIONS 

omega_test = 4;       % [rad/s] mechanical oscillation frequency
stroke     = 0.15;       % [m] total end-to-end stroke
Rload      = 1;        % [Ohm] external load resistance

% Derived translator motion (assumed sinusoidal)
A       = stroke/2;            % [m] displacement amplitude from RAO/BEM
v_amp   = A * omega_test;      % [m/s] velocity amplitude
T_test  = 2*pi / omega_test;   % [s] oscillation period


%% 2. GENERATOR PHYSICAL PARAMETERS

tau_p  = 0.0531;       % [m] estimated magnetic pole pitch
N      = 560;          % [-] effective coil turns
Br     = 1.48;         % [T] residual magnetic flux density (N52 grade)
Dcoil  = 0.0574;       % [m] coil inner diameter
Dmag   = 0.0508;       % [m] magnet diameter
R_wind = 1.1;          % [Ohm] one coil
L_wind = 0.013;        % [H] estimated series inductance

% B_fric = 35.432;     FROM OLD VERSION % [N*s/m] experimental mean mechanical friction
% K_f = 3.7501;        FROM OLD VERSION % experimentaly measured mean force constant
% NEW: Frequency-dependent calibration
[K_f, B_fric, B_PTO_ref] = DDLG_get_calibration(omega_test);   % using look up table - real experimental values

% Magnetic geometry estimates
R_int    = Dcoil / 2;
R_iman   = Dmag / 2;
g_gap    = R_int - R_iman;
k_g      = R_iman / (R_iman + g_gap);
k_fringe = 0.75;


%% 3. ELECTROMAGNETIC PARAMETER CALCULATION

A_pole    = pi * R_iman^2;
Phi_max   = k_fringe * k_g * Br * A_pole;
                     
% Method 1: Theoretical estimate from magnetic geometry
lambda_fd_theory = N * Phi_max;
K_f_theory = (pi / tau_p) * lambda_fd_theory;

% Method 2: Experimental estimate from PTO damping
R_total = R_wind + Rload;
tau_e = L_wind / R_total;
B_em = K_f^2 / R_total;            % electrical damping (coil + resistor)
lambda_fd = K_f * tau_p / pi;
B_PTO_pred = B_em + B_fric;        % Experimental total mech. PTO damping
eta_ideal  = Rload / R_total;

%% 4. PARAMETERS USED BY DDLG SIMULINK BLOCKS

% Plain structure avoids requiring the full WEC-Sim
% input-file initialization for standalone testing.

ptoSim = ptoSimClass('ddLinearGen');
ptoSim(1).directLinearGenerator.Rs          = R_wind;
ptoSim(1).directLinearGenerator.Ls          = L_wind;
ptoSim(1).directLinearGenerator.Rload       = -Rload;
ptoSim(1).directLinearGenerator.Bfric       = -B_fric;
ptoSim(1).directLinearGenerator.tau_p       = tau_p;
ptoSim(1).directLinearGenerator.lambda_fd   = lambda_fd;
ptoSim(1).directLinearGenerator.theta_d_0   = 0;
ptoSim(1).directLinearGenerator.lambda_sq_0 = 0;
ptoSim(1).directLinearGenerator.lambda_sd_0 = lambda_fd;


%% 5. SIMULATION SETTINGS

sim_time = 10;          % [s] match experimental recording
dt       = 0.00025;     % [s] initial maximum step size

simu.dtOut = dt;

%% 6. DISPLAY PARAMETERS

% fprintf('\n--- DDLG BENCH TEST ---\n');
% fprintf('Frequency          = %.2f rad/s\n', omega_test);
% fprintf('Period             = %.3f s\n', T_test);
% fprintf('Stroke             = %.3f m\n', stroke);
% fprintf('Velocity amplitude = %.4f m/s\n', v_amp);
% fprintf('External load      = %.2f Ohm\n', Rload);
% 
% fprintf('\n--- GENERATOR PARAMETERS ---\n');
% fprintf('Winding resistance = %.3f Ohm\n', R_wind);
% fprintf('Winding inductance = %.4f H\n', L_wind);
% fprintf('Force constant     = %.3f N/A\n', K_f);
% fprintf('Flux linkage       = %.4f Wb\n', lambda_fd);
% fprintf('Electrical tau     = %.6f s\n', tau_e);
% fprintf('Estimated damping  = %.2f N*s/m\n', B_em);
% fprintf('Ideal load fraction= %.2f %%\n', eta_ideal*100);
% 
% 
% fprintf('\n--- THEORETICAL VS EXPERIMENTAL ---\n');
% fprintf('Theoretical lambda_fd  = %.4f Wb\n', lambda_fd_theory);
% fprintf('Experimental lambda_fd = %.4f Wb\n', lambda_fd);
% fprintf('Theoretical K_f        = %.3f N/A\n', K_f_theory);
% fprintf('Experimental K_f       = %.3f N/A\n', K_f);
