%%  DATA ANALYSIS - WEC-Sim, PTO condition: R = 1.0 ohm (R1)
%   Reads the 5 WEC-Sim runs of this case and computes the relative-motion
%   RAOs (position, velocity, acceleration), the mechanical power and the
%   electrical (load) power, P_load = eta_PTO * P_mech.
%   Run it from this folder (the one that contains the 5 case folders).

close all
clear all
clc

%%  INPUT DATA
basePath = fileparts(mfilename('fullpath'));

conditions = {'R1_w24_h011', ...
              'R1_w28_h024', ...
              'R1_w32_h012', ...
              'R1_w36_h019', ...
              'R1_w40_h015'};

w       = [2.4 2.8 3.2 3.6 4.0];          % [rad/s]
H       = [0.111 0.240 0.122 0.187 0.154];  % [m] measured wave height
zeta    = 0.5.*H;                                  % [m] wave amplitude
B_PTO   = [68.5 62.8 56.7 50.5 46.9];       % [N·s/m] PTO damping used in each run
eta_PTO = [0.138 0.137 0.154 0.181 0.199];  % [-] P_load / P_mech

rampTime = 30;   % [s] same as simu.rampTime

n = length(conditions);
R1_pos = zeros(1,n); R1_vel = zeros(1,n); R1_acc = zeros(1,n); R1_pow = zeros(1,n);

for i = 1:n
    cond = conditions{i};
    filePath = fullfile(basePath, cond, 'output', 'ECO_RM_WEC_SD_matlabWorkspace.mat');
    fprintf('Loading: %s\n', cond);
    S = load(filePath, 'output');

    %  PTO heave data (column 3) = relative motion float - spar
    t   = S.output.ptos(1).time(:);
    pos = S.output.ptos(1).position(:,3);
    vel = S.output.ptos(1).velocity(:,3);
    acc = S.output.ptos(1).acceleration(:,3);
    pow = S.output.ptos(1).powerInternalMechanics(:,3);

    %  Store time series in a named variable (e.g. R1_w24_h011)
    eval([cond ' = [t pos vel acc pow];']);

    %  Steady state (after the ramp)
    idx = t >= rampTime;
    [pks,~] = findpeaks(abs(pos(idx)));  R1_pos(i) = mean(pks);
    [pks,~] = findpeaks(abs(vel(idx)));  R1_vel(i) = mean(pks);
    [pks,~] = findpeaks(abs(acc(idx)));  R1_acc(i) = mean(pks);
    R1_pow(i) = abs(mean(pow(idx)));
end

%%  NORMALIZED RESULTS (per unit wave amplitude zeta)
R1_pos_norm  = R1_pos ./ zeta;          % |xi_rel|/zeta        [m/m]
R1_vel_norm  = R1_vel ./ zeta;          % |xi_rel_dot|/zeta    [(m/s)/m]
R1_acc_norm  = R1_acc ./ zeta;          % |xi_rel_ddot|/zeta   [(m/s^2)/m]

R1_Pmech      = R1_pow;                 % [W]
R1_Pmech_norm = R1_Pmech ./ zeta.^2;    % [W/m^2]
R1_Pload      = eta_PTO .* R1_Pmech;    % [W]  electrical power on the load
R1_Pload_norm = R1_Pload ./ zeta.^2;    % [W/m^2]

%%  SUMMARY TABLE
T = table(w(:), 100*H(:), B_PTO(:), eta_PTO(:), R1_pos(:), R1_pos_norm(:), ...
          R1_vel_norm(:), R1_acc_norm(:), R1_Pmech(:), R1_Pmech_norm(:), ...
          R1_Pload(:), R1_Pload_norm(:), ...
    'VariableNames', {'w','H_cm','B_PTO','eta_PTO','xi_rel','xi_rel_norm', ...
                      'vel_norm','acc_norm','P_mech','P_mech_norm','P_load','P_load_norm'});
disp(T)

%%  SAVE DATA
save(fullfile(basePath,'WECSIM_vectors_R1'), conditions{:})
save(fullfile(basePath,'WECSIM_values_R1'), ...
     'R1_pos','R1_pos_norm','R1_vel','R1_vel_norm','R1_acc','R1_acc_norm', ...
     'R1_Pmech','R1_Pmech_norm','R1_Pload','R1_Pload_norm', ...
     'H','zeta','w','B_PTO','eta_PTO','T')
