%%  DATA ANALYSIS - WEC-Sim, PTO condition: open circuit (OC)
%   Reads the 5 WEC-Sim runs of this case and computes the relative-motion
%   RAOs (position, velocity, acceleration), the mechanical power and the
%   electrical (load) power, P_load = eta_PTO * P_mech.
%   Run it from this folder (the one that contains the 5 case folders).

close all
clear all
clc

%%  INPUT DATA
basePath = fileparts(mfilename('fullpath'));

conditions = {'OC_w24_h012', ...
              'OC_w28_h013', ...
              'OC_w32_h006', ...
              'OC_w36_h012', ...
              'OC_w40_h009'};

w       = [2.4 2.8 3.2 3.6 4.0];          % [rad/s]
H       = [0.115 0.128 0.060 0.119 0.093];  % [m] measured wave height
zeta    = 0.5.*H;                                  % [m] wave amplitude
B_PTO   = [48.6 44.7 38.3 31.3 27.3];       % [N·s/m] PTO damping used in each run
eta_PTO = [0.000 0.000 0.000 0.000 0.000];  % [-] P_load / P_mech

rampTime = 30;   % [s] same as simu.rampTime

n = length(conditions);
OC_pos = zeros(1,n); OC_vel = zeros(1,n); OC_acc = zeros(1,n); OC_pow = zeros(1,n);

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

    %  Store time series in a named variable (e.g. OC_w24_h012)
    eval([cond ' = [t pos vel acc pow];']);

    %  Steady state (after the ramp)
    idx = t >= rampTime;
    [pks,~] = findpeaks(abs(pos(idx)));  OC_pos(i) = mean(pks);
    [pks,~] = findpeaks(abs(vel(idx)));  OC_vel(i) = mean(pks);
    [pks,~] = findpeaks(abs(acc(idx)));  OC_acc(i) = mean(pks);
    OC_pow(i) = abs(mean(pow(idx)));
end

%%  NORMALIZED RESULTS (per unit wave amplitude zeta)
OC_pos_norm  = OC_pos ./ zeta;          % |xi_rel|/zeta        [m/m]
OC_vel_norm  = OC_vel ./ zeta;          % |xi_rel_dot|/zeta    [(m/s)/m]
OC_acc_norm  = OC_acc ./ zeta;          % |xi_rel_ddot|/zeta   [(m/s^2)/m]

OC_Pmech      = OC_pow;                 % [W]
OC_Pmech_norm = OC_Pmech ./ zeta.^2;    % [W/m^2]
OC_Pload      = eta_PTO .* OC_Pmech;    % [W]  electrical power on the load
OC_Pload_norm = OC_Pload ./ zeta.^2;    % [W/m^2]

%%  SUMMARY TABLE
T = table(w(:), 100*H(:), B_PTO(:), eta_PTO(:), OC_pos(:), OC_pos_norm(:), ...
          OC_vel_norm(:), OC_acc_norm(:), OC_Pmech(:), OC_Pmech_norm(:), ...
          OC_Pload(:), OC_Pload_norm(:), ...
    'VariableNames', {'w','H_cm','B_PTO','eta_PTO','xi_rel','xi_rel_norm', ...
                      'vel_norm','acc_norm','P_mech','P_mech_norm','P_load','P_load_norm'});
disp(T)

%%  SAVE DATA
save(fullfile(basePath,'WECSIM_vectors_OC'), conditions{:})
save(fullfile(basePath,'WECSIM_values_OC'), ...
     'OC_pos','OC_pos_norm','OC_vel','OC_vel_norm','OC_acc','OC_acc_norm', ...
     'OC_Pmech','OC_Pmech_norm','OC_Pload','OC_Pload_norm', ...
     'H','zeta','w','B_PTO','eta_PTO','T')
