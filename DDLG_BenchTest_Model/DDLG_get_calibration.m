
function [K_f, B_fric, B_PTO_ref] = DDLG_get_calibration(omega)
% DDLG frequency-dependent calibration
%
% Source: November 2026 bench-testing report
%
% Uses piecewise linear interpolation.
% Valid frequency range: 1.6 to 4.0 rad/s
%
% B_PTO_ref is measured total PTO damping at Rload = 2.2 Ohm.
% It is for comparison only, NOT an additional model input.

%% 1. ORIGINAL EXPERIMENTAL CALIBRATION

omega_data = [1.6 2.0 2.4 2.8 3.2 3.6 4.0];

Kf_data = [4.7114 5.4874 5.9890 6.1473 ...
           6.1959 6.2905 6.3467];

Bfric_data = [59.5 51.6 48.6 44.7 ...
              38.3 31.3 27.3];

Bpto_ref_data = [66.3 61.4 58.3 55.6 ...
                 49.3 42.6 39.3];

%% 2. CHECK INPUT FREQUENCY

validateattributes(omega, {'numeric'}, ...
    {'scalar','real','finite','positive'});

if omega < min(omega_data) || omega > max(omega_data)
    error('Frequency must be between 1.6 and 4.0 rad/s.');
end

%% 3. INTERPOLATE PARAMETERS

K_f = interp1(omega_data, Kf_data, omega, 'linear');

B_fric = interp1(omega_data, Bfric_data, omega, 'linear');

B_PTO_ref = interp1(omega_data, Bpto_ref_data, ...
                    omega, 'linear');

end
