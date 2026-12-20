%% Print 0.2 rad/s lookup grid from the seven measured nodes
omegas=(1.6:0.2:4.0)';
Kf=zeros(size(omegas)); Bfric=Kf; Bpto_ref=Kf;
for i=1:numel(omegas)
    [Kf(i),Bfric(i),Bpto_ref(i)] = DDLG_get_calibration(omegas(i));
end
disp(table(omegas,Kf,Bfric,Bpto_ref,'VariableNames', ...
    {'Omega_rad_s','Kf_N_per_A','Bfric_Ns_per_m','Bpto_ref_Ns_per_m'}));
