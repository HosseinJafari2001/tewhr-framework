%% Master Entry Script — Optional MATLAB Independent Verification Suite
% Project: SUSTENET 2027 (COST Action CA24120) — TE-WHR Framework
% Runs:
%   1) verify_electrothermal_matlab.m  (12-case fsolve benchmark)
%   2) simulate_dcdc_mppt_converter.m  (3.455 kW 2-phase SiC boost + P&O MPPT)

this_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(this_dir);
addpath(this_dir);

res_dir = fullfile(repo_root, 'outputs', 'results');
fig_dir = fullfile(repo_root, 'outputs', 'figures');
if ~exist(res_dir, 'dir'), mkdir(res_dir); end
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

fprintf('=================================================================\n');
fprintf(' TE-WHR Framework — MATLAB Independent Verification Suite\n');
fprintf(' Repo root: %s\n', repo_root);
fprintf('=================================================================\n\n');

et_tbl = verify_electrothermal_matlab(repo_root);
pe_sum = simulate_dcdc_mppt_converter(repo_root);

fprintf('\n---------------- ELECTROTHERMAL BENCHMARK SUMMARY ----------------\n');
disp(et_tbl(:, {'case_id', 'material_key', 'T_hot_fluid_K', 'load_ratio_m', ...
    'T_h_K', 'T_c_K', 'P_elec_W', 'energy_residual_W'}));

fprintf('---------------- CONVERTER & MPPT SUMMARY ------------------------\n');
fprintf('  Peak converter efficiency   : %.2f%%\n', 100 * pe_sum.eta_peak);
fprintf('  Nominal (3004 W, 81.1 V)    : %.2f%%\n', 100 * pe_sum.eta_nom);
fprintf('  Dynamic P&O eta_MPPT        : %.2f%%\n', 100 * pe_sum.eta_mppt_dyn);
fprintf('  Steady-state power ripple   : %.3f%%\n', pe_sum.p_ripple_pct);
fprintf('  Deep-idle cut-out verified  : %d\n', pe_sum.cutout_verified);
fprintf('=================================================================\n');
