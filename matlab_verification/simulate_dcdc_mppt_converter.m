function summary = simulate_dcdc_mppt_converter(repo_root)
%SIMULATE_DCDC_MPPT_CONVERTER Physics-grounded 3,455 W 2-phase interleaved
%synchronous SiC Boost converter loss map and discrete-time P&O MPPT simulation.
%
%   Exports:
%     - outputs/results/converter_eff_map.csv (exact schema for ConverterUnit.from_efficiency_map_csv)
%     - outputs/results/matlab_mppt_summary.csv
%     - outputs/figures/matlab_fig_converter_eff_map.{pdf,png}
%     - outputs/figures/matlab_fig_mppt_transient.{pdf,png}

    if nargin < 1 || isempty(repo_root)
        this_dir = fileparts(mfilename('fullpath'));
        repo_root = fileparts(this_dir);
    end

    res_dir = fullfile(repo_root, 'outputs', 'results');
    fig_dir = fullfile(repo_root, 'outputs', 'figures');
    if ~exist(res_dir, 'dir'), mkdir(res_dir); end
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

    %% 1. Converter Specifications & Documented Component Datasheet Parameters
    p.P_rated = 3455.0;          % [W] Matches Python ModularConverterBank (17 x 3,455 W)
    p.V_bus   = 400.0;           % [V] Regulated DC-link output voltage
    p.V_min   = 5.0;             % [V] Startup cut-in voltage threshold
    p.P_min   = 0.02 * p.P_rated;% [W] Startup cut-in power threshold (69.1 W)
    p.f_sw    = 60e3;            % [Hz] Switching frequency per phase
    p.N_ph    = 2;               % [-] 2-phase interleaved synchronous boost (180 deg shift)

    % Switches: 4x 650 V SiC MOSFETs (Infineon IMZA65R039M1H / Wolfspeed C3M0030090K class)
    %   IMZA65R039M1H datasheet rev. 2.1: R_DS(on,25C)=39 mOhm (typ.), Q_g=106 nC @18V,
    %   C_oss(er)~220 pF @400V, V_sd~3.8 V, typical hard-switched t_r=22 ns, t_f=18 ns.
    p.R_ds_25  = 0.035;          % [Ohm] Representative SiC R_DS(on) at 25 C (low-side/high-side)
    p.alpha_R  = 0.0042;         % [1/K] SiC MOSFET positive temperature coefficient
    p.T_amb    = 40.0;           % [degC] Industrial cabinet ambient temperature
    p.R_th_mos = 0.85;           % [K/W] Junction-to-ambient thermal resistance per MOSFET (heatsink)
    p.t_r      = 40e-9;          % [s] Turn-on voltage/current rise time (incl. stray inductance)
    p.t_f      = 32e-9;          % [s] Turn-off voltage/current fall time (incl. stray inductance)
    p.Q_g      = 115e-9;         % [C] Total gate charge per device
    p.V_gs_sw  = 18.0;           % [V] Gate-drive swing (+15 V / -3 V)
    p.C_oss    = 250e-12;        % [F] Energy-related output capacitance at 400 V
    p.V_sd     = 3.8;            % [V] Body diode forward drop during dead time
    p.t_dead   = 80e-9;          % [s] Dead time per switching transition (2 per cycle)

    % Inductors: 2x 180 uH planar/litz-wound (TDK/EPCOS E65/32/27 N87 ferrite core class)
    %   EPCOS N87 ferrite datasheet: V_e=79 cm^3, A_e=540 mm^2; fitted Steinmetz params
    %   around 60 kHz / 25-100 C: k_c=16.9 W/m^3, alpha=1.25, beta=2.5 (SI: Hz, T).
    p.L_ph     = 180e-6;         % [H] Inductance per phase
    p.DCR      = 0.022;          % [Ohm] Winding DC resistance per inductor (litz/planar)
    p.k_ac     = 2.5;            % [-] AC-to-DC winding resistance factor (skin + proximity)
    p.k_c      = 16.9;           % [W/m^3] Steinmetz constant (SI units)
    p.alpha_s  = 1.25;           % [-] Steinmetz frequency exponent
    p.beta_s   = 2.50;           % [-] Steinmetz flux density exponent
    p.V_e      = 7.9e-5;         % [m^3] Effective core volume (E65/32/27)
    p.N_turns  = 28;             % [-] Winding turns per phase inductor
    p.A_e      = 5.4e-4;         % [m^2] Effective core cross-sectional area

    % Passives, EMI/wiring & controller quiescent loss
    p.R_emi_bus = 0.025;         % [Ohm] Input EMI filter, DC breaker/fuse, busbar, and shunt
    p.ESR_out   = 0.025;         % [Ohm] DC-link film capacitor bank ESR (EPCOS B32778 class)
    p.P_q       = 30.0;          % [W] Industrial DSP + isolated gate-driver supplies + fan/sensors

    %% 2. Generate 2D Efficiency Map (rectangular grid, NO NaNs)
    p_in_frac_grid = [0.02, 0.04, 0.06, 0.10, 0.15, 0.20, 0.30, 0.45, 0.60, 0.75, 0.90, 1.00];
    v_in_grid      = [15.0, 20.0, 30.0, 45.0, 60.0, 80.0, 100.0, 120.0];

    n_rows = numel(p_in_frac_grid) * numel(v_in_grid);
    col_pf   = zeros(n_rows, 1);
    col_vin  = zeros(n_rows, 1);
    col_eff  = zeros(n_rows, 1);
    col_pin  = zeros(n_rows, 1);
    col_loss = zeros(n_rows, 1);
    col_pout = zeros(n_rows, 1);

    eff_mat = zeros(numel(p_in_frac_grid), numel(v_in_grid));
    row = 0;
    for ip = 1:numel(p_in_frac_grid)
        pf = p_in_frac_grid(ip);
        p_in = pf * p.P_rated;
        for iv = 1:numel(v_in_grid)
            v_in = v_in_grid(iv);
            [eta, p_loss, p_out] = eval_converter_loss(p_in, v_in, p);
            eff_mat(ip, iv) = eta;
            row = row + 1;
            col_pf(row)   = pf;
            col_vin(row)  = v_in;
            col_eff(row)  = eta;
            col_pin(row)  = p_in;
            col_loss(row) = p_loss;
            col_pout(row) = p_out;
        end
    end

    eff_tbl = table(col_pf, col_vin, col_eff, col_pin, col_loss, col_pout, ...
        'VariableNames', {'p_in_frac', 'v_in_V', 'efficiency', 'p_in_W', 'p_loss_W', 'p_out_W'});
    eff_csv = fullfile(res_dir, 'converter_eff_map.csv');
    writetable(eff_tbl, eff_csv);

    eta_peak = max(col_eff);
    [~, idx_nom_v] = min(abs(v_in_grid - 80.0));
    eta_10_nom = eff_mat(p_in_frac_grid == 0.10, idx_nom_v);
    eta_75_nom = eff_mat(p_in_frac_grid == 0.75, idx_nom_v);
    fprintf('[simulate_dcdc_mppt_converter] Peak eta = %.2f%% | eta(10%%,80V)=%.2f%% vs eta(75%%,80V)=%.2f%%\n', ...
        100*eta_peak, 100*eta_10_nom, 100*eta_75_nom);

    % Nominal operating point loss breakdown (3,004.3 W, 81.14 V)
    [eta_nom, ~, ~, bd_nom] = eval_converter_loss(3004.3, 81.14, p);
    fprintf('[simulate_dcdc_mppt_converter] Nominal (3004.3 W, 81.14 V): eta=%.2f%%, P_loss=%.1f W\n', ...
        100*eta_nom, bd_nom.total);

    %% 3. Figure 1: Efficiency Curves & Nominal Loss Breakdown
    fig1 = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11.5 4.8], 'Color', 'w');
    try theme(fig1, 'light'); catch, end
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile;
    set(ax1, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    cmap = lines(4);
    sel_v = [20, 45, 80, 120];
    hold on; grid on; box off;
    for k = 1:numel(sel_v)
        [~, jv] = min(abs(v_in_grid - sel_v(k)));
        mask_i = (p_in_frac_grid * p.P_rated / sel_v(k)) <= 60.0;
        px = 100 * p_in_frac_grid(mask_i);
        py = 100 * eff_mat(mask_i, jv);
        plot(px, py, '-o', ...
            'LineWidth', 2.0, 'MarkerSize', 5, 'Color', cmap(k, :), ...
            'DisplayName', sprintf('V_{in} = %d V', sel_v(k)));
        if sel_v(k) == 20 && ~isempty(px)
            text(px(end) + 2.0, py(end) - 1.5, '(I_{in} \leq 60 A limit)', ...
                'Color', cmap(k, :), 'FontSize', 8.5, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        end
    end
    xline(2.0, ':k', 'Cut-in (2%)', 'LabelVerticalAlignment', 'bottom', 'FontSize', 8.5, 'HandleVisibility', 'off');
    yline(97.0, '--r', 'Montecucco Peak Bound (97%)', 'LabelHorizontalAlignment', 'left', 'FontSize', 8.0, 'HandleVisibility', 'off');
    xlabel('Input Load Fraction, P_{in} / P_{rated} (%)', 'FontWeight', 'bold', 'Color', 'k');
    ylabel('Converter Efficiency, \eta_{conv} (%)', 'FontWeight', 'bold', 'Color', 'k');
    title('A. 2-Phase Interleaved SiC Boost Efficiency (3.455 kW)', 'FontWeight', 'bold', 'Color', 'k');
    ylim([50, 99]); xlim([0, 103]);
    lg1 = legend('Location', 'southeast', 'FontSize', 9);
    set(lg1, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

    ax2 = nexttile;
    set(ax2, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    vals = [bd_nom.mos_cond, bd_nom.mos_sw + bd_nom.mos_coss, bd_nom.gate + bd_nom.deadtime, ...
            bd_nom.ind_cu, bd_nom.ind_core, bd_nom.emi + bd_nom.cap_esr, bd_nom.quiescent];
    bar_h = bar(vals, 'FaceColor', [0.00, 0.45, 0.70], 'EdgeColor', 'none');
    grid on; box off;
    set(ax2, 'XTick', 1:7, 'XTickLabel', {'MOSFET Cond.', 'MOSFET Sw.', 'Gate/DT', ...
        'Ind. Cu', 'Ind. Core', 'EMI/ESR', 'Quiescent'}, 'XTickLabelRotation', 20);
    for b = 1:numel(vals)
        text(b, vals(b) + max(vals)*0.03, sprintf('%.1f W', vals(b)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8.5, 'FontWeight', 'bold', 'Color', 'k');
    end
    ylabel('Power Loss at Nominal Point (W)', 'FontWeight', 'bold', 'Color', 'k');
    title(sprintf('B. Loss Breakdown (3,004 W, 81.1 V, \\eta=%.2f%%)', 100*eta_nom), 'FontWeight', 'bold', 'Color', 'k');
    ylim([0, max(vals)*1.24]);
    clear bar_h;

    exportgraphics(fig1, fullfile(fig_dir, 'matlab_fig_converter_eff_map.png'), 'Resolution', 300, 'BackgroundColor', 'white');
    exportgraphics(fig1, fullfile(fig_dir, 'matlab_fig_converter_eff_map.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'white');
    close(fig1);

    %% 4. Discrete-Time Perturb & Observe (P&O) MPPT Across 4-State Transient + Deep-Idle Tail
    % State definitions matched to Python baseline sub-array (1 of 17 converters):
    %   [duration_s, V_mpp_V, P_mpp_W, label]
    st_V_mpp = [81.14, 62.64, 45.23, 17.16,  6.20];
    st_P_mpp = [3004.3, 1900.4, 1052.6, 208.0, 32.0];
    st_t_end = [3.0,   6.0,   9.0,   11.0,  12.5];
    st_labels = {'230 °C', '190 °C', '155 °C', '90 °C', '45 °C (Cut-out)'};

    Ts = 0.01;                 % [s] 100 Hz MPPT update period
    t_vec = (0:Ts:12.5)';
    N_t = numel(t_vec);
    dV_step = 0.45;            % [V] P&O perturbation step size
    tau_th = 0.08;             % [s] Fast sub-array electrical/thermal transition filter

    v_oc_true = zeros(N_t, 1);
    r_int_true = zeros(N_t, 1);
    p_mpp_true = zeros(N_t, 1);
    v_mpp_true = zeros(N_t, 1);
    v_ref = zeros(N_t, 1);
    p_in_arr = zeros(N_t, 1);
    p_out_conv = zeros(N_t, 1);
    eta_mppt_inst = zeros(N_t, 1);
    is_active = false(N_t, 1);

    % Target Thevenin parameters at each step (smoothly filtered)
    v_oc_target = 2.0 * st_V_mpp;
    r_int_target = (st_V_mpp.^2) ./ st_P_mpp;

    v_oc_cur = v_oc_target(1);
    r_int_cur = r_int_target(1);
    v_cmd = st_V_mpp(1) * 0.90;  % Start slightly off MPP to show acquisition
    p_prev = 0.0;
    v_prev = v_cmd;
    dir_po = 1.0;

    for k = 1:N_t
        tk = t_vec(k);
        idx_s = find(tk <= st_t_end, 1, 'first');
        if isempty(idx_s), idx_s = numel(st_t_end); end

        % First-order transition between operating states
        alpha_f = Ts / (tau_th + Ts);
        v_oc_cur = v_oc_cur + alpha_f * (v_oc_target(idx_s) - v_oc_cur);
        r_int_cur = r_int_cur + alpha_f * (r_int_target(idx_s) - r_int_cur);

        v_oc_true(k) = v_oc_cur;
        r_int_true(k) = r_int_cur;
        v_mpp_true(k) = 0.5 * v_oc_cur;
        p_mpp_true(k) = (v_oc_cur^2) / (4.0 * r_int_cur);

        % Clamp command voltage physically within [V_min, 0.95*V_oc]
        v_cmd = min(max(v_cmd, p.V_min), 0.95 * v_oc_cur);
        i_cur = max(0.0, (v_oc_cur - v_cmd) / r_int_cur);
        p_cur = v_cmd * i_cur;

        % Evaluate switching-level converter output (enforces cut-in thresholds)
        [~, ~, p_o] = eval_converter_loss(p_cur, v_cmd, p);
        v_ref(k) = v_cmd;
        p_in_arr(k) = p_cur;
        p_out_conv(k) = p_o;
        is_active(k) = (p_o > 0.0);
        if p_mpp_true(k) > 1e-6 && is_active(k)
            eta_mppt_inst(k) = min(1.0, p_cur / p_mpp_true(k));
        else
            eta_mppt_inst(k) = 0.0;
        end

        % Classic Perturb & Observe update + low-power restart sweep to avoid OCV-clamp stall
        if v_cmd >= 0.90 * v_oc_cur && p_cur < p.P_min
            dir_po = -1.0;
            v_next = v_cmd - 2.0 * dV_step;
        else
            if k > 1
                dP = p_cur - p_prev;
                dV = v_cmd - v_prev;
                if dP < 0.0
                    dir_po = -sign(dV);
                    if dir_po == 0.0, dir_po = 1.0; end
                elseif dP > 0.0
                    dir_po = sign(dV);
                    if dir_po == 0.0, dir_po = 1.0; end
                end
            end
            v_next = v_cmd + dir_po * dV_step;
        end
        p_prev = p_cur;
        v_prev = v_cmd;
        v_cmd = v_next;
    end

    % Energy-weighted dynamic MPPT efficiency over active 4-state window (t <= 11.0 s)
    mask_active_win = (t_vec <= 11.0);
    eta_mppt_dyn = sum(p_in_arr(mask_active_win)) / sum(p_mpp_true(mask_active_win));
    % Steady-state ripple in final 1.0 s of 230 C state (t in [2.0, 3.0])
    mask_ss = (t_vec >= 2.0 & t_vec <= 3.0);
    p_ripple_pct = 100.0 * (max(p_in_arr(mask_ss)) - min(p_in_arr(mask_ss))) / mean(p_mpp_true(mask_ss));
    cutout_verified = all(p_out_conv(t_vec >= 11.5) == 0.0);

    mppt_tbl = table(eta_mppt_dyn, p_ripple_pct, eta_peak, eta_nom, double(cutout_verified), ...
        'VariableNames', {'dynamic_eta_mppt', 'ss_power_ripple_pct', 'peak_eta_conv', 'nom_eta_conv', 'cutout_verified'});
    writetable(mppt_tbl, fullfile(res_dir, 'matlab_mppt_summary.csv'));
    fprintf('[simulate_dcdc_mppt_converter] Dynamic eta_MPPT = %.2f%% | SS ripple = %.3f%% | Cut-out OK = %d\n', ...
        100*eta_mppt_dyn, p_ripple_pct, cutout_verified);

    %% 5. Figure 2: P&O MPPT Transient Response
    fig2 = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11.0 6.2], 'Color', 'w');
    try theme(fig2, 'light'); catch, end
    tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax_t = nexttile;
    set(ax_t, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    hold on; grid on; box off;
    plot(t_vec, p_mpp_true, '--k', 'LineWidth', 1.6, 'DisplayName', 'True TEG Sub-Array MPP');
    plot(t_vec, p_in_arr, '-', 'Color', [0.00, 0.45, 0.70], 'LineWidth', 1.8, 'DisplayName', 'P&O Tracked Input Power');
    plot(t_vec, p_out_conv, '-', 'Color', [0.00, 0.62, 0.45], 'LineWidth', 1.6, 'DisplayName', 'Converter Output (incl. cut-out)');
    for s = 1:numel(st_t_end)-1
        xline(st_t_end(s), ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
    t_centers = [1.5, 4.5, 7.5, 10.0, 11.75];
    for s = 1:numel(t_centers)
        text(t_centers(s), 3280, st_labels{s}, 'HorizontalAlignment', 'center', ...
            'FontSize', 8.8, 'FontWeight', 'bold', 'Color', 'k');
    end
    ylabel('Power per Converter (W)', 'FontWeight', 'bold', 'Color', 'k');
    title(sprintf('A. Discrete-Time P&O MPPT Tracking (\\eta_{MPPT,dyn} = %.2f%%, SS Ripple = %.3f%%)', ...
        100*eta_mppt_dyn, p_ripple_pct), 'FontWeight', 'bold', 'Color', 'k');
    ylim([-80, 3550]); xlim([0, 12.5]);
    lg2a = legend('Location', 'southwest', 'FontSize', 9);
    set(lg2a, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

    ax_b = nexttile;
    set(ax_b, 'Color', 'w');
    color_v = [0.84, 0.37, 0.00];
    color_eta = [0.00, 0.45, 0.70];

    yyaxis left;
    hold on; grid on; box off;
    plot(t_vec, v_mpp_true, '--k', 'LineWidth', 1.5, 'DisplayName', 'V_{MPP,true} (V)');
    plot(t_vec, v_ref, '-', 'Color', color_v, 'LineWidth', 1.6, 'DisplayName', 'P&O V_{in} (V)');
    ylabel('String Voltage (V)', 'FontWeight', 'bold', 'Color', color_v);
    ylim([0, 95]);

    yyaxis right;
    plot(t_vec, 100 * eta_mppt_inst, '-', 'Color', color_eta, 'LineWidth', 1.2, 'DisplayName', 'Instant. \eta_{MPPT} (%)');
    ylabel('MPPT Efficiency (%)', 'FontWeight', 'bold', 'Color', color_eta);
    ylim([0, 108]);
    ax_b.YAxis(1).Color = color_v;
    ax_b.YAxis(2).Color = color_eta;
    xlabel('Simulation Time (s)', 'FontWeight', 'bold', 'Color', 'k');
    title('B. Sub-Array Voltage Tracking & Instantaneous MPPT Efficiency', 'FontWeight', 'bold', 'Color', 'k');
    xlim([0, 12.5]);
    for s = 1:numel(st_t_end)-1
        xline(st_t_end(s), ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
    lg2b = legend('Location', 'southwest', 'FontSize', 9);
    set(lg2b, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

    exportgraphics(fig2, fullfile(fig_dir, 'matlab_fig_mppt_transient.png'), 'Resolution', 300, 'BackgroundColor', 'white');
    exportgraphics(fig2, fullfile(fig_dir, 'matlab_fig_mppt_transient.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'white');
    close(fig2);

    summary = struct('eta_peak', eta_peak, 'eta_nom', eta_nom, ...
        'eta_mppt_dyn', eta_mppt_dyn, 'p_ripple_pct', p_ripple_pct, ...
        'cutout_verified', cutout_verified, 'eff_csv', eff_csv);
end

function [eta, p_loss, p_out, bd] = eval_converter_loss(p_in, v_in, p)
%EVAL_CONVERTER_LOSS Component-level loss model for 2-phase interleaved SiC boost.
    bd = struct('mos_cond', 0, 'mos_sw', 0, 'mos_coss', 0, 'gate', 0, ...
        'deadtime', 0, 'ind_cu', 0, 'ind_core', 0, 'emi', 0, 'cap_esr', 0, ...
        'quiescent', 0, 'total', 0);

    if p_in < p.P_min || v_in < p.V_min || v_in >= p.V_bus
        p_loss = p_in;
        p_out = 0.0;
        eta = 0.0;
        bd.total = p_loss;
        return;
    end

    D = 1.0 - v_in / p.V_bus;              % Ideal boost duty ratio
    I_in = p_in / v_in;                    % Total input DC current [A]
    I_ph = I_in / p.N_ph;                  % Average current per phase [A]

    % Inductor current ripple per phase (triangular wave)
    dI_L = (v_in * D) / (p.L_ph * p.f_sw);
    I_L_rms = sqrt(I_ph^2 + (dI_L^2) / 12.0);
    I_ac_rms = dI_L / sqrt(12.0);

    % Self-consistent MOSFET junction temperature iteration (3 passes converge to <0.1 K)
    T_j = p.T_amb + 10.0;
    for it = 1:4 %#ok<NASGU>
        R_ds = p.R_ds_25 * (1.0 + p.alpha_R * (T_j - 25.0));

        % Conduction losses (low-side conducts D, sync high-side conducts 1-D)
        P_mos_ls_cond = p.N_ph * (D * I_L_rms^2) * R_ds;
        P_mos_hs_cond = p.N_ph * ((1.0 - D) * I_L_rms^2) * R_ds;
        P_mos_cond = P_mos_ls_cond + P_mos_hs_cond;

        % Hard-switched overlap loss (low-side SiC turn-on/turn-off with V_bus)
        P_mos_sw = p.N_ph * 0.5 * p.V_bus * I_ph * (p.t_r + p.t_f) * p.f_sw;

        % Output capacitance switching loss (charge/discharge each cycle)
        P_mos_coss = p.N_ph * 0.5 * p.C_oss * (p.V_bus^2) * p.f_sw;

        % Dead-time body-diode reverse conduction (2 dead-times per cycle per phase)
        P_deadtime = p.N_ph * 2.0 * p.V_sd * I_ph * p.t_dead * p.f_sw;

        % Gate-drive loss (4 devices total: 2 low-side + 2 high-side)
        P_gate = 2.0 * p.N_ph * p.Q_g * p.V_gs_sw * p.f_sw;

        % Average loss per MOSFET updates T_j
        P_per_mos = (P_mos_cond + P_mos_sw + P_mos_coss + P_deadtime) / (2.0 * p.N_ph);
        T_j = p.T_amb + P_per_mos * p.R_th_mos;
    end

    % Inductor copper loss (DC + AC ripple skin/proximity)
    P_ind_cu = p.N_ph * (p.DCR * I_ph^2 + p.k_ac * p.DCR * I_ac_rms^2);

    % Inductor Steinmetz core loss: dB = V_in * D / (N_turns * A_e * f_sw)
    B_pk = 0.5 * (v_in * D) / (p.N_turns * p.A_e * p.f_sw);
    P_ind_core = p.N_ph * p.V_e * p.k_c * (p.f_sw^p.alpha_s) * (B_pk^p.beta_s);

    % Input EMI filter/busbar conduction loss (reduced ripple from 2-phase interleaving)
    P_emi = p.R_emi_bus * I_in^2;

    % Output film capacitor ESR loss (with 2-phase interleaved ripple cancellation)
    I_out_dc = p_in / p.V_bus;
    if D <= 0.5
        D_eff = D;
        I_c_rms_sq = (I_ph^2) * (1.0 - 2.0 * D_eff) * 2.0 * D_eff;
    else
        D_eff = D - 0.5;
        I_c_rms_sq = (I_ph^2) * (1.0 - 2.0 * D_eff) * 2.0 * D_eff;
    end
    I_cap_rms = sqrt(max(0.0, I_c_rms_sq + 0.05 * I_out_dc^2));
    P_cap_esr = p.ESR_out * I_cap_rms^2;

    P_total = P_mos_cond + P_mos_sw + P_mos_coss + P_deadtime + P_gate ...
        + P_ind_cu + P_ind_core + P_emi + P_cap_esr + p.P_q;

    p_out = max(0.0, p_in - P_total);
    p_loss = p_in - p_out;
    eta = min(max(p_out / p_in, 0.0), 0.999999);

    bd.mos_cond  = P_mos_cond;
    bd.mos_sw    = P_mos_sw;
    bd.mos_coss  = P_mos_coss;
    bd.gate      = P_gate;
    bd.deadtime  = P_deadtime;
    bd.ind_cu    = P_ind_cu;
    bd.ind_core  = P_ind_core;
    bd.emi       = P_emi;
    bd.cap_esr   = P_cap_esr;
    bd.quiescent = p.P_q;
    bd.total     = P_total;
end
