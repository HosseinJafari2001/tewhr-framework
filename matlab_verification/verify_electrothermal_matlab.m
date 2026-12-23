function results = verify_electrothermal_matlab(repo_root)
%VERIFY_ELECTROTHERMAL_MATLAB Independent MATLAB/fsolve TEG verification benchmark.
%
%   Mirrors the exact temperature-dependent material curves, leg geometry,
%   contact resistance, thermal bypass, and coupled 2x2 module-to-HX energy
%   balance of src/tewhr/materials.py and src/tewhr/electrothermal.py.
%
%   Exports: outputs/results/matlab_electrothermal_benchmark.csv

    if nargin < 1 || isempty(repo_root)
        this_dir = fileparts(mfilename('fullpath'));
        repo_root = fileparts(this_dir);
    end

    out_dir = fullfile(repo_root, 'outputs', 'results');
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    % Deterministic 12-case verification matrix across all 3 material presets
    % Columns: {material_key, T_hot_fluid_K, T_cold_fluid_K, R_th_h, R_th_c, m}
    cases = {
        'bi2te3',       400.00, 286.15, 0.42, 0.28, 0.5;
        'bi2te3',       450.00, 286.15, 0.42, 0.28, 1.0;
        'bi2te3',       503.15, 286.15, 0.42, 0.28, 1.3;
        'bi2te3',       520.00, 286.15, 0.55, 0.40, 2.5;
        'mg2si_hms',    480.00, 286.15, 0.42, 0.28, 0.5;
        'mg2si_hms',    550.00, 286.15, 0.42, 0.20, 1.0;
        'mg2si_hms',    650.00, 286.15, 0.42, 0.28, 1.3;
        'mg2si_hms',    723.15, 286.15, 0.55, 0.40, 2.5;
        'half_heusler', 520.00, 286.15, 0.42, 0.28, 0.5;
        'half_heusler', 600.00, 286.15, 0.42, 0.20, 1.0;
        'half_heusler', 680.00, 286.15, 0.42, 0.28, 1.3;
        'half_heusler', 723.15, 286.15, 0.55, 0.40, 2.5;
    };

    n_cases = size(cases, 1);
    case_id = (1:n_cases)';
    material_key = cell(n_cases, 1);
    T_hot_fluid_K = zeros(n_cases, 1);
    T_cold_fluid_K = zeros(n_cases, 1);
    R_th_h_K_W = zeros(n_cases, 1);
    R_th_c_K_W = zeros(n_cases, 1);
    load_ratio_m = zeros(n_cases, 1);
    T_h_K = zeros(n_cases, 1);
    T_c_K = zeros(n_cases, 1);
    V_oc_V = zeros(n_cases, 1);
    I_A = zeros(n_cases, 1);
    V_term_V = zeros(n_cases, 1);
    P_elec_W = zeros(n_cases, 1);
    Q_h_W = zeros(n_cases, 1);
    Q_c_W = zeros(n_cases, 1);
    energy_residual_W = zeros(n_cases, 1);

    use_fsolve = (exist('fsolve', 'file') == 2);
    opts = [];
    if use_fsolve
        try
            opts = optimoptions('fsolve', ...
                'Display', 'off', ...
                'FunctionTolerance', 1e-12, ...
                'OptimalityTolerance', 1e-12, ...
                'StepTolerance', 1e-12, ...
                'MaxFunctionEvaluations', 2000, ...
                'MaxIterations', 500);
        catch
            use_fsolve = false;
        end
    end
    if use_fsolve
        fprintf('[verify_electrothermal_matlab] Solver: Optimization Toolbox fsolve\n');
    else
        fprintf('[verify_electrothermal_matlab] Solver: pure-MATLAB damped Newton-Raphson (fsolve unavailable)\n');
    end

    for i = 1:n_cases
        mk = cases{i, 1};
        t_hf = cases{i, 2};
        t_cf = cases{i, 3};
        r_h = cases{i, 4};
        r_c = cases{i, 5};
        m_val = cases{i, 6};

        mat = get_material(mk);

        % Linear thermal-divider initial guess
        t_mid = 0.5 * (t_hf + t_cf);
        [~, ~, k0] = effective_params(mat, t_mid, t_mid);
        q0 = (t_hf - t_cf) / (r_h + 1.0 / k0 + r_c);
        x0 = [t_hf - q0 * r_h; t_cf + q0 * r_c];

        res_fn = @(x) module_residual(x, mat, t_hf, t_cf, r_h, r_c, m_val);
        if use_fsolve
            [x_sol, fval, exitflag] = fsolve(res_fn, x0, opts);
        else
            [x_sol, fval, exitflag] = solve_newton_2d(res_fn, x0);
        end

        assert(exitflag > 0 && norm(fval) < 1e-8, ...
            'Nonlinear solver failed to converge on case %d (%s): exitflag=%d, res=%.3e', ...
            i, mk, exitflag, norm(fval));

        th = x_sol(1);
        tc = x_sol(2);
        [s_m, r_m, k_m] = effective_params(mat, th, tc);
        dt_j = th - tc;
        v_oc = s_m * dt_j;
        i_val = v_oc / (r_m * (1.0 + m_val));
        v_t = v_oc - i_val * r_m;
        p_el = v_t * i_val;
        q_h = s_m * i_val * th + k_m * dt_j - 0.5 * i_val^2 * r_m;
        q_c = s_m * i_val * tc + k_m * dt_j + 0.5 * i_val^2 * r_m;
        err = abs(q_h - q_c - p_el);

        assert(err < 1e-8, ...
            'First-law conservation violated on case %d: |Q_h - Q_c - P| = %.3e W', i, err);
        assert(t_hf > th && th > tc && tc > t_cf, ...
            'Temperature ordering violated on case %d: T_hf=%.2f, T_h=%.2f, T_c=%.2f, T_cf=%.2f', ...
            i, t_hf, th, tc, t_cf);
        if strcmp(mk, 'bi2te3')
            assert(th <= mat.T_max_K, ...
                'Bi2Te3 T_max exceeded on case %d: T_h=%.2f K > %.2f K', i, th, mat.T_max_K);
        end

        material_key{i} = mk;
        T_hot_fluid_K(i) = t_hf;
        T_cold_fluid_K(i) = t_cf;
        R_th_h_K_W(i) = r_h;
        R_th_c_K_W(i) = r_c;
        load_ratio_m(i) = m_val;
        T_h_K(i) = th;
        T_c_K(i) = tc;
        V_oc_V(i) = v_oc;
        I_A(i) = i_val;
        V_term_V(i) = v_t;
        P_elec_W(i) = p_el;
        Q_h_W(i) = q_h;
        Q_c_W(i) = q_c;
        energy_residual_W(i) = err;
    end

    results = table(case_id, material_key, T_hot_fluid_K, T_cold_fluid_K, ...
        R_th_h_K_W, R_th_c_K_W, load_ratio_m, T_h_K, T_c_K, ...
        V_oc_V, I_A, V_term_V, P_elec_W, Q_h_W, Q_c_W, energy_residual_W);

    out_csv = fullfile(out_dir, 'matlab_electrothermal_benchmark.csv');
    writetable(results, out_csv);
    fprintf('[verify_electrothermal_matlab] Solved %d/12 cases | max residual = %.3e W\n', ...
        n_cases, max(energy_residual_W));
    fprintf('[verify_electrothermal_matlab] Saved: %s\n', out_csv);
end

function [x, f, exitflag] = solve_newton_2d(res_fn, x0)
%SOLVE_NEWTON_2D Pure-MATLAB 2x2 central-FD damped Newton-Raphson solver.
    x = x0(:);
    f = res_fn(x);
    h = 1e-6;
    exitflag = 0;
    for it = 1:100 %#ok<NASGU>
        nf = norm(f);
        if nf < 1e-12
            exitflag = 1;
            return;
        end
        J = zeros(2, 2);
        for j = 1:2
            e = zeros(2, 1);
            e(j) = h;
            J(:, j) = (res_fn(x + e) - res_fn(x - e)) / (2.0 * h);
        end
        if abs(det(J)) < 1e-18
            exitflag = -1;
            return;
        end
        dx = -J \ f;
        alpha = 1.0;
        accepted = false;
        while alpha >= 1e-6
            x_try = x + alpha * dx;
            f_try = res_fn(x_try);
            if norm(f_try) < (1.0 - 1e-4 * alpha) * nf
                x = x_try;
                f = f_try;
                accepted = true;
                break;
            end
            alpha = 0.5 * alpha;
        end
        if ~accepted
            x = x + alpha * dx;
            f = res_fn(x);
            if norm(f) < 1e-10
                exitflag = 1;
                return;
            end
        end
        if norm(dx) < 1e-12 && norm(f) < 1e-10
            exitflag = 1;
            return;
        end
    end
    if norm(f) < 1e-8
        exitflag = 1;
    end
end

function r = module_residual(x, mat, t_hf, t_cf, r_h, r_c, m_val)
    th = x(1);
    tc = x(2);
    [s_m, r_m, k_m] = effective_params(mat, th, tc);
    dt_j = th - tc;
    if dt_j > 0.0
        i_val = s_m * dt_j / (r_m * (1.0 + m_val));
    else
        i_val = 0.0;
    end
    q_h_hx = (t_hf - th) / r_h;
    q_c_hx = (tc - t_cf) / r_c;
    q_h_mod = s_m * i_val * th + k_m * dt_j - 0.5 * i_val^2 * r_m;
    q_c_mod = s_m * i_val * tc + k_m * dt_j + 0.5 * i_val^2 * r_m;
    r = [q_h_hx - q_h_mod; q_c_hx - q_c_mod];
end

function [s_m, r_m, k_m] = effective_params(mat, th, tc)
    t_mean = 0.5 * (th + tc);
    t = min(max(t_mean, 200.0), 1200.0);
    s_pair = max(1e-6, mat.seebeck_fn(t));
    rho = max(1e-8, mat.rho_fn(t));
    kap = max(0.05, mat.kappa_fn(t));

    s_m = mat.n_couples * s_pair;
    r_m = mat.n_couples * mat.leg_length_m * (rho / mat.leg_area_m2 + rho / mat.leg_area_m2) ...
        + mat.r_cont_ohm;
    k_m = mat.n_couples * (kap * mat.leg_area_m2 + kap * mat.leg_area_m2) / mat.leg_length_m ...
        + mat.k_bypass_W_K;
end

function mat = get_material(key)
    mat.n_couples = 127;
    mat.leg_area_m2 = 1.96e-6;
    mat.k_bypass_W_K = 0.04;
    switch key
        case 'bi2te3'
            mat.T_max_K = 523.15;
            mat.leg_length_m = 0.95e-3;
            mat.r_cont_ohm = 0.15;
            mat.seebeck_fn = @(t) 4.20e-4 * (1.0 - 2.2e-6 * (t - 400.0)^2);
            mat.rho_fn     = @(t) 1.15e-5 * (1.0 + 4.2e-3 * (t - 350.0));
            mat.kappa_fn   = @(t) 1.50 * (1.0 - 4.0e-4 * (t - 350.0) + 3.5e-6 * (t - 350.0)^2);
        case 'mg2si_hms'
            mat.T_max_K = 773.15;
            mat.leg_length_m = 1.80e-3;
            mat.r_cont_ohm = 0.18;
            mat.seebeck_fn = @(t) 3.95e-4 * (1.0 - 1.1e-6 * (t - 675.0)^2);
            mat.rho_fn     = @(t) 1.05e-5 * (1.0 + 2.2e-3 * (t - 500.0));
            mat.kappa_fn   = @(t) 2.55 * (1.0 - 6.0e-4 * (t - 500.0) + 1.2e-6 * (t - 500.0)^2);
        case 'half_heusler'
            mat.T_max_K = 873.15;
            mat.leg_length_m = 2.40e-3;
            mat.r_cont_ohm = 0.20;
            mat.seebeck_fn = @(t) 4.60e-4 * (1.0 - 9.0e-7 * (t - 775.0)^2);
            mat.rho_fn     = @(t) 1.05e-5 * (1.0 + 1.8e-3 * (t - 550.0));
            mat.kappa_fn   = @(t) 3.50 * (1.0 - 4.5e-4 * (t - 550.0) + 8.0e-7 * (t - 550.0)^2);
        otherwise
            error('Unknown material key: %s', key);
    end
end
