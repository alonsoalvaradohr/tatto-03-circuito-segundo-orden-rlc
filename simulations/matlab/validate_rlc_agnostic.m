%% TATTO-03 — Independent Core MATLAB R2026b Cross-Validation Engine
% No extra toolboxes required (uses only ode45, jsondecode, jsonencode).
% Validates:
%   1. Exact collapse of 3 physical RLC circuits (RF series, Audio series,
%      Power/Control dual parallel) sharing zeta = 0.25.
%   2. All 5 damping regimes (zeta = 0, 0.25, 0.5, 1.0, 2.0) vs Python JSON.
%   3. Normalized AC Bode magnitude/phase and First-Law energy balance.

function validate_rlc_agnostic()
    script_dir = fileparts(mfilename('fullpath'));
    proj_root  = fileparts(fileparts(script_dir));
    py_json    = fullfile(proj_root, 'simulations', 'python', 'results_metrics.json');
    out_json   = fullfile(script_dir, 'results_metrics_matlab.json');

    ref = jsondecode(fileread(py_json));
    tau_grid = ref.tau_grid(:);
    r_grid   = ref.r_grid(:);
    opts     = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

    % --- 1. Three physical RLC circuits (zeta = 0.25) ---
    n_circ = numel(ref.circuits);
    circ_out = cell(n_circ, 1);
    x_circ_mat = zeros(numel(tau_grid), n_circ);
    max_diff_circ_py = 0.0;
    max_en_res_circ  = 0.0;

    for k = 1:n_circ
        c = ref.circuits(k);
        R = c.R_ohm; L = c.L_H; C = c.C_F;
        wn = 1.0 / sqrt(L * C);
        t_eval = tau_grid / wn;

        if strcmp(c.topology, 'series')
            E_ref = 0.5 * C;
            odefun = @(t, y) [ ...
                y(2) / C; ...
                (1.0 - R * y(2) - y(1)) / L; ...
                R * y(2)^2; ...
                1.0 * y(2) ];
            [~, Y] = ode45(odefun, t_eval, [0; 0; 0; 0], opts);
            x_norm = Y(:, 1);
            e_pot  = 0.5 * C * Y(:, 1).^2 / E_ref;
            e_kin  = 0.5 * L * Y(:, 2).^2 / E_ref;
        else
            E_ref = 0.5 * L;
            odefun = @(t, y) [ ...
                y(2) / L; ...
                (1.0 - y(2) / R - y(1)) / C; ...
                (y(2)^2) / R; ...
                1.0 * y(2) ];
            [~, Y] = ode45(odefun, t_eval, [0; 0; 0; 0], opts);
            x_norm = Y(:, 1);
            e_pot  = 0.5 * L * Y(:, 1).^2 / E_ref;
            e_kin  = 0.5 * C * Y(:, 2).^2 / E_ref;
        end

        e_R   = Y(:, 3) / E_ref;
        e_in  = Y(:, 4) / E_ref;
        en_res = max(abs((e_pot + e_kin + e_R) - e_in));
        diff_py = max(abs(x_norm - c.x_norm(:)));

        x_circ_mat(:, k) = x_norm;
        max_diff_circ_py = max(max_diff_circ_py, diff_py);
        max_en_res_circ  = max(max_en_res_circ, en_res);

        circ_out{k} = struct( ...
            'id', c.id, ...
            'topology', c.topology, ...
            'wn_rad_s', wn, ...
            'zeta', c.zeta, ...
            'max_abs_diff_vs_python', diff_py, ...
            'max_energy_balance_residual', en_res ...
        );
    end

    max_collapse_ml = max([ ...
        max(abs(x_circ_mat(:, 1) - x_circ_mat(:, 2))), ...
        max(abs(x_circ_mat(:, 1) - x_circ_mat(:, 3))), ...
        max(abs(x_circ_mat(:, 2) - x_circ_mat(:, 3))) ]);

    % --- 2. Five canonical damping regimes ---
    n_reg = numel(ref.regimes);
    reg_out = cell(n_reg, 1);
    max_diff_reg_py = 0.0;
    max_diff_reg_cf = 0.0;
    max_en_res_reg  = 0.0;

    for k = 1:n_reg
        reg = ref.regimes(k);
        z   = reg.zeta;
        odefun = @(t, y) [ ...
            y(2); ...
            1.0 - 2.0 * z * y(2) - y(1); ...
            4.0 * z * y(2)^2; ...
            2.0 * y(2) ];
        [~, Y] = ode45(odefun, tau_grid, [0; 0; 0; 0], opts);
        x_num = Y(:, 1);
        x_cf  = closed_form_rlc(tau_grid, z);

        diff_py = max(abs(x_num - reg.x_num(:)));
        diff_cf = max(abs(x_num - x_cf));
        en_res  = max(abs((Y(:, 1).^2 + Y(:, 2).^2 + Y(:, 3)) - Y(:, 4)));

        max_diff_reg_py = max(max_diff_reg_py, diff_py);
        max_diff_reg_cf = max(max_diff_reg_cf, diff_cf);
        max_en_res_reg  = max(max_en_res_reg, en_res);

        reg_out{k} = struct( ...
            'zeta', z, ...
            'regime', reg.regime, ...
            'max_abs_diff_vs_python', diff_py, ...
            'max_abs_diff_vs_closed_form', diff_cf, ...
            'max_energy_balance_residual', en_res ...
        );
    end

    % --- 3. Bode frequency response cross-check ---
    bode_fields = fieldnames(ref.bode);
    max_diff_bode_db = 0.0;
    max_diff_bode_ph = 0.0;
    for k = 1:numel(bode_fields)
        bf = bode_fields{k};
        b  = ref.bode.(bf);
        z  = b.zeta;
        H  = 1.0 ./ ((1.0 - r_grid.^2) + 1j * 2.0 * z * r_grid);
        mag_db = 20.0 * log10(abs(H));
        ph_deg = -rad2deg(atan2(2.0 * z * r_grid, 1.0 - r_grid.^2));
        max_diff_bode_db = max(max_diff_bode_db, max(abs(mag_db - b.mag_dB(:))));
        max_diff_bode_ph = max(max_diff_bode_ph, max(abs(ph_deg - b.phase_deg(:))));
    end

    max_diff_overall = max([max_diff_circ_py, max_diff_reg_py]);
    max_en_overall   = max([max_en_res_circ, max_en_res_reg]);

    assert(max_diff_overall < 1e-7, sprintf('Python vs MATLAB mismatch: %.3e', max_diff_overall));
    assert(max_collapse_ml  < 1e-7, sprintf('MATLAB collapse mismatch: %.3e', max_collapse_ml));

    res = struct( ...
        'project', 'TATTO-03', ...
        'engine', ['MATLAB ' version('-release') ' core (ode45, RelTol=1e-10, AbsTol=1e-12)'], ...
        'max_abs_diff_vs_python', max_diff_overall, ...
        'max_abs_diff_circuits_vs_python', max_diff_circ_py, ...
        'max_abs_diff_regimes_vs_python', max_diff_reg_py, ...
        'max_abs_diff_regimes_vs_closed_form', max_diff_reg_cf, ...
        'max_collapse_diff_matlab', max_collapse_ml, ...
        'max_energy_balance_residual', max_en_overall, ...
        'max_bode_diff_dB', max_diff_bode_db, ...
        'max_bode_diff_deg', max_diff_bode_ph, ...
        'passed', logical(max_diff_overall < 1e-7 && max_collapse_ml < 1e-7), ...
        'circuits', {circ_out}, ...
        'regimes', {reg_out} ...
    );

    fid = fopen(out_json, 'w');
    assert(fid ~= -1, 'Could not open output JSON for writing.');
    fwrite(fid, jsonencode(res, 'PrettyPrint', true), 'char');
    fclose(fid);

    fprintf('=== TATTO-03 MATLAB CROSS-VALIDATION PASS ===\n');
    fprintf('Max diff vs Python (all circuits & regimes): %.3e\n', max_diff_overall);
    fprintf('Max collapse diff (3 physical circuits):     %.3e\n', max_collapse_ml);
    fprintf('Max closed-form vs ode45 error:              %.3e\n', max_diff_reg_cf);
    fprintf('Max energy balance residual:                 %.3e\n', max_en_overall);
    fprintf('Max Bode diff: %.3e dB / %.3e deg\n', max_diff_bode_db, max_diff_bode_ph);
    fprintf('Wrote: %s\n', out_json);
end

function x = closed_form_rlc(tau, z)
    if z == 0.0
        x = 1.0 - cos(tau);
    elseif z < 1.0
        wd = sqrt(1.0 - z^2);
        x = 1.0 - exp(-z * tau) .* (cos(wd * tau) + (z / wd) * sin(wd * tau));
    elseif z == 1.0
        x = 1.0 - exp(-tau) .* (1.0 + tau);
    else
        b  = sqrt(z^2 - 1.0);
        p1 = z - b;
        p2 = z + b;
        x  = 1.0 - (p2 * exp(-p1 * tau) - p1 * exp(-p2 * tau)) / (2.0 * b);
    end
end
