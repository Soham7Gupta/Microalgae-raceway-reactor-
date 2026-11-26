function [st_CtrlSignals, state] = controller_pH(Timeline, obs, refs, env, future, st_CtrlSignals, state)
if nargin < 8 || isempty(state), state = struct(); end
if ~isfield(state,'init') || ~state.init

    PH_OUT = 2;   % pH = output 2 in ARMAX (Depth=1, pH=2, DO=3, Xalg=4, T=5)
    state.use_armax = false;
    try
        M   = load('armax_bioreactor_model.mat');
        mdl = M.models{PH_OUT};

        sys = minreal(ss(idss(mdl)));
        state.A_m  = sys.A;
        state.B_m  = sys.B;
        state.C_m  = sys.C;
        state.D_m  = sys.D;
        state.nx   = size(sys.A, 1);
        state.nu_m = size(sys.B, 2);

        % Normalisation
        state.y0   = M.y_mean(PH_OUT);
        state.ys   = M.y_std(PH_OUT);
        state.u0   = M.u_mean(:)';
        state.us   = M.u_std(:)';

        % Input column mapping
        % u = [Temp_ext, Rad_global, RH, Wind, Qco2, Qair, Qhx, Tin_hx]
        state.col_Rad   = 2;    % radiation column in u
        state.col_Temp  = 1;    % ambient temp column
        state.col_RH    = 3;
        state.col_Wind  = 4;
        state.col_Qco2  = 5;    % CO2 column — adjust if needed

        % Verify col_Qco2 is within model inputs
        if state.nu_m < state.col_Qco2
            % Model only has env inputs (no control inputs identified)
            % Fall back to env-only ARMAX + first-principles for CO2 effect
            state.col_Qco2 = [];
            fprintf('[pH-MPC] ARMAX has no Qco2 column (nu_m=%d). Using env-ARMAX + FP gain.\n', state.nu_m);
        end

        try
            L_vec = place(state.A_m', state.C_m', 0.5*ones(state.nx,1))';
            state.Lobs = L_vec;
        catch
            state.Lobs = 0.4 * ones(state.nx, 1);
        end
        state.x_hat = zeros(state.nx, 1);
        if ~isempty(state.col_Qco2) && state.col_Qco2 <= state.nu_m
            qc = state.col_Qco2;
            b_col = state.B_m(:, qc);
            D_col = state.D_m(qc);
            try
                % DC gain (steady-state response to unit step of Qco2_norm)
                g_norm = state.C_m * ((eye(state.nx) - state.A_m) \ b_col) + D_col;
                b_eff_phys = g_norm * (state.ys / state.us(qc));
                % Must be negative (CO2 lowers pH)
                if b_eff_phys < 0
                    state.b_eff = b_eff_phys;
                    fprintf('[pH-MPC] b_eff from ARMAX DC gain: %.4f [pH/(m³/s)]\n', state.b_eff);
                else
                    error('positive gain');
                end
            catch
                state.b_eff = -60.0;
                fprintf('[pH-MPC] b_eff fallback (DC gain failed): %.1f\n', state.b_eff);
            end
        else
            state.b_eff = -60.0;
            fprintf('[pH-MPC] b_eff fallback (no Qco2 col): %.1f\n', state.b_eff);
        end

        % ---- First-principles pole (for Gamma matrix) ------------------
        % Use dominant pole of ARMAX A matrix
        ev = eig(state.A_m);
        [~, idx] = max(abs(ev));
        a_dom = real(ev(idx));
        if a_dom > 0.90 && a_dom < 1.0
            state.a_gamma = a_dom;
        else
            state.a_gamma = 0.975;
        end

        state.use_armax = true;
        fprintf('[pH-MPC] ARMAX loaded | nx=%d nu_m=%d a_dom=%.4f b_eff=%.4f\n', ...
                state.nx, state.nu_m, state.a_gamma, state.b_eff);

    catch ME
        fprintf('[pH-MPC] ARMAX load failed: %s\n', ME.message);
        fprintf('[pH-MPC] Using pure first-principles fallback.\n');
        state.b_eff    = -60.0;
        state.a_gamma  = 0.975;
    end

    % ---- MPC horizons --------------------------------------------------
    state.Np = 25;
    state.Nc = 10;

    % ---- Cost weights (asymmetric) -------------------------------------
    state.Qw_hi = 40.0;   % pH above ref: heavy (algae stress)
    state.Qw_lo =  8.0;   % pH below ref: light (respiration self-corrects)
    state.Rw    =  0.15;  % smoothness weight

    % ---- Actuator limits -----------------------------------------------
    state.u_max  = 20/1000/60;     % 3.33e-4 m³/s
    state.u_min  = 0.0;
    state.du_max = state.u_max/3;

    % ---- Residual disturbance observer ---------------------------------
    % d_hat corrects ARMAX residual (should be small if ARMAX fit is good)
    state.alpha_d = 0.85;
    state.d_hat   = 0.0;
    % Smart init: set to approximate steady-state model offset
    if state.use_armax
        state.d_hat = obs.pH * (1 - state.a_gamma) * 0.1; % small trim
    else
        state.d_hat = obs.pH * (1 - state.a_gamma);
    end

    % ---- Memory --------------------------------------------------------
    state.u_prev     = 0.0;
    state.pH_prev    = obs.pH;
    state.pH_hat_prev = obs.pH;   % ARMAX prediction from last step
    state.dU_warm    = zeros(state.Nc, 1);
    state.u_env_prev = zeros(state.nu_m, 1);

    state.init = true;
end

pH_k  = obs.pH;
u_old = state.u_prev;
Np    = state.Np;
Nc    = state.Nc;
b_eff = state.b_eff;
a_g   = state.a_gamma;

pH_ref = 8.0;
if isfield(refs,'pH') && ~isempty(refs.pH), pH_ref = refs.pH; end

nu_m  = state.nu_m;
u_env = zeros(nu_m, 1);

env_map = {state.col_Temp,  'Temp_ext'; ...
           state.col_Rad,   'RadGlobal'; ...
           state.col_RH,    'RH'; ...
           state.col_Wind,  'Wind'};

for ci = 1:size(env_map,1)
    col = env_map{ci,1};
    fn  = env_map{ci,2};
    if col <= nu_m && isfield(env,fn) && ~isempty(env.(fn))
        u_env(col) = (env.(fn) - state.u0(col)) / state.us(col);
    end
end

% Set Qco2 in u_env to current u_old (normalised)
if ~isempty(state.col_Qco2) && state.col_Qco2 <= nu_m
    qc = state.col_Qco2;
    u_env(qc) = (u_old - state.u0(qc)) / state.us(qc);
end

%% =========================================================================
%  3. LUENBERGER OBSERVER UPDATE  (ARMAX state estimation)
%% =========================================================================
if state.use_armax
    % Predicted pH from ARMAX at previous step
    y_hat_n  = state.C_m * state.x_hat + state.D_m * state.u_env_prev;
    y_meas_n = (pH_k - state.y0) / state.ys;
    innov    = y_meas_n - y_hat_n;

    % Propagate state + inject innovation
    state.x_hat = state.A_m * state.x_hat ...
                + state.B_m * state.u_env_prev ...
                + state.Lobs * innov;

    % Residual disturbance observer
    % d_hat corrects the SMALL residual that ARMAX misses
    pH_hat_phys    = y_hat_n * state.ys + state.y0;
    residual       = pH_k - pH_hat_phys;
    state.d_hat    = (1 - state.alpha_d)*state.d_hat + state.alpha_d*residual;
else
    % Pure first-principles observer
    err_fp      = pH_k - (a_g * state.pH_prev + b_eff * u_old);
    state.d_hat = (1 - state.alpha_d)*state.d_hat + state.alpha_d*err_fp;
end

d_hat = state.d_hat;

%% =========================================================================
%  4. BUILD FUTURE ENV TRAJECTORY  [nu_m × Np]
%% =========================================================================
% U_fut(:,i) = normalised env input at prediction step i
% Env inputs use future.RadGlobal, future.Temp_ext previews
% Qco2 column held at u_old for FREE RESPONSE (increments added via Gamma)
U_fut = repmat(u_env, 1, Np);   % default: hold current env

if isfield(future,'RadGlobal') && ~isempty(future.RadGlobal)
    qr = state.col_Rad;
    for ii = 1:Np
        r_f = max(future.RadGlobal(min(ii, numel(future.RadGlobal))), 0);
        U_fut(qr, ii) = (r_f - state.u0(qr)) / state.us(qr);
    end
end
if isfield(future,'Temp_ext') && ~isempty(future.Temp_ext)
    qt = state.col_Temp;
    for ii = 1:Np
        t_f = future.Temp_ext(min(ii, numel(future.Temp_ext)));
        U_fut(qt, ii) = (t_f - state.u0(qt)) / state.us(qt);
    end
end
% Qco2 column stays at u_old normalised in all future steps (free response)
if ~isempty(state.col_Qco2) && state.col_Qco2 <= nu_m
    qc = state.col_Qco2;
    U_fut(qc, :) = u_env(qc);   % hold u_old_norm
end

%% =========================================================================
%  5. FREE RESPONSE PREDICTION  Y_free  [Np × 1]
%% =========================================================================
% Propagate ARMAX state forward using future env (Qco2 = u_old held constant)
% Then add d_hat as additive residual correction (in physical pH units)
Y_free = zeros(Np, 1);

if state.use_armax
    x_sim = state.x_hat;
    for ii = 1:Np
        uf    = U_fut(:, ii);
        y_n   = state.C_m * x_sim + state.D_m * uf;
        Y_free(ii) = y_n * state.ys + state.y0 + d_hat;   % physical pH + residual
        x_sim = state.A_m * x_sim + state.B_m * uf;
    end
else
    % First-principles fallback
    xk = pH_k;
    for ii = 1:Np
        xk = a_g*xk + b_eff*u_old + d_hat;
        Y_free(ii) = xk;
    end
end

Gamma = zeros(Np, Nc);

if state.use_armax && ~isempty(state.col_Qco2) && state.col_Qco2 <= nu_m
    qc    = state.col_Qco2;
    b_col = state.B_m(:, qc);   % [nx × 1] normalised CO2 input column
    % Scale: normalised dU_norm → physical dU_phys: multiply by 1/us(qc)
    % Output physical: multiply by ys
    % Net: coefficient = C * A^k * b_col * ys / us(qc)
    scale = state.ys / state.us(qc);
    Ak    = eye(state.nx);       % A^0 initially
    for ii = 1:Np
        Ak = state.A_m * Ak;    % A^ii after loop: careful — fix below
    end
    % Recompute properly: Gamma(i,j) = C * A^{i-j} * b_col * scale
    A_powers = cell(Np+1, 1);
    A_powers{1} = eye(state.nx);
    for kk = 1:Np
        A_powers{kk+1} = state.A_m * A_powers{kk};
    end
    for ii = 1:Np
        for jj = 1:min(ii, Nc)
            lag = ii - jj;   % 0-indexed lag
            Gamma(ii,jj) = state.C_m * A_powers{lag+1} * b_col * scale;
        end
    end
else
    % First-principles: Gamma(i,j) = b_eff*(1+a+...+a^{i-j})
    for ii = 1:Np
        for jj = 1:min(ii,Nc)
            Gamma(ii,jj) = b_eff * sum(a_g .^ (0:(ii-jj)));
        end
    end
end

err_free = Y_free - pH_ref;

Qvec = state.Qw_lo * ones(Np, 1);
Qvec(err_free > 0) = state.Qw_hi;
Qmat = diag(Qvec);
Rmat = state.Rw * eye(Nc);

H = 2 * (Gamma' * Qmat * Gamma + Rmat);
H = (H + H') / 2;
f = 2 * Gamma' * Qmat * err_free;

T_low = tril(ones(Nc));
A_in  = [ T_low; -T_low; eye(Nc); -eye(Nc)];
b_in  = [(state.u_max - u_old)*ones(Nc,1);
         (u_old - state.u_min)*ones(Nc,1);
          state.du_max * ones(Nc,1);
          state.du_max * ones(Nc,1)];

dU_opt = zeros(Nc, 1);
solved = false;

if exist('quadprog','file') == 2
    try
        qp_opts = optimoptions('quadprog', ...
                               'Display',             'off', ...
                               'Algorithm',           'interior-point-convex', ...
                               'MaxIterations',       400, ...
                               'OptimalityTolerance', 1e-8);
        x0_warm = [state.dU_warm(2:end); 0];
        [sol, ~, ef] = quadprog(H, f, A_in, b_in, [], [], [], [], x0_warm, qp_opts);
        if ef >= 1
            dU_opt = sol;
            solved = true;
        end
    catch
    end
end

if ~solved
    try
        dU_unc = -(H \ f);
        u_seq  = u_old + cumsum(dU_unc);
        u_seq  = max(state.u_min, min(state.u_max, u_seq));
        dU_opt = diff([u_old; u_seq]);
        dU_opt = max(-state.du_max, min(state.du_max, dU_opt));
    catch
        dU_opt = zeros(Nc,1);
    end
end
state.dU_warm = dU_opt;

u_new = u_old + dU_opt(1);
u_new = max(state.u_min, min(state.u_max, u_new));


is_night = (env.RadGlobal < 10);
if is_night && pH_k < (pH_ref + 0.02)
    u_new = 0;
end
if pH_k < (pH_ref - 0.10)
    u_new = 0;
end


state.pH_prev    = pH_k;
state.u_prev     = u_new;
state.u_env_prev = u_env;   % save for next observer update

st_CtrlSignals.Qco2 = u_new;

end