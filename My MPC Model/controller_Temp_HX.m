function [st_CtrlSignals, state] = controller_Temp_HX(Timeline, obs, refs, env, future, st_CtrlSignals, state)
if nargin < 8 || isempty(state), state = struct(); end
if ~isfield(state,'init') || ~state.init

    T_OUT = 5;   % Temperature = output 5
    %  ARMAX outputs: 1=Depth, 2=pH, 3=DO, 4=Xalg, 5=Temperature
    state.use_armax = false;

    % ------------------------------------------------------------------ %
    %  Load ARMAX model                                                   %
    % ------------------------------------------------------------------ %
    try
        M   = load('armax_bioreactor_model.mat');
        mdl = M.models{T_OUT};

        sys = minreal(ss(idss(mdl)));
        state.A_m  = sys.A;
        state.B_m  = sys.B;
        state.C_m  = sys.C;
        state.D_m  = sys.D;
        state.nx   = size(sys.A, 1);
        state.nu_m = size(sys.B, 2);

        % Normalisation
        state.y0 = M.y_mean(T_OUT);
        state.ys = M.y_std(T_OUT);
        state.u0 = M.u_mean(:)';
        state.us = M.u_std(:)';

        % ----------------------------------------------------------------%
        %  Input column mapping                                           %
        %  u = [Temp_ext, Rad_global, RH, Wind, Qco2, Qair, Qhx, Tin_hx]%
        %  *** Adjust col_Qhx / col_Tin if your data ordering differs *** %
        % ----------------------------------------------------------------%
        state.col_Temp = 1;
        state.col_Rad  = 2;
        state.col_RH   = 3;
        state.col_Wind = 4;
        state.col_Qco2 = 5;
        state.col_Qair = 6;
        state.col_Qhx  = 7;   % ← ADJUST if needed
        state.col_Tin  = 8;   % ← ADJUST if needed

        % Luenberger observer gain
        try
            L_vec = place(state.A_m', state.C_m', 0.5*ones(state.nx,1))';
            state.Lobs = L_vec;
        catch
            state.Lobs = 0.40 * ones(state.nx, 1);
        end
        state.x_hat = zeros(state.nx, 1);

        % Dominant pole for Gamma fallback
        ev = eig(state.A_m);
        [~, idx] = max(abs(ev));
        a_dom = real(ev(idx));
        if a_dom > 0.90 && a_dom < 1.0
            state.a_gamma = a_dom;
        else
            state.a_gamma = 0.984;
        end

        state.use_armax = true;
        fprintf('[T-MPC] ARMAX loaded | nx=%d  nu_m=%d  a_dom=%.4f\n', ...
                state.nx, state.nu_m, state.a_gamma);

    catch ME
        fprintf('[T-MPC] ARMAX failed (%s). First-principles fallback.\n', ME.message);
        state.a_gamma  = 0.984;
        state.nu_m     = 8;
        state.col_Temp = 1;
        state.col_Rad  = 2;
        state.col_RH   = 3;
        state.col_Wind = 4;
        state.col_Qco2 = 5;
        state.col_Qair = 6;
        state.col_Qhx  = 7;
        state.col_Tin  = 8;
    end
    state.Np = 20;    % 20 steps × 60s = 20 min look-ahead
    state.Nc = 8;
    state.Qw_hi = 35.0;   % T above ref (overheating)
    state.Qw_lo = 20.0;   % T below ref (undercooling)
    state.Rw    =  0.20;  % smoothness (avoid HX chattering)

    state.Qhx_max  = 35/1000/60;      % ≈ 5.83e-4 m³/s
    state.Qhx_min  = 0.0;
    state.dQhx_max = state.Qhx_max/3; % max ramp per step
    state.Tin_cold = 15.0;             % [°C] cold water inlet
    state.Tin_hot  = 50.0;             % [°C] hot water inlet

    state.k_scale = 9.1;

    state.alpha_d = 0.80;
    state.d_hat   = obs.T * (1 - state.a_gamma);  % smart init

    state.u_prev     = 0.0;
    state.Tin_prev   = obs.T;
    state.T_prev     = obs.T;
    state.u_env_prev = zeros(state.nu_m, 1);
    state.dU_warm    = zeros(state.Nc, 1);

    state.init = true;
end

%% =========================================================================
%  1. READ CURRENT MEASUREMENTS
%% =========================================================================
T_k   = obs.T;
u_old = state.u_prev;    % Qhx [m³/s]
Np    = state.Np;
Nc    = state.Nc;
a_g   = state.a_gamma;

T_ref = 30.0;
if isfield(refs,'T') && ~isempty(refs.T), T_ref = refs.T; end

err_T    = T_k - T_ref;
deadband = 0.5;   % [°C]

if err_T > deadband
    Tin_cmd = state.Tin_cold;   % cooling: cold water in
elseif err_T < -deadband
    Tin_cmd = state.Tin_hot;    % heating: hot water in
else
    % Within deadband: neutral inlet (ambient-like), reduce actuation
    Tin_cmd = T_ref;
    Tin_cmd = max(state.Tin_cold, min(state.Tin_hot, Tin_cmd));
end

dT_hx = Tin_cmd - T_k;
b_eff  = state.k_scale * dT_hx;

% Safety: if driving force is too small, avoid near-singular Gamma
if abs(dT_hx) < 1.0
    % Force small cooling effect as default (safe, avoids overheating)
    b_eff = -state.k_scale * 1.0;
end

nu_m  = state.nu_m;
u_env = zeros(nu_m, 1);

if state.use_armax
    env_map = {state.col_Temp, 'Temp_ext';
               state.col_Rad,  'RadGlobal';
               state.col_RH,   'RH';
               state.col_Wind, 'Wind'};
    for ci = 1:size(env_map, 1)
        col = env_map{ci, 1};
        fn  = env_map{ci, 2};
        if col <= nu_m && isfield(env, fn) && ~isempty(env.(fn))
            u_env(col) = (env.(fn) - state.u0(col)) / state.us(col);
        end
    end
    % Control inputs: Qhx and Tin_hx (normalised)
    if state.col_Qhx <= nu_m
        u_env(state.col_Qhx) = (u_old - state.u0(state.col_Qhx)) / ...
                                 state.us(state.col_Qhx);
    end
    if state.col_Tin <= nu_m
        u_env(state.col_Tin) = (Tin_cmd - state.u0(state.col_Tin)) / ...
                                 state.us(state.col_Tin);
    end
end
if state.use_armax
    % Predicted T from last step's ARMAX propagation
    y_hat_n  = state.C_m * state.x_hat + state.D_m * state.u_env_prev;
    y_meas_n = (T_k - state.y0) / state.ys;
    innov    = y_meas_n - y_hat_n;

    % Propagate ARMAX state with last step inputs + Luenberger correction
    state.x_hat = state.A_m * state.x_hat + ...
                  state.B_m * state.u_env_prev + ...
                  state.Lobs * innov;

    % Residual disturbance (ARMAX model mismatch)
    T_hat_phys  = y_hat_n * state.ys + state.y0;
    residual    = T_k - T_hat_phys;
    state.d_hat = (1 - state.alpha_d)*state.d_hat + state.alpha_d*residual;
else
    % First-principles disturbance observer
    err_fp      = T_k - (a_g * state.T_prev + b_eff * u_old);
    state.d_hat = (1 - state.alpha_d)*state.d_hat + state.alpha_d*err_fp;
end
d_hat = state.d_hat;

% Update env channels with future.RadGlobal, future.Temp_ext previews
U_fut = repmat(u_env, 1, Np);   % default: hold current u_env

if state.use_armax
    % Radiation preview (key disturbance: solar heating)
    if isfield(future,'RadGlobal') && ~isempty(future.RadGlobal)
        qr = state.col_Rad;
        for ii = 1:Np
            r_f = max(future.RadGlobal(min(ii, numel(future.RadGlobal))), 0);
            U_fut(qr, ii) = (r_f - state.u0(qr)) / state.us(qr);
        end
    end
    % Ambient temperature preview (night-time cooling)
    if isfield(future,'Temp_ext') && ~isempty(future.Temp_ext)
        qt = state.col_Temp;
        for ii = 1:Np
            t_f = future.Temp_ext(min(ii, numel(future.Temp_ext)));
            U_fut(qt, ii) = (t_f - state.u0(qt)) / state.us(qt);
        end
    end
    % Qhx held at u_old in free response (increments added via Gamma)
    if state.col_Qhx <= nu_m
        U_fut(state.col_Qhx, :) = u_env(state.col_Qhx);
    end
    % Tin_hx held at Tin_cmd
    if state.col_Tin <= nu_m
        U_fut(state.col_Tin, :) = u_env(state.col_Tin);
    end
end
Y_free = zeros(Np, 1);

if state.use_armax
    x_sim = state.x_hat;
    for ii = 1:Np
        uf    = U_fut(:, ii);
        y_n   = state.C_m * x_sim + state.D_m * uf;
        Y_free(ii) = y_n * state.ys + state.y0 + d_hat;   % physical T + residual
        x_sim = state.A_m * x_sim + state.B_m * uf;
    end
else
    xk = T_k;
    for ii = 1:Np
        xk = a_g*xk + b_eff*u_old + d_hat;
        Y_free(ii) = xk;
    end
end
Gamma = zeros(Np, Nc);
use_FP_gamma = true;   % default: use first-principles

if state.use_armax && state.col_Qhx <= nu_m
    qc    = state.col_Qhx;
    b_col = state.B_m(:, qc);    % [nx × 1]
    scale = state.ys / state.us(qc);

    % Pre-compute matrix powers  A^0, A^1, ..., A^Np
    A_powers = cell(Np+1, 1);
    A_powers{1} = eye(state.nx);
    for kk = 1:Np
        A_powers{kk+1} = state.A_m * A_powers{kk};
    end

    % Build Gamma from ARMAX impulse response
    Gamma_armax = zeros(Np, Nc);
    for ii = 1:Np
        for jj = 1:min(ii, Nc)
            lag = ii - jj;
            Gamma_armax(ii, jj) = state.C_m * A_powers{lag+1} * b_col * scale;
        end
    end

    % Bilinear sign check: ARMAX DC gain for Qhx vs current b_eff
    try
        g_dc = state.C_m * ((eye(state.nx) - state.A_m) \ b_col) * scale;
        if sign(g_dc) == sign(b_eff) && abs(g_dc) > 0.5
            % ARMAX and physics agree → use ARMAX Gamma
            Gamma = Gamma_armax;
            use_FP_gamma = false;
        end
        % If sign mismatch → bilinear averaging → fall through to FP
    catch
        % (I-A) may be singular for near-integrating systems
    end
end

if use_FP_gamma
    % First-principles Gamma using adaptive b_eff
    % b_eff adapts to current (Tin_cmd - T_k) → correct sign always
    for ii = 1:Np
        for jj = 1:min(ii, Nc)
            Gamma(ii, jj) = b_eff * sum(a_g .^ (0:(ii-jj)));
        end
    end
end

err_free = Y_free - T_ref;

Qvec = state.Qw_lo * ones(Np, 1);
Qvec(err_free > 0) = state.Qw_hi;
Qmat = diag(Qvec);
Rmat = state.Rw * eye(Nc);

H = 2 * (Gamma' * Qmat * Gamma + Rmat);
H = (H + H') / 2;
f = 2 * Gamma' * Qmat * err_free;

% Constraints: actuator bounds + rate limits
T_low = tril(ones(Nc));
A_in  = [ T_low; -T_low; eye(Nc); -eye(Nc)];
b_in  = [(state.Qhx_max - u_old)*ones(Nc,1);
         (u_old - state.Qhx_min)*ones(Nc,1);
          state.dQhx_max * ones(Nc,1);
          state.dQhx_max * ones(Nc,1)];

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
        u_seq  = max(state.Qhx_min, min(state.Qhx_max, u_seq));
        dU_opt = diff([u_old; u_seq]);
        dU_opt = max(-state.dQhx_max, min(state.dQhx_max, dU_opt));
    catch
        dU_opt = zeros(Nc, 1);
    end
end
state.dU_warm = dU_opt;

u_new = u_old + dU_opt(1);
u_new = max(state.Qhx_min, min(state.Qhx_max, u_new));

if abs(err_T) < 0.3
    u_new = u_new * 0.4;   % reduce to 40% when very close to ref
elseif abs(err_T) < 0.8
    u_new = u_new * 0.7;   % reduce to 70% when close
end

% Hard safety: no flow if Tin_cmd cannot usefully correct T
% (e.g. Tin = ambient, ΔT < 1°C → HX has no useful effect)
if abs(Tin_cmd - T_k) < 1.0
    u_new = 0;
end

state.T_prev     = T_k;
state.u_prev     = u_new;
state.Tin_prev   = Tin_cmd;
state.u_env_prev = u_env;

st_CtrlSignals.Qhx   = u_new;
st_CtrlSignals.Tin_hx = Tin_cmd;

end