function [st_CtrlSignals, state] = controller_DO(Timeline, obs, refs, env, future, st_CtrlSignals, state)
if nargin < 8 || isempty(state), state = struct(); end
if ~isfield(state,'init') || ~state.init
    DO_OUT = 3;   % DO = output 3  (pH=2, DO=3, Xalg=4, T=5)  1-indexed
    state.use_armax = false;
    state.has_qair  = false;

    try
        M   = load('armax_bioreactor_model.mat');
        mdl = M.models{DO_OUT};

        % Convert ARMAX → minimal discrete SS (already at Ts=60 s)
        sys = minreal(ss(idss(mdl)));
        state.A_m  = sys.A;            % [nx × nx]
        state.B_m  = sys.B;            % [nx × nu_m]
        state.C_m  = sys.C;            % [1  × nx]
        state.D_m  = sys.D;            % [1  × nu_m]
        state.nx   = size(sys.A, 1);
        state.nu_m = size(sys.B, 2);   % total model inputs

        % Normalization statistics
        state.y0_do = M.y_mean(DO_OUT);   % DO offset  [%sat]
        state.ys_do = M.y_std(DO_OUT);    % DO scale   [%sat]
        state.u0    = M.u_mean(:)';       % [1 × nu_m]
        state.us    = M.u_std(:)';        % [1 × nu_m]

        % Luenberger observer state & gain
        state.x_hat = zeros(state.nx, 1);
        state.Lobs  = 0.35 * ones(state.nx, 1);  % scalar output injection
        state.has_qair  = (state.nu_m > 4);
        state.qair_col  = 6;          % ← ADJUST if needed

        state.use_armax = true;
        fprintf('[DO-MPC] ARMAX loaded | nx=%d nu_m=%d has_qair=%d qair_col=%d\n',...
                state.nx, state.nu_m, state.has_qair, state.qair_col);
    catch ME
        fprintf('[DO-MPC] ARMAX not loaded (%s). First-principles fallback.\n',...
                ME.message);
    end

    state.Np = 20;    % prediction horizon [steps × 60s = 20 min]
    state.Nc = 8;     % control   horizon

    state.Qw_hi = 20.0;   % weight when DO > ref (photoinhibition risk)
    state.Qw_lo =  5.0;   % weight when DO < ref (mild; algae OK at 100%)
    state.Rw    =  0.15;  % smoothness weight (small → more aggressive)

    state.a_fp = 0.961;
    state.b_fp = -400.0;   
    state.u_max  = 500/1000/60;    % 500 mL/min → m³/s ≈ 8.33e-3
    state.u_min  = 0.0;
    state.du_max = state.u_max / 4; % max rate-of-change per step (faster than v1)
    state.d_hat   = 0.0;
    state.alpha_d = 0.65;   % was 0.30 in v1 — much faster convergence
    state.u_prev  = 0.0;
    state.DO_prev = obs.DO;
    state.dU_warm = zeros(state.Nc, 1);

    state.init = true;
end
DO_k  = obs.DO;       % [% sat]
u_old = state.u_prev; % last Qair [m³/s]
a     = state.a_fp;
b     = state.b_fp;
Np    = state.Np;
Nc    = state.Nc;

DO_ref = 150.0;
if isfield(refs,'DO') && ~isempty(refs.DO), DO_ref = refs.DO; end


% Residual between measurement and first-principles prediction
err_obs     = DO_k - (a * state.DO_prev + b * u_old);
state.d_hat = (1 - state.alpha_d)*state.d_hat + state.alpha_d*err_obs;
d_hat       = state.d_hat;

if state.use_armax
    nu_m   = state.nu_m;
    u_env  = zeros(nu_m, 1);

    % Map env struct fields to ARMAX input columns
    env_fields = {'Temp_ext','RadGlobal','RH','Wind'};
    for ci = 1:min(4, nu_m)
        fn = env_fields{ci};
        if isfield(env, fn) && ~isempty(env.(fn))
            u_env(ci) = (env.(fn) - state.u0(ci)) / state.us(ci);
        end
    end

    % Qair column in ARMAX (if model has control inputs)
    if state.has_qair && state.qair_col <= nu_m
        u_env(state.qair_col) = (u_old - state.u0(state.qair_col)) / ...
                                  state.us(state.qair_col);
    end

    % Luenberger observer update
    y_meas_n = (DO_k - state.y0_do) / state.ys_do;
    y_hat_n  = state.C_m * state.x_hat + state.D_m * u_env;
    innov    = y_meas_n - y_hat_n;
    state.x_hat = state.A_m * state.x_hat + state.B_m * u_env + ...
                  state.Lobs * innov;
end

rad_now  = max(env.RadGlobal, 1);
d_future = d_hat * ones(Np, 1);

if isfield(future,'RadGlobal') && ~isempty(future.RadGlobal)
    d_ph  = max(d_hat, 0);   % photosynthesis component (drives DO up)
    d_rsp = min(d_hat, 0);   % respiration  component  (drives DO down)
    for ii = 1:Np
        r_f = max(future.RadGlobal(min(ii, numel(future.RadGlobal))), 0);
        d_future(ii) = d_ph * (r_f / rad_now) + d_rsp;
    end
end
Y_free = zeros(Np, 1);

if state.use_armax
    % ---- ARMAX-based free response (superior disturbance prediction) ----
    x_sim = state.x_hat;
    nu_m  = state.nu_m;

    for ii = 1:Np
        % Future env vector (start from current, update with forecast)
        uf = u_env;   % copy current normalised env

        % Radiation forecast
        if nu_m >= 2 && isfield(future,'RadGlobal') && ~isempty(future.RadGlobal)
            r_f = max(future.RadGlobal(min(ii, numel(future.RadGlobal))), 0);
            uf(2) = (r_f - state.u0(2)) / state.us(2);
        end
        % Ambient temperature forecast
        if nu_m >= 1 && isfield(future,'Temp_ext') && ~isempty(future.Temp_ext)
            t_f = future.Temp_ext(min(ii, numel(future.Temp_ext)));
            uf(1) = (t_f - state.u0(1)) / state.us(1);
        end
        % Hold Qair at u_old in free response (already set via u_env above)

        y_n = state.C_m * x_sim + state.D_m * uf;
        Y_free(ii) = y_n * state.ys_do + state.y0_do;
        x_sim = state.A_m * x_sim + state.B_m * uf;
    end

else
    % ---- Fallback: disturbance-observer-based free response ----
    xk = DO_k;
    for ii = 1:Np
        xk = a*xk + b*u_old + d_future(ii);
        Y_free(ii) = xk;
    end
end

b_eff = b;   % default first-principles gain

if state.use_armax && state.has_qair
    qc = state.qair_col;
    if qc <= state.nu_m
        % First-step impulse response of ARMAX for Qair input (normalised)
        b_norm = state.C_m * state.B_m(:, qc) + state.D_m(qc);
        b_phys = b_norm * state.ys_do / state.us(qc);
        % Sanity check: must be negative (air strips dissolved O2)
        if b_phys < -1
            b_eff = b_phys;
            fprintf('[DO-MPC] b_eff from ARMAX: %.2f\n', b_eff);
        else
            fprintf('[DO-MPC] b_phys=%.4f invalid (not negative), using b_fp\n', b_phys);
        end
    end
end



Gamma = zeros(Np, Nc);
for ii = 1:Np
    for jj = 1:min(ii, Nc)
        Gamma(ii, jj) = b_eff * sum(a .^ (0:(ii-jj)));
    end
end

err_free = Y_free - DO_ref;   % [Np × 1]


Qvec = state.Qw_lo * ones(Np, 1);
Qvec(err_free > 0) = state.Qw_hi;    % DO above ref → heavier penalty
Qmat = diag(Qvec);
Rmat = state.Rw * eye(Nc);

% QP matrices:  min  0.5*dU'*H*dU + f'*dU
H = 2 * (Gamma' * Qmat * Gamma + Rmat);
H = (H + H') / 2;             % enforce symmetry (avoid numerical drift)
f = 2 * Gamma' * Qmat * err_free;

% Constraint matrices (actuator bounds + rate limits)
T_low = tril(ones(Nc));
A_in  = [ T_low; -T_low; eye(Nc); -eye(Nc)];
b_in  = [(state.u_max - u_old)*ones(Nc,1);
         (u_old - state.u_min)*ones(Nc,1);
          state.du_max * ones(Nc,1);
          state.du_max * ones(Nc,1)];

% Solve QP
dU_opt = zeros(Nc, 1);
solved = false;

% Primary: quadprog (Optimization Toolbox)
if exist('quadprog','file') == 2
    try
        qp_opts = optimoptions('quadprog',...
                               'Display',              'off',...
                               'Algorithm',            'interior-point-convex',...
                               'MaxIterations',        400,...
                               'OptimalityTolerance',  1e-7);
        x0_warm = [state.dU_warm(2:end); 0];    % shifted warm start
        [sol, ~, ef] = quadprog(H, f, A_in, b_in, [], [], [], [], x0_warm, qp_opts);
        if ef >= 1
            dU_opt = sol;
            solved = true;
        end
    catch
    end
end

% Fallback: projected unconstrained solution
if ~solved
    try
        dU_unc = -(H \ f);
        u_seq  = u_old + cumsum(dU_unc);
        u_seq  = max(state.u_min, min(state.u_max, u_seq));
        dU_opt = diff([u_old; u_seq]);
        dU_opt = max(-state.du_max, min(state.du_max, dU_opt));
    catch
        dU_opt = zeros(Nc, 1);
    end
end
state.dU_warm = dU_opt;   % warm start for next step

u_new = u_old + dU_opt(1);
u_new = max(state.u_min, min(state.u_max, u_new));

is_night = (env.RadGlobal < 10);   % [W/m²] threshold for dark
if is_night && DO_k < (DO_ref - 5)
    u_new = 0;
end

state.DO_prev = DO_k;
state.u_prev  = u_new;

st_CtrlSignals.Qair = u_new;

end