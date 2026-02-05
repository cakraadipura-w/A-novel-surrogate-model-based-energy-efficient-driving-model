%% generate_dataset_midjourney_demo_3experts.m
% MID-JOURNEY dataset generation demo using 3 experts: CC, CR, CC_CR
% Context = (checkpoint position, current speed, remaining-time target, mass estimate)
% Label   = (best_mode, best_X) from offline best-of-3 robust search

clc; clear; close all;

%% ----------- USER SETTINGS -----------
routeMatFile = 'xiau_liu_route.mat';         % must contain vel_profile, station_info, gradient, terminal (and maybe Terminal_time)
rollingStockScript = 'rollingstock_Xiau_liu2.m';

N_context    = 8;     % number of mid-journey contexts
M_candidates = 40;    % candidates per strategy per context
massScenarioFactors = [0.9, 1.0, 1.1];  % robust mass scenarios
timeTightRange = [0.70, 1.00];          % remaining-time target = baseline_remaining_time * U(0.70..1.00)

% checkpoint ratio along distance (0..1). You can randomize too.
checkpointRange = [0.25, 0.75];         % we sample checkpoint between 25% and 75%

outPrefix = 'dataset_midjourney_3experts_demo';

%% ----------- GLOBALS (consistent with your simulator style) -----------
global vel_profile station_info gradient terminal Terminal_time;
global Mass lambda inertial_mass Davis;
global V1_traction V2_traction V3_traction V1_brake V2_brake V3_brake;
global Max_tractive_power Max_brake_power max_speed gravity;
global max_traction max_brake max_accel_trac max_accel_brake;
global var v_init;     % v_init is our mid-journey initial speed (m/s)
global Terminal_time;

% Load route + rollingstock
if ~exist(routeMatFile,'file'); error('Route mat not found: %s', routeMatFile); end
load(routeMatFile);

if ~exist(rollingStockScript,'file'); error('Rollingstock script not found: %s', rollingStockScript); end
run(rollingStockScript);

% Safety defaults if missing
if ~exist('Terminal_time','var') || isempty(Terminal_time)
    Terminal_time = 30; % seconds (fallback)
end

gravity = 9.8;
if exist('rotary','var') && ~isempty(rotary)
    lambda = rotary;
end

% Update accel limits
if max_traction < 1000, max_traction = max_traction * 1000; end
if max_brake   < 1000, max_brake   = max_brake   * 1000; end
real_mass_kg = Mass * 1000;
max_accel_trac  = max_traction / real_mass_kg;
max_accel_brake = max_brake   / real_mass_kg;

%% ----------- Strategy function handles -----------
simCC   = @simulation_fun_CC;
simCR   = @simulation_fun_CR;
simCCCR = @simulation_fun_CC_CR;

strategies = {'CC','CR','CC_CR'};
simFcns    = {simCC, simCR, simCCCR};

%% ----------- Keep a copy of original route globals -----------
orig.vel_profile  = vel_profile;
orig.gradient     = gradient;
orig.station_info = station_info;
orig.terminal     = terminal;

Mass_nominal = Mass;

%% ----------- Step 0: Build a baseline run (to get (s_now, v_now)) -----------
% Baseline: use CC_CR with a simple var pattern & one random X
var = build_var_pattern_steepdownhill(orig.vel_profile, orig.gradient);

X0 = sample_candidates_CC_CR(1, var, orig.vel_profile);
v_init = []; % start from 0 at the beginning of the trip
[r0, ~, s0, v0, ~] = simCCCR(X0);

% s0 is in meters, v0 is in m/s (from your sim output)
dist_total_m = max(s0);

fprintf('Baseline computed. Total distance = %.1f m\n', dist_total_m);

%% ----------- Build MID-JOURNEY dataset -----------
rows = struct([]);

for i = 1:N_context

    % 1) Sample a checkpoint along the trip
    alpha = checkpointRange(1) + (checkpointRange(2)-checkpointRange(1))*rand();
    s_now_m = alpha * dist_total_m;

    % Find closest index in baseline arrays
    [~, idxNow] = min(abs(s0 - s_now_m));
    v_now = v0(idxNow);              % m/s
    if ~isfinite(v_now) || v_now < 0, v_now = 0; end

    % 2) Build remaining route by trimming profiles at s_now
    s_now_km = s_now_m / 1000;
    [vel_rem, grad_rem, st_rem, term_rem] = trim_route(orig, s_now_km);

    % Set globals to remaining route
    vel_profile  = vel_rem;
    gradient     = grad_rem;
    station_info = st_rem;
    terminal     = term_rem;

    % Rebuild var for remaining route (CC_CR only)
    var = build_var_pattern_steepdownhill(vel_profile, gradient);

    % 3) Compute baseline remaining time for THIS remaining route
    % (use a simple CC_CR candidate, starting from current speed v_now)
    v_init = v_now;
    Xbase_rem = sample_candidates_CC_CR(1, var, vel_profile);
    [rt_base_rem, ~] = simCCCR(Xbase_rem);
    T_base_rem = sum(rt_base_rem);

    % 4) Sample a NEW remaining-time target (disturbance / recovery)
    T_rem_target = T_base_rem * (timeTightRange(1) + (timeTightRange(2)-timeTightRange(1))*rand());

    % 5) Sample mass estimate for this context
    m_hat = Mass_nominal * (0.90 + 0.20*rand());   % 0.9..1.1 nominal
    masses = m_hat .* massScenarioFactors;
    K_mass = numel(masses);

    % 6) Best-of-3 robust search: choose best strategy + X
    best = struct();

    for s = 1:numel(strategies)
        sName = strategies{s};
        simFn = simFcns{s};

        % sample candidates
        nSeg = size(vel_profile,1) - 1;
        switch sName
            case 'CC'
                Xcand = sample_candidates_CC(M_candidates, nSeg, vel_profile);
            case 'CR'
                Xcand = sample_candidates_CR(M_candidates, nSeg, vel_profile);
            case 'CC_CR'
                Xcand = sample_candidates_CC_CR(M_candidates, var, vel_profile);
        end

        J = inf(M_candidates,1);
        Tworst = inf(M_candidates,1);
        Emean  = inf(M_candidates,1);

        for j = 1:M_candidates

            T_k = zeros(K_mass,1);
            E_k = zeros(K_mass,1);

            for k = 1:K_mass
                set_mass_and_update(masses(k));
                v_init = v_now;

                [rt_vec, E] = simFn(Xcand(j,:));
                T_k(k) = sum(rt_vec);
                E_k(k) = E;
            end

            % Robust feasibility for remaining-time target
            if max(T_k) <= T_rem_target
                J(j) = mean(E_k);
                Tworst(j) = max(T_k);
                Emean(j)  = mean(E_k);
            else
                J(j) = inf;
            end

            % restore nominal mass
            set_mass_and_update(Mass_nominal);
        end

        [Jbest, idxBest] = min(J);
        best.(sName).J = Jbest;
        best.(sName).X = Xcand(idxBest,:);
        best.(sName).Tworst = Tworst(idxBest);
        best.(sName).Emean  = Emean(idxBest);
    end

    % Winner
    [Jwin, which] = min([best.CC.J, best.CR.J, best.CC_CR.J]);
    winMode = strategies{which};
    Xwin = best.(winMode).X;
    Tw   = best.(winMode).Tworst;
    Em   = best.(winMode).Emean;

    fprintf('Context %d/%d | alpha=%.2f | v_now=%.2f m/s | T_rem=%.1f s | m_hat=%.2f | WIN=%s | J=%.4f | Tw=%.1f\n',...
        i, N_context, alpha, v_now, T_rem_target, m_hat, winMode, Jwin, Tw);

    % Save dataset row
    rows(i).id         = i;
    rows(i).alpha      = alpha;
    rows(i).s_now_m    = s_now_m;
    rows(i).v_now_mps  = v_now;
    rows(i).T_rem_s    = T_rem_target;
    rows(i).m_hat      = m_hat;
    rows(i).best_mode  = winMode;
    rows(i).Jwin       = Jwin;
    rows(i).Tworst     = Tw;
    rows(i).Emean      = Em;
    rows(i).Xwin       = mat2str(Xwin, 4);
    rows(i).nSeg_rem   = size(vel_profile,1)-1;
    rows(i).dimX_win   = numel(Xwin);

    % Restore original route globals for next context baseline reference
    vel_profile  = orig.vel_profile;
    gradient     = orig.gradient;
    station_info = orig.station_info;
    terminal     = orig.terminal;
end

T = struct2table(rows);
save([outPrefix '.mat'], 'T');
writetable(T, [outPrefix '.csv']);
fprintf('\nSaved: %s.mat and %s.csv\n', outPrefix, outPrefix);

%% ================= LOCAL HELPER FUNCTIONS =================

function [vel_rem, grad_rem, st_rem, term_rem] = trim_route(orig, s0_km)
    % Trim vel_profile, gradient, station_info, terminal to start at s0_km
    vel_rem  = trim_piecewise(orig.vel_profile, s0_km);
    grad_rem = trim_piecewise(orig.gradient,    s0_km);

    dist_end_km = max(orig.vel_profile(:,1)) - s0_km;

    % Station info: simplest remaining segment: start(0) -> end(dist_end_km)
    st_rem = orig.station_info;
    st_rem = st_rem([1 end], :);          % keep first+last row structure
    st_rem(1,1) = 0;
    st_rem(2,1) = max(dist_end_km, 0.001);

    % Terminal: keep a stop at the end
    term_rem = orig.terminal;
    if isempty(term_rem)
        term_rem = [st_rem(2,1), 0];
    else
        term_rem = term_rem(end,:);
        term_rem(1,1) = st_rem(2,1);
    end
end

function Arem = trim_piecewise(A, s0_km)
    % A(:,1) is distance in km, A(:,2) is value (speed limit or gradient)
    d = A(:,1);
    v = A(:,2);

    if s0_km <= d(1)
        Arem = A;
        Arem(:,1) = Arem(:,1) - s0_km;
        Arem(1,1) = 0;
        return
    end

    % find segment where s0_km lies
    idx = find(d <= s0_km, 1, 'last');
    if idx == numel(d)
        idx = numel(d)-1;
    end

    v0 = v(idx); % piecewise-constant value in this segment
    d_next = d(idx+1:end) - s0_km;
    v_next = v(idx+1:end);

    Arem = [[0, v0]; [d_next, v_next]];
    Arem(Arem(:,1) < 0, 1) = 0;
end

function var_out = build_var_pattern_steepdownhill(velp, grad)
    % Simple steep-downhill heuristic -> produces var pattern for CC_CR
    global Davis Mass gravity;
    nSeg = size(velp,1) - 1;
    var_out = zeros(1,nSeg);

    R_20 = Davis(1) + Davis(2)*(20/3.6) + Davis(3)*(20/3.6)^2;
    min_steep = -R_20 / Mass / gravity;

    for i = 2:size(velp,1)
        found = false;
        vel_start = velp(i-1,1);
        vel_end   = velp(i,1);

        for j = 2:size(grad,1)
            grad_val   = grad(j-1,2);
            grad_start = grad(j-1,1);
            grad_end   = grad(j,1);

            is_steep = (grad_val <= min_steep);
            if is_steep
                has_overlap = (vel_start < grad_end) && (vel_end > grad_start);
                if has_overlap
                    if vel_start >= grad_start && vel_end <= grad_end
                        var_out(i-1) = 1; found = true; break; % full overlap
                    else
                        var_out(i-1) = 3; found = true; break; % partial overlap
                    end
                end
            end
        end

        if ~found
            var_out(i-1) = 2;
        end
    end
end

function set_mass_and_update(Mass_new)
    global Mass max_traction max_brake max_accel_trac max_accel_brake;
    Mass = Mass_new;
    real_mass_kg = Mass * 1000;
    max_accel_trac  = max_traction / real_mass_kg;
    max_accel_brake = max_brake   / real_mass_kg;
end

function X = sample_candidates_CC(M, nSeg, velp)
    % X = [cruise(1..nSeg), coast(1..nSeg)] (km/h)
    Vlim = velp(1:nSeg,2);
    cruise = zeros(M,nSeg);
    coast  = zeros(M,nSeg);

    for i = 1:nSeg
        c_hi = Vlim(i);
        c_lo = max(20, 0.60*c_hi);
        cruise(:,i) = c_lo + (c_hi - c_lo)*rand(M,1);
        coast(:,i)  = max(15, cruise(:,i) - (1 + min(15,0.2*c_hi)*rand(M,1)));
    end
    X = [cruise, coast];
end

function X = sample_candidates_CR(M, nSeg, velp)
    % X = [diff_high_low, diff_high_limit] (km/h)
    Vlim = velp(1:nSeg,2);
    dHL  = zeros(M,nSeg);
    dHLM = zeros(M,nSeg);

    for i = 1:nSeg
        slack = max(Vlim(i) - 20, 5);
        dHLM(:,i) = 0.0 + 0.5*slack*rand(M,1);
        dHL(:,i)  = 0.0 + (slack - dHLM(:,i)).*rand(M,1);
    end
    X = [dHL, dHLM];
end

function X = sample_candidates_CC_CR(M, var, velp)
    nSeg = length(var);
    dim  = sum(var);
    X = zeros(M, dim);
    Vlim = velp(1:nSeg,2);

    for j = 1:M
        idx = 1;
        for i = 1:nSeg
            vL = Vlim(i);

            if var(i)==1
                high = max(20, 0.50*vL) + (min(vL-5,vL)-max(20,0.50*vL))*rand();
                X(j,idx) = high; idx = idx + 1;

            elseif var(i)==2
                cruise = max(20, 0.60*vL) + (vL - max(20,0.60*vL))*rand();
                coast  = max(15, 0.40*vL) + (cruise - max(15,0.40*vL))*rand();
                X(j,idx)   = cruise;
                X(j,idx+1) = coast;
                idx = idx + 2;

            elseif var(i)==3
                high = max(25, 0.65*vL) + (vL-5 - max(25,0.65*vL))*rand();
                low1 = max(20, 0.45*vL) + (high - max(20,0.45*vL))*rand();
                low2 = max(15, 0.25*vL) + (low1 - max(15,0.25*vL))*rand();
                X(j,idx)   = high;
                X(j,idx+1) = low1;
                X(j,idx+2) = low2;
                idx = idx + 3;
            end
        end
    end
end
