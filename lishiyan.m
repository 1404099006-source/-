%% annulus_contact_demo.m
% Single-file demo: quasi-static annulus (ring) contact + friction (stick-slip)
% Contact: ideal plane ring (Ro=11mm, Ri=9mm) vs ideal plane substrate
% Normal: Winkler foundation p = kw * max(-g,0)
% Friction: tangential spring + Coulomb limit (stick-slip), per grid node
% Quasi-static solve each step for [z, thx, thy] using fixed-point iteration:
%   z   = z_r   + Fz_contact/kz
%   thx = thx_r + Mx_contact/kthx
%   thy = thy_r + My_contact/kthy
%
% Outputs: Fz, Fx, Fy, Mx, My, Mz, contact area Ac, angles, etc.

clear; clc; close all;

%% ----------------------------
% 1) Parameters (SI units)
% ----------------------------
P.Ro = 11e-3;           % outer radius (m)
P.Ri =  9e-3;           % inner radius (m)
P.dx =  0.05e-3;        % Cartesian grid spacing (m) 0.05mm

% Target: ~0.5 N at ~5 um indentation when fully in contact (approx)
P.kw = 8e8;             % normal stiffness per area (N/m^3)

% Gripper/compliance (quasi-static)
P.kz   = 1e5;           % N/m
P.kthx = 5e-2;          % N*mthx_t/rad  (tune)
P.kthy = 5e-2;          % N*m/rad  (tune)

% Friction (stick-slip)
P.mu = 0.2;             % friction coefficient
P.kt = 0.3 * P.kw;      % tangential stiffness per area (N/m^3)

% Quasi-static iteration
P.iter_max = 30;
P.relax    = 0.6;       % 0<relax<=1
P.tol      = 1e-9;      % tolerance for [z,thx,thy] update

% Sensor axis misalignment (to show Fz_meas affected by Fx,Fy) (optional)
P.alpha_x = 2e-3;       % rad (small)
P.alpha_y = -1e-3;      % rad (small)

%% ----------------------------
% 2) Build annulus Cartesian grid
% ----------------------------
[xg, yg, dA] = build_annulus_grid(P.Ri, P.Ro, P.dx);
N = numel(xg);

% Friction tangential spring state per node (sx, sy)
sx = zeros(N,1);
sy = zeros(N,1);

fprintf('Grid nodes in annulus: %d, dA=%.3e m^2\n', N, dA);

%% ----------------------------
% 3) Simulation plan
% ----------------------------
% Step plan:
%   Phase A: approach in z_r until contact and build up to ~0.5N
%   Phase B: while holding z_r near target region, move uv back & forth
%
% We control nominal (robot) values z_r, thx_r, thy_r.
% Here thx_r, thy_r fixed (robot not actively controlling tilt).
thx_r = 0; thy_r = 0;

% Initial small misalignment (lens starts slightly tilted)
thx0 = +8e-5;    % rad  (~0.00008)
thy0 = -6e-5;    % rad
z0   = -30e-6;   % m  (start with separation: negative means still gap in our g=-z+... convention)

% Commands
nA = 260;        % approach steps
dz_cmd = 0.25e-6; % m per step (0.25 um)

nB = 300;        % uv motion steps
du_cmd = 0.20e-6; % m per step (0.2 um)
dv_cmd = 0.00e-6;

% Total
T = nA + nB;

% Logs
log_zr  = zeros(1,T);
log_z   = zeros(1,T);
log_thx = zeros(1,T);
log_thy = zeros(1,T);

log_Fx = zeros(1,T);
log_Fy = zeros(1,T);
log_Fz = zeros(1,T);
log_Fz_meas = zeros(1,T);

log_Mx = zeros(1,T);
log_My = zeros(1,T);
log_Mz = zeros(1,T);

log_Ac = zeros(1,T);
log_gmin = zeros(1,T);
log_stick_ratio = zeros(1,T); % fraction of contact nodes sticking

%% ----------------------------
% 4) Run simulation
% ----------------------------
z_r = z0;       % nominal robot z
z   = z0;       % actual (solved) z
thx = thx0;
thy = thy0;

for k = 1:T
    % Command increments
    if k <= nA
        duv = [0;0];
        z_r = z_r + dz_cmd;    % move upward
    else
        % Keep z_r roughly constant during uv sliding (or slowly increase if you want)
        duv = [du_cmd; dv_cmd];
        % make uv oscillate for visibility
        if mod(k-nA, 80) == 0
            du_cmd = -du_cmd;
        end
    end

    % Quasi-static solve for (z,thx,thy) given z_r and current contact/friction state
    [z, thx, thy, out, sx, sy, stick_ratio] = quasistatic_solve(z_r, thx_r, thy_r, ...
        z, thx, thy, duv, xg, yg, dA, sx, sy, P);

    % "Measured" Fz with tiny axis misalignment (optional realism)
    Fz_meas = out.Fz + P.alpha_x*out.Fx + P.alpha_y*out.Fy;

    % Log
    log_zr(k)  = z_r;
    log_z(k)   = z;
    log_thx(k) = thx;
    log_thy(k) = thy;

    log_Fx(k) = out.Fx;
    log_Fy(k) = out.Fy;
    log_Fz(k) = out.Fz;
    log_Fz_meas(k) = Fz_meas;

    log_Mx(k) = out.Mx;
    log_My(k) = out.My;
    log_Mz(k) = out.Mz;

    log_Ac(k) = out.Ac;
    log_gmin(k) = out.gmin;
    log_stick_ratio(k) = stick_ratio;
end

%% ----------------------------
% 5) Plots
% ----------------------------
t = 1:T;

figure('Name','Normal force & contact area');
yyaxis left
plot(t, log_Fz, 'LineWidth', 1.3); hold on;
plot(t, log_Fz_meas, '--', 'LineWidth', 1.0);
ylabel('Fz (N)');
yline(0.5,'k:','0.5N');

yyaxis right
plot(t, log_Ac*1e6, 'LineWidth', 1.3);
ylabel('Contact area A_c (mm^2)');
xlabel('step');
legend('Fz true','Fz meas (with tilt)','A_c','Location','best');
grid on;

figure('Name','Angles and moments');
subplot(2,1,1);
plot(t, log_thx*1e6, 'LineWidth', 1.2); hold on;
plot(t, log_thy*1e6, 'LineWidth', 1.2);
ylabel('\theta (\murad)');
legend('\theta_x','\theta_y','Location','best');
grid on;

subplot(2,1,2);
plot(t, log_Mx*1e3, 'LineWidth', 1.2); hold on;
plot(t, log_My*1e3, 'LineWidth', 1.2);
ylabel('M (mN·m)');
xlabel('step');
legend('M_x','M_y','Location','best');
grid on;

figure('Name','Friction forces and stick ratio');
subplot(2,1,1);
plot(t, log_Fx, 'LineWidth', 1.2); hold on;
plot(t, log_Fy, 'LineWidth', 1.2);
ylabel('Tangential force (N)');
legend('F_x','F_y','Location','best');
grid on;

subplot(2,1,2);
plot(t, 100*log_stick_ratio, 'LineWidth', 1.2);
ylabel('Stick ratio (%)');
xlabel('step');
grid on;

figure('Name','z: commanded vs actual');
plot(t, (log_zr-log_zr(1))*1e6, 'LineWidth', 1.2); hold on;
plot(t, (log_z-log_z(1))*1e6, 'LineWidth', 1.2);
xlabel('step');
ylabel('\Delta z (\mum)');
legend('z_r (command)','z (actual equilibrium)','Location','best');
grid on;

fprintf('Done. If Fz does not reach 0.5N, increase dz_cmd or kw.\n');

%% ============================
% Local functions
% ============================

function [xg, yg, dA] = build_annulus_grid(Ri, Ro, dx)
    xs = -Ro:dx:Ro;
    ys = -Ro:dx:Ro;
    [X,Y] = meshgrid(xs, ys);
    R = sqrt(X.^2 + Y.^2);
    mask = (R >= Ri) & (R <= Ro);
    xg = X(mask);
    yg = Y(mask);
    dA = dx*dx;
end

function [z, thx, thy, out, sx, sy, stick_ratio] = quasistatic_solve( ...
    z_r, thx_r, thy_r, z0, thx0, thy0, duv, xg, yg, dA, sx, sy, P)
% Fixed-point iteration with relaxation for z,thx,thy.
% Friction tangential spring updated once per outer step (using duv) inside contact eval.

    z = z0; thx = thx0; thy = thy0;

    for it = 1:P.iter_max
        % Evaluate contact + friction using current (z,thx,thy) and duv increment
        [out, sx_new, sy_new, stick_ratio] = contact_with_friction([z;thx;thy], duv, xg, yg, dA, sx, sy, P);

        % Fixed-point targets from compliance equilibrium
        z_t   = z_r   - out.Fz / P.kz;
        thx_t = thx_r - out.Mx / P.kthx;
        thy_t = thy_r - out.My / P.kthy;

        % Relax update
        z_new   = (1-P.relax)*z   + P.relax*z_t;
        thx_new = (1-P.relax)*thx + P.relax*thx_t;
        thy_new = (1-P.relax)*thy + P.relax*thy_t;

        step_norm = norm([z_new-z; thx_new-thx; thy_new-thy]);

        z = z_new; thx = thx_new; thy = thy_new;

        % Update friction state only after computing traction for this iter
        % To keep iteration stable, we update friction state at the end of each iter,
        % but note: this is an approximation (still works well for quasi-static small steps).
        sx = sx_new;
        sy = sy_new;

        if step_norm < P.tol
            break;
        end
    end
end

function [out, sx, sy, stick_ratio] = contact_with_friction(zth, duv, xg, yg, dA, sx, sy, P)
% zth = [z; thx; thy]
% Computes normal contact (Winkler) on annulus + tangential friction with stick-slip.

    z   = zth(1);
    thx = zth(2);
    thy = zth(3);

    % --- Normal contact (ideal plane/plane gap) ---
    % g = -z + thx*y - thy*x  (g>0 separated, g<0 penetration)
    g = -z + thx .* yg - thy .* xg;
    wn = max(-g, 0);
    p  = P.kw .* wn;

    inC = (wn > 0);
    Ac  = sum(inC) * dA;

    Fz = sum(p) * dA;
    Mx = sum(yg .* p) * dA;
    My = -sum(xg .* p) * dA;

    gmin = min(g);

    % --- Tangential friction ---
    Fx = 0; Fy = 0; Mz = 0;
    stick_ratio = 1.0;

    if Ac <= 0 || ~any(inC)
        % No contact -> reset tangential springs
        sx(:) = 0; sy(:) = 0;
        stick_ratio = 1.0;
    else
        du = duv(1); dv = duv(2);

        % Trial stick displacement update (uniform)
        sx_trial = sx + du;
        sy_trial = sy + dv;

        % Trial traction
        tx_trial = P.kt .* sx_trial;
        ty_trial = P.kt .* sy_trial;

        tnorm = sqrt(tx_trial.^2 + ty_trial.^2) + 1e-18;
        tmax  = P.mu .* p;

        % Apply only on contact nodes
        tx = zeros(size(tx_trial));
        ty = zeros(size(ty_trial));

        idx = find(inC);
        scale = ones(size(idx));

        % Stick-slip scaling
        scale = min(1, tmax(idx) ./ tnorm(idx));
        tx(idx) = tx_trial(idx) .* scale;
        ty(idx) = ty_trial(idx) .* scale;

        % Update spring state consistent with actual traction
        % (slip nodes get truncated)
        sx(idx) = tx(idx) ./ P.kt;
        sy(idx) = ty(idx) ./ P.kt;

        % Nodes not in contact: reset springs
        idx0 = find(~inC);
        sx(idx0) = 0;
        sy(idx0) = 0;

        % Integrate tangential force and torsional moment
        Fx = sum(tx(idx)) * dA;
        Fy = sum(ty(idx)) * dA;
        Mz = sum(xg(idx).*ty(idx) - yg(idx).*tx(idx)) * dA;

        stick_ratio = mean(scale >= 0.999); % approx fraction sticking among contact nodes
    end

    out.Fx = Fx; out.Fy = Fy; out.Fz = Fz;
    out.Mx = Mx; out.My = My; out.Mz = Mz;
    out.Ac = Ac;
    out.gmin = gmin;
end