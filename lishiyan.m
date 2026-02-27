%% annulus_contact_redesign_demo.m
% Redesigned force simulation model for annulus contact.
% - Normal force: configurable Winkler-linear / nonlinear-power law
% - Tangential force: configurable Coulomb / Stribeck-like stick-slip
% - Quasi-static equilibrium for [z, thx, thy]

clear; clc; close all;

%% 1) Parameters (SI)
P.Ro = 11e-3;
P.Ri =  9e-3;
P.dx =  0.05e-3;

% --- Normal model redesign ---
P.normal_model = 'power_winkler';    % 'linear_winkler' | 'power_winkler'
P.kw   = 6.0e8;                      % normal stiffness scale (N/m^(2+n))
P.nexp = 1.35;                       % pressure ~ indentation^nexp
P.cn   = 4.0e6;                      % optional normal damping per area (N·s/m^3)

% --- Compliance ---
P.kz   = 1e5;
P.kthx = 5e-2;
P.kthy = 5e-2;

% --- Tangential/friction redesign ---
P.friction_model = 'stribeck_bristle';   % 'coulomb_spring' | 'stribeck_bristle'
P.kt  = 0.22 * P.kw;                     % tangential spring stiffness per area
P.ct  = 2.0e5;                           % tangential damping per area
P.mu_static  = 0.25;
P.mu_dynamic = 0.16;
P.vs = 4e-6;                             % Stribeck transition speed (m/step)

% Solver
P.iter_max = 40;
P.relax    = 0.55;
P.tol      = 1e-9;
P.dt_step  = 1.0;                        % pseudo-time per simulation step

% Sensor axis misalignment
P.alpha_x = 2e-3;
P.alpha_y = -1e-3;

%% 2) Grid
[xg, yg, dA] = build_annulus_grid(P.Ri, P.Ro, P.dx);
N = numel(xg);
sx = zeros(N,1);
sy = zeros(N,1);

fprintf('Grid nodes in annulus: %d, dA=%.3e m^2\n', N, dA);

%% 3) Trajectory
thx_r = 0; thy_r = 0;
thx0 = +8e-5;
thy0 = -6e-5;
z0   = -30e-6;

nA = 260; dz_cmd = 0.25e-6;
nB = 300; du_cmd = 0.20e-6; dv_cmd = 0.00e-6;
T = nA + nB;

% Logs
log_zr  = zeros(1,T); log_z = zeros(1,T);
log_thx = zeros(1,T); log_thy = zeros(1,T);
log_Fx  = zeros(1,T); log_Fy = zeros(1,T); log_Fz = zeros(1,T); log_Fz_meas = zeros(1,T);
log_Mx  = zeros(1,T); log_My = zeros(1,T); log_Mz = zeros(1,T);
log_Ac  = zeros(1,T); log_gmin = zeros(1,T); log_stick_ratio = zeros(1,T);

%% 4) Simulation
z_r = z0; z = z0; thx = thx0; thy = thy0;

for k = 1:T
    dz_nom = 0;
    if k <= nA
        duv = [0;0];
        z_r = z_r + dz_cmd;
        dz_nom = dz_cmd;
    else
        duv = [du_cmd; dv_cmd];
        if mod(k-nA, 80) == 0
            du_cmd = -du_cmd;
        end
    end

    [z, thx, thy, out, sx, sy, stick_ratio] = quasistatic_solve(z_r, thx_r, thy_r, ...
        z, thx, thy, duv, dz_nom, xg, yg, dA, sx, sy, P);

    Fz_meas = out.Fz + P.alpha_x*out.Fx + P.alpha_y*out.Fy;

    log_zr(k)=z_r; log_z(k)=z; log_thx(k)=thx; log_thy(k)=thy;
    log_Fx(k)=out.Fx; log_Fy(k)=out.Fy; log_Fz(k)=out.Fz; log_Fz_meas(k)=Fz_meas;
    log_Mx(k)=out.Mx; log_My(k)=out.My; log_Mz(k)=out.Mz;
    log_Ac(k)=out.Ac; log_gmin(k)=out.gmin; log_stick_ratio(k)=stick_ratio;
end

%% 5) Plot
show_results(T, log_Fz, log_Fz_meas, log_Ac, log_Mx, log_My, log_Fx, log_Fy, ...
    log_stick_ratio, log_zr, log_z);

fprintf('Done. Redesign enabled: normal=%s, friction=%s\n', P.normal_model, P.friction_model);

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

function [z, thx, thy, out, sx, sy, stick_ratio] = quasistatic_solve(...
    z_r, thx_r, thy_r, z0, thx0, thy0, duv, dz_nom, xg, yg, dA, sx, sy, P)

    z = z0; thx = thx0; thy = thy0;
    for it = 1:P.iter_max
        [out, sx_new, sy_new, stick_ratio] = contact_with_friction(...
            [z;thx;thy], duv, dz_nom, xg, yg, dA, sx, sy, P);

        z_t   = z_r   - out.Fz / P.kz;
        thx_t = thx_r - out.Mx / P.kthx;
        thy_t = thy_r - out.My / P.kthy;

        z_new   = (1-P.relax)*z   + P.relax*z_t;
        thx_new = (1-P.relax)*thx + P.relax*thx_t;
        thy_new = (1-P.relax)*thy + P.relax*thy_t;

        step_norm = norm([z_new-z; thx_new-thx; thy_new-thy]);
        z = z_new; thx = thx_new; thy = thy_new;
        sx = sx_new; sy = sy_new;

        if step_norm < P.tol
            break;
        end
    end
end

function [out, sx, sy, stick_ratio] = contact_with_friction(zth, duv, dz_nom, xg, yg, dA, sx, sy, P)
    z = zth(1); thx = zth(2); thy = zth(3);

    g = -z + thx .* yg - thy .* xg;       % g<0 => penetration
    wn = max(-g, 0);
    p = normal_pressure(wn, dz_nom, P);

    inC = (wn > 0);
    Ac = sum(inC) * dA;

    Fz = sum(p) * dA;
    Mx = sum(yg .* p) * dA;
    My = -sum(xg .* p) * dA;
    gmin = min(g);

    Fx = 0; Fy = 0; Mz = 0; stick_ratio = 1.0;
    if Ac > 0 && any(inC)
        [tx, ty, sx, sy, stick_ratio] = friction_traction(inC, p, duv, sx, sy, P);

        idx = find(inC);
        Fx = sum(tx(idx)) * dA;
        Fy = sum(ty(idx)) * dA;
        Mz = sum(xg(idx).*ty(idx) - yg(idx).*tx(idx)) * dA;

        sx(~inC) = 0;
        sy(~inC) = 0;
    else
        sx(:) = 0;
        sy(:) = 0;
    end

    out = struct('Fx',Fx,'Fy',Fy,'Fz',Fz,'Mx',Mx,'My',My,'Mz',Mz,'Ac',Ac,'gmin',gmin);
end

function p = normal_pressure(wn, dz_nom, P)
    vz = dz_nom / max(P.dt_step, 1e-12);
    pn_damp = P.cn * max(vz, 0);

    switch P.normal_model
        case 'linear_winkler'
            p = P.kw .* wn + pn_damp;
        case 'power_winkler'
            p = P.kw .* (wn .^ P.nexp) + pn_damp;
        otherwise
            error('Unknown normal_model: %s', P.normal_model);
    end
end

function [tx, ty, sx, sy, stick_ratio] = friction_traction(inC, p, duv, sx, sy, P)
    du = duv(1); dv = duv(2);
    vx = du / max(P.dt_step,1e-12);
    vy = dv / max(P.dt_step,1e-12);
    vmag = sqrt(vx^2 + vy^2);

    sx_trial = sx + du;
    sy_trial = sy + dv;

    tx_trial = P.kt .* sx_trial + P.ct * vx;
    ty_trial = P.kt .* sy_trial + P.ct * vy;

    switch P.friction_model
        case 'coulomb_spring'
            mu_eff = P.mu_static;
        case 'stribeck_bristle'
            mu_eff = P.mu_dynamic + (P.mu_static - P.mu_dynamic) * exp(-(vmag / max(P.vs,1e-12))^2);
        otherwise
            error('Unknown friction_model: %s', P.friction_model);
    end

    tnorm = sqrt(tx_trial.^2 + ty_trial.^2) + 1e-18;
    tmax = mu_eff .* p;

    tx = zeros(size(tx_trial)); ty = zeros(size(ty_trial));
    idx = find(inC);
    scale = min(1, tmax(idx) ./ tnorm(idx));

    tx(idx) = tx_trial(idx) .* scale;
    ty(idx) = ty_trial(idx) .* scale;

    sx(idx) = tx(idx) ./ P.kt;
    sy(idx) = ty(idx) ./ P.kt;

    stick_ratio = mean(scale >= 0.999);
end

function show_results(T, log_Fz, log_Fz_meas, log_Ac, log_Mx, log_My, log_Fx, log_Fy, log_stick_ratio, log_zr, log_z)
    t = 1:T;

    figure('Name','Normal force & contact area');
    yyaxis left
    plot(t, log_Fz, 'LineWidth', 1.3); hold on;
    plot(t, log_Fz_meas, '--', 'LineWidth', 1.0);
    ylabel('Fz (N)'); yline(0.5,'k:','0.5N');

    yyaxis right
    plot(t, log_Ac*1e6, 'LineWidth', 1.3);
    ylabel('A_c (mm^2)'); xlabel('step'); grid on;
    legend('Fz true','Fz measured','Ac','Location','best');

    figure('Name','Tilt moments');
    plot(t, log_Mx*1e3, 'LineWidth', 1.2); hold on;
    plot(t, log_My*1e3, 'LineWidth', 1.2);
    ylabel('M (mN·m)'); xlabel('step'); legend('M_x','M_y','Location','best'); grid on;

    figure('Name','Friction forces and stick ratio');
    subplot(2,1,1);
    plot(t, log_Fx, 'LineWidth', 1.2); hold on;
    plot(t, log_Fy, 'LineWidth', 1.2);
    ylabel('Tangential force (N)'); legend('F_x','F_y','Location','best'); grid on;

    subplot(2,1,2);
    plot(t, 100*log_stick_ratio, 'LineWidth', 1.2);
    ylabel('Stick ratio (%)'); xlabel('step'); grid on;

    figure('Name','z commanded vs equilibrium');
    plot(t, (log_zr-log_zr(1))*1e6, 'LineWidth', 1.2); hold on;
    plot(t, (log_z-log_z(1))*1e6, 'LineWidth', 1.2);
    xlabel('step'); ylabel('\Delta z (\mum)');
    legend('z_r (command)','z (equilibrium)','Location','best'); grid on;
end
