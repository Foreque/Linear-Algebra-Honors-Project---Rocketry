clear, clc, close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'sim'));
figDir = fullfile(here, '..', 'docs', 'figures');
if ~isfolder(figDir), mkdir(figDir); end

masses    = [6.369 8 9 10 10.4 10.5 10.6 10.65 10.7 12];
nodes     = 0.80:0.05:1.20;
n         = numel(nodes);
dM        = nodes(2) - nodes(1);
sigma_357 = 0.00987;                 % from A2a
nRun      = numel(masses);

M_bo   = zeros(1, nRun);
kap    = zeros(1, nRun);
minCnt = zeros(1, nRun);
maxse  = NaN(1, nRun);
maxerr = NaN(1, nRun);
tanT   = NaN(1, nRun);
smin   = NaN(1, nRun);
col9   = NaN(1, nRun);
% Loading RasAero Data
ras = loadRasAero();                     % read the CSVs and fit the atmosphere once
out = simFlight(m_wet, ras);             % each run reuses the same tables
for p = 1:nRun
    o = simFlight(masses(p));

    t  = o.t(1:end-1);
    v  = o.v(1:end-1);
    mg = o.m_grid(1:end-1);
    f  = -o.D_hist ./ mg;
    q  = 0.5 * o.rho_hist .* v.^2;
    M_bo(p) = interp1(t, o.M_hist, o.t_bo);

    k = 1:8:numel(f);
    t = t(k); f = f(k); q = q(k); mg = mg(k); M = o.M_hist(k);
    mask = (t > o.t_bo) & (M >= 0.8) & (M <= 1.2);
    Mm = M(mask);

    cnt       = sum(abs(Mm(:) - nodes) < dM, 1);
    minCnt(p) = min(cnt);

    A = buildA(Mm, q(mask), mg(mask), nodes, o.S);
    b = -f(mask);
    b = b(:);
    kap(p)  = cond(A);
    smin(p) = min(svd(A));
    col9(p) = norm(A(:, end));

    if minCnt(p) > 0
        c       = A \ b;
        tanT(p) = norm(b - A*c)/norm(A*c);
        [~, R]  = qr(A / sigma_357, "econ");
        Rinv    = R \ eye(n);
        se      = sqrt(diag(Rinv*Rinv'));
        Cd_true = interp1(o.M_tab, o.Cd_tab, nodes, 'pchip');
        maxse(p)  = 100*max(se' ./ Cd_true);
        maxerr(p) = 100*max(abs(c' - Cd_true) ./ Cd_true);
    end

    fprintf(['m = %6.3f | M_bo = %.3f | min count = %4d | kappa = %9.3g | max se = %.4f %% | ' ...
        'max err = %.3f %% | tan = %.2e | smin = %.3g | col9 = %.3g\n'], ...
        masses(p), M_bo(p), minCnt(p), kap(p), maxse(p), maxerr(p), tanT(p), smin(p), col9(p));
end

figure
semilogy(M_bo, kap, 'bo-', 'LineWidth', 1)
xlabel('Burnout Mach'); ylabel('\kappa(A)'); grid on
title('Trajectory sets conditioning')
xline(1.15, 'r--', 'node 1.20 loses support');
exportgraphics(gcf, fullfile(figDir, 'F4_kappa.pdf'), 'ContentType', 'vector')

figure
semilogy(M_bo, 1.96*maxse, 'ko-', 'LineWidth', 1)
xlabel('Burnout Mach'); ylabel('max 95% error bar / C_d (%)'); grid on
title('Error bars grow with \kappa')
exportgraphics(gcf, fullfile(figDir, 'F5_errorbar.pdf'), 'ContentType', 'vector')