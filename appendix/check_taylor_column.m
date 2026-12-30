%% check_taylor_column.m
% Accuracy of the second-order Taylor closure for the column-integrated
% density (paper Eq. 34, shared/computeUpRho.m) against exact
% integration of the hydrostatic ODE dp/dz = -rho(p) g (paper, Appendix A figure).
% Both use the fitted correlations of the VE model (Appendix A).
%
% Two tests:
%   1) single column: CO2 or CH4 column of height h above base pressure p0;
%   2) stacked column: brine (hb) / CO2 (hc) / CH4 (hm), with the CH4 base
%      pressure computed as in the VE scripts, pa_m = Pc - rhoc(Pc) g (H-hm).
%
% Needs MRST startup and MATLAB R2025b (Curve Fitting + Symbolic toolboxes).

clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'shared'));
mrstModule add ad-core ad-props compositional

T = 273.15 + 60;
[rhoc, rhom] = computeRhoMu(0.01*barsa, 320*barsa, T);
[drhoc, ddrhoc] = computeDerivatives(rhoc);
[drhom, ddrhom] = computeDerivatives(rhom);
gravity reset on                     % MRST default is off; computeUpRho uses it too
g = norm(gravity());

%% 1) Single column
pb = (40:2:250)'*barsa;
hs = [10 25 50 100 200];
[errC, errM, err0C, err0M] = deal(zeros(numel(pb), numel(hs)));
for j = 1:numel(hs)
    h = hs(j);
    for i = 1:numel(pb)
        mC = exactColumn(rhoc, pb(i), h, g);
        mM = exactColumn(rhom, pb(i), h, g);
        errC(i,j)  = computeUpRho(rhoc, pb(i), h, drhoc, ddrhoc)/mC - 1;
        errM(i,j)  = computeUpRho(rhom, pb(i), h, drhom, ddrhom)/mM - 1;
        err0C(i,j) = rhoc(pb(i))*h/mC - 1;   % zeroth order: rho(p0)*h
        err0M(i,j) = rhom(pb(i))*h/mM - 1;
    end
end

%% 2) Stacked column: physical pressure pa_c at the brine-CO2 interface
hbs = [0 100 400]; hcs = [25 50 100]; hm = 50;
[dpM, errSM] = deal(zeros(numel(pb), numel(hbs), numel(hcs)));
for a = 1:numel(hbs)
    for b = 1:numel(hcs)
        hb = hbs(a); hc = hcs(b);
        for i = 1:numel(pb)
            pa_c = pb(i);
            [~, pimc] = exactColumn(rhoc, pa_c, hc, g);
            mM = exactColumn(rhom, pimc, hm, g);
            % VE primary variable Pc (CO2 pressure at column bottom) that
            % reproduces this interface pressure: pa_c = Pc - rhoc(Pc) g hb
            Pc = pa_c;
            for it = 1:200
                Pc = pa_c + rhoc(Pc)*g*hb;
            end
            pa_m = Pc - rhoc(Pc)*g*(hb + hc);
            dpM(i,a,b)   = pa_m - pimc;
            errSM(i,a,b) = computeUpRho(rhom, pa_m, hm, drhom, ddrhom)/mM - 1;
        end
    end
end

%% Report
fid = fopen(fullfile(scriptDir, 'taylor_stats.txt'), 'w');
out(fid, 'Taylor closure (Eq. 34) vs exact column integral, T = 60 C, base pressure %g-%g bar\n', ...
    pb(1)/barsa, pb(end)/barsa);
out(fid, '%8s | %24s | %24s\n', 'h (m)', 'CO2: max|err| 2nd / 0th', 'CH4: max|err| 2nd / 0th');
for j = 1:numel(hs)
    out(fid, '%8g | %10.4f%% / %9.3f%% | %10.4f%% / %9.3f%%\n', hs(j), ...
        100*max(abs(errC(:,j))), 100*max(abs(err0C(:,j))), ...
        100*max(abs(errM(:,j))), 100*max(abs(err0M(:,j))));
end
for pp = [80 150 200]
    i = find(abs(pb/barsa - pp) < 1e-9);
    out(fid, 'p0 = %3d bar, h = 100 m: CO2 err %.4f%%, CH4 err %.4f%%\n', pp, ...
        100*errC(i, hs==100), 100*errM(i, hs==100));
end
[~, iw] = max(abs(errC(:, hs==100)));
out(fid, 'Worst CO2 case for h = 100 m at p0 = %g bar\n', pb(iw)/barsa);
out(fid, '\nStacked column (hm = %g m): CH4 base-pressure error and CH4 column-mass error\n', hm);
for a = 1:numel(hbs)
    for b = 1:numel(hcs)
        out(fid, 'hb = %3g m, hc = %3g m: max|dp| = %.3f bar, max|err| = %.3f%%\n', ...
            hbs(a), hcs(b), max(abs(dpM(:,a,b)))/barsa, 100*max(abs(errSM(:,a,b))));
    end
end
fclose(fid);

%% Figure (paper, Appendix A)
fig = figure('Units', 'centimeters', 'Position', [2 2 24 9]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = {'(a) CO_2 column', '(b) CH_4 column'};
E  = {errC, errM}; E0 = {err0C, err0M};
cols = lines(numel(hs));
for k = 1:2
    nexttile; hold on; box on; grid on;
    for j = 1:numel(hs)
        semilogy(pb/barsa, 100*abs(E{k}(:,j)) + eps, '-', 'Color', cols(j,:), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('h = %g m', hs(j)));
    end
    semilogy(pb/barsa, 100*abs(E0{k}(:, hs==100)), '--', 'Color', [0.4 0.4 0.4], ...
        'LineWidth', 1.2, 'DisplayName', 'h = 100 m, \rho(p_0)h');
    set(gca, 'YScale', 'log', 'FontSize', 11); ylim([1e-6 1e2]); xlim([40 250]);
    xlabel('Base pressure p_0 (bar)'); ylabel('|Relative error in column mass| (%)');
    title(lab{k}, 'FontWeight', 'normal');
    if k == 2, legend('Location', 'north', 'NumColumns', 2, 'FontSize', 9); end
end
exportgraphics(fig, fullfile(scriptDir, 'taylor_error.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(scriptDir, 'taylor_error.png'), 'Resolution', 200);

function [m, ptop] = exactColumn(rho, p0, h, g)
% Column mass per unit area and porosity, int_0^h rho(p(z)) dz, and the
% pressure at the top, from dp/dz = -rho(p) g with p(0) = p0.
    f = @(~, y) [-rho(y(1))*g; rho(y(1))];
    [~, y] = ode45(f, [0 h], [p0; 0], odeset('RelTol', 1e-11, 'AbsTol', 1e-6));
    ptop = y(end, 1);
    m    = y(end, 2);
end

function out(fid, varargin)
% Print to the console and to the stats file.
    fprintf(1, varargin{:});
    fprintf(fid, varargin{:});
end
