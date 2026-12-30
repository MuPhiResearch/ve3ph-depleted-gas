%% Three-Phase VE Simulation – Case 1
% Flat Cartesian reservoir (1000×1×100). CO2 injected at the west face.
% Methane gas cap initially occupies the upper half of the column.
%
% Workflow:
%   1. Build grid, rock, fluid model, wells, and boundary conditions.
%   2. (Optional) run the compositional reference model. Saved snapshots
%      are auto-loaded when run_compositional = false so the script still
%      produces the manuscript figure standalone.
%   3. Build the VE top-surface grid and pore-volume-weighted initial
%      heights (hb, hm).
%   4. Newton solve of the three-phase VE equations (paper Eqs 24–35).
%      Primary unknowns per VE cell: Pc, hb, hm.
%   5. Reconstruct fine-scale saturations/pressure and produce the
%      comparison figure.
%
% Notation follows the paper (§3): b = brine, c = CO2, m = methane.
% Pc is the CO2 phase pressure at the reservoir bottom ζB.

clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'shared'));
tic();

%% --- Run control ---
run_compositional = false;   % true: write JutulDarcy input (run it in Julia, see README)
resultsDir = fullfile(scriptDir, 'results');
figuresDir = fullfile(scriptDir, 'figures');

%% --- Shared constants ---
AvgInitPres = 150*barsa;
pR          = AvgInitPres;
T_res       = 273.15 + 60;   % reservoir temperature [K] (60 °C)

% Notation matches the paper: b = brine, c = CO2, m = methane.
mub   = 1*centi*poise;
cb    = 0e-6/psia;
rhobR = 1000*kilogram/meter^3;
rhobS = 1000*kilogram/meter^3;
rhocS = 2*kilogram/meter^3;

rhob = @(p) rhobR .* exp( cb * (p - pR) );
[rhoc, rhom, muc, mum] = computeRhoMu(10*barsa, 300*barsa, T_res);

gravity reset on
g = norm(gravity());

%% --- Grid ---
[nx, ny, nz] = deal(1000, 1, 100);
[Dx, Dy, Dz] = deal(10000, 1, 50);
G_fine = cartGrid([nx, ny, nz], [Dx, Dy, Dz]);
G_fine = computeGeometry(G_fine);

Gt = topSurfaceGrid(G_fine);
H  = Gt.cells.H;

gascap = Dz/2;   % initial gas-cap thickness (m)

%% --- Rock ---
% Homogeneous reservoir. `rock_ve` is the column-averaged rock for the
% top-surface grid — its transmissibility is scaled by column height H so
% that Darcy fluxes in 2D reproduce the integrated flow of the 3D column.
perm       = 100*milli*darcy;
poro       = 0.20;
rock_fine  = makeRock(G_fine, perm, poro);
pvR_fine   = poreVolume(G_fine, rock_fine);

rock_ve        = makeRock(Gt, perm, poro);
rock_ve.perm   = rock_ve.perm .* Gt.cells.H;
pvR_ve         = poreVolume(Gt, rock_ve) .* Gt.cells.H;
pv_ve          = @(p) pvR_ve .* exp(0 * (p - pR));   % incompressible rock

%% --- Injection rate ---
inRate     = sum(pvR_fine)*0.01/day;
inRateMass = rhocS * inRate;
fprintf('Injection Rate:      %.7f m^3/day\n', inRate*day);
fprintf('Mass Injection Rate: %.7f kg/day\n',  inRateMass*day);

%% --- Fluid model ---
[fluid, info] = getMethaneCO2Mixture(T_res);

swr = 0.00; sgr = 0.00;
% MRST's three-phase fluid uses WOG slots: W=brine, O=CO2, G=methane.
flowfluid = initSimpleADIFluid('phases', 'WOG', 'n', [1,1,1], ...
    'smin', [swr, sgr, sgr], ...
    'rho',  [rhobR, rhocS, 1], ...
    'mu',   [1, 1, 1]*centi*poise);

flowfluid.krG  = @(sg) (max(sg-sgr, 0)/(1-sgr)).^2;
flowfluid.krO  = flowfluid.krG;
flowfluid.krW  = @(sw) (max(sw-swr, 0)/(1-swr)).^2;
flowfluid.krOG = flowfluid.krG;
flowfluid.krOW = flowfluid.krW;

%% --- Initial state ---
% Build a fine-grid state with a gas-water contact (GWC) separating an
% initial methane gas cap (upper half) from brine (lower half). This state
% serves both as the compositional-model initial condition and as the
% source for the pore-volume-weighted VE initial heights further down.
gravity reset on
model = NaturalVariablesCompositionalModel(G_fine, rock_fine, flowfluid, ...
    fluid, 'water', true);

state0 = initCompositionalState(model, AvgInitPres, info.temp, ...
    [0,0,1], [1,0], model.EOSModel);

GWC     = min(G_fine.faces.centroids(:,3)) + gascap;   % gas-water contact depth
AqInds  = find(G_fine.cells.centroids(:,3) >= GWC);    % cells below GWC = brine
GasInds = find(G_fine.cells.centroids(:,3) <  GWC);    % cells above GWC = methane cap

state0.components(AqInds,:) = repmat([0,0], size(AqInds));
state0.s(AqInds,:)          = repmat([1,0,0], size(AqInds));

% Hydrostatic pressure: each phase carries its own ρ·g·Δz below/above GWC.
state0.pressure(AqInds)  = AvgInitPres + rhob(AvgInitPres).*g.*(G_fine.cells.centroids(AqInds,3)  - GWC);
state0.pressure(GasInds) = AvgInitPres + rhom(AvgInitPres).*g.*(G_fine.cells.centroids(GasInds,3) - GWC);

%% --- Well ---
inIx = [1, 1];
W = [];
W = verticalWell(W, G_fine, rock_fine, inIx(1), inIx(2), [], ...
    'comp_i', [0,1,0], 'name', 'Inj', ...
    'Val', inRate, 'sign', 1, 'type', 'rate');
for i = 1:numel(W)
    W(i).components = [0, 1];
end

%% --- Boundary conditions (compositional) ---
% Open east face: fixed-pressure outlet with hydrostatic profile derived
% from the initial state so the system starts in equilibrium.
bc = pside([], G_fine, 'East', AvgInitPres-1*barsa, 'sat', [0,1,0]);
bc.components = repmat([0,1], numel(bc.face), 1);
outPres       = state0.pressure(sum(G_fine.faces.neighbors(bc.face,:), 2));
bc.value(1:nz) = outPres;

%% --- Schedule ---
% 30 years of continuous injection (no post-injection migration period).
time     = 30*year;
ndt_mig  = 0;
dt       = rampupTimesteps(time, 360*day, 10);
nstep    = numel(dt) + ndt_mig;
schedule = simpleSchedule(dt, 'W', W, 'bc', bc);
schedule.control(2) = schedule.control;
schedule.step.val     = [schedule.step.val;     repmat(180*day, ndt_mig, 1)];
schedule.step.control = [schedule.step.control; ones([ndt_mig,1])*2];
dt_total = schedule.step.val;

%% =========================================================
%  COMPOSITIONAL SIMULATION (optional / load saved)
%  =========================================================
%  Three resolution paths are tried in order:
%    (1) run_compositional=true  → solve with Jutul and return full states
%    (2) saved Jutul output found → reload full states for overlay plots
%    (3) only lightweight snapshots found → use those for the figure
%  If none are available the VE run falls back to plotting VE-vs-VE.
jutulName    = 'case1_jutul';
jutulPath    = fullfile(resultsDir, [jutulName, '.mat']);
jutulDir     = fullfile(resultsDir, [jutulName, '_output_mrst']);
snapshotFile = fullfile(resultsDir, 'comp_snapshots.mat');

if run_compositional
    pth = writeJutulInput(state0, model, schedule, jutulName, 'path', resultsDir);
    [ws, states] = readJutulOutput(pth);
elseif isfolder(jutulDir)
    fprintf('Loading saved compositional results from %s\n', jutulDir);
    [ws, states] = readJutulOutput(jutulPath);
elseif isfile(snapshotFile)
    fprintf('Loading compositional snapshots from %s\n', snapshotFile);
    load(snapshotFile, 'comp_snapshots', 'snapshot_indices');
end

if exist('states', 'var') && ~isempty(states)
    for i = 1:numel(states)
        % Split the gas saturation into CO2 and methane volume fractions at
        % the local pressure (additive pure-component molar volumes), so the
        % compositional fields are directly comparable with VE saturations.
        sg = 1 - states{i}.ImmiscibleSaturation;
        vm = states{i}.components(:,1).*fluid.molarMass(1)./rhom(states{i}.pressure);
        vc = states{i}.components(:,2).*fluid.molarMass(2)./rhoc(states{i}.pressure);
        states{i}.methaneVolFrac = sg.*vm./(vm + vc);
        states{i}.CO2VolFrac     = sg.*vc./(vm + vc);
    end
end
has_comp = exist('states', 'var') && ~isempty(states);
has_snapshots = exist('comp_snapshots', 'var') && ~isempty(comp_snapshots);

%% =========================================================
%  VE MODEL SETUP
%  =========================================================

%% --- VE boundary condition ---
% Open east face on the 2.5D VE grid, hydrostatic outlet pressure.
bcVE = pside([], Gt, 'East', 10, 'sat', [1,0,0]);
outCellIx    = sum(Gt.faces.neighbors(bcVE.face, :), 2);
outPress_ve  = max(outPres);

%% --- VE operators ---
% Sparse face-based discrete operators for the columnar VE mesh:
%   grad = D      : interior-face gradient (neighbour difference)
%   div  = -D'    : cell-wise divergence    (adjoint of grad)
%   avg  = 0.5·(N1+N2) : face-centred average from neighbour cells
%   upw  = first-order upwind selector keyed by flux sign
%   T    = interior-face half-trans harmonic average (one-sided 1/T sum)
nf_all = Gt.faces.num;
nc     = Gt.cells.num;
N      = double(Gt.faces.neighbors);
F      = Gt.cells.faces(:,1);
intInx = all(N ~= 0, 2);
N      = N(intInx, :);
nf_int = sum(intInx);

hT   = computeTrans(Gt, rock_ve);
T    = 1 ./ accumarray(F, 1./hT, [nf_all, 1]);
Tall = T;
T    = T(intInx);

D     = sparse([(1:nf_int)'; (1:nf_int)'], N, ones(nf_int,1)*[-1,1], nf_int, nc);
grad  = @(x)  D*x;
div   = @(x) -D'*x;
avg   = @(x)  0.5*(x(N(:,1)) + x(N(:,2)));
upw   = @(flag, x) flag.*x(N(:,1)) + ~flag.*x(N(:,2));

gradz_top = grad(Gt.cells.z);
gradz_bot = grad(Gt.cells.z + Gt.cells.H);

%% --- Initial VE state (pore-volume-weighted) ---
% Project the fine-grid state onto the VE grid:
%   Pc0 = bottom-of-column pressure (maximum z within each column).
%   hb0 = brine-column thickness,  pore-volume-weighted from state0.s(:,1)
%         so it is exact on graded/non-uniform vertical grids.
%   hm0 = methane thickness = H − hb0 (no free CO2 initially in Case 1).
Pc0  = max(reshape(state0.pressure(Gt.columns.cells), nz, []), [], 1)';
pvCol = sum(reshape(pvR_fine(Gt.columns.cells), nz, []), 1)';
hb0  = (H ./ pvCol) .* sum(reshape(state0.s(Gt.columns.cells,1) .* pvR_fine(Gt.columns.cells), nz, []), 1)';
hm0  = abs(H - hb0);
hc0  = max(H - hb0 - hm0, 0);

%% --- ADI variables and storage ---
[Pc, hb, hm]    = initVariablesADI(Pc0, hb0, hm0);
[pIx, bIx, mIx] = deal(1:nc, (nc+1):(2*nc), (2*nc+1):(3*nc));
[tol, maxits]   = deal(1e-6, 50);

[drhoc, ddrhoc] = computeDerivatives(rhoc);
[drhom, ddrhom] = computeDerivatives(rhom);

% Paper Eq 34: upscaled density of phase α = computeUpRho(rhoα, pa, hα),
% where pa is the phase pressure at the LOWER edge of that phase's column.
% Phase α column (lower → upper edge), with p = Pc at the reservoir bottom ζB:
%   brine   : ζB        → ζB + hb           ;   pa = Pc + (ρb-ρc)g·hb ≡ Pc + Pbc
%   CO2     : ζB + hb   → ζB + hb + hc      ;   pa = Pc - ρc(Pc)g·hb   (hydrostatic)
%   methane : ζT - hm   → ζT                ;   pa = Pc - ρc(Pc)g·(H-hm) ≡ Pc - Pmc
% Brine is incompressible: Rb = ρb·hb (no Taylor expansion needed).

sol_ve = repmat(struct('time',[],'Pc',[], 'hb',[], 'hm',[], ...
    'hbmax',[], 'hbmin',[], 'Rc',[], 'Rm',[]), [nstep+1, 1]);

pa_c0 = Pc0 - rhoc(Pc0).*g.*hb0;
pa_m0 = Pc0 - rhoc(Pc0).*g.*(H - hm0);
sol_ve(1) = struct('time', 0, ...
    'Pc', value(Pc), 'hb', value(hb), 'hm', value(hm), ...
    'hbmax', hb0, 'hbmin', hb0, ...
    'Rc', computeUpRho(rhoc, pa_c0, hc0, drhoc, ddrhoc), ...
    'Rm', computeUpRho(rhom, pa_m0, hm0, drhom, ddrhom));

inIx_ve = 1;   % injection into column 1 (boundary injection)

%% =========================================================
%  VE NEWTON LOOP
%  =========================================================
t    = 0;
nits = nan(nstep,1);

for n = 1:nstep
    t = t + dt_total(n);
    fprintf('\nStep %d/%d: %.2f -> %.2f days\n', ...
        n, nstep, convertTo(t-dt_total(n), day), convertTo(t, day));

    resNorm = 1e99;
    [Pc0, hb0, hm0] = deal(value(Pc), value(hb), value(hm));
    nit = 0;

    while (resNorm > tol) && (nit <= maxits)

        %% Phase densities at the reference pressure Pc
        % Paper Eq 18 (zeroth-order approximation for fluxes): all densities
        % evaluated at the CO2 reference pressure Pc. This is the formal
        % simplification discussed around paper eqs 22 & 30.
        [rb, rb0, rc, rc0, rm, rm0] = deal( ...
            rhob(Pc), rhob(Pc0), rhoc(Pc), rhoc(Pc0), rhom(Pc), rhom(Pc0));
        [vol, vol0] = deal(pv_ve(Pc), pv_ve(Pc0));

        %% Upscaled densities R_α  (paper Eq 34)
        % Reference pressure pa = phase pressure at the LOWER edge of the
        % phase column, thickness = phase height.
        hc    = H - hb - hm;                        % CO2 column thickness
        pa_c  = Pc - rc.*g.*hb;                     % CO2 pressure at ζ_ibc
        pa_m  = Pc - rc.*g.*(H - hm);               % methane pressure at ζ_imc
        Rc  = computeUpRho(rhoc, pa_c, hc, drhoc, ddrhoc);
        Rm  = computeUpRho(rhom, pa_m, hm, drhom, ddrhom);
        Rc0 = sol_ve(n).Rc;
        Rm0 = sol_ve(n).Rm;

        %% Upscaled inter-phase pressure differences (paper Eqs 24-25)
        Pbc = (rb - rc) .* g .* hb;                 % brine   – CO2
        Pmc = (rc - rm) .* g .* (H - hm);           % methane – CO2

        %% Upscaled mobilities Λ_α (paper Eq 31)
        mobb = flowfluid.krW(1) .* hb       ./ H ./ mub;
        mobc = flowfluid.krG(1) .* hc       ./ H ./ muc(Pc);
        mobm = flowfluid.krG(1) .* hm       ./ H ./ mum(Pc);

        %% Lateral phase pressure gradients  ∇Pα + ρα g ∇ζB   (paper Eq 26)
        % Phase pressures at the bottom: Pb = Pc + Pbc,  Pm = Pc - Pmc.
        gradPb = grad(Pc + Pbc) - g .* avg(rhob(Pc + Pbc)) .* gradz_bot;
        gradPc = grad(Pc)       - g .* avg(rhoc(Pc))       .* gradz_bot;
        gradPm = grad(Pc - Pmc) - g .* avg(rhom(Pc - Pmc)) .* gradz_bot;

        %% Horizontal mass fluxes F_α  (paper Eq 32)
        Fb = -upw(value(gradPb) <= 0, rb.*mobb) .* T .* gradPb;
        Fc = -upw(value(gradPc) <= 0, rc.*mobc) .* T .* gradPc;
        Fm = -upw(value(gradPm) <= 0, rm.*mobm) .* T .* gradPm;

        %% Mass conservation (paper Eq 35), normalised by column height H
        eq_b = (1/dt_total(n)) .* (vol.*rb.*hb - vol0.*rb0.*hb0) ./ H + div(Fb);
        eq_c = (1/dt_total(n)) .* (vol.*Rc     - vol0.*Rc0     ) ./ H + div(Fc);
        eq_m = (1/dt_total(n)) .* (vol.*Rm     - vol0.*Rm0     ) ./ H + div(Fm);

        %% Source and boundary conditions
        if n <= nstep - ndt_mig
            eq_c(inIx_ve) = eq_c(inIx_ve) - inRateMass;
        end

        eq_c(outCellIx) = eq_c(outCellIx) + mobc(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhoc(Pc(outCellIx));
        eq_m(outCellIx) = eq_m(outCellIx) + mobm(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhom(Pc(outCellIx));
        eq_b(outCellIx) = eq_b(outCellIx) + mobb(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhob(Pc(outCellIx));

        %% Solve Newton step
        eqs = {eq_c, eq_b, eq_m};
        eq  = cat(eqs{:});
        res = eq.val;
        upd = -(eq.jac{1} \ res);

        Pc.val = Pc.val + upd(pIx);
        hb.val = max(min(hb.val + upd(bIx), H), 0);
        hm.val = max(min(hm.val + upd(mIx), H), 0);

        resNorm = norm(res);
        nit     = nit + 1;
        fprintf('  Iter %3d:  Res = %.4e\n', nit, resNorm);
    end

    if nit > maxits
        error('VE Newton loop did not converge at step %d', n);
    end

    nits(n) = nit;
    sol_ve(n+1) = struct('time',  t, ...
        'Pc',    value(Pc), ...
        'hb',    value(hb), ...
        'hm',    value(hm), ...
        'hbmax', value(max(hb, sol_ve(n).hbmax)), ...
        'hbmin', value(min(hb, sol_ve(n).hbmin)), ...
        'Rc',    value(Rc), ...
        'Rm',    value(Rm));
end

%% =========================================================
%  POST-PROCESSING
%  =========================================================
% Reconstruct fine-grid saturation and pressure fields from the VE heights
% so the VE solution can be overlaid on the compositional reference.
%   • height2fineSat3ph : sharp-interface projection h → (Sb,Sc,Sm) per cell
%   • finePressure      : hydrostatic integration of the local mixture
%     density downwards from the bottom of each column.
for i = 1:nstep+1
    reconSat = height2fineSat3ph(sol_ve(i), Gt, G_fine);
    sol_ve(i).Sb = reconSat(:,1);   % brine
    sol_ve(i).Sc = reconSat(:,2);   % CO2
    sol_ve(i).Sm = reconSat(:,3);   % methane
    sol_ve(i).S  = [sol_ve(i).Sm, sol_ve(i).Sc, sol_ve(i).Sb];  % [CH4, CO2, brine] for plots

    sol_ve(i).hbn = sol_ve(i).hb ./ H;
    sol_ve(i).hmn = sol_ve(i).hm ./ H;
    sol_ve(i).hc  = H - sol_ve(i).hb - sol_ve(i).hm;

    % Fine-scale pressure: start from Pc at bottom, accumulate ρ_mix·g·Δz upward.
    nxy = Gt.cells.num;
    dz_reshaped = reshape(Gt.columns.dz, nz, [])';
    dpres = value(rb).*dz_reshaped.*g.*reshape(sol_ve(i).Sb, [], nz) ...
          + value(rc).*dz_reshaped.*g.*reshape(sol_ve(i).Sc, [], nz) ...
          + value(rm).*dz_reshaped.*g.*reshape(sol_ve(i).Sm, [], nz);
    pres_fine = value(sol_ve(i).Pc) + cumsum(dpres, 2);
    sol_ve(i).finePressure = reshape(pres_fine, [nxy*nz, 1]);
end

%% =========================================================
%  FIGURE – Main comparison (manuscript figure)
%  3 subplots: saturation at 3 representative timesteps
%  =========================================================
% Ternary RGB mix: each row of M is the colour for one phase
% (brine, CO2, methane). A cell's RGB value is [Sm Sc Sb]·M·gain, so
% single-phase cells render at their pure colour and mixtures interpolate.
M = [ 0.775822  0.074214  0.038204;   % R
      0.010330  0.428690  0.208637;   % G
      0.011612  0.068478  0.479320];  % B
alpha = 0.00; white = [1 1 1]';
M    = (1-alpha)*M + alpha*white;
gain = 2.5;

passed_time = round(cumsum(dt_total)./year);
snapshot_steps = [20, 30, nstep];

%% Save compositional snapshots (if full states available)
if has_comp
    snapshot_indices = snapshot_steps;
    comp_snapshots = cell(numel(snapshot_indices), 1);
    for k = 1:numel(snapshot_indices)
        ts = snapshot_indices(k);
        comp_snapshots{k} = [states{ts}.methaneVolFrac, states{ts}.CO2VolFrac, states{ts}.s(:,1)];
    end
    save(snapshotFile, 'comp_snapshots', 'snapshot_indices');
    fprintf('Compositional snapshots saved to %s\n', snapshotFile);
end

figure(1415); clf; hold on;
x_coords = linspace(Dx/nx/2, Dx-Dx/nx/2, nx);

for sp = 1:3
    subplot(3,1,sp)
    timestep = snapshot_steps(sp);
    fprintf('Subplot %d: %d years\n', sp, passed_time(min(timestep, nstep)));
    txt = sprintf('After %d years', passed_time(min(timestep, nstep)));
    view([0 0]);
    if has_comp
        plotCellData(G_fine, ...
            [states{timestep}.methaneVolFrac, states{timestep}.CO2VolFrac, states{timestep}.s(:,1)] ...
            * M .* gain, 'EdgeAlpha', 0);
    elseif has_snapshots
        plotCellData(G_fine, comp_snapshots{sp} * M .* gain, 'EdgeAlpha', 0);
    else
        plotCellData(G_fine, sol_ve(timestep+1).S * M .* gain, 'EdgeAlpha', 0);
    end
    xlim([0 Dx]); ylim([-Dy/2, Dy/2]); zlim([-Dz/8, Dz]);
    hold on;
    plot3(x_coords, zeros(1,nx), H(1:nx) - sol_ve(timestep+1).hb(1:nx), 'k-',  'LineWidth', 2.5);
    plot3(x_coords, zeros(1,nx),             sol_ve(timestep+1).hm(1:nx), 'k-.', 'LineWidth', 2.5);
    plotWell(G_fine, W, 'fontsize', 16, 'radius', 5, 'height', 5);
    daspect([24,1,1]); axis on;
    set(gca, 'ZDir', 'reverse');
    clim([0,1]);
    xlabel('X (m)'); zlabel('Depth (m)');
    title(txt, 'FontSize', 18);
end

%% --- Save figures ---
if ~isfolder(figuresDir); mkdir(figuresDir); end
exportgraphics(figure(1415), fullfile(figuresDir, 'case1_comparison.png'), 'Resolution', 300);
fprintf('Figure saved to %s\n', figuresDir);

toc();
