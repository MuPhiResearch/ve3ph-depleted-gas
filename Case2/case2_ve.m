%% Three-Phase VE Simulation – Case 2
% Snake-topography Cartesian reservoir (500×1×50).
% CO2 injected as a vertical well at the west end.
% Multiple anticline traps along a sinusoidal top surface. The first
% anticline carries an initial methane gas cap.
%
% Workflow:
%   1. Construct a corner-point grid from horizons that follow a
%      sinusoidal "snake" top surface (with graded vertical spacing).
%   2. Identify anticline/syncline compartments from the top-surface
%      extrema for the initial gas-cap placement.
%   3. Build fluid, wells, BCs, and the injection schedule (50 yr inject
%      + 2000 yr migration).
%   4. (Optional) run the compositional reference; otherwise auto-load
%      saved snapshots so the figures still render.
%   5. Newton solve of the VE equations (paper Eqs 24–35) with primary
%      unknowns (Pc, hb, hm) per VE cell.
%   6. Reconstruct fine-scale fields and produce manuscript figures.
%
% Notation follows the paper (§3): b = brine, c = CO2, m = methane.

clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'shared'));
mrstModule add co2lab-common jutul ad-core ad-props
tic();

%% --- Run control ---
run_compositional = false;   % true: write JutulDarcy input (run it in Julia, see README)
resultsDir = fullfile(scriptDir, 'results');
figuresDir = fullfile(scriptDir, 'figures');

%% --- Grid parameters ---
nx = 500; ny = 1; nz = 50;
Dx = 5000; Dy = 1; Dz = 50;

%% --- Reservoir topography (snake profile) ---
% Top surface is a sinusoid riding on a gentle slope:
%     z(x) = z0 + S·x + A·sin(2π N x/L + phi)
% so the reservoir has a sequence of anticline/syncline pairs along x.
% `synclineTroughs` returns the anticline *crest* positions (local minima
% of depth z) and `anticlinePeaks` returns the syncline *trough* positions
% — these are the compartment delimiters used for the gas-cap placement.
z0  = 1500;   % elevation at x=0  (m)
S   = -0.01;  % overall slope     (m/m)
A   = 30;     % half-amplitude    (m)
L   = Dx;     % reservoir length  (m)
N   = 2.2;    % number of wiggles
phi = 1.5;    % phase shift       (rad)

funcZ = @(x) z0 + S.*x + A .* sin(2*pi*N/L .* x + phi);

[xPeaks,  zPeaks]  = synclineTroughs(z0, S, A, L, N, phi);   % anticline crests
[xTroughs, ~]      = anticlinePeaks( z0, S, A, L, N, phi);   % syncline troughs

[y, x, ~]  = peaks(nx);
xAmp = Dx/6; yAmp = Dy/6;
x    = x*xAmp + Dx/2;
y    = y*yAmp;
z    = funcZ(x);
zb   = z + Dz;

% Graded vertical gridding (finer near top) to resolve the thin gas layer
% that accumulates under each anticline crest. A power-law spacing
% z_norm ∈ [0,1] with exponent > 1 pushes layers towards the upper surface.
gradingFactor = 2.0;
z_norm = linspace(0,1,nz+1).^gradingFactor;

horizons = cell(nz+1,1);
for k = 1:nz+1
    curr_z = z + Dz * z_norm(k);
    horizons{k} = struct('x', x, 'y', y, 'z', curr_z);
end
grdecl = convertHorizonsToGrid(horizons, 'dims', [nx, ny], 'layers', ones(nz,1));
G_fine = processGRDECL(grdecl);
G_fine = computeGeometry(G_fine);
nx = G_fine.cartDims(1);
ny = G_fine.cartDims(2);
nz = G_fine.cartDims(3);

Gt = topSurfaceGrid(G_fine);
H  = Gt.cells.H;

% Per-cell layer thicknesses (used later for fine-scale pressure reconstruction).
col_areas = Gt.cells.volumes ./ Gt.cells.H;
V_3d      = reshape(G_fine.cells.volumes, nx, ny, nz);
dz_matrix = reshape(permute(V_3d, [3,1,2]), nz, []) ./ col_areas';

%% --- Anticline compartments ---
% Split the reservoir into compartments bounded by the syncline troughs.
% Each compartment contains exactly one anticline crest and is used below
% to place the initial gas cap only under the first crest.
xBoundaries = [0; sort(xTroughs(:)); L];
GasCapInds  = cell(numel(xPeaks), 1);
for i = 1:numel(xPeaks)
    lb = max(xBoundaries(xBoundaries <= xPeaks(i)));
    rb = min(xBoundaries(xBoundaries >  xPeaks(i)));
    GasCapInds{i} = find(G_fine.cells.centroids(:,1) >= lb & ...
                         G_fine.cells.centroids(:,1) <  rb);
end

%% --- Fluid properties ---
AvgInitPres = 200*barsa;
pR          = AvgInitPres;
T_res       = 273.15 + 60;   % reservoir temperature [K] (60 °C)
gascap      = 30;        % initial gas-cap at anticline crest (m)

% Notation matches the paper: b = brine, c = CO2, m = methane.
mub   = 1*centi*poise;
cb    = 0e-6/psia;
rhobR = 1000*kilogram/meter^3;
rhobS = 1000*kilogram/meter^3;
rhocS = 2*kilogram/meter^3;
rhomS = 1;

rhob = @(p) rhobR .* exp(cb*(p - pR));
[rhoc, rhom, muc, mum] = computeRhoMu(0.01*barsa, 320*barsa, T_res);

gravity reset on
g = norm(gravity);

%% --- Rock ---
% Homogeneous reservoir. The VE rock scales transmissibility by H so that
% face fluxes on the 2.5D top-surface grid match the column integral.
% pvR_ve is the exact column pore-volume (sum over layers) rather than the
% aggregated Gt.cells.H · φ product — important because vertical grading
% produces unequal layer thicknesses.
perm     = 10*milli*darcy;
poro     = 0.20;
rock     = makeRock(G_fine, [perm, perm, perm], poro);
pvR_fine = poreVolume(G_fine, rock);

rock_ve       = makeRock(Gt, perm, poro);
rock_ve.perm  = rock_ve.perm .* Gt.cells.H;
pvR_ve        = sum(reshape(pvR_fine(Gt.columns.cells), nz, []), 1)';
pv_ve         = @(p) pvR_ve .* exp(0*(p - pR));   % incompressible rock

%% --- Injection ---
inRateMass = 0.25e5/year;
inRate     = inRateMass / rhocS;

%% --- Compositional model (used when run_compositional=true) ---
[fluid, info] = getMethaneCO2Mixture(T_res);

swr = 0.00; sgr = 0.00;
flowfluid = initSimpleADIFluid('phases','WOG','n',[1,1,1], ...
    'smin', [swr, sgr, sgr], ...
    'rho',  [rhobS, rhocS, rhomS], ...
    'mu',   [1, 1, 1]*centi*poise);
flowfluid.krG  = @(sg) (max(sg-sgr,0)/(1-sgr)).^2;
flowfluid.krO  = flowfluid.krG;
flowfluid.krW  = @(sw) (max(sw-swr,0)/(1-swr)).^2;
flowfluid.krOG = flowfluid.krG;
flowfluid.krOW = flowfluid.krW;

gravity reset on
model = NaturalVariablesCompositionalModel(G_fine, rock, flowfluid, fluid, 'water', true);

%% --- Initial state ---
% Start fully brine-saturated at a hydrostatic pressure profile anchored
% at the deepest point, then drop a methane gas cap into the first
% anticline (crest 1 only) to model a pre-existing hydrocarbon trap.
state0 = initCompositionalState(model, AvgInitPres, info.temp, ...
    [0,0,1], [1,0], model.EOSModel);

AnchorPtZ = max(G_fine.cells.centroids(:,3));
state0.pressure = pR + rhob(pR).*g.*(G_fine.cells.centroids(:,3) - AnchorPtZ);

% Gas cap at first anticline only
All_GasInds = [];
if numel(xPeaks) >= 1
    GWC           = zPeaks(1) + gascap;
    compartCells  = GasCapInds{1};
    GasInds       = compartCells(G_fine.cells.centroids(compartCells,3) < GWC);
    GWC_p         = pR + rhob(pR).*g.*(GWC - AnchorPtZ);
    state0.pressure(GasInds) = GWC_p + rhom(GWC_p).*g.*(G_fine.cells.centroids(GasInds,3) - GWC);
    All_GasInds   = GasInds;
end

AqInds = (1:G_fine.cells.num)';
AqInds(All_GasInds) = [];
state0.components(AqInds,:) = repmat([0,0], size(AqInds));
state0.s(AqInds,:)          = repmat([1,0,0], size(AqInds));

%% --- Well ---
inIx = [1, 1];
W = verticalWell([], G_fine, rock, inIx(1), inIx(2), [], ...
    'comp_i', [0,1,0], 'name', 'Inj', ...
    'Val', inRate, 'sign', 1, 'type', 'rate');
for i = 1:numel(W)
    W(i).components = info.injection;
end

%% --- Boundary conditions ---
% Pressure outlet on the east face, held at the hydrostatic initial
% profile of the first column of cells so the system starts in
% equilibrium. `bcVE` is its 2.5D counterpart used by the VE solver.
bc = pside([], G_fine, 'East', AvgInitPres, 'sat', [1,0,0]);
bc.components        = repmat([0.5,0.5], numel(bc.face), 1);
bc.value(1:nz)       = state0.pressure(G_fine.faces.neighbors(bc.face(1:nz),1));

bcVE = pside([], Gt, 'East', 10, 'sat', [1,0,0]);

%% --- Schedule ---
% 50 yr injection followed by 2000 yr post-injection migration. The tail
% of the injection is time-refined because closing the well produces a
% fast pressure transient that would otherwise fail to converge, and the
% first 2 yr of migration are also refined for the same reason.
injTime  = 50*year;
migTime  = 2000*year;
ndt_mig  = 200;
nInj     = 10;

dt = rampupTimesteps(injTime, 180*day, nInj);
% Refine last 8 injection steps around shut-in
nTailRefine = 8;
if nTailRefine > 1
    dt = [dt(1:end-1); repmat(dt(end)/nTailRefine, nTailRefine, 1)];
end

schedule = simpleSchedule(dt, 'W', W, 'bc', bc);
schedule.control(2)          = schedule.control;
schedule.control(2).W(1).status = 0;

% Migration: 2yr refined window, then uniform
refine_win  = 2*year; n_refine = 24;
dt_mig_ref  = repmat(refine_win/n_refine, n_refine, 1);
n_rest      = ndt_mig - n_refine;
dt_mig_rest = repmat((migTime - refine_win)/n_rest, n_rest, 1);
dt_mig      = [dt_mig_ref; dt_mig_rest];

schedule.step.val     = [schedule.step.val;     dt_mig];
schedule.step.control = [schedule.step.control; ones(numel(dt_mig),1)*2];
dt_total = schedule.step.val;
nstep    = numel(dt_total);

fprintf('Steps: inj=%d (tail x%d), mig=%d\n', numel(dt), nTailRefine, numel(dt_mig));

%% =========================================================
%  COMPOSITIONAL SIMULATION (optional / load saved)
%  =========================================================
jutulName    = 'case2_jutul';
jutulPath    = fullfile(resultsDir, [jutulName, '.mat']);
jutulDir     = fullfile(resultsDir, [jutulName, '_output_mrst']);
snapshotFile = fullfile(resultsDir, 'comp_snapshots.mat');

if run_compositional
    if ~isfolder(resultsDir); mkdir(resultsDir); end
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

%% --- VE operators ---
% Face-based discrete operators for the VE top-surface grid:
%   grad, div : adjoint gradient / divergence (interior faces only)
%   avg       : neighbour-cell average at each face
%   upw       : first-order upwind selector keyed by flux sign
%   T         : harmonic-average interior-face transmissibility
% gradz_top and gradz_bot are cell-to-face differences of the column top
% and bottom depths, used in the ρg∇ζ term of the phase pressure gradients.
nf_all = Gt.faces.num;
nc     = Gt.cells.num;
N      = double(Gt.faces.neighbors);
F      = Gt.cells.faces(:,1);
intInx = all(N ~= 0, 2);
N      = N(intInx, :);
nf_int = sum(intInx);

hT   = computeTrans(Gt, rock_ve);
T    = 1 ./ accumarray(F, 1./hT, [nf_all,1]);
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
% Project state0 onto the VE grid. Pore-volume weighting is important here
% because the vertical grid is graded (finer near top), so a simple
% layer-count average would misrepresent the gas-cap thickness.
Pc0 = max(reshape(state0.pressure(Gt.columns.cells), nz, []), [], 1)';
hb0 = (H ./ pvR_ve) .* sum(reshape( ...
    state0.s(Gt.columns.cells,1) .* pvR_fine(Gt.columns.cells), nz, []), 1)';
hm0 = abs(H - hb0);
hc0 = max(H - hb0 - hm0, 0);

%% --- VE boundary pressure ---
outCellIx   = sum(Gt.faces.neighbors(bcVE.face,:), 2);
outPress_ve = Pc0(outCellIx);

%% --- ADI initialisation ---
[Pc, hb, hm]    = initVariablesADI(Pc0, hb0, hm0);
[pIx, bIx, mIx] = deal(1:nc, (nc+1):(2*nc), (2*nc+1):(3*nc));
[tol, maxits]   = deal(1e-5, 500);

[drhoc, ddrhoc] = computeDerivatives(rhoc);
[drhom, ddrhom] = computeDerivatives(rhom);

% Paper Eq 34: upscaled density of phase α = computeUpRho(rhoα, pa, hα),
% where pa is the phase pressure at the LOWER edge of that phase's column.
sol_ve = repmat(struct('time',[],'Pc',[],'hb',[],'hm',[], ...
    'hbmax',[],'hbmin',[],'Rc',[],'Rm',[]), [nstep+1,1]);

pa_c0 = Pc0 - rhoc(Pc0).*g.*hb0;
pa_m0 = Pc0 - rhoc(Pc0).*g.*(H - hm0);
sol_ve(1) = struct('time', 0, ...
    'Pc', value(Pc), 'hb', value(hb), 'hm', value(hm), ...
    'hbmax', hb0, 'hbmin', hb0, ...
    'Rc', computeUpRho(rhoc, pa_c0, hc0, drhoc, ddrhoc), ...
    'Rm', computeUpRho(rhom, pa_m0, hm0, drhom, ddrhom));

inIx_ve = 1;

%% =========================================================
%  VE NEWTON LOOP
%  =========================================================
t    = 0;
nits = nan(nstep,1);
tic

for n = 1:nstep
    t = t + dt_total(n);
    fprintf('\nStep %d/%d: %.2f -> %.2f days\n', ...
        n, nstep, convertTo(t-dt_total(n),day), convertTo(t,day));

    hbmax = sol_ve(n).hbmax;
    hbmin = sol_ve(n).hbmin;
    resNorm = 1e99;
    [Pc0, hb0, hm0] = deal(value(Pc), value(hb), value(hm));
    nit = 0;

    while (resNorm > tol) && (nit <= maxits)

        %% Phase densities at the reference pressure Pc  (paper Eq 18)
        [rb, rb0, rc, rc0, rm, rm0] = deal( ...
            rhob(Pc), rhob(Pc0), rhoc(Pc), rhoc(Pc0), rhom(Pc), rhom(Pc0));
        [vol, vol0] = deal(pv_ve(Pc), pv_ve(Pc0));

        %% Upscaled densities R_α  (paper Eq 34)
        hc    = H - hb - hm;
        pa_c  = Pc - rc.*g.*hb;               % CO2     pressure at ζ_ibc
        pa_m  = Pc - rc.*g.*(H - hm);         % methane pressure at ζ_imc
        Rc  = computeUpRho(rhoc, pa_c, hc, drhoc, ddrhoc);
        Rm  = computeUpRho(rhom, pa_m, hm, drhom, ddrhom);
        Rc0 = sol_ve(n).Rc;
        Rm0 = sol_ve(n).Rm;

        %% Upscaled mobilities Λ_α  (paper Eq 31)
        mobb = flowfluid.krW(1) .* hb ./ H ./ mub;
        mobc = flowfluid.krG(1) .* hc ./ H ./ muc(Pc);
        mobm = flowfluid.krG(1) .* hm ./ H ./ mum(Pc);

        %% Inter-phase pressure differences  (paper Eqs 24-25)
        Pbc = (rb - rc) .* g .* hb;
        Pmc = (rc - rm) .* g .* (H - hm);

        %% Lateral phase pressure gradients  (paper Eq 26)
        gradPb = grad(Pc + Pbc) - g .* avg(rhob(Pc + Pbc)) .* gradz_bot;
        gradPc = grad(Pc)       - g .* avg(rhoc(Pc))       .* gradz_bot;
        gradPm = grad(Pc - Pmc) - g .* avg(rhom(Pc - Pmc)) .* gradz_bot;

        %% Horizontal mass fluxes F_α  (paper Eq 32)
        Fb = -upw(value(gradPb) <= 0, rb.*mobb) .* T .* gradPb;
        Fc = -upw(value(gradPc) <= 0, rc.*mobc) .* T .* gradPc;
        Fm = -upw(value(gradPm) <= 0, rm.*mobm) .* T .* gradPm;

        %% Mass conservation (paper Eq 35), normalised by H
        eq_b = (1/dt_total(n)).*(vol.*rb.*hb - vol0.*rb0.*hb0) ./ H + div(Fb);
        eq_c = (1/dt_total(n)).*(vol.*Rc     - vol0.*Rc0     ) ./ H + div(Fc);
        eq_m = (1/dt_total(n)).*(vol.*Rm     - vol0.*Rm0     ) ./ H + div(Fm);

        %% Source and boundary conditions
        if n <= nstep - ndt_mig
            eq_c(inIx_ve) = eq_c(inIx_ve) - inRateMass;
        end
        eq_c(outCellIx) = eq_c(outCellIx) + mobc(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhoc(Pc(outCellIx));
        eq_m(outCellIx) = eq_m(outCellIx) + mobm(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhom(Pc(outCellIx));
        eq_b(outCellIx) = eq_b(outCellIx) + mobb(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhob(Pc(outCellIx));

        %% Newton update
        eqs = {eq_c, eq_b, eq_m};
        eq  = cat(eqs{:});
        res = eq.val;
        upd = -(eq.jac{1} \ res);

        Pc.val = Pc.val + upd(pIx);
        hb.val = max(min(hb.val + upd(bIx), H), 0);
        hm.val = max(min(hm.val + upd(mIx), H), 0);

        % Relax tolerance after 50 iterations to guard against rare
        % stalled steps during the post-shut-in pressure transient.
        if nit < 50; tol = 1e-5; else; tol = 1e-3; end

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
toc

%% =========================================================
%  POST-PROCESSING
%  =========================================================
% Reconstruct fine-grid saturation and pressure fields from the VE heights
% so the solution can be plotted on the full 3D corner-point grid.
for i = 1:nstep+1
    reconSat = height2fineSat3ph(sol_ve(i), Gt, G_fine);
    sol_ve(i).Sb = reconSat(:,1);   % brine
    sol_ve(i).Sc = reconSat(:,2);   % CO2
    sol_ve(i).Sm = reconSat(:,3);   % methane

    sol_ve(i).hbn = sol_ve(i).hb ./ H;
    sol_ve(i).hmn = sol_ve(i).hm ./ H;
    sol_ve(i).hc  = H - sol_ve(i).hb - sol_ve(i).hm;

    % Fine-scale pressure: integrate ρ_mix·g·Δz upward from the bottom of
    % each column (Pc is anchored at the reservoir bottom ζB).
    nxy       = Gt.cells.num;
    dz_layers = reshape(Gt.columns.dz, nz, []);          % [nz x nxy]
    Sb_mat    = reshape(sol_ve(i).Sb, nxy, nz)';
    Sm_mat    = reshape(sol_ve(i).Sm, nxy, nz)';
    Sc_mat    = 1 - Sb_mat - Sm_mat;
    Pc_bot    = sol_ve(i).Pc(:)';
    rho_cell  = Sb_mat.*rhob(Pc_bot) + Sc_mat.*rhoc(Pc_bot) + Sm_mat.*rhom(Pc_bot);
    dp_cell   = rho_cell .* g .* dz_layers;
    dp_from_bot = flipud(cumsum(flipud(dp_cell), 1));
    pres_mat  = Pc_bot - (dp_from_bot - 0.5*dp_cell);
    sol_ve(i).finePressure = reshape(pres_mat', [], 1);
    sol_ve(i).S = [sol_ve(i).Sm, sol_ve(i).Sc, sol_ve(i).Sb];  % [CH4, CO2, brine] for plots
end

%% =========================================================
%  FIGURE – Profile Evolution (manuscript figure)
%  4 rows × 6 cols:
%    Row 1: (a) initial sat, (b) anticline IDs, (c) initial pressure
%    Rows 2-4: Comp vs VE at ~half-injection, end-injection, end-migration
%  =========================================================
M = [ 0.775822  0.074214  0.038204;
      0.010330  0.428690  0.208637;
      0.011612  0.068478  0.479320];
alpha = 0.02; white = [1 1 1]';
M    = (1-alpha)*M + alpha*white;
gain = 2.0;
plot_daspect = [16*Dx/10000, 1, 1];
fs   = 14;

W_clean = W;
for i = 1:numel(W_clean); W_clean(i).name = ' '; end

time_years_all = cumsum(dt_total)/year;
[~, ts_75]     = min(abs(time_years_all - injTime/year/2));
ts_inj_end     = numel(dt);  % last injection timestep (before migration)
ts_final       = nstep;
target_steps   = [ts_75, ts_inj_end, ts_final];
row_labels     = {sprintf('%.0f years', time_years_all(ts_75)), ...
                  sprintf('%.0f years', time_years_all(ts_inj_end)), ...
                  sprintf('%.0f years', time_years_all(ts_final))};

figure('Name','Figure 1: Profile Evolution','Position',[10,10,1600,1000]);
tlo = tiledlayout(4, 6, 'TileSpacing','compact','Padding','compact');

% Row 1 – initial state (VE)
nexttile([1 2]);
plotCellData(G_fine, sol_ve(1).S*M.*gain, 'EdgeAlpha', 0.05);
plotWell(G_fine, W_clean, 'color','k','FontSize',0.01);
view([0 0]); axis tight; daspect(plot_daspect);
title('(a) Initial Gas Saturation (VE) & Well','FontSize',fs);
zlabel('Depth (m)','FontSize',fs);
set(gca,'XTickLabel',[]);
caxis([0 1]);

nexttile([1 2]);
temp_Ginds = zeros(G_fine.cells.num,1);
for i = 1:numel(xPeaks)
    temp_Ginds(GasCapInds{i}) = i;
end
plotCellData(G_fine, temp_Ginds, 'EdgeAlpha', 0.05);
% Region labels: white on a dark box so they read on both colormap ends.
% Placed just in front of the y-slab so the patches cannot occlude them.
y_front = min(G_fine.nodes.coords(:,2)) - 1;
for i = 1:numel(xPeaks)
    c = mean(G_fine.cells.centroids(GasCapInds{i},:), 1);
    text(c(1), y_front, c(3), num2str(i), 'Color', 'w', 'FontSize', fs+2, ...
        'FontWeight', 'bold', 'BackgroundColor', [0.2 0.2 0.2], ...
        'Margin', 2, 'HorizontalAlignment', 'center');
end
view([0 0]); axis tight; daspect(plot_daspect);
title('(b) Anticline Identifiers','FontSize',fs);
set(gca,'YTickLabel',[],'ZTickLabel',[],'XTickLabel',[]);

nexttile([1 2]);
plotCellData(G_fine, sol_ve(1).finePressure, 'EdgeAlpha', 0.05);
view([0 0]); axis tight; daspect(plot_daspect);
title('(c) Initial Pressure','FontSize',fs);
set(gca,'YTickLabel',[],'ZTickLabel',[],'XTickLabel',[]);
cb = colorbar; ylabel(cb,'Pressure (Pa)','FontSize',fs);

%% Save compositional snapshots (if full states available)
if has_comp
    snapshot_indices = target_steps;
    comp_snapshots = cell(numel(snapshot_indices), 1);
    for k = 1:numel(snapshot_indices)
        ts = snapshot_indices(k);
        comp_snapshots{k} = [states{ts}.methaneVolFrac, states{ts}.CO2VolFrac, ...
                             states{ts}.ImmiscibleSaturation];
    end
    save(snapshotFile, 'comp_snapshots', 'snapshot_indices');
    fprintf('Compositional snapshots saved to %s\n', snapshotFile);
end

% Rows 2-4 – time evolution
letters = {'d','e'; 'f','g'; 'h','i'};
for k = 1:3
    ts      = target_steps(k);
    t_label = row_labels{k};

    % Left: Compositional (or VE when comp not available)
    nexttile([1 3]);
    if has_comp
        comp_data = [states{ts}.methaneVolFrac, states{ts}.CO2VolFrac, ...
                     states{ts}.ImmiscibleSaturation] * M .* gain;
        plotCellData(G_fine, comp_data, 'EdgeAlpha', 0);
        lbl = sprintf('(%s) Compositional: %s', letters{k,1}, t_label);
    elseif has_snapshots
        plotCellData(G_fine, comp_snapshots{k}*M.*gain, 'EdgeAlpha', 0);
        lbl = sprintf('(%s) Compositional: %s', letters{k,1}, t_label);
    else
        plotCellData(G_fine, sol_ve(ts+1).S*M.*gain, 'EdgeAlpha', 0);
        lbl = sprintf('(%s) VE: %s', letters{k,1}, t_label);
    end
    plotWell(G_fine, W_clean, 'color','k','FontSize',0.1);
    view([0 0]); axis tight; daspect(plot_daspect);
    clim([0 1]); title(lbl,'FontSize',fs);
    zlabel('Z (m)','FontSize',fs);
    if k < 3; set(gca,'XTickLabel',[]); else; xlabel('X (km)','FontSize',fs); xt=xticks; xticklabels(xt/1000); end

    % Right: VE
    nexttile([1 3]);
    plotCellData(G_fine, sol_ve(ts+1).S*M.*gain, 'EdgeAlpha', 0);
    plotWell(G_fine, W_clean, 'color','k','FontSize',0.01);
    view([0 0]); axis tight; daspect(plot_daspect);
    clim([0 1]);
    lbl = sprintf('(%s) VE: %s', letters{k,2}, t_label);
    title(lbl,'FontSize',fs);
    set(gca,'YTickLabel',[],'ZTickLabel',[]);
    if k < 3; set(gca,'XTickLabel',[]); else; xlabel('X (km)','FontSize',fs); xt=xticks; xticklabels(xt/1000); end
end

% Ternary color legend: small triangle showing the (CH4, CO2, brine) mix
% produced by sampling saturations over the 2-simplex and projecting
% through the same colour matrix M used for the reservoir plots.
legen_ax = axes('Position',[0.92 0.12 0.08 0.08]);
hold on; axis off; axis equal;
Nt = 40;
[A_c, B_c] = meshgrid(linspace(0,1,Nt));
mask = (A_c + B_c) <= 1;
s1 = A_c(mask); s2 = B_c(mask); s3 = 1-s1-s2;
v1=[0,sqrt(3)/2]; v2=[-0.5,0]; v3=[0.5,0];
X = s1*v1(1)+s2*v2(1)+s3*v3(1);
Y = s1*v1(2)+s2*v2(2)+s3*v3(2);
C_rgb = min(max([s1,s2,s3]*M*gain,0),1);
scatter(X,Y,10,C_rgb,'filled','s');
text(v1(1),v1(2)+0.15,'CH_4','HorizontalAlignment','center','FontSize',10,'FontWeight','bold');
text(v2(1)-0.1,v2(2)-0.1,'CO_2','HorizontalAlignment','center','FontSize',10,'FontWeight','bold');
text(v3(1)+0.05,v3(2)-0.12,'Water','HorizontalAlignment','right','FontSize',10,'FontWeight','bold');
plot([v1(1) v2(1) v3(1) v1(1)],[v1(2) v2(2) v3(2) v1(2)],'k-','LineWidth',1);

%% =========================================================
%  FIGURE 2 – Mass Analysis: Spatial & Temporal (manuscript figure)
%  2×2 layout: Row 1 = spatial mass per column, Row 2 = temporal per anticline
%  =========================================================
% This figure reads pre-computed mass-analysis .mat files (generated by a
% separate post-processing script). If they are absent the figure is
% simply skipped and the script still runs to completion.
spatialFile = fullfile(resultsDir, 'spatial_mass.mat');
massFile    = fullfile(resultsDir, 'anticline_mass.mat');

has_spatial = isfile(spatialFile);
has_mb      = isfile(massFile);

if has_spatial || has_mb
    fig2 = figure('Name', 'Figure 2: Mass Analysis', ...
        'Units', 'inches', 'Position', [1, 1, 10, 8]);
    t2 = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    time_colors = {[0, 0.4470, 0.7410], [0.8500, 0.3250, 0.0980], [0.4660, 0.6740, 0.1880]};

    % --- Row 1: Spatial mass distribution ---
    if has_spatial
        sd = load(spatialFile, 'spatial_mass_data');
        spatial_data = sd.spatial_mass_data;
        sp_time_labels = arrayfun(@(t) sprintf('%.0f yrs', t), ...
            spatial_data.time_years, 'UniformOutput', false);

        % (a) CO2 Spatial
        nexttile; hold on;
        title('(a) CO_2 Spatial Distribution', 'FontSize', 14, 'FontWeight', 'bold');
        for t_idx = 1:size(spatial_data.co2_mass_comp, 2)
            plot(spatial_data.x_coords/1000, spatial_data.co2_mass_comp(:, t_idx), ...
                '-', 'Color', time_colors{t_idx}, 'LineWidth', 2, ...
                'DisplayName', ['Comp ' sp_time_labels{t_idx}]);
            plot(spatial_data.x_coords/1000, spatial_data.co2_mass_ve(:, t_idx), ...
                '--', 'Color', time_colors{t_idx}, 'LineWidth', 1.5, ...
                'DisplayName', ['VE ' sp_time_labels{t_idx}]);
        end
        xlabel('Distance (km)'); ylabel('Mass (kg)');
        legend('Location', 'northeast', 'FontSize', 12); grid on; box on;

        % (b) CH4 Spatial
        nexttile; hold on;
        title('(b) CH_4 Spatial Distribution', 'FontSize', 14, 'FontWeight', 'bold');
        for t_idx = 1:size(spatial_data.ch4_mass_comp, 2)
            plot(spatial_data.x_coords/1000, spatial_data.ch4_mass_comp(:, t_idx), ...
                '-', 'Color', time_colors{t_idx}, 'LineWidth', 2, ...
                'DisplayName', ['Comp ' sp_time_labels{t_idx}]);
            plot(spatial_data.x_coords/1000, spatial_data.ch4_mass_ve(:, t_idx), ...
                '--', 'Color', time_colors{t_idx}, 'LineWidth', 1.5, ...
                'DisplayName', ['VE ' sp_time_labels{t_idx}]);
        end
        xlabel('Distance (km)'); ylabel('Mass (kg)');
        grid on; box on;
    end

    % --- Row 2: Temporal mass balance per anticline ---
    if has_mb
        md = load(massFile, 'anticline_mass_data', 'dt');
        mb_time_all = cumsum(md.dt) / year;
        cap1 = md.anticline_mass_data(1);
        cap2 = md.anticline_mass_data(2);

        n_plot = min([numel(mb_time_all), ...
            size(cap1.co2_mass, 1), size(cap2.co2_mass, 1), ...
            size(cap1.ch4_mass, 1), size(cap2.ch4_mass, 1)]);
        mb_time = mb_time_all(1:n_plot);

        % Piecewise time-axis: the injection phase (50 yr) is only ~2.5%
        % of the total simulated time (50 + 2000 yr). To keep its
        % dynamics legible we allocate `inj_frac` of the axis length to
        % the injection window and compress the post-injection period.
        inj_end_year = injTime / year;
        final_year   = mb_time(end);
        inj_frac     = 0.55;
        if final_year > inj_end_year
            post_scale = (inj_end_year * (1 - inj_frac)) / ...
                         (inj_frac * (final_year - inj_end_year));
        else
            post_scale = 1.0;
        end
        map_t = @(t) (t <= inj_end_year).*t + ...
                     (t > inj_end_year).*(inj_end_year + (t - inj_end_year)*post_scale);
        mb_t_plot = map_t(mb_time);

        tick_yrs = unique([0, 25, inj_end_year, ...
            inj_end_year + (500:500:final_year-inj_end_year), round(final_year)]);
        tick_yrs = tick_yrs(tick_yrs >= 0 & tick_yrs <= final_year);
        tick_pos = map_t(tick_yrs);
        tick_lbl = arrayfun(@(t) sprintf('%.0f', t), tick_yrs, 'UniformOutput', false);

        % (c) CO2 Mass Balance
        nexttile; hold on;
        title('(c) CO_2 Mass Balance (Anticline 1 & 2)', 'FontSize', 14, 'FontWeight', 'bold');
        plot(mb_t_plot, cap1.co2_mass(1:n_plot,1)/1e5, '-',  'Color', 'b', 'LineWidth', 2,   'DisplayName', 'Ant 1 Comp');
        plot(mb_t_plot, cap1.co2_mass(1:n_plot,2)/1e5, '--', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'Ant 1 VE');
        plot(mb_t_plot, cap2.co2_mass(1:n_plot,1)/1e5, '-',  'Color', 'r', 'LineWidth', 2,   'DisplayName', 'Ant 2 Comp');
        plot(mb_t_plot, cap2.co2_mass(1:n_plot,2)/1e5, '--', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Ant 2 VE');
        xline(map_t(inj_end_year), ':k', 'LineWidth', 1, 'HandleVisibility', 'off');
        xlim([0, mb_t_plot(end)*1.04]);
        set(gca, 'XTick', tick_pos, 'XTickLabel', tick_lbl, 'XTickLabelRotation', 30);
        xlabel('Time (years; post-injection compressed)'); ylabel('Mass (10^5 kg)');
        legend('Location', 'best', 'FontSize', 12); grid on; box on;

        % (d) CH4 Mass Balance
        nexttile; hold on;
        title('(d) CH_4 Mass Balance (Anticline 1 & 2)', 'FontSize', 14, 'FontWeight', 'bold');
        plot(mb_t_plot, cap1.ch4_mass(1:n_plot,1)/1e5, '-',  'Color', 'b', 'LineWidth', 2,   'DisplayName', 'Ant 1 Comp');
        plot(mb_t_plot, cap1.ch4_mass(1:n_plot,2)/1e5, '--', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'Ant 1 VE');
        plot(mb_t_plot, cap2.ch4_mass(1:n_plot,1)/1e5, '-',  'Color', 'r', 'LineWidth', 2,   'DisplayName', 'Ant 2 Comp');
        plot(mb_t_plot, cap2.ch4_mass(1:n_plot,2)/1e5, '--', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Ant 2 VE');
        xline(map_t(inj_end_year), ':k', 'LineWidth', 1, 'HandleVisibility', 'off');
        xlim([0, mb_t_plot(end)*1.04]);
        set(gca, 'XTick', tick_pos, 'XTickLabel', tick_lbl, 'XTickLabelRotation', 30);
        xlabel('Time (years; post-injection compressed)'); ylabel('Mass (10^5 kg)');
        grid on; box on;
    end
    set(findall(fig2, 'Type', 'axes'), 'FontSize', 13);
    set(findall(fig2, 'Type', 'legend'), 'FontSize', 12);
else
    fprintf('spatial_mass.mat and anticline_mass.mat not found – skipping Figure 2.\n');
end

%% --- Save figures ---
if ~isfolder(figuresDir); mkdir(figuresDir); end
figs = findobj('Type', 'figure');
for fi = 1:numel(figs)
    figName = get(figs(fi), 'Name');
    if contains(figName, 'Profile Evolution')
        exportgraphics(figs(fi), fullfile(figuresDir, 'case2_profile_evolution.png'), 'Resolution', 300);
    elseif contains(figName, 'Mass Analysis')
        exportgraphics(figs(fi), fullfile(figuresDir, 'case2_mass_analysis.png'), 'Resolution', 300);
    end
end
fprintf('Figures saved to %s\n', figuresDir);

toc();
