%% Three-Phase VE Simulation – Case 3
% Real field case: Hugin Formation East (MRST Atlas dataset). CO2 is
% injected at a single vertical well; the east edge of the reservoir is
% an open pressure outlet so both CO2 and CH4 can migrate out of the
% domain during the long post-injection period.
%
% Workflow:
%   1. Load the Hugin corner-point grid and per-column average rock from
%      the Atlas dataset.
%   2. Load the pre-computed fine-grid initial state from disk (avoids
%      running a costly compositional spin-up inside this script).
%   3. Set up the injector, the east-face pressure-outlet boundary, and
%      the schedule (50 yr injection + 1000 yr migration).
%   4. (Optional) run the compositional reference; otherwise auto-load
%      saved snapshots for the comparison figures.
%   5. Newton solve of the VE equations (paper Eqs 24–35) with primary
%      unknowns (Pc, hb, hm) per VE cell.
%   6. Reconstruct fine-scale fields and render the manuscript figures.
%
% Notation follows the paper (§3): b = brine, c = CO2, m = methane.
%
% Required data file: init_huginE_fine.mat  (initial state for the fine grid)

clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'shared'));
tic();

%% --- Run control ---
run_compositional = false;   % true: write JutulDarcy input (run it in Julia, see README)
resultsDir = fullfile(scriptDir, 'results');
figuresDir = fullfile(scriptDir, 'figures');

%% --- Fluid properties ---
AvgInitPres = 80*barsa;
pR          = AvgInitPres;
T_res       = 273.15 + 60;   % reservoir temperature [K] (60 °C)

% Notation matches the paper: b = brine, c = CO2, m = methane.
mub   = 1*centi*poise;
cb    = 0e-6/psia;
rhobR = 1000*kilogram/meter^3;
rhobS = 1000*kilogram/meter^3;
rhocS = 2*kilogram/meter^3;

rhob = @(p) rhobR .* exp(cb*(p - pR));
[rhoc, rhom, muc, mum] = computeRhoMu(0.01*barsa, 320*barsa, T_res);

gravity reset on
g = norm(gravity());

%% --- Grid ---
% Hugin East corner-point grid from the MRST Atlas library, vertically
% layered into nz sub-columns. `rockinfo` carries the per-column averaged
% permeability/porosity for the formation.
[gr, ~, rockinfo] = getAtlasGrid('Huginfmeast', 'nz', 20);
G_fine = processGRDECL(gr{1});
G_fine = computeGeometry(G_fine(1));

[nx, ny, nz] = deal(G_fine.cartDims(1), G_fine.cartDims(2), G_fine.cartDims(3));

inIx = [140, 417];   % injector (i,j) index

Gt = topSurfaceGrid(G_fine);
H  = Gt.cells.H;

%% --- Rock ---
% Use the column-averaged Atlas rock. As in Cases 1 & 2, the VE
% transmissibility is scaled by H so that face flux on the top-surface
% grid reproduces the integrated 3D column flow.
perm     = rockinfo{1}.avgperm;
poro     = rockinfo{1}.avgporo;
rock_fine = makeRock(G_fine, perm, poro);
pvR_fine  = poreVolume(G_fine, rock_fine);

rock_ve       = makeRock(Gt, perm, poro);
rock_ve.perm  = rock_ve.perm .* Gt.cells.H;
pvR_ve        = poreVolume(Gt, rock_ve) .* Gt.cells.H;
pv_ve         = @(p) pvR_ve .* exp(0*(p - pR));   % incompressible rock

%% --- Injection ---
% Constant mass-rate injector. The volumetric `inRate` passed to the well
% constructor uses the surface density so it matches the compositional
% reference's volumetric bookkeeping.
inRateMass = 2.5e9/year;
inRate     = inRateMass / rhocS;

%% --- Fluid model ---
[fluid, info] = getMethaneCO2Mixture(T_res);

swr = 0.00; sgr = 0.00;
flowfluid = initSimpleADIFluid('phases','WOG','n',[1,1,1], ...
    'smin', [swr, sgr, sgr], ...
    'rho',  [rhobS, rhocS, 1], ...
    'mu',   [1, 20, 40]*centi*poise);
flowfluid.krG  = @(sg) (max(sg-sgr,0)/(1-sgr)).^2;
flowfluid.krO  = flowfluid.krG;
flowfluid.krW  = @(sw) (max(sw-swr,0)/(1-swr)).^2;
flowfluid.krOG = flowfluid.krG;
flowfluid.krOW = flowfluid.krW;

gravity reset on
model = NaturalVariablesCompositionalModel(G_fine, rock_fine, flowfluid, fluid, 'water', true);

%% --- Initial state (loaded from file) ---
% `init_huginE_fine.mat` holds a pre-run spin-up of the field's natural
% hydrostatic state. Loading it is much cheaper than repeating the
% spin-up here and guarantees the compositional and VE runs start from
% identical conditions.
load(fullfile(resultsDir, 'init_huginE_fine.mat'), 'init_state')
state0   = init_state;
state0.T = repmat(T_res, [G_fine.cells.num, 1]);

%% --- Well ---
W = verticalWell([], G_fine, rock_fine, inIx(1), inIx(2), [], ...
    'comp_i', [0,1,0], 'name', 'Inj', ...
    'Val', inRate, 'sign', 1, 'type', 'rate');

%% --- Boundary conditions (pressure outlet at eastern box) ---
% The east edge of the Hugin domain is approximated as a pressure outlet:
% we select all faces inside a small coordinate box, keep only those
% lying on the mesh boundary, discard horizontal (top/bottom) faces, and
% fix the pressure to the initial hydrostatic value of the adjacent cell.
% The same procedure is repeated on the VE top-surface grid to build the
% matching VE boundary set used by the Newton loop below.
box_coords = [4.9e5 5.0e5; 6.645e6 6.66e6];

bc_xinds = find(G_fine.faces.centroids(:,1) >= box_coords(1,1) & ...
                G_fine.faces.centroids(:,1) <= box_coords(1,2));
bc_yinds = find(G_fine.faces.centroids(:,2) >= box_coords(2,1) & ...
                G_fine.faces.centroids(:,2) <= box_coords(2,2));
bc_inds  = intersect(bc_xinds, bc_yinds);
bc_inds  = bc_inds(any(G_fine.faces.neighbors(bc_inds,:)==0, 2));   % boundary only
bc_inds(G_fine.faces.normals(bc_inds,3) ~= 0) = [];                 % drop top/bottom

outPres  = state0.pressure(sum(G_fine.faces.neighbors(bc_inds,:), 2));
bc       = addBC([], bc_inds, 'pressure', outPres, 'sat', [1,0,0]);
bc.components = repmat([1,0], numel(bc.face), 1);

% VE boundary faces (same coordinate box, top-surface grid)
bc_xve = find(Gt.faces.centroids(:,1) >= box_coords(1,1) & ...
              Gt.faces.centroids(:,1) <= box_coords(1,2));
bc_yve = find(Gt.faces.centroids(:,2) >= box_coords(2,1) & ...
              Gt.faces.centroids(:,2) <= box_coords(2,2));
bcVE_inds = intersect(bc_xve, bc_yve);
bcVE_inds = bcVE_inds(any(Gt.faces.neighbors(bcVE_inds,:)==0, 2));
bcVE_inds(G_fine.faces.normals(bcVE_inds,3) ~= 0) = [];

bcVE = addBC([], bcVE_inds, 'pressure', 0);
outCellIx    = sum(Gt.faces.neighbors(bcVE.face,:), 2);
outPress_ve  = state0.pressure(outCellIx);

gravity reset on

%% --- Schedule ---
% 50 yr of injection followed by 1000 yr of post-injection migration
% (200 uniform 5-yr steps). A second control clone is used to switch the
% injector off at the start of the migration period.
injTime = 50*year;
migTime = 200*5*year;   % 200 steps × 5 yr
ndt_mig = 200;
nInj    = numel(rampupTimesteps(injTime, 180*day, 10));
dt      = rampupTimesteps(injTime, 180*day, 10);

schedule = simpleSchedule(dt, 'W', W, 'bc', bc);
schedule.control(2)             = schedule.control;
schedule.control(2).W(1).status = 0;
schedule.step.val               = [schedule.step.val; repmat(5*year, ndt_mig, 1)];
schedule.step.control           = [schedule.step.control; ones([ndt_mig,1])*2];
dt_total = schedule.step.val;
nstep    = numel(dt_total);

%% =========================================================
%  COMPOSITIONAL SIMULATION (optional / load saved)
%  =========================================================
jutulName    = 'case3_jutul';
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
% Face-based discrete operators on the VE top-surface grid:
%   grad, div : adjoint gradient / divergence (interior faces only)
%   avg       : neighbour average at each face
%   upw       : first-order upwind selector keyed by flux sign
%   T         : harmonic-average interior-face transmissibility
% gradz_bot is the cell-to-face difference of the column-bottom depth
% ζB, used in the ρg∇ζB term of the phase pressure gradients.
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

%% --- Injection cell in VE grid ---
% Map the (i,j) injector index back to the VE cell index by unwinding
% the top-surface grid's indexMap.
[ive, jve, ~] = ind2sub(Gt.cartDims, Gt.cells.indexMap);
inIx_ve = find(ive == inIx(1) & jve == inIx(2));

%% --- Initial VE state (pore-volume-weighted) ---
% Project state0 onto the VE grid. Pc is the CO2 phase pressure at the
% reservoir bottom (primary unknown, paper §3.2); hb/hm are pore-volume
% weighted averages of the fine-grid phase thicknesses so they are exact
% on the Hugin grid's non-uniform vertical spacing.
Pc0   = max(reshape(state0.pressure(Gt.columns.cells), nz, []), [], 1)';
pvCol = sum(reshape(pvR_fine(Gt.columns.cells), nz, []), 1)';
hb0   = (H ./ pvCol) .* sum(reshape(state0.s(Gt.columns.cells,1) .* pvR_fine(Gt.columns.cells), nz, []), 1)';
hm0   = abs(H - hb0);
hc0   = max(H - hb0 - hm0, 0);

%% --- ADI initialisation ---
[Pc, hb, hm]    = initVariablesADI(Pc0, hb0, hm0);
[pIx, bIx, mIx] = deal(1:nc, (nc+1):(2*nc), (2*nc+1):(3*nc));
[tol, maxits]   = deal(1e-6, 50);

[drhoc, ddrhoc] = computeDerivatives(rhoc);
[drhom, ddrhom] = computeDerivatives(rhom);

% Initial upscaled densities (paper Eq 34): Rα = computeUpRho(ρα, pa, hα, ...)
% where pa is the phase pressure at the lower edge of the phase column.
pa_c0 = Pc0 - rhoc(Pc0).*g.*hb0;           % CO2 lower-edge pressure = Pc at ζ_ibc
pa_m0 = Pc0 - rhoc(Pc0).*g.*(H - hm0);     % CH4 lower-edge pressure = Pc at ζ_imc
Rc0   = computeUpRho(rhoc, pa_c0, hc0, drhoc, ddrhoc);
Rm0   = computeUpRho(rhom, pa_m0, hm0, drhom, ddrhom);

sol_ve = repmat(struct('time',[],'Pc',[],'hb',[],'hm',[], ...
    'hbmax',[],'hbmin',[],'Rc',[],'Rm',[]), [nstep+1,1]);
sol_ve(1) = struct('time', 0, ...
    'Pc', Pc0, 'hb', hb0, 'hm', hm0, ...
    'hbmax', hb0, 'hbmin', hb0, ...
    'Rc', Rc0, 'Rm', Rm0);

%% =========================================================
%  VE NEWTON LOOP
%  =========================================================
t    = 0;
nits = nan(nstep,1);

for n = 1:nstep
    t = t + dt_total(n);
    fprintf('\nStep %d/%d: %.2f -> %.2f days\n', ...
        n, nstep, convertTo(t-dt_total(n),day), convertTo(t,day));

    resNorm = 1e99;
    [Pc0_n, hb0_n, hm0_n] = deal(value(Pc), value(hb), value(hm));
    Rc0_n  = sol_ve(n).Rc;
    Rm0_n  = sol_ve(n).Rm;
    nit = 0;

    while (resNorm > tol) && (nit <= maxits)

        %% Reservoir-bottom densities (brine is incompressible)
        rb  = rhob(Pc);
        rc  = rhoc(Pc);
        rm  = rhom(Pc);
        rb0 = rhob(Pc0_n);
        [vol, vol0] = deal(pv_ve(Pc), pv_ve(Pc0_n));

        %% Thicknesses and phase lower-edge pressures (paper §3.2)
        hc   = H - hb - hm;
        pa_c = Pc - rc.*g.*hb;            % CO2 pressure at ζ_ibc (lower edge of CO2 column)
        pa_m = Pc - rc.*g.*(H - hm);      % CH4 pressure at ζ_imc (lower edge of CH4 column)

        %% Upscaled phase densities (paper Eq 34)
        % Brine is incompressible → Rb = ρb·hb analytically
        Rc = computeUpRho(rhoc, pa_c, hc, drhoc, ddrhoc);
        Rm = computeUpRho(rhom, pa_m, hm, drhom, ddrhom);

        %% Capillary-upscaling pressure differences (paper Eqs 24–25)
        Pbc = (rb - rc) .* g .* hb;
        Pmc = (rc - rm) .* g .* (H - hm);

        %% Sharp-interface mobilities (paper Eq 31)
        mobb = flowfluid.krW(1) .* hb ./ H ./ mub;
        mobc = flowfluid.krG(1) .* hc ./ H ./ muc(Pc);
        mobm = flowfluid.krG(1) .* hm ./ H ./ mum(Pc);

        %% Lateral pressure gradients (paper Eq 26): ∇pα = ∇Pα + ρα g ∇ζB
        gradPb = grad(Pc + Pbc) - g .* avg(rhob(Pc + Pbc)) .* gradz_bot;
        gradPc = grad(Pc)       - g .* avg(rhoc(Pc))        .* gradz_bot;
        gradPm = grad(Pc - Pmc) - g .* avg(rhom(Pc - Pmc)) .* gradz_bot;

        %% Phase mass fluxes (paper Eq 32)
        Fb = -upw(value(gradPb) <= 0, rb.*mobb) .* T .* gradPb;
        Fc = -upw(value(gradPc) <= 0, rc.*mobc) .* T .* gradPc;
        Fm = -upw(value(gradPm) <= 0, rm.*mobm) .* T .* gradPm;

        %% Mass conservation residuals (paper Eq 35)
        eq_b = (1/dt_total(n)).*(vol.*rb.*hb - vol0.*rb0.*hb0_n) ./H + div(Fb);
        eq_c = (1/dt_total(n)).*(vol.*Rc     - vol0.*Rc0_n     ) ./H + div(Fc);
        eq_m = (1/dt_total(n)).*(vol.*Rm     - vol0.*Rm0_n     ) ./H + div(Fm);

        %% Source and boundary conditions
        if n <= nstep - ndt_mig
            eq_c(inIx_ve) = eq_c(inIx_ve) - inRateMass;
        end
        eq_c(outCellIx) = eq_c(outCellIx) + mobc(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhoc(Pc(outCellIx));
        eq_m(outCellIx) = eq_m(outCellIx) + mobm(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhom(Pc(outCellIx));
        eq_b(outCellIx) = eq_b(outCellIx) + mobb(outCellIx).*Tall(outCellIx).*(Pc(outCellIx)-outPress_ve).*rhob(Pc(outCellIx));

        %% Newton update (ordering must match initVariablesADI: Pc, hb, hm)
        eqs = {eq_c, eq_b, eq_m};
        eq  = cat(eqs{:});
        res = eq.val;
        upd = -(eq.jac{1} \ res);

        Pc.val = Pc.val + upd(pIx);
        % Clamp heights to [0, H] after each Newton step.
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
% Reconstruct fine-scale saturations and pressure from the VE heights so
% the VE solution can be overlaid on the compositional reference on the
% original 3D Hugin grid.
for i = 1:nstep+1
    reconSat = height2fineSat3ph(sol_ve(i), Gt, G_fine);
    sol_ve(i).Sb = reconSat(:,1);
    sol_ve(i).Sc = reconSat(:,2);
    sol_ve(i).Sm = reconSat(:,3);

    sol_ve(i).hbn = sol_ve(i).hb ./ H;
    sol_ve(i).hmn = sol_ve(i).hm ./ H;
    sol_ve(i).hc  = H - sol_ve(i).hb - sol_ve(i).hm;

    % Fine-scale pressure: hydrostatic integration of the local mixture
    % density upward from the bottom of each column (Pc = bottom pressure).
    nxy = Gt.cells.num;
    dz_reshaped = reshape(Gt.columns.dz, nz, [])';
    dpres = rhob(sol_ve(i).Pc) .* dz_reshaped .* g .* reshape(sol_ve(i).Sb, [], nz) ...
          + rhoc(sol_ve(i).Pc) .* dz_reshaped .* g .* reshape(sol_ve(i).Sc, [], nz) ...
          + rhom(sol_ve(i).Pc) .* dz_reshaped .* g .* reshape(sol_ve(i).Sm, [], nz);
    pres_fine = sol_ve(i).Pc + cumsum(dpres, 2);
    sol_ve(i).finePressure = reshape(pres_fine, [nxy*nz, 1]);
    sol_ve(i).S = [sol_ve(i).Sm, sol_ve(i).Sc, sol_ve(i).Sb];   % [CH4, CO2, brine] for plots
end

%% =========================================================
%  FIGURES (manuscript figures)
%  =========================================================
% Ternary RGB mix: row k of M is the colour for phase k, and each cell's
% RGB value is [Sm Sc Sb]·M·gain. Pure single-phase cells render at their
% own colour and mixtures interpolate smoothly.
M = [ 0.775822  0.074214  0.038204;
      0.010330  0.428690  0.208637;
      0.011612  0.068478  0.479320];
alpha = 0.04; white = [1 1 1]';
M    = (1-alpha)*M + alpha*white;
gain = 2.8;

[ci, cj, ~] = ind2sub(G_fine.cartDims, G_fine.cells.indexMap);

%% Figure A – Grid location (XZ and YZ slice positions)
% Orientation figure: highlights the two perpendicular slice planes
% through the injector that are used for the cross-section plots below.
figA = figure; clf;
plotGrid(extractSubgrid(G_fine, cj==inIx(2) & ci>0 & ci<1000), ...
    'FaceColor','red','EdgeAlpha',0.55);
plotGrid(extractSubgrid(G_fine, ci==inIx(1) & cj>0 & cj<1000), ...
    'FaceColor','m','EdgeAlpha',0.55);
plotGrid(G_fine, 'EdgeAlpha',0.05,'FaceAlpha',0.05,'FaceColor','w'); hold on;
xlabel('\fontsize{16}X (m)')
ylabel('\fontsize{16}Y (m)')
zlabel('\fontsize{16}Depth (m)')
title('Slice positions for comparison figures')

% Horizontal ticks in km: avoids x10^5/x10^6 exponent labels colliding with
% neighbouring tiles and colorbars. Ticks are frozen before relabelling.
toKm = @(ax) set(ax, 'XTick', ax.XTick, 'XTickLabel', compose('%g', ax.XTick/1e3), ...
                     'YTick', ax.YTick, 'YTickLabel', compose('%g', ax.YTick/1e3));

%% Figure 5 – Initial saturation and pressure (manuscript)
fig5 = figure('Name', 'Figure 5: Initial State', 'Units', 'centimeters', 'Position', [1 1 34 14]);

subplot(1,2,1)
% Phase coloring: [methane(sG), CO2(sO), water(sW)] → RGB via M
init_rgb = [state0.s(:,3), state0.s(:,2), state0.s(:,1)] * M .* gain;
plotCellData(G_fine, init_rgb, 'EdgeAlpha', 0.05);
plotWell(G_fine, W, 'fontsize', 16); hold on;
xlabel('\fontsize{16}X (km)'); ylabel('\fontsize{16}Y (km)'); zlabel('\fontsize{16}Depth (m)');
view([45, 30]); axis tight; toKm(gca);

subplot(1,2,2)
plotCellData(G_fine, state0.pressure, 'EdgeAlpha', 0.05);
cb = colorbar; ylabel(cb, 'Pressure (Pa)');
plotWell(G_fine, W, 'fontsize', 16); hold on;
xlabel('\fontsize{16}X (km)'); ylabel('\fontsize{16}Y (km)'); zlabel('\fontsize{16}Depth (m)');
view([45, 30]); axis tight; toKm(gca);

%% Figure B – 3×4 all-timestep XZ+YZ slices (manuscript)
% Rows: after 10 yr, after 50 yr, after migration
% Cols: Comp XZ, VE XZ, Comp YZ, VE YZ
% The three target timesteps (10 yr, 50 yr = end injection, end migration)
% are picked by finding the first schedule step whose cumulative time
% exceeds the target so the figure is robust to minor schedule changes.
passed_time = round(cumsum(dt_total) ./ year);
idx_10yr    = min(find(passed_time >= 10,  1), nstep);   % ~10 yr
idx_50yr    = min(find(passed_time >= 50,  1), nstep);   % ~50 yr (end injection)
idx_mig     = nstep;                                      % end of migration
indices     = [idx_10yr, idx_50yr, idx_mig];
row_lbl     = {sprintf('After %d years', passed_time(idx_10yr)), ...
               sprintf('After %d years', passed_time(idx_50yr)), ...
               sprintf('After %d years', passed_time(idx_mig))};

%% Save compositional snapshots (if full states available)
if has_comp
    snapshot_indices = indices;
    comp_snapshots = cell(numel(snapshot_indices), 1);
    for k = 1:numel(snapshot_indices)
        ts = snapshot_indices(k);
        comp_snapshots{k} = [states{ts}.methaneVolFrac, states{ts}.CO2VolFrac, ...
                             states{ts}.ImmiscibleSaturation];
    end
    save(snapshotFile, 'comp_snapshots', 'snapshot_indices');
    fprintf('Compositional snapshots saved to %s\n', snapshotFile);
end

figB = figure('Name', 'Figure B: XZ/YZ Slices', 'Units', 'centimeters', 'Position', [1 1 34 24]); clf;
t_layout = tiledlayout(3, 4, 'TileSpacing','compact','Padding','compact');
xlabel(t_layout, 'X / Y Coordinate (km)')

for row = 1:3
    index = indices(row);

    if has_comp
        comp_data = [states{index}.methaneVolFrac, states{index}.CO2VolFrac, ...
                     states{index}.ImmiscibleSaturation];
    elseif has_snapshots
        comp_data = comp_snapshots{row};
    else
        comp_data = sol_ve(index+1).S;   % fall back to VE when comp not available
    end

    % XZ slice – Compositional (or VE fallback)
    nexttile
    plotCellData(extractSubgrid(G_fine, cj==inIx(2) & ci>0 & ci<1000), ...
        comp_data(cj==inIx(2) & ci>0 & ci<1000, :)*M.*gain, 'EdgeAlpha',0.1);
    if row == 1; title('\fontsize{18}Compositional – XZ slice'); end
    view(0,0); set(gca,'XDir','reverse'); axis on;
    set(gca,'ytick',[]);
    if row < 3; set(gca,'xtick',[],'ztick',[]); else; toKm(gca); end
    zlabel({['\fontsize{16}', row_lbl{row}], 'Depth (m)'});

    % XZ slice – VE
    nexttile
    plotCellData(extractSubgrid(G_fine, cj==inIx(2) & ci>0 & ci<1000), ...
        sol_ve(index+1).S(cj==inIx(2) & ci>0 & ci<1000, :)*M.*gain, 'EdgeAlpha',0.1);
    if row == 1; title('\fontsize{18}VE – XZ slice'); end
    view(0,0); set(gca,'XDir','reverse'); axis on;
    set(gca,'ytick',[],'ztick',[]);
    if row < 3; set(gca,'xtick',[]); else; toKm(gca); end

    % YZ slice – Compositional (or VE fallback)
    nexttile
    plotCellData(extractSubgrid(G_fine, ci==inIx(1) & cj>0 & cj<1000), ...
        comp_data(ci==inIx(1) & cj>0 & cj<1000, :)*M.*gain, 'EdgeAlpha',0.1);
    if row == 1; title('\fontsize{18}Compositional – YZ slice'); end
    view(-90,0); axis on;
    set(gca,'xtick',[]);
    if row < 3; set(gca,'ytick',[],'ztick',[]); else; toKm(gca); end

    % YZ slice – VE
    nexttile
    plotCellData(extractSubgrid(G_fine, ci==inIx(1) & cj>0 & cj<1000), ...
        sol_ve(index+1).S(ci==inIx(1) & cj>0 & cj<1000, :)*M.*gain, 'EdgeAlpha',0.1);
    if row == 1; title('\fontsize{18}VE – YZ slice'); end
    view(-90,0); axis on;
    set(gca,'xtick',[],'ztick',[]);
    if row < 3; set(gca,'ytick',[]); else; toKm(gca); end
end

%% Figure 6 – Top-view comparison (manuscript)
fig6 = figure('Name', 'Figure 6: Top-view Comparison', 'Units', 'centimeters', 'Position', [1 1 30 26]); clf;
tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for row = 1:3
    index = indices(row);

    if has_comp
        comp_data = [states{index}.methaneVolFrac, states{index}.CO2VolFrac, ...
                     states{index}.ImmiscibleSaturation];
    elseif has_snapshots
        comp_data = comp_snapshots{row};
    else
        comp_data = sol_ve(index+1).S;
    end

    % Compositional (left column)
    nexttile
    plotCellData(G_fine, comp_data * M .* gain, 'EdgeAlpha', 0);
    view([90 90]); clim([0 1]); axis on;
    plotWell(G_fine, W, 'fontsize', 0); toKm(gca);
    if row == 1; title('\fontsize{18}Compositional'); end
    xlabel({['\fontsize{16}', row_lbl{row}], '\fontsize{16}X (km)'});
    if row == 3; ylabel('\fontsize{16}Y (km)'); end

    % VE (right column)
    nexttile
    plotCellData(G_fine, sol_ve(index+1).S * M .* gain, 'EdgeAlpha', 0);
    view([90 90]); clim([0 1]); axis on;
    plotWell(G_fine, W, 'fontsize', 0); toKm(gca);
    if row == 1; title('\fontsize{18}VE'); end
    if row == 3; ylabel('\fontsize{16}Y (km)'); end
end

%% Figure 8 – Absolute difference, compositional vs VE (manuscript)
% D = 0.5*sum_alpha |S_alpha^comp - S_alpha^VE| over [CH4 CO2 brine]: the
% fraction of the pore volume occupied by a different phase in the two
% models (0 = identical, 1 = completely different).
xz = cj==inIx(2) & ci>0 & ci<1000;
yz = ci==inIx(1) & cj>0 & cj<1000;
cmapD = flipud(hot(320)); cmapD = cmapD(1:256, :);   % white = no difference
fig8 = figure('Name', 'Figure 8: Absolute difference', 'Units', 'centimeters', 'Position', [1 1 34 22]); clf;
t8 = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for row = 1:3
    index = indices(row);
    if has_comp
        comp_data = [states{index}.methaneVolFrac, states{index}.CO2VolFrac, ...
                     states{index}.ImmiscibleSaturation];
    elseif has_snapshots
        comp_data = comp_snapshots{row};
    else
        comp_data = sol_ve(index+1).S;
    end
    D = 0.5*sum(abs(comp_data - sol_ve(index+1).S), 2);
    gas = 1 - min(comp_data(:,3), sol_ve(index+1).S(:,3)) > 1e-3;   % gas in either model
    fprintf('%s: D > 0.1 in %.1f%% and D > 0.5 in %.1f%% of the cells with gas\n', ...
        row_lbl{row}, 100*mean(D(gas) > 0.1), 100*mean(D(gas) > 0.5));

    nexttile
    plotCellData(G_fine, D, 'EdgeAlpha', 0);
    view([90 90]); axis on; plotWell(G_fine, W, 'fontsize', 0); toKm(gca);
    if row == 1; title('\fontsize{18}Top view'); end
    xlabel({['\fontsize{16}', row_lbl{row}], '\fontsize{16}X (km)'});   % view([90 90]): X is vertical
    if row == 3; ylabel('\fontsize{16}Y (km)'); end

    nexttile
    plotCellData(extractSubgrid(G_fine, xz), D(xz), 'EdgeAlpha', 0.1);
    view(0,0); set(gca,'XDir','reverse'); axis on;
    set(gca,'ytick',[]);
    if row < 3; set(gca,'xtick',[]); else; toKm(gca); xlabel('\fontsize{16}X (km)'); end
    if row == 1; title('\fontsize{18}XZ slice'); end
    zlabel('\fontsize{16}Depth (m)');

    nexttile
    plotCellData(extractSubgrid(G_fine, yz), D(yz), 'EdgeAlpha', 0.1);
    view(-90,0); axis on;
    set(gca,'xtick',[],'ztick',[]);
    if row < 3; set(gca,'ytick',[]); else; toKm(gca); ylabel('\fontsize{16}Y (km)'); end
    if row == 1; title('\fontsize{18}YZ slice'); end
end
set(findall(fig8, 'Type', 'axes'), 'CLim', [0 1], 'Colormap', cmapD);
cb8 = colorbar; cb8.Layout.Tile = 'east';
ylabel(cb8, 'Absolute difference D (-)');

%% --- Save figures ---
% Readable tick labels at the printed size (figures are ~2x print width).
set(findall([fig5 fig6 figB fig8], 'Type', 'axes'), 'FontSize', 14);
set(findall([fig5 fig8], 'Type', 'colorbar'), 'FontSize', 14);
t_layout.XLabel.FontSize = 16;
if ~isfolder(figuresDir); mkdir(figuresDir); end
exportgraphics(figA, fullfile(figuresDir, 'case3_grid_slices.png'), 'Resolution', 300);
exportgraphics(fig5, fullfile(figuresDir, 'case3_initial_state.png'), 'Resolution', 300);
exportgraphics(figB, fullfile(figuresDir, 'case3_xz_yz_comparison.png'), 'Resolution', 300);
exportgraphics(fig6, fullfile(figuresDir, 'case3_topview_comparison.png'), 'Resolution', 300);
exportgraphics(fig8, fullfile(figuresDir, 'case3_difference.png'), 'Resolution', 300);
fprintf('Figures saved to %s\n', figuresDir);

toc();
