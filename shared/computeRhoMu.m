%% computeRhoMu.m
% Purpose: Fits analytical equations to density and viscosity data for methane and carbon dioxide 
% using flash calculations over a pressure range. The script generates MATLAB function handles for 
% density and viscosity as functions of pressure, and visualizes the fit against the original data.
%
% Key Features:
% - Uses MRST compositional models for property calculations
% - Fits Fourier series to density and viscosity data
% - Outputs function handles for use in other scripts
% - Plots fitted and original data for visual comparison
%
% Inputs:
%   minP - Minimum pressure (default: 0.01*barsa)
%   maxP - Maximum pressure (default: 320*barsa)
%
% Outputs:
%   rhoC - Function handle for CO2 density
%   rhoM - Function handle for methane density
%   muC  - Function handle for CO2 viscosity
%   muM  - Function handle for methane viscosity

function [rhoC, rhoM, muC, muM]=computeRhoMu(minP, maxP, T)
%% A function to fit equations to data points of density and viscosity from flash calculation
arguments
    minP = 0.01*barsa;
    maxP = 320*barsa;
    T    = 273.15 + 60;   % reservoir temperature [K]
end
mrstModule add ad-core ad-blackoil compositional ad-props


%% Initialize one grid block and fluid object
[nx,ny,nz] = deal(  1,  1,  1);
[Dx,Dy,Dz] = deal(1, 1, 1);
G = cartGrid([nx, ny, nz], [Dx, Dy, Dz]);
G = computeGeometry(G);
rock = makeRock(G, 1*darcy, 0.1);
flowfluid = initSimpleADIFluid('phases', 'og', 'n', [1, 1], ...
    'rho', [1000, 200, 10], ...
    'mu', [10, 21, 61]*centi*poise);

% Define pressure range
p = linspace(minP, maxP, 200);
Z = [];
% Do flash calculation for each component for all pressure values,
% temperature is constant.
names = {'Methane', 'CarbonDioxide'};
for i=1:2
    fluid = TableCompositionalMixture(names(i));
    model = NaturalVariablesCompositionalModel(G, rock, flowfluid, fluid, 'water', false);
    state0 = initCompositionalState(model, 100*barsa, T, [0, 0, 1], 1, model.EOSModel);
    [~, x, y, Z_L, Z_V] = standaloneFlash(p, T, 1, model.EOSModel);
    Z = [Z, Z_V];
    % disp(state0.Z_V);
    state0.rho = model.PropertyModel.computeDensity(model.EOSModel, p, state0.x, Z_V', T, 0);
    state0.mu = model.PropertyModel.computeViscosity(model.EOSModel, p, state0.x, Z_V', T, 0);
    state{i} = state0;
end

%% Custom equation to fit data

%% Fit equation to data
[rhoC, goodnessrhoC] = fit(p', state{2}.rho', 'fourier8');
[rhoM, goodnessrhoM] = fit(p', state{1}.rho', 'fourier5');
[muC, goodnessmuC] = fit(p', state{2}.mu', 'fourier8');
[muM, goodnessmuM] = fit(p', state{1}.mu', 'fourier3');
%  goodnessrhoC
%  goodnessrhoM
% goodnessmuC
%  goodnessmuM
%% Convert cfit object to a one line equation
% by replacing coef names with values and then string to function
rhoC = str2func(regexprep(strrep(['@(x)' formula(rhoC)], newline, ''),...
    string(coeffnames(rhoC)), string(coeffvalues(rhoC))'));
rhoM = str2func(regexprep(strrep(['@(x)' formula(rhoM)], newline, ''),...
    string(coeffnames(rhoM)), string(coeffvalues(rhoM))'));

muC = str2func(regexprep(strrep(['@(x)' formula(muC)], newline, ''),...
    string(coeffnames(muC)), string(coeffvalues(muC))'));
muM = str2func(regexprep(strrep(['@(x)' formula(muM)], newline, ''),...
    string(coeffnames(muM)), string(coeffvalues(muM))'));


% plot density and viscosity vs. pressure
figure(505);clf;
subplot(1,2,1);hold all;
title('Density', 'FontSize', 16)
% rhoC = fit(p', state{i}.rho', 'linear');
plot(p./barsa, rhoC(p), 'b-')
plot(p./barsa, rhoM(p), 'r-')
plot(p(1:10:end)./barsa, state{2}.rho(1:10:end), 'ks')
plot(p(1:10:end)./barsa, state{1}.rho(1:10:end), 'ko')

ylabel("Density (Kg/m3)", 'FontSize', 14)
xlabel("Pressure (bar)", 'FontSize', 14)
xlim([minP./barsa, maxP./barsa])
legend('CO_2 (fitted)', 'CH_4 (fitted)', 'CO_2 (EoS)', 'CH_4 (EoS)');
subplot(1,2,2);hold all;
% figure(506);clf;hold all;
title('Viscosity', 'FontSize', 16)
% rhoC = fit(p', state{i}.rho', 'linear');
plot(p./barsa, muC(p), 'b-')
plot(p./barsa, muM(p), 'r-')
plot(p(1:10:end)./barsa, state{2}.mu(1:10:end), 'ks')
plot(p(1:10:end)./barsa, state{1}.mu(1:10:end), 'ko')
ylabel("Viscosity (Pa.s)", 'FontSize', 14)
xlabel("Pressure (bar)", 'FontSize', 14)
xlim([minP./barsa, maxP./barsa])
legend('CO_2 (fitted)', 'CH_4 (fitted)', 'CO_2 (EoS)', 'CH_4 (EoS)');

end 