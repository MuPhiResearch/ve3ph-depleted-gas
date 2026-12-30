function [fluid, info] = getMethaneCO2Mixture(T)
% Two-component CH4-CO2 mixture for three-phase VE simulations.
%
% Replaces getBenchmarkMixture('methaneco2'), which is not part of a
% standard MRST installation, so that the scripts run out-of-the-box.
%
% Returns:
%   fluid - TableCompositionalMixture with Methane and CarbonDioxide
%   info  - struct with fields: injection, initial, pressure, temp/T
    arguments
        T = 273.15 + 60;   % reservoir temperature [K]
    end

    mrstModule add compositional
    fluid = TableCompositionalMixture({'Methane', 'CarbonDioxide'});
    fluid.name = 'methaneco2';

    info.injection = [0, 1];      % pure CO2 injection
    info.initial   = [1, 0];      % initial gas cap is pure methane
    info.pressure  = 75*barsa;    % reference pressure [Pa]
    info.T         = T;           % reservoir temperature [K]
    info.temp      = info.T;
end
