%% computeDerivatives.m
% Purpose: Generates MATLAB function handles for the first, second, and third derivatives of a given 
% function (typically density as a function of pressure).
%
% Key Features:
% - Uses symbolic differentiation
% - Returns function handles for use in Taylor expansions or sensitivity analysis
%
% Inputs:
%   rhoFunc - Function handle or symbolic expression to differentiate
%
% Outputs:
%   drhoFunc   - Function handle for first derivative
%   ddrhoFunc  - Function handle for second derivative
%   dddrhoFunc - Function handle for third derivative

function [drhoFunc,ddrhoFunc,dddrhoFunc] = computeDerivatives(rhoFunc)
syms x
% f = x^2 * sin(x);  % Example function
df = diff(rhoFunc, x);   % Take the derivative with respect to x
drhoFunc = matlabFunction(df);
ddf = diff(drhoFunc, x);   % Take the derivative with respect to x
ddrhoFunc = matlabFunction(ddf);
dddf = diff(ddrhoFunc, x);   % Take the derivative with respect to x
dddrhoFunc = matlabFunction(dddf);
end 