function UpRhoC = computeUpRho(rhoFunc, pRef, h, drhoFunc, ddrhoFunc)

% Computes upscaled density of CO2
% Important: the default is that the function is written as f(x) not f(p)
% rhoC is a function
% pRef and h are arrays for each cell in Gt
g = gravity();
g = norm(g);
syms x
% f = x^2 * sin(x);  % Example function 
% df = diff(rhoFunc, x);   % Take the derivative with respect to x
% drhoFunc = matlabFunction(df);
% ddf = diff(drhoFunc, x);   % Take the derivative with respect to x
% ddrhoFunc = matlabFunction(ddf);
% dddf = diff(ddrhoFunc, x);   % Take the derivative with respect to x
% dddrhoFunc = matlabFunction(dddf);

UpRhoC = rhoFunc(pRef).*h - drhoFunc(pRef).*rhoFunc(pRef).*g.*h.*h./2 ...
    + ddrhoFunc(pRef)./2.*(rhoFunc(pRef).*g).^2.*(h.^3)./3; ...
    % - dddrhoFunc(pRef)./6.*((rhoFunc(pRef).*g).^3).*(h.^4)./4;

end 