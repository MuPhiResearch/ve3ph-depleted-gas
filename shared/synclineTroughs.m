function [xTrough, zTrough] = synclineTroughs(z0,S,A,L,N,phi)
%--------------------------------------------------------------------------
% Return x– and z–coordinates of every syncline trough (local minimum)
%
%   z(x) = z0 + S*x + A*sin(2*pi*N/L*x + phi)
%
% Works for positive *or* negative A.  Mirrors anticlineCrests.m, but
% selects the critical point whose second derivative is positive.
%
% INPUT  : z0, S, A, L, N, phi   (scalars)
% OUTPUT : xTrough (column vector) – horizontal positions of troughs (m)
%          zTrough (column vector) – elevations at troughs (m)
%--------------------------------------------------------------------------

    % ----- check that extrema actually exist -----------------------------
    C = -S*L/(2*pi*N*A);        % from  dz/dx = 0  →  cos(theta) = C
    if abs(C) > 1
        error(['No local extrema: |S| is too large relative to A * ' ...
               '(2πN/L). Increase A or reduce S.']);
    end

    % ----- two critical points per wavelength ---------------------------
    thetaA =  acos(C);          % in (0,π)
    thetaB = 2*pi - thetaA;     % in (π,2π)

    kappa  = (2*pi*N/L)^2;      % positive constant
    d2A    = -kappa * A * sin(thetaA);   % second derivative at A
    d2B    = -kappa * A * sin(thetaB);   % second derivative at B

    % Select the concave-UP root (trough ⇒ d²z/dx² > 0)
    if d2A > 0
        thetaTrough0 = thetaA;
    else
        thetaTrough0 = thetaB;
    end

    % ----- replicate for every cycle ------------------------------------
    k        = (0:N-1).';                       % cycle index
    xTrough  = (L/(2*pi*N)) * (thetaTrough0 - phi + 2*pi*k);

    % keep only the troughs lying within [0, L]
    inside   = (xTrough >= 0) & (xTrough <= L);
    xTrough  = xTrough(inside);

    % ----- elevations at those troughs ----------------------------------
    zTrough  = z0 + S.*xTrough + A.*sin( 2*pi*N/L .* xTrough + phi );
end
