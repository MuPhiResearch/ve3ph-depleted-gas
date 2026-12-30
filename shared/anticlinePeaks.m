function [xPeak, zPeak] = anticlinePeaks(z0,S,A,L,N,phi)
% Return x- and z- coordinates of all anticline crests
%
%  z(x) = z0 + S*x + A*sin(2*pi*N/L*x + phi)
%
% INPUTS: z0, S, A, L, N, phi  (scalars)
% OUTPUTS:
%   xPeak : column vector of crest x-coordinates (m)
%   zPeak : column vector of crest elevations   (m)

% ---- existence check ---------------------------------------------------
C = -S*L/(2*pi*N*A);           % RHS of cos(theta) = C
if abs(C) > 1
    error('No local maxima: |S| is too large compared with A*(2πN/L).');
end

% ---- crest locations ---------------------------------------------------
theta0 = acos(C);
if A < 0
    theta0 = 2*pi - theta0;   % flip to the other root when A is negative
end             % unique solution in (0,π)
k      = (0:N-1).';            % integer cycles
xPeak  = (L/(2*pi*N)) * ( theta0 - phi + 2*pi*k );

% keep only crests inside [0, L]
xPeak  = xPeak( xPeak>=0 & xPeak<=L );

% ---- crest elevations --------------------------------------------------
zPeak  = z0 + S.*xPeak + A.*sin( 2*pi*N/L .* xPeak + phi );
end
