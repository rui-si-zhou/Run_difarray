function [Chi2,Res]=chi2_astrometric_binary(Pars,P,t,X,Y,ErrX,ErrY)
%--------------------------------------------------------------------------
% chi2_astrometric_binary function                                      EB
% Description: Given the astrometric observations of a binary and its
%              eccentricity, Time of periastron and period, fit linearly
%              the remaining four orbital elements (omega, Omega, i, a).
%              This function is used by fit_astrometric_binary.m
% Input  : - Two elements vector of [e, T].
%          - Astrometric binary trial period.
%          - Vector of time of observations.
%          - Column vector of observed X positions.
%          - Coloum vector of observed Y positions.
%          - Column vector of errors in X positions. Default is empty [].
%          - Column vector of errors in Y positions. Default is empty [].
% Output : - Chi2 of best fit.
%          - Structure of best fit parameters.
% Tested : Matlab R2011b
%     By : Eran O. Ofek                    Jan 2014
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% See also: fit_astrometric_binary.m; astrometric_binary.m
% Example: [Orbit,Par]=astrometric_binary;
%          [Chi2,Res]=chi2_astrometric_binary([365,0.5,1],Orbit.JD,Orbit.X,Orbit.Y,[],[]);
% Reliable: 2
%--------------------------------------------------------------------------

e = Pars(1);
T = Pars(2);


Def.ErrX = [];
Def.ErrY = [];
if (nargin==4),
    ErrX = Def.ErrX;
    ErrY = Def.ErrY;
elseif (nargin==5),
    ErrY = Def.ErrY;
else
    % do nothing
end

N   = length(t);
if (isempty(ErrX))
   ErrX = ones(N,1);
end
if (isempty(ErrY))
   ErrY = ones(N,1);
end


n = 2.*pi./P;
M = n.*(t-T);
a = 1;  % scale a
[Nu,R] = kepler_elliptic(M,a.*(1-e),e,NaN);

% fit the linear parameters
% design matrix
Vec = [X;Y];
Err = [ErrX;ErrY];
Hx   = [R.*cos(Nu), R.*sin(Nu)];
Hy   = [R.*cos(Nu), R.*sin(Nu)];
H    = [Hx, zeros(N,2); zeros(N,2), Hy];

[Res.Par,Res.ParErr] = lscov(H,Vec,1./(Err.^2));

Res.Resid  = Vec - H*Res.Par;
Res.ResidX = Res.Resid(1:N);
Res.ResidY = Res.Resid(N+1:end);
Res.Chi2   = sum((Res.Resid./Err).^2);
Res.Dof    = 2.*N - 4;  % 4 is for [a, omega, Omega, i]
Chi2       = Res.Chi2;

Res.El = thiele_innes2el(Res.Par(1),Res.Par(2),Res.Par(3),Res.Par(4));

