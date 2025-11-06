function [Mag,Flux,Mu,Mu1,Mu2,U]=ps_microlens(T,T0,Beta,V,Alpha,BaseMag,Con2Flux)
%------------------------------------------------------------------------------
% ps_microlens function                                           microlensing
% Description: Calculate the microlensing light curve for a point source.
% Input  : - Vector of times in which to calculate the light curve.
%          - Time of minimum impact aparameter (e.g., days).
%          - Impact parameter in units of the Einstein radius.
%          - Relative velocity (e.g., Einstein radius per day).
%          - Blending parameter, 0<Alpha<=1, Alpha=1 if no blending.
%          - Base line magnitude [mag].
%          - Convert to flux {'y' | 'n'}.
%            If 'n', assumes that BaseMag is in flux units.
%            Default is 'y'.
% Output : - Magnitude for each time.
%          - Flux (approx. nJy) for each time.
%          - Total magnification for each time.
%          - Magnification of bright image.
%          - Magnification of faint image.
%          - Distance from lens in Einstein radius units.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                       Feb 2007
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%------------------------------------------------------------------------------

Def.Con2Flux = 'y';
if (nargin==6),
   Con2Flux = Def.Con2Flux;
elseif (nargin==7),
   % do nothing
else
   error('Illegal number of input arguments');
end

switch lower(Con2Flux)
 case 'y'
    BaseFlux = convert_flux_mag(BaseMag,'J');  % convert to Flux (approx mJy)
    BaseFlux = BaseFlux(1);
 case 'n'
    BaseFlux = BaseMag;
 otherwise
    error('Unknown Con2Flux option');
end

U2 = Beta.^2 + (V.*(T - T0)).^2;        % Distance^2 [ER units]
Mu = (U2 + 2)./(sqrt(U2).*sqrt(U2+4));  % Total Magnification

Flux = (1-Alpha).*BaseFlux  + Alpha.*BaseFlux.*Mu;
Mag  = convert_flux_mag(Flux,'A');
Mag  = Mag(:,1);


Mu1  = 0.5.*Mu + 0.5;
Mu2  = 0.5.*Mu - 0.5;
U    = sqrt(U2);
