function [R,N]=refraction_wave(Alt,Lam,T,P,Pw)
%--------------------------------------------------------------------------
% refraction_wave function                                           ephem
% Description: Calculate the wavelength-dependent atmospheric refraction
%              and index of refraction based on Cox (1999) formula.
% Input  : - Altitude [radians].
%          - Wavelength [Ang]. Default is 5000 Ang.
%          - Temperature [K]. Default is 293 K.
%          - Pressure [hPa]. Default is 1013.25 hPa.
%          - Partial vapour pressure [hPa]. Default is 1013.25 hPa.
% Output : - Atmospheric refraction [radians].
%          - Index of refraction.
% Tested : Matlab R2011b
%     By : Eran O. Ofek                   Nov 2013
%    URL : http://weizmann.ac.il/home/eran/matlab/
% See also: refraction_wave.m
% Example: [R,N]=refraction_wave([20;30]./RAD,7000);
% Reliable: 2
%--------------------------------------------------------------------------

Def.Lam = 5000;
Def.T   = 293;
Def.P   = 1013.25;
Def.Pw  = 1013.25;

if (nargin==1),
    Lam   = Def.Lam;
    T     = Def.T;
    P     = Def.P;
    Pw    = Def.Pw;
elseif (nargin==2),
    T     = Def.T;
    P     = Def.P;
    Pw    = Def.Pw;
elseif (nargin==3),
        P     = Def.P;
    Pw    = Def.Pw;
elseif (nargin==4),
    Pw    = Def.Pw;
elseif (nargin==5),
    % do nothing
else
    error('Illegal number of input arguments');
end


Lam = Lam.*1e-4;  % Ang -> microns



N = 1 + (6.4328e-5 + 2.94981e-2./(146-Lam.^-2) + 2.554e-4./(41-Lam.^-2)).* ...
        (288.15./T).*(P./1013.25) - 4.349e-5.*(1-7.956.*1e-3.*Lam.^-2).* ...
        (Pw./1013.25);
    
    
R1 = N - 1; %(N.^2 - 2)./(2.*N.^2);

R  = R1.*tan(pi./2-Alt);

    