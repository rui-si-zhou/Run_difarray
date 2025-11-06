function [LC]=fresnel_occultation_lc_mono(ObjRad,StarRad,ImpactPar,Max_r,Nsamp,StarSamp);
%---------------------------------------------------------------------------
% fresnel_occultation_lc_mono function                              General
% Description: Calculate monochromatic light curve of an occultation,
%              including diffraction.
% Input  : - Occulting object radius [Fresnel Scale units].
%          - Star angular radius [Fresnel scale units].
%          - Impact parameter [Fresnel scale units], default is 0.
%          - Maximum radius in which to calculate light curve
%            [Fresnel scale units]. Default is 20.
%          - Light curve sampling [Fresnel scale units].
%            Default is 0.01.
%          - Star radius sampling. Default is 0.002.
% Output : - Structure containing the observed diffraction pattern:
%            .x - X axis [Fresnel scale] - equal steps.
%            .r - distance from occulting object [Fresnel scale]
%            .I - relative intensity.
%            .DeltaX - Length of light curve (for normalization).
%            .Total  - Integrated excess/decrement in light over the
%                      entire (-Inf..Inf) occultation.
%            .Error  - Estimated error/bias in the integrated excess.
%            .Min    - Minimum excess (relative to zero) in light curve.
%            .Max    - Maximum excess (relative to zero) in light curve.
% Tested : Matlab 7.6
%     By : Eran O. Ofek                    Aug 2009
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: [LC]=fresnel_occultation_lc_mono(0.5,0.5,1);
% See also: fresnel_occultation_ps.m
% Reliable: 2
%-----------------------------------------------------------------------------
Def.ImpactPar = 0;
Def.Max_r     = 20;     %[Fresnel scale units]
Def.Nsamp     = 0.01;   % sampling of the diffraction pattern [Fresnel scale units]
Def.StarSamp  = 0.001;   % Sampling of star radius [Fresnel scale units]

PS_StarRad    = 0.01;   % [Fresnel Scale] - star radius which below to treat as a point source

if (nargin==2),
   ImpactPar = Def.ImpactPar;
   Max_r     = Def.Max_r;
   Nsamp     = Def.Nsamp;
   StarSamp  = Def.StarSamp;
elseif (nargin==3),
   Max_r     = Def.Max_r;
   Nsamp     = Def.Nsamp;
   StarSamp  = Def.StarSamp;
elseif (nargin==4),
   Nsamp     = Def.Nsamp;
   StarSamp  = Def.StarSamp;
elseif (nargin==5),
   StarSamp  = Def.StarSamp;
elseif (nargin==6),
   % do nothing
else
   error('Illegal number of input arguments');
end

 
Replace = 0;
if (ObjRad<StarRad),
   % replace ObjRad and StarRad for faster and more accurate calculation
   Replace = 1;
   Temp    = ObjRad;
   ObjRad  = StarRad;
   StarRad = Temp;
end


OverSamp = Nsamp./min(StarSamp.*StarRad, Nsamp); % over sampling factor for star radius


r = [0:Nsamp:Max_r+StarRad+Nsamp];

[I_rho,A_rho] = fresnel_occultation_ps(ObjRad,r);

DeltaX = sqrt(Max_r.^2 - ImpactPar.^2);
VecX   = [0:Nsamp:DeltaX].';
Vecr   = sqrt(VecX.^2 + ImpactPar.^2);

if (StarRad==0),
%(StarRad<PS_StarRad & StarRad<ObjRad),
   % Star radius is smaller than resolution element
   % use point source approximation
   Int = interp1(r,I_rho,Vecr,'linear');
else

   % test:
   % Integrate the area beyond the star using coordinate system centered on the occulting object:
   FunL = inline('real(2.*(r+b).*acos( (r.^2+(r+b).^2 -R.^2)./(2.*r.*(r+b)) ))','b','r','R');
   %r=10; R=1;  quad(FunL,-R,+R,[],[],r,R)

   VecStarRad = [-StarRad+0.5.*Nsamp./OverSamp:Nsamp./OverSamp:StarRad-0.5.*Nsamp./OverSamp]';
   
   Nr     = length(Vecr);
%   Int    = zeros(Nr,1);
%   for Ir=1:1:Nr,
%   	   
%      Int(Ir) = nansum(FunL(VecStarRad,Vecr(Ir),StarRad).*Nsamp .* interp1q(r,I_rho,Vecr(Ir)+VecStarRad,'linear') );  % = l(r) dr I(r)
%   end
%   Int = Int./(pi.*StarRad.^2)./OverSamp;

   Nsr        = length(VecStarRad);
   MatStarRad = repmat(VecStarRad,1,Nr);
   Matr       = repmat(Vecr.',Nsr,1);
   %Int = nansum(FunL(MatStarRad,Matr,StarRad).*Nsamp .* interp1(r,I_rho,Matr+MatStarRad,'linear') ).';  % = l(r) dr I(r)

   Int = nansum(FunL(MatStarRad,Matr,StarRad).*Nsamp .* interp1(r,A_rho,Matr+MatStarRad,'linear') ).';  % = l(r) dr I(r)

   Area = nansum(FunL(MatStarRad,Matr,StarRad).*Nsamp).';
   Int = Int.*conj(Int);
   Int = Int./(pi.*StarRad.^2)./OverSamp./Area;

end

LC.r = Vecr;
LC.x = VecX;
LC.DeltaX = DeltaX;

switch Replace
 case 0
    LC.I = Int;
 case 1
    % StarRad and ObjRad were replaced - scale results by area
    LC.I = (Int-1).*(StarRad./ObjRad).^2 + 1;
 otherwise
    error('Unknown Replace option');
end


LC.Total = 2.*trapz(LC.x,LC.I-1);
LC.Error = 2.*LC.DeltaX.*median(LC.I-1);
LC.Min   = min(LC.I-1);
LC.Max   = max(LC.I-1);
