function U1=light_deflection(E,U,Q,Units);
%------------------------------------------------------------------------------
% light_deflection function                                              ephem
% Description: calculate the position of a star corrected for light
%              deflection due to the Sun gravitational field.
%              Rigoursly, these is applied after accounting for the light
%              travel time effect and before the abberation of light,
%              precession and nutation are being applied.
% Input  : - Matrix containing three columns [X,Y,Z], where X,Y,Z
%            are the cosine directions of
%            the observer barycentric position in a given epoch.
%          - The object position in the observer reference frame,
%            in the same format as the previous parameter.
%          - The object position in the heliocentric reference frame,
%            in the same format as the previous parameter.
%          - Input/output vector units - options are:
%            'cgs'  - for [cm].
%            'SI'   - for [m].
%            'agd'  - for [AU] - default.
% Output : - The position of the object corrected for light deflection
%            and given in the observer reference frame in the same
%            format as the input parameters.
% Reference: Explanatory supplement to the Astronomical Almanac, p. 149-150.
% Tested : Matlab 7.10
%     By : Eran O. Ofek                   October 2010
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%------------------------------------------------------------------------------

Def.Units = 'agd';
if (nargin==3),
   Units = Def.Units;
elseif (nargin==4),
   % do nothing
else
   error('Illegal number of input arguments');
end


C = get_constant('C',Units);
G = get_constant('G',Units);
M = get_constant('SolM',Units);
Mu = G.*M;    % solar system gravitational constant

AbsU = sqrt(sum(U.^2,2));
AbsQ = sqrt(sum(Q.^2,2));
AbsE = sqrt(sum(E.^2,2));

% normalized quantaties
NormU = bsxfun(@rdivide,U,AbsU);
NormQ = bsxfun(@rdivide,Q,AbsQ);
NormE = bsxfun(@rdivide,E,AbsE);


G1 = 2.*Mu./(C.^2.*AbsE);
G2 = 1 + dot(NormQ,NormE,2);
U1 = AbsU.*(NormU + G1./G2 .* (... 
	    bsxfun(@times,dot(NormU,NormQ,2),NormE) -
	    bsxfun(@times,dot(NormE,NormU,2),NormQ)));
