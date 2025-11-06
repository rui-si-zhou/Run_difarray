function XYZ=orbit2xyz(R,Ni,Omega,OmP,Inc);
%------------------------------------------------------------------------------
% orbit2xyz function                                                     ephem
% Description: Calculate Cartezian coordinates from true-Anomaly,
%              radius-vector and orbital elements, in respect to the
    %              the reference frame (e.g., ecliptic).
% Input  : - Vector of radius vector, [length unit].
%          - Vector of True anomaly, [radians].
%          - Argument of Ascending node, [radians].
%          - Longitude of periastron, [radians]. 
%          - Inclination, [radians].
% Output : - [X,Y,Z] matrix [length unit].
% Tested : Matlab 5.3
%     By : Eran O. Ofek                    August 2001
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 1
%------------------------------------------------------------------------------

X = R.*(cos(OmP+Ni).*cos(Omega) - sin(OmP+Ni).*sin(Omega).*cos(Inc));
Y = R.*(cos(OmP+Ni).*sin(Omega) + sin(OmP+Ni).*cos(Omega).*cos(Inc));
Z = R.*sin(OmP+Ni).*sin(Inc);

XYZ = [X,Y,Z];
