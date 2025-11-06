function FS=fresnels(T);
%------------------------------------------------------------------------------
% fresnels function                                                    General
% Description: Return the Fresnel sine function f(T): sin(0.5*pi*T^2)
% Input  : - Parameter.
% Output : - Fresnel sine function.
% Tested : Matlab 5.3
%     By : Eran O. Ofek                     April 2000
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%------------------------------------------------------------------------------
FS = sin(0.5.*pi.*T.^2);
