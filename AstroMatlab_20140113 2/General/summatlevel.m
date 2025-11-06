function Frac=summatlevel(Level,Mat);
%------------------------------------------------------------------------------
% summatlevel function                                                 General
% Description: Given a matrix and a level value, return the sum of all the
%              values in the matrix which are larger than the level.
% Input  : - Level.
%          - Matrix.
% Output : - Sum of values larger than level.
% Tested : Matlab 7.6
%     By : Eran O. Ofek                      June 2009
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%------------------------------------------------------------------------------

I    = find(Mat>=Level);
Frac = sumnd(Mat(I));

