function JD=year2jd(Year,Type);
%------------------------------------------------------------------------------
% year2jd function                                                       epehm
% Description: Convert Julian or Besselian years to Julian days.
% Input  : - Vector of (Julian or Besselian) years with decimal years.
%          - Type of years: 
%            'J'  - Julian year (default).
%            'B'  - Besselian year.
% Output : - Vector of JD.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                     April 2007
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% See also: jd2year.m
% Reliable: 1
%------------------------------------------------------------------------------
DefType  = 'J';
if (nargin==1),
   Type   = DefType;
elseif (nargin==2),
   % do nothing
else
   error('Illegal number of input arguments');
end


switch lower(Type)
 case 'j'
    JulYear  = 365.25;
    JD0      = julday([1 1 2000 0]);
    JD       = JD0 + (Year - 2000).*JulYear;
 case 'b'
    BesYear  = 365.242189;
    JD0      = 2451544.53;
    JD       = JD0 + (Year - 2000).*BesYear;
 otherwise
    error('Unknown Type option');
end
