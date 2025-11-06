function [X,Y]=eq2gal(Long,Lat,Dir);
%--------------------------------------------------------
% eq2gal function    converting Long & Lat to
%                    RA & Dec and visa versa.
% Input  : - Longitude column vector (grados).
%          - Latitude coulmn vector (grados).
%          - Direction of transformation
%            'e2g' - equatorial to galactic (default).
%            'g2e' - galactic to equatorial.
% Output : - vector of RA or longitude, grados.
%          - vector of b or latitude, grados.
%    By : Eran O. Ofek             August 1999     
%--------------------------------------------------------

RotM = [-0.0548755604, +0.4941094279, -0.8676661490; -0.8734370902, -0.4448296300, -0.1980763734; -0.4838350155, +0.7469822445, +0.4559837762];

if (nargin==2),
   Dir = 'e2g';
elseif (nargin==3),
   % no defaults
else
   error('Illigal number of argument');
end
% Agregue el 29 Ag 2008 LV
Long=pi/180*Long;
Lat=pi/180*Lat;
% convert to direction cosines
Pos = [cos(Long).*cos(Lat), sin(Long).*cos(Lat), sin(Lat)]';

if (Dir=='g2e'),
   RPos = RotM*Pos;
elseif (Dir=='e2g'),
   RPos = [RotM']*Pos;
else
   error('unknown type of conversion');
end

% convert to long & lat
RPos = RPos';
X = atan2(RPos(:,2),RPos(:,1));
Y = atan(RPos(:,3)./sqrt(RPos(:,1).^2+RPos(:,2).^2));
% Agregue el 29 Ag 2008 LV
X=180/pi*X;
Y=180/pi*Y;