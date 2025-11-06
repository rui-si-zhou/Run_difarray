function [X,Y]=eq2ec(Long,Lat,Dir);
%--------------------------------------------------------
% eq2gal function    converting Long & Lat to
%                    RA & Dec and visa versa.
% Input  : - Longitude column vector (grados).
%          - Latitude coulmn vector (grados).
%          - Direction of transformation
%            'e2s' - equatorial to ecliptic (default).
%            's2e' - ecliptic to equatorial.
% Output : - vector of RA or longitude, grados.
%          - vector of b or latitude, grados.
%    By : Huigen  2014    
%--------------------------------------------------------

eps=23.4375;
RotM = [1,0,0;0,cosd(eps),-sind(eps);0,sind(eps),cosd(eps)];

if (nargin==2),
   Dir = 'e2s';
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

if (Dir=='s2e'),
   RPos = RotM*Pos;
elseif (Dir=='e2s'),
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