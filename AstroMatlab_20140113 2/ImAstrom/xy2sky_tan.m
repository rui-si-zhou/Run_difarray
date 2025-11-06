function [Long,Lat]=xy2sky_tan(FileName,X,Y)
%------------------------------------------------------------------------------
% xy2sky_tan function                                                 ImAstrom
% Description: Given a FITS image or a structure containing the FITS
%              WCS keyword (returned by get_fits_wcs.m), where the
%              FITS image is represented using the tangential 
%              projection, convert X and Y position in the image to
%              longitude and latitude.
% Input  : - A string containing a FITS image name, or a structure
%            containing the FITS WCS keyword, returned by get_fits_wcs.m.
%          - Vector of X positions [pixel].
%          - Vector of Y positions [pixel].
% Output : - Column vector of Longitudes [radian].
%          - Column vector of Latitude [radian].
% Tested : Matlab R2011b
%     By : Eran O. Ofek                    Nov 2012
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Reliable: 2
%------------------------------------------------------------------------------

RAD = 180./pi;


if (ischar(FileName)),
  WCS = get_fits_wcs(FileName);
elseif (isstruct(FileName)),
  WCS = FileName;
 else
   error('Unsupported FileName input option');
end

if (~strcmp(WCS.CUNIT1,WCS.CUNIT2)),
  error('CUNIT1 must be identical to CUNIT2');
end

switch lower(WCS.CUNIT1)
    case {'deg','degree'}
       Factor = RAD;
    case 'rad'
       Factor = 1;
    otherwise
       error('Unknown CUNIT option');
end


if (size(X,2)==1),
   X = X.';
end
if (size(Y,2)==1),
   Y = Y.';
end

D = WCS.CD*[X - WCS.CRPIX1; Y - WCS.CRPIX2]; % + [WCS.CRVAL1; WCS.CRVAL2]
D = D./Factor;
DX = D(1,:);
DY = D(2,:);
[Long,Lat] = pr_ignomonic(DX.',DY.',[WCS.CRVAL1, WCS.CRVAL2]./Factor);

