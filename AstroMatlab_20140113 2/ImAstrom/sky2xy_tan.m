function [X,Y]=sky2xy_tan(FileName,Long,Lat)
%------------------------------------------------------------------------------
% sky2xy_tan function                                                 ImAstrom
% Description: Given a FITS image or a structure containing the FITS
%              WCS keyword (returned by get_fits_wcs.m), where the
%              FITS image is represented using the tangential 
%              projection, convert longitude and latitude position
%              to X and Y in the image.
% Input  : - A string containing a FITS image name, or a structure
%            containing the FITS WCS keyword, returned by get_fits_wcs.m.
%          - Vector of Longitudes (e.g., RA)
%            [radian, sexagesimal string or vector] see convertdms.m
%          - Vector of Latitudes (e.g., Dec)
%            [radian, sexagesimal string or vector] see convertdms.m
% Output : - Column vector of X [pixel].
%          - Column vector of Y [pixel].
% Tested : Matlab R2011b
%     By : Eran O. Ofek                    Nov 2012
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Reliable: 2
%------------------------------------------------------------------------------

RAD = 180./pi;

Long = convertdms(Long,'gH','r');
Lat  = convertdms(Lat,'gD','r');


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
    otherwise
       error('Unknown CUNIT option');
end

if (size(Long,1)==1),
   Long = Long.';
end                                                                            
if (size(Lat,1)==1),
   Lat = Lat.';
end


[DX,DY]=pr_gnomonic(Long,Lat,1,[WCS.CRVAL1, WCS.CRVAL2]./Factor);
XY     = bsxfun(@plus,(WCS.CD^-1)*[DX.';DY.'].*Factor,[WCS.CRPIX1; WCS.CRPIX2]);
X      = XY(1,:).';
Y      = XY(2,:).';
