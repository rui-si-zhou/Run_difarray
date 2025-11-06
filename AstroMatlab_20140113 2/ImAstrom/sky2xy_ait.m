function [X,Y]=sky2xy_ait(FileName,Long,Lat)
%-------------------------------------------------------------------------
% sky2xy_ait function                                            ImAstrom
% Description: Given a FITS image or a structure containing the FITS
%              WCS keyword (returned by get_fits_wcs.m), where the
%              FITS image is represented using the Hammer-Aitoff
%              projection, convert longitude and latitude to X and
%              Y position.
% Input  : - A string containing a FITS image name, or a structure
%            containing the FITS WCS keyword, returned by get_fits_wcs.m.
%          - Longitude [radians].
%          - Latitude [radians].
% Output : - X position [pixels].
%          - Y position [pixels].
% Tested : Matlab 7.13
%     By : Eran O. Ofek             Sep 2012
%    URL : http://weizmann.ac.il/home/eofek/
% Example: [X,Y]=sky2xy_ait('File.fits',1,1);
%          % or:
%          WCS = get_fits_wcs('File.fits');
%          [X,Y]=sky2xy_ait(WCS,1,1);
% Reliable: 2
%-------------------------------------------------------------------------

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

if (WCS.CRVAL1~=0 || WCS.CRVAL2~=0),
    error('This version does not support CRVAL ne 1');
end

[X,Y] = pr_hammer_aitoff(Long,Lat,Factor);

%Vec = WCS.CD*[X - WCS.CRPIX1;Y - WCS.CRPIX2]; 
X     = WCS.CRPIX1 + X./WCS.CDELT1;
Y     = WCS.CRPIX2 + Y./WCS.CDELT2;


