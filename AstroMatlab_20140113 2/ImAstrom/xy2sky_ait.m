function [Long,Lat]=xy2sky_ait(FileName,X,Y)
%-------------------------------------------------------------------------
% xy2sky_ait function                                            ImAstrom
% Description: Given a FITS image or a structure containing the FITS
%              WCS keyword (returned by get_fits_wcs.m), where the
%              FITS image is represented using the Hammer-Aitoff
%              projection, convert X and Y position in the image to
%              longitude and latitude.
% Input  : - A string containing a FITS image name, or a structure
%            containing the FITS WCS keyword, returned by get_fits_wcs.m.
%          - X position [pixels].
%          - Y position [pixels].
% Output : - Longitude [radians].
%          - Latitude [radians].
% Tested : Matlab 7.13
%     By : Eran O. Ofek                    Sep 2012
%    URL : http://weizmann.ac.il/home/eofek/matlab/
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

X     = (X - WCS.CRPIX1).*WCS.CDELT1;
Y     = (Y - WCS.CRPIX2).*WCS.CDELT2;
[Long,Lat] = pr_ihammer_aitoff(X,Y,Factor);



