function [CorCoo]=wcs2corners(WCS,Corners);
%---------------------------------------------------------------------
% wcs2corners function                                       ImAstrom
% Description: Given a WCS of an image, calculate the coordinates
%              of the corners of the imager.
%              The program uses only the CD matrix and ignores high
%              order terms.
% Input  : - Structure containing the WCS keywords:
%            .CRPIX1, .CRPIX2, .CRVAL1, .CRVAL2, 
%            .CD1_1, .CD1_2, .CD2_1, .CD2_2
%            Units are pixels, deg, and deg/pix, respectively.
%            Alternatively, if a string containing a FITS
%            image name, the script will attempt to read the WCS
%            keywords from the header.
%            If a cell array that assumes that input is the image header.
%          - [X, Y] in pixels of the corners of the image
%            (e.g., [1 1; 1 1024; 1024 1024; 1024 1]).
% Output : - [RA, Dec] in radians of the corners of the image.
% Tested : Matlab 7.6
%     By : Eran O. Ofek                 September 2008
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%---------------------------------------------------------------------
RAD = 180./pi;
if (isstr(WCS)==1),
   % Read Fits header
   WCS = get_fits_wcs(WCS);
elseif (iscell(WCS)==1),
   [NewCellHead,Lines]=cell_fitshead_getkey(WCS,...
       {'CRPIX1','CRPIX2','CRVAL1','CRVAL2','CD1_1','CD1_2','CD2_1','CD2_2'});
   WCS = cell2struct(NewCellHead(:,2),NewCellHead(:,1),1);
else
   % do nothing - assume already a structure
end

RotMat = [WCS.CD1_1 WCS.CD1_2; WCS.CD2_1, WCS.CD2_2];
Nc = size(Corners,1);
CorCoo = zeros(Nc,2);
for Ic=1:1:Nc,
   Shift = [RotMat*[(Corners(Ic,1)-WCS.CRPIX1); (Corners(Ic,2)-WCS.CRPIX2)]].';

   CorCoo(Ic,1:2) = [WCS.CRVAL1, WCS.CRVAL2] + [Shift(1)./cos(WCS.CRVAL2./RAD), Shift(2)];

end
CorCoo = CorCoo./RAD;



