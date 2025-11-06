function ExtractedSpec=extract_trace(ImMat,TraceMat,ExtSemiW,InterpMethod,DispAxis)
%------------------------------------------------------------------------------
% extract_trace function                                                InSpec
% Description: Given a matrix describing the trace of a spectrum along
%              the dispersion axis [Disp_pos, Spat_pos], extract by
%              interpolation the 2-dimensional spectrum centered on the
%              spectrum spatial position in each dispersion position.
% Input  : - Matrix containing the 2-dimensional spectrum in which the
%            dispersion axis is along the x-axis.
%            Alternatively, this can be a string containing a FITS image
%            file name.
%          - Trace matrix [Disp_pos, Spat_pos].
%          - Semi width of extracted spectrum (the width of the extracted
%            region will be twice this size + 1). Default is 50.
%          - Interpolation method (see interp1.m), default is 'linear'.
%          - Direction of dispersion axis {'x'|'y'}, default is 'x'.
% Output : - Extracted spectrum in which the dispersion axis is along
%            the x-axis, and the traced spectrum is in position
%            ExtSemiW+1.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                    May 2007
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Reliable: 2
%------------------------------------------------------------------------------
DefExtSemiW     = 50;
DefInterpMethod = 'linear';
DefDispAxis     = 'x';
if (nargin==2),
   ExtSemiW     = DefExtSemiW;
   InterpMethod = DefInterpMethod;
   DispAxis     = DefDispAxis;
elseif (nargin==3),
   InterpMethod = DefInterpMethod;
   DispAxis     = DefDispAxis;
elseif (nargin==4),
   DispAxis     = DefDispAxis;
elseif (nargin==5),
   % do nothing
else
   error('Illegal number of input arguments');
end

if (isstr(ImMat)==1),
   ImMat = fitsread(ImMat);
end

switch DispAxis
 case 'x'
    % do nothing
 case 'y'
    ImMat = ImMat.';
 otherwise
    error('Unknown DispAxis option');
end


SizeIm    = size(ImMat);
SizeDisp  = SizeIm(2);
SizeSpat  = SizeIm(1);
VecSpat   = [1:1:SizeSpat].';
VecDisp   = [1:1:SizeDisp].';


%----------------------------
%--- Extract the spectrum ---
%----------------------------
Nt            = size(TraceMat,1);
ExtSpat       = [-ExtSemiW:1:ExtSemiW].';
Nspat         = length(ExtSpat);   % number of extracted pixel
                                   % in cross-dispersion direction
ExtractedSpec = zeros(Nt,Nspat);

for It=1:1:Nt,
   Xt = TraceMat(It,1);
   Yt = TraceMat(It,2);

   ExtractedSpec(It,:) = interp1(VecSpat,ImMat(:,Xt),ExtSpat+Yt,InterpMethod,NaN).';
end
ExtractedSpec = ExtractedSpec.';

