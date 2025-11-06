function [Trace,ExtractedSpec]=spec_trace(Image,StartPos,varargin)
%------------------------------------------------------------------------------
% spec_trace function                                                   ImSpec
% Description: Trace and extract spectrum from a 2-dimensional image.
% Input  : - A string containing FITS file name or a matrix containing
%            2-dimensional spectral image.
%          - [X, Y] points in which to start the spectrum tracing.
%            if empty matrix (i.e., []), then choose interactively.
%          * Arbitrary number of pairs or arguments: ...,keyword,value,...
%            where keyword are one of the followings:
%            'DispAxis'  - Dispesrion axis {'x'|'y'}, default is 'x'.
%            'Disp'      - Display image using {'ds9'}, default
%                          is 'ds9' (in this case ds9 should be open).
%            'Int'       - Interactive mode {'y'|'n'}. If 'n', then try
%                          to use non-interactive mode whenever possible.
%                          Default is 'y'.
%            'ExtSemiW'  - Semi width of extracted spectrum (the width of
%                          the extracted region will be twice this size + 1).
%                          Default is 50.
%            'BinDisp'   - Number of pixels (in half-bin) to bin in the
%                          dispersion direction (for improving S/N),
%                          default is 50.
%            'Deg'       - Deg of polynomials to fit. If empty matrix
%                          (i.e., []), then prompt user for degree
%                          of polynomial, default is 2.

%            'PolyPar'   - A cell array of pairs of input parameters
%                          ...,key,val,... to pass to the polynomial
%                          fitting function (fitgenpoly.m).
%                          e.g., {'Method','Std','MaxIter',1,'Clip',[3 3]}.
%                          Default is {} will use fitgenpoly.m default
%                          parameters.
%            'UseWeight' - Use the inverse of the sqrt of the trace height
%                          as a weight for the trace polynomial fitting.
%                          {'y'|'n'}. Default is 'n'.
%            'PeakMethod'- Method for maximum position estimation
%                          {'max'|'wmean'|'stirling4'},
%                          default is 'stirling4'.
%            'PeakSWidth'- Semi width in which to search for the maximum,
%                          default is 5.
%            'PeakType'  - Optional selection method for 'stirling4' -
%                          if more than one maximum is found in region,
%                          then select the {'nearest'|'heighest'},
%                          default is 'nearest'.
%            'InterpMethod'- Interpolation method for spectrum extraction,
%                          default is 'linear' (see interp1.m)
%            'FitsPars'  - Cell array of extra parameters to pass to
%                          fitsread.m (e.g., {'Image',1}). Default is {}.
% Output : - Trace structure containing the following fields:
%            .Disp    - Position along the dispersion direction.
%            .Spat    - Spatial position of the best traced spectrum,
%                       (corresponding to .Disp).
%            .SpatP   - Spatial position of the best traced spectrum,
%                       after polynomial fitting (corresponding to .Disp).
%            .Par     - Best fit polynomial coefficients.
%            .RMS     - Best fit RMS in the spatial direction.
%          - Matrix of extracted 2D spectrum, each row corresponds to
%            X in BestTrace.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                    Apr 2007
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: [Trace,ExtractedSpec]=spec_trace('lred0131.fits',[],'PeakMethod','stirling4')
% Reliable: 2
%------------------------------------------------------------------------------
Def.StartPos = [];
if (nargin==1),
   StartPos   = Def.StartPos;
end

% set default values:
DefV.DispAxis    = 'x';
DefV.Disp        = 'ds9';
DefV.Interactive = 'y';
DefV.ExtSemiW    = 50;
DefV.BinDisp     = 50;
DefV.Deg         = 2;
DefV.PolyPar     = {};
DefV.UseWeight   = 'n';
%DefV.SigClip     = [Inf Inf];
DefV.PeakMethod  = 'stirling4';
DefV.PeakSWidth  = 5;
DefV.PeakType    = 'nearest';
DefV.InterpMethod= 'linear';
DefV.RemoveEdges = 20;  % number of pixels to remove from spectrum edge during the polynomial fit
DefV.FitsPars    = {};  % fitsread.m additional parameters
DefV.PolyPar     = {'Algo','chol','NormX','y','MaxIter',2,'Method','StdP','Mean','median','Clip',[2 2]};
InPar = set_varargin_keyval(DefV,'y','use',varargin{:});



%--- read image ---
if (ischar(Image)==1),
   ImMat    = fitsread(Image,InPar.FitsPars{:});
   IsTmp    = 0;
else
   ImMat    = Image;
   % write temporay FITS image
   Image    = 'tmp.spec_trace.fits';
   fitswrite(InMat,Image);
   IsTmp    = 1;
end


if (isempty(StartPos)),
   % select StartPos interactively

   switch lower(InPar.Disp)
    case 'ds9'
       ds9_disp(Image,'new');
       disp('Select a trace starting point in ds9 display');
       [X,Y] = ds9_getcoo(1,'image');
       StartPos = [X, Y];     
    
    otherwise
       error('Unknown Disp option');
   end   
end


% rotate image
switch lower(InPar.DispAxis)
 case 'x'
    % do nothing
 case 'y'
    % rotate
    ImMat    = ImMat.';
    StartPos = [StartPos(2), StartPos(1)];
 otherwise
    error('Unknown DispAxis option');
end

% round start position
StartPosDisp = round(StartPos(1));
StartPosSpat = round(StartPos(2));

% Image parameters
SizeIm    = size(ImMat);
SizeDisp  = SizeIm(2);
SizeSpat  = SizeIm(1);
VecSpat   = [1:1:SizeSpat].';
VecDisp   = [1:1:SizeDisp].';

%--------------------------
%--- Trace the spectrum ---
%--------------------------

% initalize trace structure
Trace.Disp   = VecDisp;                       % X position
Trace.Spat   = zeros(size(VecDisp)).*NaN;     % Y position
Trace.SpatP  = zeros(size(VecDisp)).*NaN;     % fitted Y position

% find the spectrum peak
% cut spectrum in the direction perpendicular to the dispersion axis
[MinInd,MaxInd] = check_range(SizeDisp,StartPosDisp-InPar.BinDisp,StartPosDisp+InPar.BinDisp);

% cut along the spatial axis
CutSpat  = median(ImMat(:,MinInd:MaxInd),2);

% find peak near StartPos
[PeakSpatPos,PeakH]=find_peak(VecSpat,CutSpat,StartPosSpat,InPar.PeakMethod,InPar.PeakSWidth,InPar.PeakType,10);
Trace.Spat(StartPosDisp) = PeakSpatPos;

PeakSpatPos = StartPosSpat;

% Trace the rest of the spectrum spectrum
Istart = StartPosDisp;
% go backward
for Ipos=Istart:-1:1,
   %Ipos
   [MinInd,MaxInd] = check_range(SizeDisp,Ipos-InPar.BinDisp,Ipos+InPar.BinDisp);
   CutSpat  = median(ImMat(:,MinInd:MaxInd),2);
   [PeakSpatPos,PeakH]=find_peak(VecSpat,CutSpat,PeakSpatPos,...
                                 InPar.PeakMethod,...
                                 InPar.PeakSWidth,...
                                 InPar.PeakType,10);
   Trace.Spat(Ipos) = PeakSpatPos;
end

PeakSpatPos = StartPosSpat;

% go forward
for Ipos=Istart:1:SizeDisp,
   %Ipos
   [MinInd,MaxInd] = check_range(SizeDisp,Ipos-InPar.BinDisp,Ipos+InPar.BinDisp);
   CutSpat  = median(ImMat(:,MinInd:MaxInd),2);
   [PeakSpatPos,PeakH]=find_peak(VecSpat,CutSpat,PeakSpatPos,...
                                 InPar.PeakMethod,...
                                 InPar.PeakSWidth,...
                                 InPar.PeakType,10);
   Trace.Spat(Ipos)   = PeakSpatPos;
   Trace.Height(Ipos) = PeakH;
end


%-------------------------------------
%--- Fit a polynomial to the trace ---
%-------------------------------------

switch lower(InPar.UseWeight)
 case 'y'
    DelY = 1./sqrt(Trace.Height);
 case 'n'
    DelY = 1; %ones(size(Trace.Height));
 otherwise
    error('Unknown UseWeight option');
end

switch lower(InPar.Interactive)
 case 'y'
    % Interactive rejection of points
    %MaxIter    = 1;
    %PlotOption = 1;
    %[XY2,XY1,XY0,Par,Res,IU,INU,GraphicH] = plot_rm(Trace.Disp,Trace.Spat,'b.','polyfit_sc',5,InPar.Deg,InPar.SigClip,MaxIter,PlotOption);

    VecUse = (InPar.RemoveEdges:1:SizeDisp-InPar.RemoveEdges).';
    plot(Trace.Disp(VecUse),Trace.Spat(VecUse),'o');
    H = xlabel('Dispersion axis [pix]');
    set(H,'FontSize',16);
    H = ylabel('Spatial axis [pix]');
    set(H,'FontSize',16);
    [Res] = plot_int([],[],...
                     @fitgenpoly,...
                     {DelY,InPar.Deg,InPar.PolyPar{:},'Plot','fitonly'},...
                     'FunParInd',2,...
                     'FunBehav','i');

    waitfor(gcf,'KeyPressFcn','');
    Poly = Res.FunOut{1};
 case 'n'
    %[Par,Res]      = polyfit_sc(Trace.Disp,Trace.Spat,InPar.Deg,InPar.SigClip);

    VecUse = (InPar.RemoveEdges:1:SizeDisp-InPar.RemoveEdges).';

    Res = fitgenpoly(Trace.Disp(VecUse),Trace.Spat(VecUse),DelY,...
                     InPar.Deg,...
                     InPar.PolyPar{:})
    Poly = Res.FunOut{1};

 otherwise
    error('Unknown Int option');
end

[Trace.SpatP,~]=polyconf_cov(Poly.Par,Trace.Disp,Poly.Cov);

% smooth polynomial trace
Trace.Poly  = Poly;



%----------------------------
%--- Extract the spectrum ---
%----------------------------
ExtractedSpec=extract_trace(ImMat,[Trace.Disp,Trace.SpatP],InPar.ExtSemiW,InPar.InterpMethod,'x');


%Nt            = length(Trace.Disp);
%ExtSpat       = [-InPar.ExtSemiW:1:InPar.ExtSemiW].';
%Nspat         = length(ExtSpat);   % number of extracted pixel
%                                   % in cross-dispersion direction
%ExtractedSpec = zeros(Nt,Nspat);
%
%for It=1:1:Nt,
%   Xt = Trace.Disp(It);
%   Yt = Trace.SpatP(It);
%
%   ExtractedSpec(It,:) = interp1(VecSpat,ImMat(:,Xt),ExtSpat+Yt,InPar.InterpMethod,NaN).';
%end
%ExtractedSpec = ExtractedSpec.';



% delete temp image
if (IsTmp==1),
   delete(Image);
end





