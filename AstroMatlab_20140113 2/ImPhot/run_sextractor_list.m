function [CatSex,OutParam,D]=run_sextractor_list(ImList,AlignType,CooList,ConfigFile,varargin);
%---------------------------------------------------------------------------
% run_sextractor_list function                                       ImPhot
% Description: A version of run_sextractor.m that measures the photometry
%              of a predefined list of stars.
% Input  : - File listing containing FITS flat images (in a single
%            filter). This can be a cell array, or a string containing
%            wild cards, or a file name preceded by '@', which contains
%            a list of images (see create_list.m).
%          - Type of alignment between images {'wcs' | 'image'}, default
%            is 'image'.
%          - A fits file name containing a reference image in which
%            to look for the stars, or a two column matrix containing
%            the [X Y] or [RA Dec] coordinates of stars to measure.
%            Type of coordinates should be according to the AlignType
%            parameter. RA/Dec should be given in degrees.
%            If empty, the search for all stars in each image.
%          - Configuration file name for SExtractor, default is matlab.sex
%            (in Path). If empty matrix (i.e., []) use default.
%          * Arbitrary number of pairs of arguments (for SExtractor),
%            where the first argument is the configuration parameter name
%            and the second is its value (...,keyword,value,...).
%            see SExtractor manual for details.
% Output : - Cell array of matrices, each matrix containing the
%            SExtractor output for one image.
%            For the defaulr parameters file, the columns are:
%          - Cell array of output parameter names.
%          - Structure of magnitudes...
% See also: run_sextractor.m
% Tested : Matlab 7.0
%     By : Eran O. Ofek                       Jun 2007
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Reliable: 2
%---------------------------------------------------------------------------
DistThresh = 1;
Separation = 4;

Key.AirMass  = 'AIRMASS';
Key.JD       = 'OBSJD';
Key.Exposure = 'EXPTIME'; 

VerifyFiles       = 'n';    % verify if files exist.

DefAlignType      = 'image';
DefCooList        = [];
DefConfigFile     = [];
if (nargin==1),
   AlignType      = DefAlignType;
   CooList        = DefCooList;
   ConfigFile     = DefConfigFile;
elseif (nargin==2),
   CooList        = DefCooList;
   ConfigFile     = DefConfigFile;
elseif (nargin==3),
   ConfigFile     = DefConfigFile;
elseif (nargin==4),
   % do nothing
else
   error('Illegal number of input arguments');
end


[TmpFlatList,CellImList] = create_list(ImList,[],VerifyFiles);


ParamFile  = {'X_IMAGE','Y_IMAGE','ALPHA_J2000','DELTA_J2000','MAG_AUTO','MAGERR_AUTO','X2_IMAGE','Y2_IMAGE','XY_IMAGE'};
Col.X      = 1;
Col.Y      = 2;
Col.RA     = 3;
Col.Dec    = 4;
Col.Mag    = 5;
Col.MagErr = 6;
Col.X2     = 7;
Col.Y2     = 8;
Col.XY     = 9;
switch AlignType
 case 'wcs'
    Col.AX = Col.RA;
    Col.AY = Col.Dec;
    CooType = 'sphere';
 case 'image'
    Col.AX = Col.X;
    Col.AY = Col.Y;
    CooType = 'plane';
 otherwise
    error('Unknown AlignType option');
end


if (isempty(CooList)==1),
   % Search for all stars in all images
   PreDefStars = 'no';
else
   PreDefStars = 'yes';
   if (isstr(CooList)==1),
      [CatCoo] = run_sextractor({CooList},ConfigFile,ParamFile,[],varargin{:});
      CooList  = CatCoo{1}(:,[Col.AX, Col.AY]);
   else
      % CooList already defined
   end
end


switch lower(PreDefStars)
 case 'yes'
    error('Predefined stars option is not yet available');
    % run SExtractor on CooList...
    % [CatSex,OutParam] = run_sextractor(CellImList,ConfigFile,ParamFile,[],varargin{:});

    % stars are matched by definition

 case 'no'
    % Search for all stars in all images
    [CatSex,OutParam] = run_sextractor(CellImList,ConfigFile,ParamFile,[],varargin{:});

    %--- preliminary ---

    % How many stars detected in each image
    Nstars = cellfun('size',CatSex,1);
    [MaxSt,MaxInd] = max(Nstars);
    ListRef = CatSex{MaxInd};
    ListRef = sortrows(ListRef,Col.AY);   % sort by 'declination'

    % match all stars    
    % compare with MaxInd image (image with largest number of stars)
    Nim = length(CatSex);
    D.Mag = zeros(Nim,MaxSt);
    D.Err = zeros(Nim,MaxSt);
    D.X2  = zeros(Nim,MaxSt);
    D.Y2  = zeros(Nim,MaxSt);
    D.XY  = zeros(Nim,MaxSt);
    D.X   = zeros(Nim,MaxSt);
    D.Y   = zeros(Nim,MaxSt);
    for Iim=1:1:Nim,
       % get keywords pars for image
       KeywordVal = get_fits_keyword(CellImList{Iim},{Key.AirMass,Key.JD,Key.Exposure});
       D.AirMass(Iim) = str2num_nan(KeywordVal{1});
       D.JD(Iim) = str2num_nan(KeywordVal{2});
       D.Exp(Iim) = str2num_nan(KeywordVal{3});

       ListIm = CatSex{Iim};
       ListIm = sortrows(ListIm,Col.AY);   % sort by 'declination'
       [MatchInd,MatchInd2] = xyxymatch(ListRef,ListIm,[Col.AX, Col.AY],[Col.AX, Col.AY],DistThresh,Separation,CooType);

       for Ist=1:1:MaxSt,
          if (isnan(MatchInd(Ist,2))==1),
	     D.Mag(Iim,Ist)  = NaN;
             D.Err(Iim,Ist)  = NaN;
             D.X(Iim,Ist)    = NaN; 
             D.Y(Iim,Ist)    = NaN; 
             D.X2(Iim,Ist)   = NaN; 
             D.Y2(Iim,Ist)   = NaN; 
             D.XY(Iim,Ist)   = NaN; 
          else
             D.Mag(Iim,Ist)  = ListIm(MatchInd(Ist,2),Col.Mag);
             D.Err(Iim,Ist)  = ListIm(MatchInd(Ist,2),Col.MagErr);
             D.X(Iim,Ist)    = ListIm(MatchInd(Ist,2),Col.X);
             D.Y(Iim,Ist)    = ListIm(MatchInd(Ist,2),Col.Y);
             D.X2(Iim,Ist)   = ListIm(MatchInd(Ist,2),Col.X2);
             D.Y2(Iim,Ist)   = ListIm(MatchInd(Ist,2),Col.Y2);
             D.XY(Iim,Ist)   = ListIm(MatchInd(Ist,2),Col.XY);
          end
       end
    end


 otherwise
    error('Unknown PreDefStars Option');
end



