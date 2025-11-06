function ds9_disp(ImageName,Frame,varargin)
%------------------------------------------------------------------------------
% ds9_disp function                                                        ds9
% Description: Load images (FITS file, image or matlab matrix) into ds9.
%              The user should open ds9 before execution of this function.
% Input  : - Image name - one of the followings:
%            A string containing a FITS file name to load, or a string
%            containing wild cards (see create_list.m for options).
%            A string that start with "@" in this case the string will
%            be regarded as a file name containing a list of images.
%            A matrix containing an image.
%            A cell array of FITS file names.
%            A cell array of matrices.
%            If empty, then only change the properties of the chosen frame.
%          - Frame - This can be a function {'new'|'first'|'last'|'next'|'prev'}
%            or a number, default is 'new'.
%            If the image name is a cell array then
%            the frame number can be a vector, otherwise it will
%            load the images to the sucessive frames.
%            Default is next frame.
%          * Arbitrary number of pairs of arguments: ...,keyword,value,...
%            Keywords and values can be one of the followings:
%            'Scale'       - Scale function {'linear'|'log'|'pow'|'sqrt'
%                                            'squared'|'histequ'}
%                            default is 'linear'.
%            'ScaleLimits' - Scale limits [Low High], no default.
%            'ScaleMode'   - Scale mode {percentile |'minmax'|'zscale'|'zmax'},
%                            default is 'zscale'.
%            'CMap'        - Color map {'Grey'|'Red'|'Green'|'Blue'|'A'|'B'|
%                                       'BB'|'HE'|'I8'|'AIPS0'|'SLS'|'HSV'|
%                                       'Heat'|'Cool'|'Rainbow'|'Standard'|
%                                       'Staircase'|Color'},
%                            default is 'Grey'.
%             'InvertCM'   - Invert colormap {'yes'|'no'}, default is 'no'.
%             'Rotate'     - Image rotation [deg], default is to 0 deg.
%             'Orient'     - Image orientation (flip) {'none'|'x'|'y'|'xy'},
%                            default is 'none'.
%                            Note that Orient is applayed after rotation.
%             'Zoom'       - Zoom to 'fit' or [XY] or [X Y] zoom values,
%                            default is [2] (i.e., [2 2]).
%             'Pan'        - Center image on coordinates [X,Y],
%                            default is [] (do nothing).
%             'PanCoo'     - Coordinate system for Pan
%                            {'fk4'|'fk5'|'icrs'|'iamge'|'physical'},
%                            default is 'image'.
%             'Match'      - If more than one image is loaded, then
%                            match (by coordinates) all the images to
%                            the image in the first frame.
%                            Options are
%                            {'wcs'|'physical'|'image'|'none'},
%                            default is 'none'.
%             'MatchCB'    - If more than one image is loaded, then
%                            match (by colorbars) all the images to
%                            the image in the first frame.
%                            Options are {'none'|'colorbars'}
%                            default is 'none'.
%             'MatchS'     - If more than one image is loaded, then
%                            match (by scales) all the images to
%                            the image in the first frame.
%                            Options are {'none'|'scales'}
%                            default is 'none'.
%             'Tile'       - Tile display mode {'none'|'column'|'row'} or
%                            the number of [row col], default is 'none'.
% Output : null
% Required: XPA - http://hea-www.harvard.edu/saord/xpa/
% Reference: http://hea-www.harvard.edu/RD/ds9/ref/xpa.html
% Tested : Matlab 7.0
%     By : Eran O. Ofek                    Feb 2007
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: ds9_disp('20050422051427p.fits',4,'InvertCM','yes')
% Reliable: 1
%------------------------------------------------------------------------------
DefFrame = 'new';
if (nargin==1),
   Frame = DefFrame;
end
if (isempty(Frame)==1),
   Frame = DefFrame;
end

OpenFlag = ds9_start;

CurDir = pwd;

%--------------------------
%--- Set default values ---
%--------------------------
Scale        = 'linear';
ScaleLimits  = [];
ScaleMode    = 'zscale';
CMap         = 'Grey';
InvertCM     = 'no';
Rotate       = 0;
Orient       = 'none';
Zoom         = 2;
Pan          = [];
PanCoo       = 'image';
Match        = 'none';
MatchCB      = 'none';
MatchS       = 'none';
Tile         = 'none';

Narg = length(varargin);
for Iarg=1:2:Narg-1,
   switch lower(varargin{Iarg})
    case 'scale'
       Scale       = varargin{Iarg+1};
    case 'scalelimits'
       ScaleLimits = varargin{Iarg+1};
    case 'scalemode'
       ScaleMode   = varargin{Iarg+1};
    case 'cmap'
       CMap        = varargin{Iarg+1};
    case 'invertcm'
       InvertCM    = varargin{Iarg+1};
    case 'rotate'
       Rotate      = varargin{Iarg+1};
    case 'orient'
       Orient      = varargin{Iarg+1};
    case 'zoom'
       Zoom        = varargin{Iarg+1};
    case 'pan'
       Pan         = varargin{Iarg+1};
    case 'pancoo'
       PanCoo      = varargin{Iarg+1};
    case 'match'
       Match       = varargin{Iarg+1};
    case 'matchcb'
       MatchCB     = varargin{Iarg+1};
    case 'matchs'
       MatchS      = varargin{Iarg+1};
    case 'tile'
       Tile        = varargin{Iarg+1};

    otherwise
       error('Unknown keyword option');
   end
end


%-----------------------------
%--- convert to cell array ---
%-----------------------------
if (isempty(ImageName)==1),
   % change properties of frame
   Nim = 1;
   Images = [];
else
   % load new image into frame
   [~,Images] = create_list(ImageName,NaN);

   %if (iscell(ImageName)==0),
   %   Images{1} = ImageName;
   %else
   %   Images    = ImageName;
   %end
   Nim = length(Images);   % number of frames
end

if (ischar(Frame)==0),
   if (length(Frame)==1),
      Frame = (1:1:length(Frame)).'; %Frame.*ones(Nim,1);
   end
end
switch PanCoo
 case {'fk4','fk5','icrs'}
    PanCoo = sprintf('wcs %s',PanCoo);
 otherwise
    % do nothing
end

for Iim=1:1:Nim,
   %--------------------
   %--- create frame ---
   %--------------------
   if (ischar(Frame)==1),
       if (Iim==1),
          %CF=ds9_get_filename;
          %strcmp(CF,'  ')
          %if strcmp(CF,'  ')
          %   ds9_system(sprintf('xpaset -p ds9 frame 1'));
          %else
          ds9_system(sprintf('xpaset -p ds9 frame %s',Frame));
          %end
       else
          ds9_system(sprintf('xpaset -p ds9 frame %s',Frame));
       end
   else
      ds9_system(sprintf('xpaset -p ds9 frame frameno %d',Frame(Iim)));
   end

   %------------------
   %--- Load image ---
   %------------------
   if (isempty(Images)==1),
      % use existing image
   else
      % load image
      if (ischar(Images{Iim})==1),
         % load FITS file name
         ds9_system(sprintf('xpaset -p ds9 file %s%s%s',CurDir,filesep,Images{Iim}));
      else
         % load matrix
      end
   end

   %-----------------------
   %--- set image scale ---
   %-----------------------
   ds9_system(sprintf('xpaset -p ds9 scale %s',Scale));
   if (ischar(ScaleMode)==1),
      ds9_system(sprintf('xpaset -p ds9 scale mode %s',ScaleMode));
   else
      ds9_system(sprintf('xpaset -p ds9 scale mode %f',ScaleMode));
   end
   if (isempty(ScaleLimits)==1),
      % do nothing
   else
      ds9_system(sprintf('xpaset -p ds9 scale limits %f %f',ScaleLimits));
   end

   %---------------------
   %--- Set color map ---
   %---------------------
   ds9_system(sprintf('xpaset -p ds9 cmap %s',CMap));
   ds9_system(sprintf('xpaset -p ds9 cmap invert %s',InvertCM));

   %--------------------------------------
   %--- Image orientation and rotation ---
   %--------------------------------------
   ds9_system(sprintf('xpaset -p ds9 rotate to %f',Rotate));
   ds9_system(sprintf('xpaset -p ds9 orient %s',Orient));

   %------------------
   %--- Image zoom ---
   %------------------
   if (ischar(Zoom)==1),
      ds9_system(sprintf('xpaset -p ds9 zoom to %s',Zoom));
   else
      if (length(Zoom)==1),
         Zoom = [Zoom Zoom];
      end
      ds9_system(sprintf('xpaset -p ds9 zoom to %f %f',Zoom));
   end

   %-----------------
   %--- Image pan ---
   %-----------------
   if (isempty(Pan)==1),
      % do nothing
   else
      ds9_system(sprintf('xpaset -p ds9 pan to %f %f %s',Pan(1),Pan(2),PanCoo));
   end
end


%--------------------
%--- Match frames ---
%--------------------
switch lower(Match),
 case 'none'
    % do nothing
 otherwise
    ds9_system(sprintf('xpaset -p ds9 frame first'));
    ds9_system(sprintf('xpaset -p ds9 match frames %s',Match));

    % return focus to last frame
    ds9_system(sprintf('xpaset -p ds9 frame last'));
end

switch lower(MatchCB),
 case 'none'
    % do nothing
 otherwise
    ds9_system(sprintf('xpaset -p ds9 frame first'));
    ds9_system(sprintf('xpaset -p ds9 match %s',MatchCB));

    % return focus to last frame
    ds9_system(sprintf('xpaset -p ds9 frame last'));
end

switch lower(MatchS),
 case 'none'
    % do nothing
 otherwise
    ds9_system(sprintf('xpaset -p ds9 frame first'));
    ds9_system(sprintf('xpaset -p ds9 match %s',MatchS));

    % return focus to last frame
    ds9_system(sprintf('xpaset -p ds9 frame last'));
end


%---------------------
%--- Set Tile mode ---
%---------------------
switch lower(Tile)
 case 'none'
    % do nothing
 otherwise
    if (ischar(Tile)==1),
       ds9_system(sprintf('xpaset -p ds9 tile mode %s',Tile));
    else
       ds9_system(sprintf('xpaset -p ds9 tile grid layout %d %d',Tile));
    end
end

