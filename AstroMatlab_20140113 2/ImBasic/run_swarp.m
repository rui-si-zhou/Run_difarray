function [OutImage,OutWImage]=run_swarp(ImageList,ConfigFile,MP,varargin)
%---------------------------------------------------------------------------
% run_swarp function                                                ImBasic
% Description: Execute Terapix swarp (combine images).
% Input  : - List of images.
%            This can be a: (i) string containing images name
%            (e.g., with wildcards);
%            or (ii) string starting with "@" where the string following
%            the "@" is a file name containing a list of images;
%            or (iii) cell array of images.
%          - String containing an optional configuration file.
%            If empty matrix (i.e., []), then do not specify a
%            configuration file. Default is empty matrix.
%          - Multi-processor version {'y' | 'n'}, default is 'n'.
%          * Arbitrary number of pairs of arguments (strings) containing
%            a swarp parameter name and its value.
% Output : - Name of output coadded image.
%          - Name of output weight image.
% Tested : Matlab 7.6      & Swarp 2.17 or later
%     By : Eran O. Ofek                 September 2008
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Example: run_swarp('fpC*.fit',[],'n','CENTER_TYPE','MANUAL',...
%                                  'PIXELSCALE_TYPE','MANUAL',...
%                                  'PIXEL_SCALE','0.25',...
%                                  'RESAMPLING_TYPE','LANCZOS4',...
%                                  'OVERSAMPLING','3,3',...
%                                  'COMBINE_TYPE','WEIGHTED',...
%                                  'IMAGE_SIZE','2250,2250',...
%                                  'CENTER','00:45:50.2,+00:00:00.0');
% Reliable: 2
%---------------------------------------------------------------------------
TmpFile   = 'tmp.swarp';

OutImage  = 'coadd.fits';
OutWImage = 'coadd.weight.fits';

Def.ConfigFile  = [];
Def.MP          = 'n';
if (nargin==1),
   ConfigFile = Def.ConfigFile;
   MP         = Def.MP;
elseif (nargin==2),
   MP         = Def.MP;
else
   % do nothing
end


%ProgDir = '/usr/local/optical/swarp/bin/';
ProgDir = '/usr/local/bin/';
switch lower(MP)
 case 'n'
    ProgName  = 'swarp';
 case 'y'
    ProgName  = 'swarp-mp';
 otherwise
    error('Unknown MP option');
end
ProgName = sprintf('%s%s',ProgDir,ProgName);

Narg = length(varargin);
if (Narg.*0.5==floor(Narg.*0.5)),
   % ok
else
   error('Illegal number of input arguments');
end

Pars = '';
for Iarg=1:2:Narg-1,
   Pars = sprintf(' %s -%s %s',Pars,varargin{Iarg},varargin{Iarg+1});
end

if (isempty(ConfigFile)==1),
   % do nothing
else
   Pars = sprintf('-c %s %s',ConfigFile,Pars);
end

[ListFileName,ListCell,Exist] = create_list(ImageList,TmpFile);

%ListFileName

ExecStr = sprintf('%s @%s %s',ProgName,ListFileName,Pars);
system(ExecStr);

%delete(TmpFile)
