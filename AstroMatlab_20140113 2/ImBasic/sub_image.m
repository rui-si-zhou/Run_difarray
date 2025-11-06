function [SubImage,VecX,VecY]=sub_image(Image,SectionPar,Scale,SectionType,InterpMethod);
%------------------------------------------------------------------------
% sub_image function                                             ImBasic
% Description: Cut and re-sample subsection of an image (matrix) given
%              the subsection coordinates, or center and size of
%              subsection.
% Input  : - 2D array containing image or cell array of images.
%          - Section parameters, in one of the following
%            formats defined by SectionType.
%          - Output scale [X, Y], default is [1 1].
%            If empty use default.
%          - Section type format - one of the followings:
%            'boundry' - [xmin xmax ymin ymax], default.
%            'center'  - [xcenter ycenter xhalfsize yhalfsize]
% Output : - Sub image
%          - Two column matrix of offset parameters, relating
%            the original coordinate system to the new
%            coordinate systtem.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                      July 2005
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% See also: cut_image.m
% Reliable: 2
%------------------------------------------------------------------------


Def.Scale        = [1 1];
Def.SectionType  = 'boundry';
Def.InterpMethod = 'linear';

if (nargin==2),
   Scale       = Def.Scale;
   SectionType = Def.SectionType
   InterpMethod= Def.InterpMethod;
elseif (nargin==3),
   SectionType = Def.SectionType
   InterpMethod= Def.InterpMethod;
elseif (nargin==4),
   InterpMethod= Def.InterpMethod;
elseif (nargin==5),
   % do nothing
else
   error('Illegal number of input arguments');
end

if (isempty(Scale)==1),
   Scale = Def.Scale;
end

if (iscell(Image)),
   ImageCell = Image;
else
   ImageCell{1} = Image;
end

Nim    = length(ImageCell);
Nsec   = size(SectionPar,1);
if (Nsec==1),
   SectionPar = ones(Nim,1)*SectionPar;
   Nsec       = Nim;
end

ImSize = zeros(Nim,2);
for Iim=1:1:Nim,
   ImSize(Iim,:) = size(ImageCell{Iim});
end

%--- Convert section type to boundry section type ---
switch SectionType
 case 'boundry'
    Section  = SectionPar;

 case 'center'
    Section  = [SectionPar(:,1)-SectionPar(:,3), SectionPar(:,1)+SectionPar(:,3), SectionPar(:,2)-SectionPar(:,4), SectionPar(:,2)+SectionPar(:,4)];
 otherwise
    error('Unknown SectionType Option');
end

% define the section that is contained within image
%ContSection = [max([ones(Nsec,1),              Section(:,1)],[],2),...
%               min([ones(Nsec,1).*ImSize(:,2), Section(:,2)],[],2),...
%               max([ones(Nsec,1),              Section(:,3)],[],2),...
%               min([ones(Nsec,1).*ImSize(:,1), Section(:,4)],[],2)];

VecX = [Section(1):Scale(1):Section(2)]';
VecY = [Section(3):Scale(2):Section(4)]';
[MatX, MatY] = meshgrid(VecX,VecY);


for Iim=1:1:Nim,
   %CurrSubImage = ImageCell{Iim}(ContSection(Iim,3):ContSection(Iim,4),ContSection(Iim,1):ContSection(Iim,2));
   CurrSubImage = interp2(ImageCell{Iim},MatX,MatY,InterpMethod,NaN);

   if (iscell(Image)==0),
      SubImage = CurrSubImage;
   else
      SubImage{Iim} = CurrSubImage;
   end
end


