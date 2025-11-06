function [Res,varargout]=plot_interactive(X,Y,PlotPars,GCApar,XLabel,YLabel,CallFun,FunPar)
%------------------------------------------------------------------------------
% plot_interactive function                                           plotting
% Description: Plot a 2-dimensional graph and interactively remove and
%              restore data points from the plot.
% Input  : - Vector of X data to plot.
%          - Vector of Y data to plot.
%          - Cell array of additional parameters to pass to the
%            plot function (e.g., {'^','MarkerSize',12}.
%            Alternatively this can be a string containing
%            the marker type (e.g., 'bo').
%            Default is 'ko'.
%          - A cell array of keyword, value,... to pass to 
%            the set(gca,...) command.
%            Default is {}.
%          - String of the plot XLabel text.
%            Default is '';
%          - String of the plot XLabel text.
%            Default is '';
%          - Optional function to call when the 'f' option is
%            selected (see menu). The Function has the form:
%            [...] = Fun(X,Y,FunPar{:}); where X and Y are the current
%            X and Y which are not deleted and not marked by red cross.
%            Default is empty matrix (i.e., no function).
%          - Cell array of parameters to pass to the function.
% Output : - Result structure containing the following fields.
%            .X       - Final X left in the list.
%            .Y       - Final Y left in the list.
%            .Ind     - Indices of the final X/Y left in the list.
%            .IndRM   - Indices of the X/Y taken out of the list.
%            .FlagAll - A flag indicating if the point was
%                       deleted (0) or not (1).
%          * Arbitrary number of output parameters returned
%            during the last call to the function.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                    May 2005
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: X = [1:1:20].';  Y=1+2.*X+0.5.*X.^2+randn(size(X)).*5;
%          [R,PolyPar]=plot_interactive(X,Y,'bo',{},'X','Y','polyfit',{2});
% Reliable: 2
%------------------------------------------------------------------------------


CrossedMarkerSize = 10;

Def.PlotPars = 'ko';
Def.GCApar   = {};
Def.XLabel   = '';
Def.YLabel   = '';
Def.CallFun  = [];
Def.FunPar   = {};

if (nargin==2),
   PlotPars = Def.PlotPars;
   GCApar   = Def.GCApar;
   XLabel   = Def.XLabel;
   YLabel   = Def.YLabel;
   CallFun  = Def.CallFun;
   FunPar   = Def.FunPar;
elseif (nargin==3),
   GCApar   = Def.GCApar;
   XLabel   = Def.XLabel;
   YLabel   = Def.YLabel;
   CallFun  = Def.CallFun;
   FunPar   = Def.FunPar;
elseif (nargin==4),
   XLabel   = Def.XLabel;
   YLabel   = Def.YLabel;
   CallFun  = Def.CallFun;
   FunPar   = Def.FunPar;
elseif (nargin==5),
   YLabel   = Def.YLabel;
   CallFun  = Def.CallFun;
   FunPar   = Def.FunPar;
elseif (nargin==6),
   CallFun  = Def.CallFun;
   FunPar   = Def.FunPar;
elseif (nargin==7),
   FunPar   = Def.FunPar;
elseif (nargin==8),
   % do nothing
else
   error('Illegal number of input arguments');
end




GraphicH  = [];

H2  = plot(X,Y,PlotPars{:});
Hxl = xlabel(XLabel);
set(Hxl,'FontSize',16);
Hyl = xlabel(YLabel);
set(Hyl,'FontSize',16);
set(gca,GCApar{:}); 

H1 = [];

disp('Zoom is on')

HoldStatus = get(gcf,'NextPlot');
hold on;
zoom on;
plot_rm_menu;


X  = get(H2,'XData');
Y  = get(H2,'YData');
N  = length(X);

Res.X        = X.';
Res.Y        = Y.';
Res.Ind      = [1:1:N].';
Res.IndRM    = [];
FlagAll      = ones(N,1);   % 1 in; 0 crossed


% Status: 2- in plot;  1- red cross; 0- deleted
Status = 2.*ones(N,1);   


Ans = input('Press a menu key to continue (or m for menu): ','s');
while (strcmpi(Ans,'q')==0),
   X  = Res.X(Res.Ind);
   Y  = Res.Y(Res.Ind);
   switch Ans
    case 'x'
       disp(' select a point using the mouse - and mark with red cross')
       [Xm,Ym] = ginput(1);
       Dist = plane_dist(Xm,Ym,X,Y);
       [Min,MinInd] = min(Dist);
       Dist = plane_dist(Res.X,Res.Y,X(MinInd),Y(MinInd));
       [Min,MinInd] = min(Dist);

       Res.IndRM = unique([Res.IndRM; MinInd]);
       FlagAll(Res.IndRM) = 0;

       set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));

       % red cros
       H1 = [H1;plot(X(FlagAll==0),Y(FlagAll==0),'rx','MarkerSize',CrossedMarkerSize)];
    case 'r'
       disp(' select a rectangular region - and marke points with red cross')
       Rect = getrect;
       Xmin = Rect(1); Xmax = Rect(1)+Rect(3);
       Ymin = Rect(2); Ymax = Rect(2)+Rect(4);
       MinInd   = find(Res.X>Xmin & Res.X<Xmax & Res.Y>Ymin & Res.Y<Ymax & FlagAll==1);

       Res.IndRM = unique([Res.IndRM; MinInd]);
       FlagAll(Res.IndRM) = 0;

       set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));

       % red cros
       H1 = [H1; plot(Res.X(FlagAll==0),Res.Y(FlagAll==0),'rx','MarkerSize',CrossedMarkerSize)];

    case 'a'

       disp(' return the nearest red cross point')
       if (isempty(find(FlagAll==0))),
          disp(' plot does not contain red croses - skip')
       else
          [Xm,Ym] = ginput(1);
          Dist = plane_dist(Xm,Ym,Res.X(FlagAll==0),Res.Y(FlagAll==0));
          [Min,MinInd] = min(Dist);
          F0 = find(FlagAll==0);
	      MinInd = F0(MinInd);

	      Res.IndRM = setdiff(Res.IndRM, MinInd);
	      FlagAll = ones(N,1);
          FlagAll(Res.IndRM) = 0;

          set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));
          % delete the red cross from plot
	      delete(H1);
	      H1 = plot(Res.X(FlagAll==0),Res.Y(FlagAll==0),'rx','MarkerSize',CrossedMarkerSize);
          %set(H1,'XData',Res.X(FlagAll==0),'YData',Res.Y(FlagAll==0));
       end

    case 'b'
       disp(' return all red cross within rectangular area')
       if (isempty(find(FlagAll==0))),
          disp(' plot does not contain red croses - skip')
       else
          Rect = getrect;
          Xmin = Rect(1); Xmax = Rect(1)+Rect(3);
          Ymin = Rect(2); Ymax = Rect(2)+Rect(4);
          MinInd   = find(Res.X>Xmin & Res.X<Xmax & Res.Y>Ymin & Res.Y<Ymax & FlagAll==0);

	      Res.IndRM = setdiff(Res.IndRM, MinInd);
	      FlagAll = ones(N,1);
          FlagAll(Res.IndRM) = 0;

          set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));
          % delete the red cross from plot
	      delete(H1);
	      H1 = plot(Res.X(FlagAll==0),Res.Y(FlagAll==0),'rx','MarkerSize',CrossedMarkerSize);
          %set(H1,'XData',Res.X(FlagAll==0),'YData',Res.Y(FlagAll==0));
       end

    case 'd'
       disp(' return all red cross')
       if (isempty(find(FlagAll==0))),
          disp(' plot does not contain red croses - skip')
       else
          FlagAll      = ones(N,1);   % 1 in; 0 crossed
	      Res.IndRM    = [];

          set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));
          % delete the red cross from plot
	      delete(H1);
          H1 = [];
          %set(H1,'XData',Res.X(FlagAll==0),'YData',Res.Y(FlagAll==0));
       end

    case 'A'
       disp(' Add artifial point')
       [ArtX, ArtY] = ginput(1);
       Res.X = [Res.X; ArtX];
       Res.Y = [Res.Y; ArtY];

       N = N + 1;
       FlagAll(N) = 1;
       Res.Ind    = [1:1:N].';

       set(H2,'XData',Res.X(FlagAll==1),'YData',Res.Y(FlagAll==1));
       % delete the red cross from plot
       %set(H1,'XData',Res.X(FlagAll==0),'YData',Res.Y(FlagAll==0));

    case 'f'

       % deleted GraphicH (from last call of function)
       if (isempty(GraphicH)==1),
          % do nothing
       else
          delete(GraphicH);
       end

       % call function
       if (isempty(CallFun)==1),
          disp('No function to call')
       else
          %N = nargout-1;
          %varargout = cell(N,1);
          %ParStr = '[';
          %for I=1:1:N-1,
          %   ParStr = sprintf('%s varargout{%d},',ParStr,I);
          %end
          %ParStr = sprintf('%s varargout{%d}]',ParStr,N);
          %eval(sprintf('%s = feval(CallFun,Res.X(FlagAll==1),Res.Y(FlagAll==1),FunPar{:});',ParStr));
          
          [varargout{:}] = feval(CallFun,Res.X(FlagAll==1),Res.Y(FlagAll==1),FunPar{:});
       end

%       if (isempty(IndH)==1),
%          GraphicH = [];
%       else
%          GraphicH = varargout{IndH};
%       end

    case 'm'
       disp('');
       disp('Display Menu:');
       plot_rm_menu;

    otherwise
       disp('');
       disp('Unknown option - options are:');
       plot_rm_menu;
   end
   Ans = input('Press a menu key to continue (or m for menu): ','s');

end

Res.FlagAll = FlagAll;
Res.Ind     = Res.Ind(FlagAll==1);

set(gcf,'NextPlot',HoldStatus);



function plot_rm_menu;
%---------------------
disp('----------')
disp('Menu:     ')
disp('    q - quit')
disp('    x - put a red cross on the nearest point')
disp('    r - put a red cross on all the points inside a rectangular box')
disp('    a - return the nearest point with a red cross')
disp('    b - return all the points with a red cross within a rectabgular region')
disp('    d - return all the red croses')
disp('    A - Add artificial point')
disp('    f - call the function')
disp('    m - display this menu')
disp('----------')
