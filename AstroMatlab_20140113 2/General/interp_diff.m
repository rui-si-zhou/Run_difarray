function [Yi,SPoly,H,X0]=interp_diff(X,Y,Xi,Deg,Check);
%---------------------------------------------------------------------
% interp_diff function                                        General
% Description: Interpolation of equally spaced data using 
%              high-order differences.
% Input  : - Equally spaced and (asendingly) sorted X.
%          - Y
%          - X values for which to interpolate.
%          - Degree of differences, default is 4.
%          - Check if X is equally spaced {'y' | 'n'}, default is 'n'.
% Output : - Interpolated Y values.
%            Return NaN in case that extrapolation is needed.
%          - Stirling interpolation polynomial (only for 4th deg).
%            Each line contains a4, a3, a2, a1, a0 coeff.
%            then: f_p=(((a4*p+a3)*p+a2)*p+a1)*p+a0 ,
%            where p is the interpolation factor: p=(X-X0)./H 
%            The polynomial is suitable for use in the range -0.5<p<0.5,
%            and it may be adequate in the range -2<p<2. 
%          - The tabulation interval H.
%          - X0 of the interpolation for each point/polynomial.
% See also: find_local_extramum.m, find_local_zeros.m, interp_diff_ang.m
% Reference: Seidelmann 1992, Explanatory Supp. to the Astron. Almanac
% Tested : Matlab 7.0
%     By : Eran O. Ofek                       May 2006
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% Example: X=[-5:1:5].';  Y=(X-0.2).^2;
%          [Yi,SPoly,H,X0]=interp_diff(X,Y,0.2);
% Reliable: 1
%---------------------------------------------------------------------
DefDeg     = 4;
DefCheck   = 'n';
if (nargin==3),
   Deg    = DefDeg;
   Check  = DefCheck;
elseif (nargin==4),
   Check  = DefCheck;
elseif (nargin==5),
   % do nothing
else
   error('Illegal number of input arguments');
end

if (size(X,1)>=size(X,2)),
   Dim = 1;
else
   Dim = 2;
end

% check if X is equally spaced
switch Check
 case 'n'
    % do nothing
 case 'y'
    if (length(find(diff(X,2,Dim)~=0))>0 | (X(2)<X(1))),
       error('X must be equally spaced');
    end
 otherwise
    error('Unknown Check Option');
end

% Interval of tabulation
H = X(2) - X(1);

% Pad start and end by NaNs
MinX = X(1);
MaxX = X(end);
PadN = ceil(0.5.*Deg);
X    = [[MinX-PadN.*H : H : MinX-H].'; X; [MaxX+H : H : MaxX+PadN.*H].'];
Y    = [zeros(PadN,1).*NaN; Y ; zeros(PadN,1).*NaN];

% calculate n-th order differences
for Id=1:1:Deg,
   Diff{Id} = diff(Y,Id,Dim);
end

N   = length(Xi);
Yi  = zeros(N,1);
X0  = zeros(N,1);
for I=1:1:N,
   Ii   = find((Xi(I) - X)>0);
   Ind0 = Ii(end);                % index of X0
   X0(I)= X(Ind0);
   Y0   = Y(Ind0);

   P    = (Xi(I) - X0(I))./H;            % The interpolation factor

%   Yi(I) = Y0; 
   Delta = zeros(Deg,1);
   for Id=1:1:Deg,
      % build the Bessel's deltas
      if ((0.5.*Id)==floor(0.5.*Id)),
         % even degree
	     Delta(Id) = Diff{Id}(Ind0-0.5.*Id) + Diff{Id}(Ind0-0.5.*Id+1); 
      else
         % odd degree
	     Delta(Id) = Diff{Id}(Ind0-0.5.*(Id-1));
      end

%      Bn     = bessel_icoef(Id,P);
%      Yi(I) = Yi(I) + Bn.*Delta;
   end

   Bn    = bessel_icoef([1:1:Deg]',P.*ones(Deg,1));   
   Yi(I) = Y0 + sum(Bn.*Delta);    

   if (Deg==4),
      % Stirling interpolation polynomial is avalaible only for 4th degree
      A0 = Y0;
      A3 = (Diff{3}(Ind0-1) + Diff{3}(Ind0-2))./12;
      A4 = Diff{4}(Ind0-2)./24;
      A1 = 0.5.*(Diff{1}(Ind0) + Diff{1}(Ind0-1)) - A3;
      A2 = 0.5.*Diff{2}(Ind0-1) - A4;
      SPoly(I,:) = [A4 A3 A2 A1 A0]; 
   else
      SPoly = NaN;
   end

end 
