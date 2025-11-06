function TrimStr=spacetrim(Str)
%---------------------------------------------------------------------------
% spacetrim function                                                General
% Description: Given a string, recursively replace any occurance of two
%              spaces with a single
%              space, such that the final product is a string with a
%              single spaces between words.
% Input  : - A string.
%          - A special charachter (default is ' ').
% Output : - A trimmed string.
% Tested : Matlab 7.13
%     By : Eran O. Ofek                    August 2012
%    URL : http://wise-obs.tau.ac.il/~eran/matlab.html
% See also: spacedel.m
% Example: spacetrim({'aa    a','ysys  a a'});
%          spacetrim('aa    a');
% Reliable: 2
%---------------------------------------------------------------------------


TrimStr = regexprep(Str,'  ',' ');

if (iscell(TrimStr)),
    If = find(isempty_cell(strfind(TrimStr,'  '))==0);
else
    If = strfind(TrimStr,'  ');
end

if (~isempty(If)),
   TrimStr=spacetrim(TrimStr);
end



