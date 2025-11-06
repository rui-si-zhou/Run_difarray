function [Match,ListCatTr]=test_match(ListRef,ListCat,A,DistThreshold)
%--------------------------------------------------------------------------
% function test_match                                             ImAstrom
% Description: Given two lists of coordinates, and an affine
%              transformation that relates them, attempt to match the
%              two lists by coordinates.
%              This program is used only for testing a possible match
%              by tri_match_lsq.m
% Input  : - Reference list (ListRef) of coordinates [X,Y].
%          - Second list (ListCat) of coordinates [X,Y].
%          - An affine transformation 3x3 matrix that is used to
%            transform the second list coordinates to the reference list
%            system.
%          - Distance threshold in the unit system of the reference
%            coordinate system. Default is 2.
% Output : - A structure array in which each element corresponds to
%            a source in the second list (ListCat) which have matches
%            in the reference list.
%            The follwoing fields are available:
%            .MinDist - minimum distance between matche sources
%            .Icat    - Index of matched source in ListCat.
%            .Iref    - Index of all sources matched in ListRef.
%            .Nfound  - Number of ListRef sources found.
%            .DX      - Delta X 
%            .DY      - Delta Y
%          - The second list (ListCat) transformed to the coordinate
%            system of the ListRef using the input transformation.
% Tested : Matlab R2011b
%     By : Eran O. Ofek                    Nov 2013
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: Match = test_match(ListRef,ListCat,ParBest(Ibest).T,TestMatchDist);
% Reliable: 2
%--------------------------------------------------------------------------

Def.DistThreshold = 2;
if (nargin==3),
    DistThreshold = Def.DistThreshold;
end

%DefV.DistThreshold = 2;
%InPar = set_varargin_keyval(DefV,'y','use',varargin{:});

%R = [Par(3) -Par(4); Par(4) Par(3)];
%A = [R, [Par(1); Par(2)]; 0 0 1];

N = size(ListCat,1);
ListCatTr = A*[ListCat, ones(N,1)].';
ListCatTr = ListCatTr(1:2,:).';
% match ListCatTr with ListRef
Match = struct('Nfound',{},'Icat',{},'Iref',{},'MinDist',{},'DX',{},'DY',{});
IndM = 0;
for I=1:1:N,
    D = plane_dist(ListCatTr(I,1),ListCatTr(I,2),...
                   ListRef(:,1),ListRef(:,2));
    Inear = find(D<DistThreshold);
    if (~isempty(Inear)),
        IndM = IndM + 1;       
        [Match(IndM).MinDist,MinInd] = min(D(Inear));
        Match(IndM).Icat = I;
        Match(IndM).Iref = Inear(MinInd);
        Match(IndM).Nfound  = length(Inear);
        Match(IndM).DX      = ListCatTr(I,1) - ListRef(Inear(MinInd),1);
        Match(IndM).DY      = ListCatTr(I,2) - ListRef(Inear(MinInd),2);
    end
end
