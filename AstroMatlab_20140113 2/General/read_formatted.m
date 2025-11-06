function Data=read_formatted(File,FormatCell,varargin)
%--------------------------------------------------------------------------
% read_formatted function                                          General
% Description: Read text/data file with constant format. The start and end
%              column for each entry should be specified.
% Input  : - File name (string).
%          - Cell array containing three columns, specifing the file
%            structure:
%            {start column, end column, format string}.
%            Example: {1,5,'%d'; 7,15,'%f'}.
%          * Arbitrary number of pairs of arguments {...,key,val,...},
%            Where the following keyword are allowed:
%            'skip'      - number of lines to skip, default is 0.
%            'comment'   - comment character, default is '%'.
% Output : - Cell array containing data.
% Tested : Matlab 7.3
%     By : Eran O. Ofek                January 2008
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: Data=read_formatted('file.txt',{1,5,'%d'; 7,15,'%f'});
% Reliable: 2
%--------------------------------------------------------------------------
Skip     = 0;
Comment  = '%s';
Narg     = length(varargin);
for Iarg=1:2:Narg,
   switch lower(varargin{Iarg})
    case 'skip'
       Skip      = varargin{Iarg+1};
    case 'comment'
       Comment   = varargin{Iarg+1};
    otherwise
       error('Unknown keyword option');
   end
end


%Nl   = wc(File,'l');
Ncol = size(FormatCell,1);
%Data = cell(Nl,Ncol);
Data = cell(1,Ncol);

FID = fopen(File,'r');

for Iskip=1:1:Skip,
   fgetl(FID);
end
I   = 0;
while (feof(FID)==0),
   I = I + 1;
   Line = fgetl(FID);
   if (isempty(Line)),
      % ignore line
   else
      if (strcmp(Line(1),Comment)==1),
         % ignore line
      else
         for Icol=1:1:Ncol,
            switch FormatCell{Icol,3}
             case {'%s','%c'}
                Data{I,Icol} = sscanf(Line(FormatCell{Icol,1}:FormatCell{Icol,2}),FormatCell{Icol,3});
             otherwise
	        Data{I,Icol} = str2num_nan(Line(FormatCell{Icol,1}:FormatCell{Icol,2}));
            end
         end
      end
   end
end
fclose(FID);

Data = Data(1:I,:);

