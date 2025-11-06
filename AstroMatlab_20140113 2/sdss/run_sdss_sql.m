function [Cat,Msg,FirstLine,SCat]=run_sdss_sql(Query,OutputFileName,QueryType,ConcatString);
%------------------------------------------------------------------------------
% run_sdss_sql function                                                   sdss
% Description: Run a SDSS command line SQL quary. Running python sqlcl.py
%              from matlab.
% Input  : - File name containing the SQL query, or alternatively,
%            a string containing the full query,  or alternatively,
%            this can be a 3 elements cell array, in which the 
%            first cell contains : a cell array of attributes in the
%                                  SELECT clause.
%            second cell contains: a cell array of tables/views in the
%                                  FROM clause.
%            third cell contains : a string to appear in the WHERE clause. 
%          - Output file name.
%            If empty (i.e., []), then create a tmp file, which will
%            be deleteded at the end of the process, default is [].
%          - Query type:
%            'file'   - First argument is file name containing query (default).
%            'string' - First argument is the full query string.
%            'cell'   - First argument is a cell array of attributes.
%          - Optional string to concatenate to query (e.g., this could be
%            a variable part of the query), default is empty string (i.e., '').
% Output : - Optional catalog, containing the search result.
%          - Return code: 1 - objects found; 0- No objects have been found
%          - First line in resulted file.
%          - Structure containing a list of all column indices.
%            Available only if QueryType is 'cell'.
% Tested : Matlab 7.0
%     By : Eran O. Ofek                    Jul 2005
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Needed : The python script sqlcl.py should be located in ./sqlcl/ directory
%          relative to the location of this script.
% Notes  : Generic SDSS queries can be found in the ./sqlcl/sql/ directory.
% Example: % Static file query:
%          Query='/scr2/eran/bin/sdssQA/CasJOB/sql/get_1004.sql';
%          [Cat,Msg,FirstLine]=run_sdss_sql(Query,[],'file');
%          % dynamic file query:
%          Query='/scr2/eran/matlab/sdss/bin/sql/get_obj_field.sql';
%          Con='run=3813 and rerun=41 and camcol=6 and field=60';
%          [Cat,Msg,FirstLine]=run_sdss_sql(Query,[],'file',Con);
%          % string query:
%          QueryStr = 'select top 2 ra,dec from star';
%          [Cat,Msg,FirstLine]=run_sdss_sql(QueryStr,[],'string');
%          % Cell query:
%          Q{1} = {'ra','dec','psfMag_g'};
%          Q{2} = {'Star'};
%          Q{3} = '(ra between 0 and 0.1) and (dec between 0 and 0.1)';
%          [Cat,Msg,FirstLine]=run_sdss_sql(Q,[],'cell');
% Reliable: 1
%------------------------------------------------------------------------------

URL     = 'http://cas.sdss.org/astro/en/tools/search/x_sql.asp';
URL = 'http://skyserver.sdss3.org/dr9/en/tools/search/x_sql.asp'; % changed URL to DR9 instead
TmpFile = tempname;

Extra = 'source /home/eran/bin/ciao/ciao-4.5/bin/ciao.csh;'; % for some reason this is required in some systems


Dir     = which_dir(mfilename);
Dir     = sprintf('%s%sbin',Dir,filesep);  % SET the path for the sqlcl.py program

SQLCL = sprintf('python %s%ssqlcl.py -s "%s" -q',Dir,filesep,URL);

%SQLCL = 'python sqlcl.py -q -s "http://cas.sdss.org/dr4/en/tools/search/x_sql.asp"';
%SQLCL = 'python ~eran/castor/matlab/sdss/sqlcl/sqlcl.py -q';
%
% in acse of timeout error try:
% python sqlcl.py -s "http://cas.sdss.org/astro/en/tools/search/x_sql.asp"
% 

if (nargin==1),
   OutputFileName = [];
   QueryType    = 'file';
   ConcatString = '';
elseif (nargin==2),
   QueryType    = 'file';
   ConcatString = '';
elseif (nargin==3),
   ConcatString = '';
elseif (nargin==4),
   % do nothing
else
   error('Illegal number of input arguments');
end


if (iscell(Query)==1),
   % if first argument is acell array set type to 'cell'
   QueryType = 'cell';
end

switch QueryType
 case 'file'
    %--- Read query from file ---
    FID = fopen(Query,'r');
    QueryLine = '';
    while (feof(FID)==0),
       Line       = fgetl(FID);
    
       %--- remove comment line started with # ---
       if (isempty(Line)==0)
          if (strcmp(Line(1),'#')),
             % comment line - ignore
          else
             QueryLine  = sprintf('%s %s',QueryLine,Line);
          end
       else
          %--- ignore empty lines ---
       end
    end
 case 'string'
    %--- Query is already in string format ---
    QueryLine = Query;
 case 'cell'
    % construct query from a cell array:

    % SELECT
    QueryLine = 'SELECT ';
    QueryLine = [QueryLine, fprintf_cell([],'%s, ',Query{1})];
    % remove last coma from string
    QueryLine = QueryLine(1:end-2);

    % FROM
    QueryLine = [QueryLine, ' FROM ', fprintf_cell([],'%s, ',Query{2})];
    % remove last coma from string
    QueryLine = QueryLine(1:end-2);

    % WHERE
    QueryLine = [QueryLine, ' WHERE ', Query{3}];
    % remove last coma from string

 otherwise
    error('Unknown QueryType Option');
end

%--- concatenate string to query ---
QueryLine = sprintf('%s %s',QueryLine,ConcatString);

if (isempty(OutputFileName)==1),
   OutputFileName = TmpFile;
   DeleteFile = 'y';
else
   DeleteFile = 'n';
end

%--- running SQL Query ---
CL = sprintf('%s %s "%s" > %s',Extra,SQLCL,QueryLine,OutputFileName);
Status = 0;



try
   Status = system(CL);
catch
   Status = 1;   % failed
end


Msg = 0;
if (Status==1),
   % Failed in running python script
   Msg = 0;
else
   if (nargout>0),
   
      FID=fopen(OutputFileName,'r');
      FirstLine = fgetl(FID);
      fclose(FID);
      if (strcmp(FirstLine,'No objects have been found')==1),
         Msg = 0;
      end

      try
         Cat = textread(OutputFileName,'','commentstyle','shell','delimiter',',','headerlines',1);
      catch
         [LastMsg,LastID] = lasterr;
         Cat = [];
         Msg = 0;
      end
   
      if (size(Cat,1)>0),
         Msg = 1;
      end
   end
end

switch DeleteFile
 case 'y'
    delete(OutputFileName);
 case 'n'
    % do nothing
 otherwise
    error('Unknown DeleteFile option');
end

if (nargout>3),
   switch lower(QueryType)
    case 'cell'
        % remove "." for all fields:
        B = regexp(Query{1},'\.','split');
        SelectedFields = cell(1,length(B));
        for Isf=1:1:length(B),
            SelectedFields{Isf} = B{Isf}{end};
        end
        SCat=cell2struct(num2cell([1:1:length(SelectedFields)]),SelectedFields,2);
       
    otherwise
       % do nothing
   end
end
