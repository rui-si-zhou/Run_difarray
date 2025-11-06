function Cats=read2cat(List,varargin)
%------------------------------------------------------------------------------
% read2cat function                                                     ImPhot
% Description: Given a list of FITS images (on which to run SExtractor) or a
%              list of SExtractor FITS binary tables that contains the stars
%              detected in each image and some header information,
%              the program will read the catalog data into a structure array.
% Input  : - Cell array of images, or a cell array of SExtractor FITS binary
%            tables that contains the stars detected in each image, or
%            a structure array which contain a field named 'ImageFileName'
%            that contain the name of images. In this case the ouput
%            structure will contain also the fields in the input structure.
%            If catalogs are given, then the image headers should contain
%            some basic information (e.g., Filters).
%            Alternatively, instead of a cell array, a string containing
%            wild cards is supported (see create_list.m for options).
%          * Arbitrary number of pairs of ...,key,val,... arguments.
%            The possible keywords are avialable:
%            'Type'  - Specify the type of the files listed
%                      in the first input argument (i.e., List).
%                      'cat'  - SExtractor FITS binary tables (default).
%                               In this case the FITS file should have an
%                               image extension containing the original
%                               image header.
%                      'im'   - FITS images (i.e., will run SExtractor to
%                               generate catalog).
%                      'auto' - Will use the first file to try an
%                               automatically identify if the list
%                               contains catalogs, images or
%                               structure array.
%            'FilesPath' - Path of files from which to upload.
%                     e.g., '/home/eran/tmp/'
%                     Default is ''.
%            'Keys' - SExtractor columns to extract.
%                     If the first input argument is a list of SExtractor
%                     FITS binary tables, then the program will extract
%                     from the tables only the specified columns.
%                     Default is:
%                     {'ALPHAWIN_J2000','DELTAWIN_J2000',...
%  		               'XWIN_IMAGE','YWIN_IMAGE',...
%                      'ERRX2WIN_IMAGE','ERRY2WIN_IMAGE',...
%                      'MAG_AUTO','MAGERR_AUTO',...
%                      'FLUX_AUTO','FLUXERR_AUTO',...
%                      'MU_MAX',...
%                      'FLAGS','IMAFLAGS_ISO'}
%                      Note that if Type='im' vectorized parameters
%                      should be requested e.g., 'MAG_APER(1)',
%                      while when Type='cat' use e.g., 'MAG_APER_1_'.
%                      Note that by default 'IMAFLAGS_ISO' will be removed
%                      if Type='im' and a flag image is not specified.
%            'AddKeys' - A cell array of additional columns to calculate
%                      outside of SExtractor and add to table table.
%                      The following keys additional keys are available.
%                      'AirMass' - Calculate the star airmass.
%                      'ParAng'  - Calculate the star parallactic angle.
%                      'Az'      - Star azimuth (radians).
%                      'Alt'     - Star altitude (radians).
%                      'ALPHAWIN_J2000_RAD' - J2000 R.A. (radians).
%                      'DELTAWIN_J2000_RAD' - J2000 Dec. (radians).
%                      'X_Err'   - Positional error in X (pixels).
%                      'Y_Err'   - Positional error in Y (pixels).
%                      'Luptitude'- Luptitude.
%                      'MU_Type' - source classify based on MU_MAX-MAG_AUTO.
%                      Default is empty matrix (i.e., {}; nothing to add).
%            'SExPar'- Cell array of additional parameters to pass to
%                     SExtractor
%                     (e.g.,{'DETECT_THRESH','1.5','BACK_SIZE','128'}).
%                      Default is empty matrix (i.e., {}; nothing to add).
%            'FLAG_IMAGE' - A mask/flag FITS image to pass to SExtractor.
%                     This can be wither a string containing an image
%                     or a cell array of images, corresponding to each
%                     input image.
%                     Default is empty matrix (i.e., {}; no flag image).
%            'DoubleIm' - A string containing reference image, or a cell
%                     array of images (per each image in the input list).
%                     If specified then will run SExtractor in a double
%                     image mode in which the objects are detected in the
%                     reference image and measured in the listed images.
%                     Default is empty cell array (i.e., {}).  
%            'HeaderCon' - A string specifying the location of the header
%                     keywords section within the structure returned from
%                     fitsinfo. Default is empty. If empty use the following:
%                     set Header to 'Image' if Type='cat'
%                     set Header to 'PrimaryData if Type='im'.
%                     Use fitsinfo on one of your data files to learn
%                     which value you need to use.
%            'AlphaColName' - String containing the name of the J2000.0 R.A.
%                     column which to convert from deg to radians and/or
%                     to use in the airmass/parang/Az/Alt calculations.
%                     This is required if AddKeys
%                     contains 'ALPHAWIN_J2000_RAD'.
%                     Default is 'ALPHAWIN_J2000'.
%            'DeltaColName' - String containing the name of the J2000.0 Dec
%                     column which to convert from deg to radians and/or
%                     to use in the airmass/parang/Az/Alt calculations.
%                     This is required if AddKeys
%                     contains 'DELTAWIN_J2000_RAD'.
%                     Default is 'DELTAWIN_J2000'.
%            'FluxColName' - String containing the name of the flux
%                     column which to convert from flux to luptitude.
%                     This is required if AddKeys
%                     contains 'Luptitude'.
%                     Default is 'FLUX_AUTO'.
%            'ZP'   - Zero point (mag) used for luptitude calculation.
%                     Default is 0.
%            'MagColName' - String containing the name of the magnitude
%                     column which to use in the MU_Type calculation.
%                     This is required if AddKeys
%                     contains 'MU_Type'.
%                     Default is 'MAG_AUTO'.
%            'JDInfo' - This is either a vector of JDs (one per image/cat)
%                     or a string specifying the name of the JD header
%                     keyword from which to get the image JD.
%                     Default is 'OBSJD'.
%            'DateInfo' - This is either a cell array of UTC dates strings
%                     (one per image/cat; e.g. '2013-09-11T11:12:13').
%                     or a string specifying the name of the date header
%                     keyword from which to get the image date.
%                     Default is 'DATE-OBS'.
%            'LongInfo' - This is either a vector or scalar of observatory
%                     longitude in degrees or a string specifying the name
%                     of the observatory longitude header keyword from
%                     which to get the longitude in deg.
%                     Default is 'OBSLON'.
%            'LatInfo' - This is either a vector or scalar of observatory
%                     latitude in degrees or a string specifying the name
%                     of the observatory latitude header keyword from
%                     which to get the latitude in deg.
%                     Default is 'OBSLAT'.
%                                                                              
% Output : - A structure array with an element per image/catalog and the
%            following fields:
%            .FileName - file name from which the catalog was uploaded.
%            .Cat - Catalog in matrix format.
%            .ColCell - Cell array of names of columns in Cat.
%            .Col     - Structure in which the fields names are the column
%                       names, and the column index is in the field content.
%            .Header  - Cell array of image header.
% Bugs   : fitsinfo.m in version 2013a doesn't work properly - use version 2011b
% See also: read2sim.m, sim2cube.m, sim2file.m
% Tested : Matlab 2011a                                                        
%     By : Eran O. Ofek / Evgeny Gorbikov  Aug 2013                            
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Reliable: 2
%------------------------------------------------------------------------------
RAD = 180./pi;

FileNameField = 'ImageFileName';

DefHeaderCon_cat   = 'Image';
DefHeaderCon_im    = 'PrimaryData';

DefV.Type          = 'cat';
DefV.Keys          = {'ALPHAWIN_J2000','DELTAWIN_J2000',...
  		      'XWIN_IMAGE','YWIN_IMAGE',...
                      'ERRX2WIN_IMAGE','ERRY2WIN_IMAGE',...
                      'MAG_AUTO','MAGERR_AUTO',...
                      'FLUX_AUTO','FLUXERR_AUTO',...
                      'MU_MAX',...
                      'FLAGS','IMAFLAGS_ISO'};
% 'MAG_APER_1_','MAG_APER(2)'};
DefV.AddKeys       = {};
DefV.FilesPath     = '';
DefV.SExPar        = {};
DefV.FLAG_IMAGE    = {};
DefV.DoubleIm      = {};
DefV.HeaderCon     = [];
DefV.AlphaColName  = 'ALPHAWIN_J2000';
DefV.DeltaColName  = 'DELTAWIN_J2000';
DefV.MagColName    = 'MAG_AUTO';
DefV.FluxColName   = 'FLUX_AUTO';
DefV.ZP            = 0;
DefV.JDInfo        = 'OBSJD';
DefV.DateInfo      = 'DATE-OBS';
DefV.LongInfo      = 'OBSLON';
DefV.LatInfo       = 'OBSLAT';
InPar = set_varargin_keyval(DefV,'y','use',varargin{:});



if (ischar(List)),
   if (~isempty(InPar.FilesPath)),
      List = strcat(InPar.FilesPath,List);
   end
   [~,ListCell] = create_list(List,NaN);
elseif (iscell(List)),
   ListCell = List;
elseif (isstruct(List)),
   ListCell = {List.(FileNameField)};
   Cats     = List;
else
   error('Illegal List input type');
end

Nlist = length(ListCell); 

% auto detect file type
switch lower(InPar.Type)                                                       
 case 'auto'
    ReadAttempt = fitsread(ListCell{1});
    if (isempty(ReadAttempt)),
       InPar.Type = 'cat';
    else
       InPar.Type = 'im';
    end
 otherwise
    % do nothing
end


if (isempty(InPar.FLAG_IMAGE)),
   switch lower(InPar.Type)
    case 'im'
       % remove 'IMAFLAGS_ISO' from Keys
       Inotmaflag = find(~strcmp(InPar.Keys,'IMAFLAGS_ISO'));
       InPar.Keys = InPar.Keys(Inotmaflag);
   end
end
       

Nkeys = length(InPar.Keys);

if (~isempty(InPar.FLAG_IMAGE)),
   % duplicate flag image for each image
   if (ischar(InPar.FLAG_IMAGE)),
      InPar.FLAG_IMAGE = {InPar.FLAG_IMAGE};
   end
   Nflag = length(InPar.FLAG_IMAGE);
   if (Nflag==1 && Nlist>1),
      InPar.FLAG_IMAGE = deal(InPar.FLAG_IMAGE{1});
   end
end

if (~isempty(InPar.DoubleIm)),
   % duplicate ref image for each image
   if (ischar(InPar.DoubleIm)),
      InPar.DoubleIm = {InPar.DoubleIm};
   end
   Ndi = length(InPar.DoubleIm);
   if (Ndi==1 && Nlist>1),
      InPar.DoubleIm = deal(InPar.DoubleIm{1});
   end
end




switch lower(InPar.Type)                                                       
 case 'cat'
    % read FITS binary catalogs
    for Icat=1:1:Nlist,
       [~,~,ColCell,Col,Cat]  = get_fitstable_col(ListCell{Icat});
       % Cat     = cell2mat(fitsread(CatList{Icat},'BinTable'));

       % select only specified columns from table
       KeysInd = zeros(Nkeys,1);
       for Ikeys=1:1:Nkeys,
	       IndOfKey = find(strcmp(ColCell,InPar.Keys{Ikeys})==1);
           if (isempty(IndOfKey)),
	          error('Requested column %s (in Keys) was not found in FITS binary table',InPar.Keys{Ikeys});
           end
	   KeysInd(Ikeys) = find(strcmp(ColCell,InPar.Keys{Ikeys})==1);
       end
       
       % file name
       RE                 = regexp(ListCell{Icat},filesep,'split');
       FileName           = RE{end};
       Cats(Icat).FileName= FileName;

       Cat                = cell2mat(Cat);
       Cats(Icat).Cat     = Cat(:,KeysInd);
       ColCell            = ColCell(KeysInd);
       Cats(Icat).ColCell = ColCell;
       Cats(Icat).Col     = cell2struct(num2cell((1:1:length(ColCell))),ColCell,2);

       AllHeader          = fitsinfo(ListCell{Icat});
       if (isempty(InPar.HeaderCon)),
          InPar.HeaderCon = DefHeaderCon_cat;
       end
       Cats(Icat).Header  = AllHeader.(InPar.HeaderCon).Keywords;
    end
                                                       
 case 'im'                                                                     
    % read FITS images
    for Iim=1:1:Nlist,
       if (isempty(InPar.DoubleIm)),
   	   ImStr = ListCell{Iim};
           
       else
	   ImStr = sprintf('%s,%s',InPar.DoubleIm{Iim},ListCell{Iim})
       end
       if (isempty(InPar.FLAG_IMAGE)),
	         FlagIm = {};
       else
	         FlagIm = {'FLAG_IMAGE',InPar.FLAG_IMAGE{Iim}};
       end
       [Cat,ColCell,Col] = run_sextractor(ImStr,[],InPar.Keys,[],[]); %,...
%                                          InPar.SExPar{:},...
%                                          FlagIm{:});
       % file name
       RE                 = regexp(ListCell{Iim},filesep,'split');
       FileName           = RE{end};
       Cats(Icat).FileName= FileName;

       Cats(Iim).Cat     = Cat{1};
       Cats(Iim).ColCell = ColCell;
       Cats(Iim).Col     = Col;
       AllHeader          = fitsinfo(ListCell{Iim});
       if (isempty(InPar.HeaderCon)),
          InPar.HeaderCon = DefHeaderCon_im;
       end
       Cats(Iim).Header  = AllHeader.(InPar.HeaderCon).Keywords;
    end
 otherwise
    error('Unknown Type option');                                              
end


% Calculate and add additional colums:
Naddkeys = length(InPar.AddKeys);
if (Naddkeys>0),

   if (iscell(InPar.JDInfo)),
      % convert dates strings to JD
      InPar.JDInfo = julday(InPar.JDInfo);
   end
   if (iscell(InPar.DateInfo)),
      % convert dates strings to JD
      InPar.JDInfo = julday(InPar.DateInfo);
   end
   if (isnumeric(InPar.LongInfo)),
      if (length(InPar.LongInfo)==1),
         InPar.LongInfo = InPar.LongInfo.*ones(length(Cats),1);
      end
   end
   if (isnumeric(InPar.LatInfo)),
      if (length(InPar.LatInfo)==1),
         InPar.LatInfo = InPar.LatInfo.*ones(length(Cats),1);
      end
   end


   for Icat=1:1:length(Cats),
       Ncol     = length(Cats(Icat).ColCell);
       for Iaddkeys=1:1:Naddkeys,
           KeyName = InPar.AddKeys{Iaddkeys};

           % calc some common info
           switch lower(KeyName)
               case {'airmass','parang','az','alt'}
                   if (isnumeric(InPar.JDInfo)),
                       JD = InPar.JDInfo(Icat);
                   else
                       % get JD from JD header keyword
                       [NewCellHead,Lines]=cell_fitshead_getkey(Cats(Icat).Header,InPar.JDInfo);
                       if (~isempty(Lines)),
                           JD = NewCellHead{1,2};
                       else
                           % attempt to get JD from date keyword
                           [NewCellHead,Lines]=cell_fitshead_getkey(Cats(Icat).Header,InPar.DateInfo);
                           if (~isempty(Lines)), 
                               JD = julday(NewCellHead{1,2});
                           else
                               fprintf('Failing on image/cat = %d',Icat);
                               error('Can not find JD/Date info in header');
                           end
                       end

                       RA  = Cats(Icat).Cat(:,Cats(Icat).Col.(InPar.AlphaColName))./RAD;
                       Dec = Cats(Icat).Cat(:,Cats(Icat).Col.(InPar.DeltaColName))./RAD;
                   end

                   if (isnumeric(InPar.LongInfo)),
                       Long = InPar.LongInfo(Icat);
                   else
                       % get Long from header keyword
                       [NewCellHead,Lines]=cell_fitshead_getkey(Cats(Icat).Header,InPar.LongInfo);
                       if (~isempty(Lines)),
                           Long = NewCellHead{1,2};
                       else
                          error('Longitude keyword is not found in header');
                       end
                   end

                   if (isnumeric(InPar.LatInfo)),
                       Lat = InPar.LatInfo(Icat);
                   else
                       % get Lat header keyword
                       [NewCellHead,Lines]=cell_fitshead_getkey(Cats(Icat).Header,InPar.LatInfo);
                       if (~isempty(Lines)),
                           Lat = NewCellHead{1,2};
                       else
                          error('Latitude keyword is not found in header');
                       end
                   end

           end

           switch lower(KeyName)
               case 'airmass'
                   ColName = 'AirMass';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   HCoo = horiz_coo([RA, Dec],JD,[Long Lat]./RAD,'h');
                   Cats(Icat).Cat(:,Ncol) = hardie(pi./2-HCoo(:,2));

               case 'parang'
                   ColName = 'ParAng';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   LST = lst(JD,Lat,'a');
                   Cats(Icat).Cat(:,Ncol) = parallactic_angle(RA,Dec,LST,Lat./RAD);

               case 'az'
                   ColName = 'Az';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   HCoo = horiz_coo([RA, Dec],JD,[Long Lat]./RAD,'h');
                   Cats(Icat).Cat(:,Ncol) = HCoo(:,1);

               case 'alt'
                   ColName = 'Alt';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   HCoo = horiz_coo([RA, Dec],JD,[Long Lat]./RAD,'h');
                   Cats(Icat).Cat(:,Ncol) = HCoo(:,2);

               case 'alphawin_j2000_rad'
                   ColName = 'ALPHAWIN_J2000_RAD';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.(InPar.AlphaColName);
                   Cats(Icat).Cat(:,Ncol) = Cats(Icat).Cat(:,ColInd)./RAD;

               case 'deltawin_j2000_rad'
                   ColName = 'DELTAWIN_J2000_RAD';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.(InPar.DeltaColName);
                   Cats(Icat).Cat(:,Ncol) = Cats(Icat).Cat(:,ColInd)./RAD;

               case 'x_err'
                   ColName = 'X_Err';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.ERRX2WIN_IMAGE;
                   Cats(Icat).Cat(:,Ncol) = sqrt(Cats(Icat).Cat(:,ColInd));

               case 'y_err'
                   ColName = 'Y_Err';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.ERRY2WIN_IMAGE;
                   Cats(Icat).Cat(:,Ncol) = sqrt(Cats(Icat).Cat(:,ColInd));

               case 'luptitude'
                   ColName = 'Luptitude';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.(InPar.FluxColName);
                   Cats(Icat).Cat(:,Ncol) = luptitude(Cats(Icat).Cat(:,ColInd),InPar.ZP);

               case 'mu_type'
                   ColName = 'MU_Type';
                   Ncol = Ncol + 1;
                   Cats(Icat).ColCell{Ncol} = ColName;
                   Cats(Icat).Col.(ColName) = Ncol;
                   ColInd = Cats(Icat).Col.(InPar.MagColName);
                   Cats(Icat).Cat(:,Ncol) = classify_pointsources(Cats(Icat).Cat(:,ColInd),...
                                                                  Cats(Icat).Cat(:,Cats(1).Col.MU_MAX));
       
               otherwise
                  error('Unknown AddKeys key name');
           end
       end
   end
end


