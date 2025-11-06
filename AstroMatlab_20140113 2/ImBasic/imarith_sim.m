function [OutList,StructOut]=imarith_sim(varargin)
%--------------------------------------------------------------------------
% imarith_sim function                                             ImBasic
% Description: Perform a binary arithmatic operations between two sets of
%              images and or constants. The input/output can be either
%              FITS images, matrices or structure arrays (see read2sim.m).
%              This function first load all the files into memory and
%              only then perform the operations. Use imarith_fits.m if
%              you want to operate on a single image each time.
%              Use of imarith_sim.m may save time in reading/writing
%              FITS images, but requires a lot of memory.
% Input  : * Arbitrary number of pairs of input parameters: key,val,...
%            Available keywords are:
%            'Output'   - List of output images. This is required if
%                         'Save' is true. See create_list.m for options.
%                         Default is empty matrix. If empty then will
%                         use the first input list 'Input1' as the ouput
%                         list, but will add 'OutDir' and 'OutPrefix'.
%            'Input1'   - First list of input images. See read2sim.m
%                         for options.
%            'Input2'   - First list of input images. See read2sim.m
%                         for options.
%            'Operator' - A string of binary operator.
%                         e.g., '.*', '*', '+', './', etc.
%            'Divide0'  - Set division by zero to specific value, default is 0.
%            'Scalar'   - Scalar operator {'y' | 'n'}, default is 'y'.
%                         If 'n' then the operator will be assume to be
%                         vectorize instead of scalar.
%            'OutPrefix'- Add prefix before output image names,
%                         default is empty string (i.e., '').
%            'OutDir'   - Directory in which to write the output images,
%                         default is empty string (i.e., '').
%            'Header'   - From which input to copy header {1 | 2} or to
%                         use minimal header {0}.
%                         Default is 1, however, if Input1 is scalar than
%                         default will be 2.
%            'AddHead'  - Cell array with 3 columns containing additional
%                         keywords to be add to the header.
%                         See cell_fitshead_addkey.m for header structure
%                         information. Default is empty matrix.
%            'DataType' - Output data type (see fitswrite.m for options), 
%                         default is float32.
%            'CCDSEC'   - Image sction for both images on which to do the
%                         arithmatic operation.
%                         This could be string containing image keyword 
%                         name (e.g., 'CCDSEC'), or a vector of 
%                         [Xmin, Xmax, Ymin, Ymax].
%                         If keyword than it will be obtained from
%                         the first input image.
%                         The output image size will be equal to that specified
%                         in the CCDSEC keyword, so in practice the output 
%                         image will be trimmed only if Trim='y'.
%                         If empty matrix (default; i.e., []) than do not use CCDSEC.
%            'Trim'     - Trim the resultant image {'y' | 'n'} according to CCDSEC).
%                         Default is 'y'. NOT AVAILABLE YET (behaves like default).
%            'Save'     - Save output FITS image {true|false}.
%                         Default is false.
%            'Format'   - Output image format. See sim2file.m for options.
%                         Default is 'FITS'.
%            'Extension'- The index of extension in the input FITS file.
%                         Default is 1.
%            'ImreadOpt'- A cell array of additional options to the
%                         imread.m function - see read2sim.m.
%            'ImwriteOpt'- A cell array of additional options to the
%                         imwrite.m function - see sim2file.m.
%            'Index'     - This is a vector of integers specifying the
%                          index of the images to read. 
%                          Default is empty matrix (i.e., read all).
%            'Flag'      - Add to the output structure array a field
%                          named 'FlagIm' containing a flag image.
%                          Options are {true|false}. Default is false.
%                          The Flag get its value from the FlagMap.
%                          Default is 1 for Inf, 2 for NaN, 0 otherwise.
%            'SaveFlag'  - Save Flag image {true|false}. The same
%                          paramters as the actual image will be used.
%                          Default is false.
%            'FlagName'  - Cell array of Flag images to save.
%                          Default is empty.
%            'FlagOutPrefix' - Like the OutPrefix argument, but for the
%                          flag images. Default is ''.
% Output  : - Cell array containing output image names.
%           - Structure array of output images.
%           - Structure array containing a flag images. The Flag is set to
%             1 if the output image contains a NaN, 2 if it contains Inf,
%             and 0 otherwise.
% Tested : Matlab R2013a
%     By : Eran O. Ofek                    Sep 2013
%    URL : http://weizmann.ac.il/home/eofek/matlab/
% Example: [OutList,OutStruct]=imarith_sim('Output','out.fits','Input1','try1.fits','Operator','+','Input2',2);
%          [List,OutS]=imarith_sim('Input1','try*.fits','Operator','-','Input2','o_try*','OutPrefix','oo_');
%          [~,OutS]=imarith_sim('Input1','@list','Input2','@list','Operator','-');
%          [List,OutS]=imarith_sim('Input1','try*.fits','Operator','-','Input2','o_try*','Save',true,'OutPrefix','oo_','AddHead',{'NEWKEY',3,''});
%          [~,OutS]=imarith_sim('Input1','@list','Input2','@list','Operator','-','CCDSEC',[1 10 1 10]);
%          [~,OutS] = imarith_sim('Input1',{[2 3;4 5], [12 13;14 15]},'Input2',1,'Operator','+')
%          [~,OutS] = imarith_sim('Input1',{[2 3;4 5], [12 13;14 15]},'Input2',num2cell([1;2]),'Operator','+');
%          [~,OutS] = imarith_sim('Input1',[2 3;4 5],'Input2',[1 1;0 NaN],'Operator','./','Flag',true);
%          [~,OutS] = imarith_sim('Input1',[2 3;4 5],'Input2',[1 1;0 NaN],'Operator','./','Flag',true,'SaveFlag',true,'FlagName',{'Flag.fits'});
% Reliable: 2
%-----------------------------------------------------------------------------


ImageField   = 'Im';
HeaderField  = 'Header';
FileField    = 'ImageFileName';
FlagField    = 'FlagIm';
FlagFileField= 'FlagFileName';

FlagMap      = struct('UnFlag',0,'Inf',1,'NaN',2);

DefV.Output      = [];
DefV.Input1      = [];  % must supply
DefV.Input2      = [];  % must supply
DefV.Operator    = [];  % must supply
DefV.Divide0     = 0;
DefV.Scalar      = 'y';
DefV.OutPrefix   = '';
DefV.OutDir      = '';
DefV.Header      = 1;
DefV.AddHead     = [];
DefV.DataType    = 'float32';
DefV.CCDSEC      = [];
DefV.Trim        = 'y';
DefV.Save        = false;
DefV.Format      = 'FITS';
DefV.Extension   = 1;
DefV.ImreadOpt   = {};
DefV.ImwriteOpt  = {};
DefV.Index       = [];
DefV.Flag        = false;
DefV.SaveFlag    = false;
DefV.FlagName    = {};
DefV.FlagOutPrefix = '';

InPar = set_varargin_keyval(DefV,'y','use',varargin{:});


% check validity of input
if (isempty(InPar.Input1)),
    error('Input1 must be supplied');
end
if (isempty(InPar.Input2)),
    error('Input2 must be supplied');
end
if (isempty(InPar.Operator)),
    error('Operator must be supplied');
end


%--- upload all images ---
[Struct1,ListCell1] = read2sim(InPar.Input1,...
                               'CCDSEC',InPar.CCDSEC,...
                               'Format',InPar.Format,...
                               'Extension',InPar.Extension,...
                               'ImreadOpt',InPar.ImreadOpt,...
                               'Index',InPar.Index);
[Struct2,ListCell2] = read2sim(InPar.Input2,...
                               'CCDSEC',InPar.CCDSEC,...
                               'Format',InPar.Format,...
                               'Extension',InPar.Extension,...
                               'ImreadOpt',InPar.ImreadOpt,...
                               'Index',InPar.Index);  
Ninput1 = length(Struct1);
Ninput2 = length(Struct2);


% set Output defaults
if (InPar.Save),
    % need to define Output images
    if (isempty(InPar.Output)),
        OutList = ListCell1;
    else
        [~,OutList] = create_list(InPar.Output,NaN);
    end
else
    OutList = [];
end


%--- Perform operation on all images ---
%StructOut = struct(ImageField,{},HeaderField,{},FileField,{})
Ninput = max(Ninput1,Ninput2);
for Iim=1:1:Ninput,
    I1 = min(Iim,Ninput1);
    I2 = min(Iim,Ninput2);
    
    %--- run operation ---
    eval(sprintf('OutImage = Struct1(I1).(ImageField) %s Struct2(I2).(ImageField);',InPar.Operator));
    
    %--- special cases ---
    % deal with devision by zero
    switch InPar.Operator
       case '/'
           % deal with devision by zero
           FlagInf = OutImage==Inf;
           OutImage(FlagInf) = InPar.Divide0;
       otherwise
           FlagInf = OutImage==Inf;
           % do nothing
    end
   
    
    %--- Prepare Header for output image ---
    switch InPar.Header
       case 0
          % use minimal header
          HeaderInfo = [];
       case 1
          HeaderInfo = Struct1(I1).(HeaderField);
       case 2
          HeaderInfo = Struct2(I2).(HeaderField);
       otherwise
          error('Unknown Header option');
    end
    
    %--- Add to header comments regarding file creation ---
    [HeaderInfo] = cell_fitshead_addkey(HeaderInfo,...
                                        Inf,'COMMENT','','Created by imarith_fits.m written by Eran Ofek',...
                                        Inf,'HISTORY','',InPar.Operator,...
                                        Inf,'HISTORY','',sprintf('InImage1=%s',Struct1(I1).(FileField)),...
                                        Inf,'HISTORY','',sprintf('InImage2=%s',Struct2(I2).(FileField)));
    if (~isempty(InPar.AddHead)),
        %--- Add additional header keywords ---
        HeaderInfo = [HeaderInfo; InPar.AddHead];
    end   
   
    StructOut(Iim).(ImageField)  = OutImage;
    StructOut(Iim).(HeaderField) = HeaderInfo;
    
    % set Flag image
    if (InPar.Flag),
        FlagImage = zeros(size(OutImage)) + FlagMap.UnFlag;
        
        FlagImage(FlagInf)         = FlagMap.Inf;
        FlagImage(isnan(OutImage)) = FlagMap.NaN;
        
        StructOut(Iim).(FlagField) = FlagImage;
                
    end
    
end

% save output
if (InPar.Save),
    StructOut(Iim).(FileField) = OutList{Iim};
    [StructOut,OutList]=sim2file(StructOut,'OutDir',InPar.OutDir,...
                                           'OutPrefix',InPar.OutPrefix,...
                                           'Format',InPar.Format,...
                                           'ImwriteOpt',InPar.ImwriteOpt,...
                                           'ListCell',OutList);
end

if (InPar.SaveFlag),
    StructOut(Iim).(FlagFileField) = InPar.FlagName{Iim};

    [~,OutListFlag]=sim2file(StructOut,'OutDir',InPar.OutDir,...
                                   'OutPrefix',InPar.FlagOutPrefix,...
                                   'Format',InPar.Format,...
                                   'ImwriteOpt',InPar.ImwriteOpt,...
                                   'ListCell',InPar.FlagName,...
                                   'WriteField',FlagField);
end

