function datastruct = loaddata(datafile, cfgpath, varargin)
% fast data reading interface
% datastruct = loaddata(datafile, cfgpath)

% Copyright Dier Zhang
% 
% Licensed under the Apache License, Version 2.0 (the "License");
% you may not use this file except in compliance with the License.
% You may obtain a copy of the License at
% 
%     http://www.apache.org/licenses/LICENSE-2.0
% 
% Unless required by applicable law or agreed to in writing, software
% distributed under the License is distributed on an "AS IS" BASIS,
% WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
% See the License for the specific language governing permissions and
% limitations under the License.

if nargin<2
    cfgpath = '';
    binwarnonoff = false;
else
    binwarnonoff = true;
end

datafile= char(datafile);

if ~exist(datafile, 'file')
    error(['Not found file ' datafile]); 
end

[~, ~, fileEXT] = fileparts(datafile);

switch lower(fileEXT)
    case '.mat'
        % mat file
        datastruct = loadmats(datafile);
    case {'.corr', '.raw', '.bin'}
        % bin file (calibration table, rawdata, binarry data)
        datastruct = loadbindata(datafile, cfgmatchrule(datafile, cfgpath), binwarnonoff);
    case {'.xml', '.json'}
        % configure file
        datastruct = readcfgfile(datafile);
    case '.csv'
        % .csv data
        datastruct.data = csvread(datafile);
        % it is not a good idea in using this function to read .csv, 
        % and no options supported
    case '.txt'
        % ascii data
        datastruct.data = load(datafile, '-acsii');
    case {'.dcm', '.dicom'}
        % dicom info
        datastruct = dicominfo(datafile);
        % not dicomread
%     case '.pd'
%         % external CRIS .pd rawdata file
%         % TBC, plz use CRIS2dataflow.m to read .pd files
    case '.ct'
        % external CRIS .ct file 
        datastruct = CRISgetcorr(datafile, varargin{:});
    otherwise
        warning(['Uknown file ext ''' fileEXT ''' to read file.'])
        datastruct = struct();
end

end


function datastruct = loadmats(datafile)

datastruct = load(datafile);

[filepath, filename, ~] = fileparts(datafile);
morefile = fullfile(filepath, [filename '.m01']);
mindex = 1;
while isfile(morefile)
    moredata = load(morefile, '-mat');
    datafields = fieldnames(moredata);
    for ifld = 1 : length(datafields)
        if isfield(datastruct, datafields{ifld})
            datastruct.(datafields{ifld}) = [datastruct.(datafields{ifld}) moredata.(datafields{ifld})];
        else
            datastruct.(datafields{ifld}) = moredata.(datafields{ifld});
        end
    end
    mindex = mindex + 1;
    morefile = fullfile(filepath, [filename sprintf('.m%02d', mindex)]);
end

end