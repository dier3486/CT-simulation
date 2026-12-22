function [rawhead, rawdata, headprm, offset, outcfg] = loadrawdata(...
    filename, IOstandard, prmraw, startview, viewnum, circulatereading, externalIO)
% A subfunction to load rawdata files, mostly called by reconnode_readrawdata.m.
% It is NOT an IO tool for normal usages, but as a quick start it can be called like this,
%   [rawhead, rawdata] = loadrawdata(filename, IOstandard);
% or,
%   [rawhead, rawdata] = loadrawdata(filename);
% NOTE: Please use raw = loaddata(filename) if you want to manually open a rawdata file that is an IO tool.

% IOstandard is a path to locate the file format configgure files
if nargin < 2
    IOstandard = '';
end
% prmraw is the prmflow.raw which are the parameter in prmflow
if nargin < 3
    prmraw = [];
end
% the start view index
if nargin < 4
    startview = 1;
end
% view number to read
if nargin < 5
    viewnum = inf;
end
% circulatereading is a flag of circulating reading, if it is true the reading pointer will go back the file start while it
% reached the end of a file
if nargin < 6
    circulatereading = false;
end
% externalIO is a string to set external IO interfaces
if nargin < 7
    externalIO = '';
end

offset = [];
outcfg = [];
headprm = [];

if strcmpi(filename, 'fake')
    fileEXT = 'fake';
else
    [~, ~, fileEXT] = fileparts(filename);
end

if isempty(externalIO)
    switch lower(fileEXT)
        case {'.raw', '.bin'}
            % It is like "raw = loaddata(filename, IOstandard);" but not enough, 
            [rawhead, rawdata, headprm, outcfg] = readbinraw(prmraw, filename, IOstandard, startview, viewnum, ...
                circulatereading);
        case {'.mat', 'm00'}
            % load mat
            [rawhead, rawdata, headprm, offset] = readmatraw(prmraw, filename, startview, viewnum);
        case '.pd'
            % external IO of .pd （I will move it to externalIO cases)
            [rawdata, rawhead, offset, headprm] = CRIS2dataflow(filename, startview, viewnum);
            % We may need a function to translate the CRIS protocol to headprm
        case 'fake'
            % fake rawdata
            rawdata = ones(1, viewnum, 'single');
            rawhead = struct();
            rawhead.OrigReadingNumber = single(startview : startview + viewnum - 1);
        otherwise
            if regexp(fileEXT, '[.]m\d+$')
                % the files like .m01, .m02
                [rawhead, rawdata, headprm] = readmatraw(prmflow.raw, filename, startview, viewnum);
                % In this case the datablock is fixed (by file size)
            else
                error('Unknown rawdata ext: %s', fileEXT);
            end
    end
else
    % to add the external IO of rawdata format here
end

% % fill up default rawhead
% rawhead = defaultrawhead(rawhead, prmflow, startview, viewnum);

end


function [rawhead, rawdata, headprm, outcfg] = ...
    readbinraw(prmraw, filename, IOstandard, startview, viewnum, circulatereading)
% I know the prmraw is prmflow.raw

% It is like, raw = loaddata(filename, IOstandard);
% But not enough, yep, let'd do it
if isfield(prmraw, 'formatcfg')
    rawcfg = prmraw.formatcfg;
else
    rawcfg = [];
end
if isfield(prmraw, 'formatversion')
    versionflag = prmraw.formatversion;
else
    versionflag = '';
end
if isempty(rawcfg)
    [cfgfile, versionflag] = cfgmatchrule(filename, IOstandard);
    rawcfg = crossreferenceconfig(readcfgfile(cfgfile), IOstandard);
elseif isempty(versionflag)
    [~, versionflag] = cfgmatchrule(filename, IOstandard);
end

rawcfg.number = viewnum;
viewskip = startview-1;
if circulatereading && isfield(rawcfg, 'filelength')
    viewskip = mod(viewskip, rawcfg.filelength);
end
fid = fopen(filename, 'r');
[raw, outcfg] = sparsepack(fid, rawcfg, viewskip);
readingnumber = outcfg.number;
% circulate reading
if circulatereading && ~isinf(viewnum)
    while readingnumber < viewnum
        outcfg.number = viewnum - readingnumber;
        fseek(fid, 0, 'bof');
        [raw1, outcfg] = sparsepack(fid, outcfg, 0);
        raw = cat(2, raw, raw1);
        readingnumber = readingnumber + outcfg.number;
    end
end
fclose(fid);
if isinf(viewnum)
    viewnum = readingnumber;
elseif viewnum > readingnumber
    % unexpected file end
    1;
    % should have a warning
end

% version flag
keyversion = regexp(versionflag(2:end), '\.', 'split');
if length(keyversion) > 1
    keyversion = str2double(keyversion{end-1});
elseif ~isempty(keyversion{1})
    keyversion = str2double(keyversion{1});
else
    keyversion = 0;
end

% to dataflow
if keyversion == 2
    % external rawdata sparse for deployments
    [rawhead, rawdata, headprm] = raw2dataflowV2(raw);
else
    % v1.* or v0.* (for general using)
    [rawhead, rawdata, headprm] = raw2dataflow(raw);
end
% save the versionflag
headprm.versionflag = versionflag;

end

function [rawhead, rawdata, headprm, offset] = readmatraw(prmraw, filename, startview, viewnum)
% I know the prmraw is prmflow.raw

offset = [];

versionflag = prmraw.formatversion;
% version flag
keyversion = regexp(versionflag(2:end), '\.', 'split');
if length(keyversion) > 1
    keyversion = str2double(keyversion{end-1});
elseif ~isempty(keyversion{1})
    keyversion = str2double(keyversion{1});
else
    keyversion = 0;
end

% load
raw = load(filename, '-mat');
% to dataflow
if isfield(raw, 'rawhead') && isfield(raw, 'rawdata')
    rawhead = raw.rawhead;
    rawdata = raw.rawdata;
    % but we can not select the views after it has been merged in dataflow
    if isfield(raw, 'headprm')
        headprm = raw.headprm;
    end
    if isfield(raw, 'offset')
        offset = raw.offset;
    end
else
    tmpfield = fieldnames(raw);
    % to dataflow
    if keyversion == 2
        % external rawdata sparse for deployments
        [rawhead, rawdata, headprm] = raw2dataflowV2(raw.(tmpfield{1}), startview, viewnum);
        % I will move that external sparse to external IO
    else
        % v1.* or v0.* (for general using)
        [rawhead, rawdata, headprm] = raw2dataflow(raw.(tmpfield{1}), startview, viewnum);
    end
end

% save the versionflag
headprm.versionflag = versionflag;

end

function [rawhead, rawdata, headprm] = raw2dataflow(raw, startview, viewnum)
% raw to dataflow structure format

% raw shall be in size 1*Nview
raw = raw(:)';

% current shot(s)
if nargin > 2
    Nview = size(raw, 2);
    endview = min(startview + viewnum - 1, Nview);
    raw = raw(startview : endview);
elseif nargin > 1
    raw = raw(startview : end);
end

% rawhead
rawhead.AngleEncoder = [raw.AngleEncoder];
rawhead.ReadingNumber = [raw.ReadingNumber];
rawhead.IntegrationTime = [raw.IntegrationTime];
rawhead.ShotNumber = [raw.ShotNumber];
% rawhead.TimeStamp = [raw.TimeStamp];
rawhead.mA = single([raw.mA]);
rawhead.KV = single([raw.KV]);
rawhead.TableEncoder = [raw.TableEncoder];
if isfield(raw, 'TableGear')
    rawhead.TableGear = [raw.TableGear];
end
if isfield(raw, 'IndexRange')
    rawhead.IndexRange = [raw.IndexRange];
end
% We may have a list to configure in reading those tags to rawhead, which could be depending on protocol.

% rawdata
rawdata = single([raw.RawData]);
% I know all the fields of rawhead and rawdata are in size n*Nview

if ~isempty(raw)
    headprm.PackageVersion = raw(1).PackageVersion;
    headprm.SeriesNumber = raw(1).SeriesNumber;
    headprm.StartSlice = raw(1).StartSlice;
    headprm.EndSlice = raw(1).EndSlice;
    headprm.SliceMergescale = raw(1).SliceMergescale;
    headprm.SliceNumber = raw(1).SliceNumber;
    headprm.RawDataSize = raw(1).RawDataSize;
else
    headprm = [];
end

end
