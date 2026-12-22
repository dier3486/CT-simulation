function raw = packrawdata(rawhead, rawdata, rawdataBasis, rawdataSize)
% pack the dataflow (or pool.data) .rawdata and .rawhead to dataflowraw.bin

% default rawdataBasis
if nargin < 3 || ~isavail(rawdataBasis)
    if isfield(rawhead, 'rawdataBasis')
        rawdataBasis = [];
    else
        if isreal(rawdata)
            rawdataBasis = 1;
        else
            rawdataBasis = 2;
        end
    end
end

% default rawdataSize
if nargin < 4 || ~isavail(rawdataSize)
    if isfield(rawhead, 'rawdataSize')
        rawdataSize = [];
    else
        rawdataSize = size(rawdata, 1) * 4;
    end
    % the default class is single
end

Nview = size(rawdata, 2);
raw(Nview) = struct();

for ifield = fieldnames(rawhead)'
    headdata = num2cell(rawhead.(ifield{1}), 1);
    [raw.(ifield{1})] = headdata{:};
end

% basis and size
if ~isempty(rawdataBasis)
    [raw.rawdataBasis] = deal(rawdataBasis);
end
if ~isempty(rawdataSize)
    [raw.rawdataSize] = deal(rawdataSize);
end

rawdata = num2cell(rawdata, 1);
[raw.rawdata] = rawdata{:};

end