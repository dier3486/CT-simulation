function [datastruct, cfg] = loadbindata(datafile, cfgfile, warnonoff)
% load bin data file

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

if nargin<3
    warnonoff = true;
end

% read the cfgfile
if isstruct(cfgfile)
    cfg = cfgfile;
elseif isfile(cfgfile)
    cfg = readcfgfile(cfgfile);
elseif exist(cfgfile, 'file')
    if warnonoff
        warning('To load configure file in MATLAB search path! It might be unsafe.');
    end
    cfg = readcfgfile(cfgfile);
else
    error('Can not open the cfgfile!');
end

% cross-reference
[cfgpath, ~, ~] = fileparts(cfgfile);
cfg = crossreferenceconfig(cfg, cfgpath, warnonoff);

% call sparsepack
if isnumeric(datafile) && isa(datafile, 'uint8')
    % not a file??
    [datastruct, cfg] = sparsepack(datafile, cfg);
else
    % open file
    fid = fopen(datafile, 'r');
    [datastruct, cfg] = sparsepack(fid, cfg);
    fclose(fid);
end

end
