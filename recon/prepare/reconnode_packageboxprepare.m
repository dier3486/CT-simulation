function [dataflow, prmflow, status] = reconnode_packageboxprepare(dataflow, prmflow, status)
% prepare node, package box prepare
% [dataflow, prmflow, status] = reconnode_packageboxprepare(dataflow, prmflow, status);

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

% parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

% no buttom bag (while true the node will box all images as one package
if ~isfield(nodeprm, 'nobuttombag')
    prmflow.pipe.(nodename).nobuttombag = false;
end

if ~isfield(nodeprm, 'coveryorcheck')
    prmflow.pipe.(nodename).coveryorcheck = 3;
end

if ~isfield(nodeprm, 'boxcheck')
    prmflow.pipe.(nodename).boxcheck = 5;
end

if ~isfield(nodeprm, 'imagedelay')
    prmflow.pipe.(nodename).imagedelay = round(50 / prmflow.image.imageincrement);
end

% ask the field 'BoxIndex' in imagehead
prmflow.image.imageheadfields = union(prmflow.image.imageheadfields, {'BoxIndex'});

% pipe line
if pipeline_onoff
    % pipeline console paramters
    % H-H.1.S
    prmflow.pipe.(nodename).pipeline.kernellevel = 1;
    prmflow.pipe.(nodename).pipeline.viewrely = [0 prmflow.pipe.(nodename).imagedelay];

    % default GPU off
    if prmflow.pipe.(nodename).pipeline.GPUonoff == -1
        prmflow.pipe.(nodename).pipeline.GPUonoff = 0;
    end
    % carried
    if prmflow.protocol.tocarrythepools     % default is true
        prmflow.pipe.(nodename).pipeline.iscarried = true;
        % default was false
    end

end

dataflow.buffer.(nodename).BoxIndex = 1;

end