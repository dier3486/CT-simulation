function [dataflow, prmflow, status] = reconnode_crosstalkcaliprepare(dataflow, prmflow, status)
% cali node, prepare of cross-talk calibration
% [dataflow, prmflow, status] = reconnode_crosstalkcaliprepare(dataflow, prmflow, status);

% parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

% water number (2 or 4)
if ~isfield(nodeprm, 'waternumber') || isempty(nodeprm.waternumber)
    % the default water number is the status.seriesindex
    prmflow.pipe.(nodename).waternumber = status.seriesindex;
    % Warning: make it sure
end

if ~isfield(nodeprm, 'mixweight') || isempty(nodeprm.mixweight)
    prmflow.pipe.(nodename).mixweight = 1.0;
end

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

% pipe line
if pipeline_onoff
    % pipeline console paramters

    % no GPU anywhile
    prmflow.pipe.(nodename).pipeline.GPUonoff = 0;

    % carried
    if prmflow.protocol.tocarrythepools     % default is true
        prmflow.pipe.(nodename).pipeline.iscarried = true;
        % default was false
    end

    % call default prepare
    [dataflow, prmflow] = defaultpipelineprepare(dataflow, prmflow, status);

    % branches
    Npool = prmflow.pipe.(nodename).waternumber * 2;
    dataflow.pipepool.(nodename)(2 : Npool) = dataflow.pipepool.(nodename)(1);
    
    % to carry the previous node
    prevnode = status.pipeline.(nodename).prevnode;
    if ~isempty(regexpi(prevnode, '^nonlinearcali', 'once'))
        Npool_prev = length(dataflow.pipepool.(prevnode));
        for ii = 2 : min(Npool, Npool_prev)
            dataflow.pipepool.(prevnode)(ii).iscarried = true;
            dataflow.pipepool.(prevnode)(ii).carrynode = nodename;
            dataflow.pipepool.(prevnode)(ii).carryindex = ii;
        end
    end

end

% status
status.jobdone = true;

end