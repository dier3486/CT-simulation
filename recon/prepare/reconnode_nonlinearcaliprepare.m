function [dataflow, prmflow, status] = reconnode_nonlinearcaliprepare(dataflow, prmflow, status)
% cali node, prepare of non-linear calibration
% [dataflow, prmflow, status] = reconnode_nonlinearcaliprepare(dataflow, prmflow, status);

% parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

% water number (2 or 4)
if ~isfield(nodeprm, 'waternumber') || isempty(nodeprm.waternumber)
    % the default water number is the status.seriesindex
    prmflow.pipe.(nodename).waternumber = status.seriesindex;
    % Warning: make it sure
end

% polynomial order
if ~isfield(nodeprm, 'polyorder') || isempty(nodeprm.polyorder)
    prmflow.pipe.(nodename).polyorder = 2;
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
    [dataflow.pipepool.(nodename)(2 : Npool).iscarried] = deal(false);
end

% status
status.jobdone = true;
end