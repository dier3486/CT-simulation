function [dataflow, prmflow, status] = reconnode_idealwaterprepare(dataflow, prmflow, status)
% prepare node, prepare of idealwater
% [dataflow, prmflow, status] = reconnode_idealwaterprepare(dataflow, prmflow, status);

% parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

if ~isfield(nodeprm, 'cali') || isempty(nodeprm.cali)
    prmflow.pipe.(nodename).cali = true;
end

if ~isfield(nodeprm, 'calinode')
    prmflow.pipe.(nodename).calinode = '';
end

if ~isfield(nodeprm, 'caliseries') || isempty(nodeprm.caliseries)
    % the default cali-series is the status.seriesindex
    prmflow.pipe.(nodename).caliseries = status.seriesindex;
end

if ~isfield(nodeprm, 'corrversion') || isempty(nodeprm.corrversion)
    prmflow.pipe.(nodename).corrversion = 'v2.0';
end

if pipeline_onoff
    % pipeline console paramters
    % carried
    if prmflow.protocol.tocarrythepools     % default is true
        prmflow.pipe.(nodename).pipeline.iscarried = true;
        % default was false
    end
    % circulte ?
    % prmflow.pipe.(nodename).pipeline.currcirculte = true;
    
    % call default prepare
    [dataflow, prmflow] = defaultpipelineprepare(dataflow, prmflow, status);
    
    % branch 2
    dataflow.pipepool.(nodename)(2) = dataflow.pipepool.(nodename)(1);
    dataflow.pipepool.(nodename)(2).poolsize = prmflow.raw.Nviewprot;
    % dataflow.pipepool.(nodename)(2).circulatemode
end

% status
status.jobdone = true;

end