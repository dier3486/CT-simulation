function [dataflow, prmflow, status] = reconnode_watergobackprepare(dataflow, prmflow, status)
% prepare node, prepare of watergoback
% [dataflow, prmflow, status] = reconnode_watergobackprepare(dataflow, prmflow, status);

% parameters set in pipe
nodename = status.nodename;

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

prmflow.raw.rawheadfields = union(prmflow.raw.rawheadfields, {'IndexRange'});

% pipe line
if pipeline_onoff

    if strcmpi(prmflow.raw.scan, 'axial')
        prmflow.pipe.(nodename).pipeline.nextcirculte = true;
        prmflow.pipe.(nodename).pipeline.nextpoolsize = double(prmflow.recon.Nviewprot);
    end

    % pipeline console paramters
    % default GPU off
    if prmflow.pipe.(nodename).pipeline.GPUonoff == -1
        prmflow.pipe.(nodename).pipeline.GPUonoff = 0;
    end
    % carried
    if prmflow.protocol.tocarrythepools     % default is true
        prmflow.pipe.(nodename).pipeline.iscarried = true;
        % default was false
    end
    % prmflow.pipe.(nodename).pipeline.iscarried = false;
    prmflow.pipe.(nodename).pipeline.inputminlimit = prmflow.raw.Nviewprot;
end

% status
status.jobdone = true;

end