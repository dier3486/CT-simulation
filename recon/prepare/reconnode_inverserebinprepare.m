function [dataflow, prmflow, status] = reconnode_inverserebinprepare(dataflow, prmflow, status)

% parameters set in pipe
nodename = status.nodename;

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

% pipe line
if pipeline_onoff
    % pipeline console paramters
    prmflow.pipe.(nodename).pipeline.kernellevel = 1;
    prmflow.pipe.(nodename).pipeline.viewrescale = double([prmflow.rebin.Nfocal 1]);  % int32
    prmflow.pipe.(nodename).pipeline.inputminlimit = prmflow.recon.Nviewprot;
    prmflow.pipe.(nodename).pipeline.nextobjecttype = 'rawdata';
    prmflow.pipe.(nodename).pipeline.nextdatasize = double(prmflow.rebin.Npixel * prmflow.rebin.Nslice);
    prmflow.pipe.(nodename).pipeline.nextpoolsize = double(prmflow.rebin.Nviewprot);
    % ask circulte
    prmflow.pipe.(nodename).pipeline.nextcirculte = true;
    % only for axial

    % if strcmpi(scan, 'axial')
    %     prmflow.pipe.(nodename).pipeline.nextcirculte = true;
    % end

    % default GPU off
    if prmflow.pipe.(nodename).pipeline.GPUonoff == -1
        prmflow.pipe.(nodename).pipeline.GPUonoff = 0;
    end

end

% status
status.jobdone = true;

end