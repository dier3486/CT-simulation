function [dataflow, prmflow, status] = reconnode_poolbranch(dataflow, prmflow, status)
% support node, copy data to branch pool(s)
% [dataflow, prmflow, status] = reconnode_poolbranch(dataflow, prmflow, status);

% not prepared?
if ~status.pipeline.(status.nodename).prepared
    [dataflow, prmflow, status] = reconnode_poolbranchprepare(dataflow, prmflow, status);
    status.pipeline.(status.nodename).prepared = true;
end

% parameters set in pipe
nodename = status.nodename;

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

% prio step
if pipeline_onoff  
    % node prio-step
    [dataflow, prmflow, status] = nodepriostep(dataflow, prmflow, status);
    
    if status.currentjob.topass
        % error or pass
        return;
    end
else
    status.jobdone = true;
end

% node kernel function
nodeprm = prmflow.pipe.(nodename);

if pipeline_onoff
    % input pool is dataflow.pipepool.(nodename)
    inputcarry = dataflow.pipepool.(nodename)(1).carrynode;
    inputindex = dataflow.pipepool.(nodename)(1).carryindex;
    if isempty(inputcarry)
        inputcarry = nodename;
        inputindex = 1;
    end
    % reading number
    readnumber = status.currentjob.pipeline.readnumber;

    % loop the nodeprm.branchnode
    for ii = 1 : length(nodeprm.branchnode)
        % output pool
        branchnode = nodeprm.branchnode{ii};
        branchindex = nodeprm.branchindex(ii);
        carrynode = dataflow.pipepool.(branchnode)(branchindex).carrynode;
        carryindex = dataflow.pipepool.(branchnode)(branchindex).carryindex;
        if isempty(carrynode)
            carrynode = branchnode;
            carryindex = branchindex;
        end
        % copy data
        [dataflow.pipepool.(carrynode)(carryindex).data, writenum] = ...
            pooldatacopy(dataflow.pipepool.(nodename)(1), dataflow.pipepool.(inputcarry)(inputindex).data, ...
            dataflow.pipepool.(branchnode)(branchindex), dataflow.pipepool.(carrynode)(carryindex).data, readnumber);
        % check stuck
        if readnumber ~= writenum
            status.jobdone = 0;
            status.errorcode = -301;
            status.errormsg = 'The data copy in branch is stucked!';
            return;
        end
    end
else
    % % while pipeline off, it is hard coded to copy the dataflow.rawdata to dataflow.rawdata_bk%d
    % if isavail(nodeprm.backupindex)
    %     if isfield(dataflow, 'rawdata')
    %         dataflow.(sprintf('rawdata_bk%d', nodeprm.backupindex)) = dataflow.rawdata;
    %     end
    %     if isfield(dataflow, 'rawhead')
    %         dataflow.(sprintf('rawhead_bk%d', nodeprm.backupindex)) = dataflow.rawhead;
    %     end
    % end
    
    % while pipeline off, it it the databackup node
    [dataflow, prmflow, status] = reconnode_databackup(dataflow, prmflow, status);
end

% post step
if pipeline_onoff
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
end

end
