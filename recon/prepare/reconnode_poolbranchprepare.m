function [dataflow, prmflow, status] = reconnode_poolbranchprepare(dataflow, prmflow, status)
% support node, prepare of pool branch
% [dataflow, prmflow, status] = reconnode_poolbranchprepare(dataflow, prmflow, status);

% parameters set in pipe
nodename = status.nodename;
% nodeprm = prmflow.pipe.(nodename);

% pipeline_onoff
pipeline_onoff = status.pipeline.(nodename).pipeline_onoff;

% if ~pipeline_onoff
%     prmflow.pipe.(nodename).branchnode = {};
%     status.errormsg = 'The poolbranch node only works while pipeline on!';
%     return;
% end

% branchnode(s)
if isfield(prmflow.pipe.(nodename), 'branchnode')
    if ~iscell(prmflow.pipe.(nodename).branchnode)
        prmflow.pipe.(nodename).branchnode = {prmflow.pipe.(nodename).branchnode};
    end
else
    prmflow.pipe.(nodename).branchnode = {};
end

% branchindex
if isfield(prmflow.pipe.(nodename), 'branchindex')
    if length(prmflow.pipe.(nodename).branchindex) < length(prmflow.pipe.(nodename).branchnode)
        prmflow.pipe.(nodename).branchindex(length(prmflow.pipe.(nodename).branchindex) + 1 : ...
            length(prmflow.pipe.(nodename).branchnode)) = 1;
    end
else
    prmflow.pipe.(nodename).branchindex = ones(1, length(prmflow.pipe.(nodename).branchnode));
end

% backup
if ~pipeline_onoff 
    % play as reconnode_databackup
    if isfield(prmflow.pipe.(nodename), 'backupindex')
        prmflow.pipe.(nodename).index = prmflow.pipe.(nodename).backupindex;
    else
        prmflow.pipe.(nodename).index = [];
    end
    if ~isfield(prmflow.pipe.(nodename), 'backupfields')
        % default to backup the rawdata and rawhead
        prmflow.pipe.(nodename).dataflow = 'rawdata, rawhead';
    elseif isstruct(prmflow.pipe.(nodename).backupfields)
        prmflow.pipe.(nodename) = structmerge(prmflow.pipe.(nodename), prmflow.pipe.(nodename).backupfields);
    end
    
end

% The poolbranch is level 0 and all setting followed previous node, like the donothing node.
% Therefore nothing need to prepare on prmflow.pipe and dataflow.pipepool
[dataflow, prmflow, status] = reconnode_donothingprepare(dataflow, prmflow, status);

end