function [dataflow, prmflow, status] = reconnode_idealwater(dataflow, prmflow, status)
% cali node, get projection of ideal water phantom by a real scan, new verison
% [dataflow, prmflow, status] = reconnode_idealwater(dataflow, prmflow, status);
% use to replace the idealwater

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

% not prepared?
if ~status.pipeline.(status.nodename).prepared
    [dataflow, prmflow, status] = reconnode_newidealwaterprepare(dataflow, prmflow, status);
    status.pipeline.(status.nodename).prepared = true;
end

nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

% pipeline_onoff
pipeline_onoff = status.currentjob.pipeline_onoff;

% prio
if pipeline_onoff
    % node prio-step
    [dataflow, prmflow, status] = nodepriostep(dataflow, prmflow, status);
    if status.currentjob.topass
        % error or pass
        return;
    end
    carrynode = status.currentjob.carrynode;
    readnumber = status.currentjob.pipeline.readnumber;
    % branche input
    status.currentjob.pipeline.branchinput.poolindex = 2;
    status.currentjob.pipeline.branchinput.readnumber = readnumber;
    % branche ouputs
    if ~isempty(nodeprm.calinode)
        for ii = 1 : length(dataflow.pipepool.(nodeprm.calinode)) - 1
            status.currentjob.pipeline.branchoutput(ii).nextnode = nodeprm.calinode;
            status.currentjob.pipeline.branchoutput(ii).poolindex = ii + 1;
            status.currentjob.pipeline.branchoutput(ii).writenumber = readnumber;
            status.currentjob.pipeline.branchoutput(ii).newAvail = readnumber;
        end
    end
end

% get the previous idealwater corr
if isfield(prmflow.corrtable, nodename) && ~isempty(prmflow.corrtable.(nodename))
    watercorr = prmflow.corrtable.(nodename);
    Nw0 = watercorr.waternumber;
else
    watercorr = [];
    Nw0 = 0;
end

% node kernel function
if pipeline_onoff
    % the branch 2
    branchcarry = dataflow.pipepool.(nodename)(2).carrynode;
    branchindex = dataflow.pipepool.(nodename)(2).carryindex;
    if isempty(branchcarry)
        branchcarry = nodename;
        branchindex = 2;
    end
    % which is the series of this calling
    caliseries = nodeprm.caliseries;
    
    % to output calibration table (if to)
    if nodeprm.cali
        
        % initial the watercorr (if not)
        if isempty(watercorr)
            dataflow.calibration.idealwatercorr = caliprmforcorr(prmflow, nodeprm.corrversion);
            dataflow.calibration.idealwatercorr.waternumber = 0;
        else
            dataflow.calibration.idealwatercorr = watercorr;
        end
        % p2
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2 - 1).viewnumber = prmflow.raw.Nviewprot;     
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2 - 1).dataflowraw = packrawdata(...
            dataflow.pipepool.(branchcarry)(branchindex).data.rawhead, ...
            gather(dataflow.pipepool.(branchcarry)(branchindex).data.rawdata));
        % p1
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2).viewnumber = prmflow.raw.Nviewprot;
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2).dataflowraw = packrawdata(...
            dataflow.pipepool.(carrynode)(1).data.rawhead, ...
            gather(dataflow.pipepool.(carrynode)(1).data.rawdata));
        % waternumber
        dataflow.calibration.idealwatercorr.waternumber = max(caliseries * 2, Nw0);
    end

    % copy data to calinode (if to)
    if ~isempty(nodeprm.calinode)
        % check if the output pool 2 is carried (mostly true)
        nextcarry = dataflow.pipepool.(nodeprm.calinode)(2).carrynode;
        nextindex = dataflow.pipepool.(nodeprm.calinode)(2).carryindex;
        if isempty(nextcarry)
            nextcarry = nodeprm.calinode;
            nextindex = 2;
        end
        if ~strcmp(nextcarry, branchcarry) || nextindex~=branchindex   % mostly false
            % copy the branch2
            [dataflow.pipepool.(nextcarry)(nextindex).data, writenum] = ...
                pooldatacopy(dataflow.pipepool.(nodename)(2), dataflow.pipepool.(branchcarry)(branchindex).data, ...
                dataflow.pipepool.(nodeprm.calinode)(2), dataflow.pipepool.(nextcarry)(nextindex).data, readnumber);
            if readnumber ~= writenum
                status.jobdone = 0;
                status.errorcode = -301;
                status.errormsg = 'The data copy to branch2 was stucked!';
                status.currentjob.topass = true;
            end
        end

        % copy other branches
        if ~isempty(watercorr)
            for ii = 3 : min(caliseries*2, length(dataflow.pipepool.(nodeprm.calinode)))
                % the output pool ii
                nextcarry = dataflow.pipepool.(nodeprm.calinode)(ii).carrynode;
                nextindex = dataflow.pipepool.(nodeprm.calinode)(ii).carryindex;
                if isempty(nextcarry)
                    nextcarry = nodeprm.calinode;
                    nextindex = ii;
                end
                waterindex = caliseries*2 - ii + 1;
                if waterindex <= 0 || waterindex > watercorr.waternumber
                    continue
                end
                % hard copy
                [dataflow.pipepool.(nextcarry)(nextindex).data.rawhead, ...
                    dataflow.pipepool.(nextcarry)(nextindex).data.rawdata] = ...
                    sparsedataflowpack(watercorr.waterdata(waterindex).dataflowraw, prmflow.raw.rawheadfields);
                % I know those branch pools are not on GPU
            end
        end
    end
else  % pipeline off
    % which is the series of this calling
    caliseries = nodeprm.caliseries;
    % to output calibration table (if to)
    if nodeprm.cali
        % initial the watercorr (if not)
        if isempty(watercorr)
            dataflow.calibration.idealwatercorr = caliprmforcorr(prmflow, nodeprm.corrversion);
            dataflow.calibration.idealwatercorr.waternumber = 0;
        else
            dataflow.calibration.idealwatercorr = watercorr;
        end
        Nw0 =  dataflow.calibration.idealwatercorr.waternumber;
        % p2
        bkname = sprintf('_bk%d', caliseries * 2 - 1);
        % I know it was hard coded to _bk1 while caliseries==1
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2 - 1).viewnumber = prmflow.raw.Nviewprot;
        if isfield(dataflow.backup, ['rawhead' bkname])
            dataflow.calibration.idealwatercorr.waterdata(caliseries * 2 - 1).dataflowraw = packrawdata(...
                dataflow.backup.(['rawhead' bkname]), gather(dataflow.backup.(['rawdata' bkname])));
        else
            % sometimes we did not back up the rawhead
            dataflow.calibration.idealwatercorr.waterdata(caliseries * 2 - 1).dataflowraw = packrawdata(...
                struct(), gather(dataflow.backup.(['rawdata' bkname])));
        end
        % p1
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2).viewnumber = prmflow.raw.Nviewprot;
        dataflow.calibration.idealwatercorr.waterdata(caliseries * 2).dataflowraw = packrawdata(...
            dataflow.rawhead, gather(dataflow.rawdata));

        % fill the missed bk data in idealwatercorr
        for ii = Nw0 + 1 : caliseries * 2 - 2
            % if Nw0 < caliseries * 2 - 2
            dataflow.calibration.idealwatercorr.waterdata(ii).viewnumber = prmflow.raw.Nviewprot;
            bkname = sprintf('_bk%d', ii);
            if isfield(dataflow.backup, ['rawhead' bkname]) && isfield(dataflow.backup, ['rawdata' bkname])
                dataflow.calibration.idealwatercorr.waterdata(ii).dataflowraw = packrawdata(...
                    dataflow.backup.(['rawhead' bkname]), gather(dataflow.backup.(['rawdata' bkname])));
            elseif isfield(dataflow.backup, ['rawdata' bkname])
                % sometimes we did not back up the rawhead
                dataflow.calibration.idealwatercorr.waterdata(ii).dataflowraw = packrawdata(...
                    struct(), gather(dataflow.backup.(['rawdata' bkname])));
            end
        end
        % waternumber
        dataflow.calibration.idealwatercorr.waternumber = max(caliseries * 2, Nw0);
    end

    % copy data to backup (always)
    bkname = sprintf('_bk%d', caliseries * 2);
    dataflow.backup.(['rawhead' bkname]) = dataflow.rawhead;
    dataflow.backup.(['rawdata' bkname]) = dataflow.rawdata;
    if ~isempty(watercorr)
        for ii = 1 : min(watercorr.waternumber, caliseries * 2 - 2)
            bkname = sprintf('_bk%d', ii);
            [dataflow.backup.(['rawhead' bkname]), dataflow.backup.(['rawdata' bkname])] = ...
                sparsedataflowpack(watercorr.waterdata(ii).dataflowraw);
        end
    end

end

% status
if ~pipeline_onoff
    % jobdone
    status.jobdone = true;
end

% post
if pipeline_onoff
    % post step
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
end
% Done

end


function [rawhead, rawdata] = sparsedataflowpack(raw, rawheadfields)

if nargin < 2
    rawheadfields = setdiff(fieldnames(raw), 'rawdata');
end

rawhead = struct();
for ifield = fieldnames(raw)'
    if ismember(ifield, rawheadfields)
        rawhead.(ifield{1}) = [raw.(ifield{1})];
    end
end

rawdata = [raw.rawdata];

end