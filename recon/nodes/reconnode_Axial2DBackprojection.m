function [dataflow, prmflow, status] = reconnode_Axial2DBackprojection(dataflow, prmflow, status)
% recon node, Axial 2D BP (afrer reconnode_BPprepare)
% [dataflow, prmflow, status] = reconnode_Axial2DBackprojection(dataflow, prmflow, status);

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
    [dataflow, prmflow, status] = reconnode_backprojectionprepare(dataflow, prmflow, status);
    status.pipeline.(status.nodename).prepared = true;
end

% pipeline_onoff
pipeline_onoff = status.currentjob.pipeline_onoff;

nodename = status.nodename;
nextnode = status.pipeline.(nodename).nextnode;

% reject while the nextnode is NULL
if pipeline_onoff
    if isempty(nextnode) || strcmpi(nextnode, 'NULL')
        % return;
        status.jobdone = 0;
        status.errorcode = -311;
        status.errormsg = 'The recon node cannot end in last node.';
        return
    end
end

% prio
if pipeline_onoff
    % node prio-step
    [dataflow, prmflow, status] = BPpriostep(dataflow, prmflow, status);
    % to pass?
    if status.currentjob.topass
        % error or pass
        return;
    end
    carrynode = status.currentjob.carrynode;
    % CUDA on/off (not support yet)
    % CUDAonoff = prmflow.pipe.(nodename).pipeline.CUDAonoff;
end

% main
% Nloop
if pipeline_onoff
    % skip looping the shots
    Nloop = 1;
else
    % to loop Nshot times
    Nloop = prmflow.recon.Nshot;
end
% loop the shots
for iloop = 1 : Nloop
    if pipeline_onoff
        [dataflow.pipepool.(carrynode)(1).data, dataflow.buffer.(nodename)] = Axial2DBPKernelfuntion(...
            dataflow.pipepool.(carrynode)(1).data, dataflow.pipepool.(nodename)(1).data, dataflow.buffer.(nodename), ...
            dataflow.pipepool.(nodename)(1), dataflow.pipepool.(nextnode)(1));
    else
        [dataflow, dataflow.buffer.(nodename)] = Axial2DBPKernelfuntion(dataflow, dataflow, dataflow.buffer.(nodename));
    end
end

% post
if pipeline_onoff
    % post step
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
    % private post step, to record the views read and images written
    prmflow.recon.viewread = prmflow.recon.viewread + status.currentjob.pipeline.readnumber;
    prmflow.recon.imagewritten = prmflow.recon.imagewritten + status.currentjob.pipeline.writenumber;
end

% Kernel funtion
    function [dataOut, buffer] = Axial2DBPKernelfuntion(dataOut, dataIn, buffer, currpool, nextpool)
        % The anonymous function is static
        debug = [];

        % recon parameters
        recon = prmflow.recon;
        Nviewprot = recon.Nviewprot;
        % startviewangle = recon.startviewangle;
        imagesize = recon.imagesize;
        % midchannel = recon.midchannel;
        % delta_d = recon.delta_d/SID;
        Npixel = recon.Npixel;
        Nslice = recon.Nslice;
        isXupsampling = recon.upsampling;
        Xupsampgamma = recon.upsampgamma;
        Nimage = recon.Nimage;
        % reconcenter = recon.center;
        couchdirection = recon.couchdirection;
        viewblock = recon.viewblock;
        Nviewblock = ceil(Nviewprot/viewblock);
        XY = recon.XY;
        Sxy = recon.activeXY;
        NactiveXY = recon.NactiveXY;
        % viewangle
        anglepercode = recon.anglepercode;          % double
        viewangleshift = recon.viewangleshift;      % double

        % GPU on/off
        GPUonoff = status.currentjob.GPUdevice > 0;

        % data classes
        if GPUonoff
            dataclass_single = ones(1, 'single', 'gpuArray');
            dataclass_raw = gpuArray(ones(1, 'like', dataIn.rawdata));
        else
            dataclass_single = ones(1, 'single');
            dataclass_raw = ones(1, 'like', dataIn.rawdata);
        end

        % is upsampling?
        if recon.upsampling || recon.upsampled
            Npixel_up = recon.Npixel_up;
            midchannel = recon.midchannel_up;
            delta_d = recon.delta_d_up/recon.SID;
        else
            Npixel_up = Npixel;
            delta_d = recon.delta_d/recon.SID;
            midchannel = recon.midchannel;
        end

        % filters
        basicfilter = recon.filter.basicfilter;
        fftlength = length(basicfilter);
        
        % ini image
        if ~isfield(dataOut, 'image')
            dataOut.image = zeros(imagesize(1)*imagesize(2), 0, 'like', dataclass_img);
        end
        % ini imagehead
        if ~isfield(dataOut, 'imagehead') || isempty(fieldnames(dataOut.imagehead))
            if pipeline_onoff
                dataOut.imagehead = initialimagehead(nextpool.poolsize, prmflow.image.imageheadfields);
            else
                dataOut.imagehead = initialimagehead(recon.Nimage, prmflow.image.imageheadfields);
            end
        end

        % ishot
        ishot = buffer.ishot;
        imageindex = (1 : Nslice) + (ishot - 1)*Nslice;

        % the console parameters for pipeline on or off
        if pipeline_onoff
            plconsol = status.currentjob.pipeline;
            index_in = poolindex(currpool, plconsol.Index_in);
            index_out = poolindex(nextpool, plconsol.Index_out);
            NviewIn = length(index_in);
            Nimageout = length(index_out);
            % ishot++ while shot end
            buffer.ishot = buffer.ishot + plconsol.isshotend;
        else
            index_in = (1 : Nviewprot) + (ishot-1) * Nviewprot;
            NviewIn = Nviewprot;
            Nimageout = Nslice;
            index_out = imageindex;
            % ishot++
            buffer.ishot = buffer.ishot + 1;
        end

        % ini data
        if recon.filtered
            data_f = zeros(Npixel_up, Nslice*NviewIn, 'like', dataclass_raw);
        else
            data_f = zeros(fftlength, Nslice*NviewIn, 'like', dataclass_raw);
        end

        % get FBP data
        if GPUonoff
            data0 = gpuArray(dataIn.rawdata(:, index_in));
        else
            data0 = dataIn.rawdata(:, index_in);
        end
        % couch direction
        if recon.couchdirection >= 0
            data0 = reshape(fliplr(reshape(data0, [], Nslice, NviewIn)), [], NviewIn);
        end

        % X-upsampling
        if isXupsampling
            data_f(1:Npixel_up, :) = doubleup(reshape(data0, Npixel, []), Xupsampgamma);
        else
            data_f(1:Npixel_up, :) = reshape(data0, Npixel_up, []);
        end
        
        % Filter, inner node function
        if ~recon.filtered
            % isreal
            isreal_flag = isreal(data_f);
            if isreal_flag
                data_f = ifft(fft(data_f).*basicfilter, 'symmetric');
            else
                data_f = ifft(fft(data_f).*basicfilter);
            end
        end
        data_f = reshape(data_f, [], Nslice, NviewIn);

        % BP normalize
        BPnormalize = cast(pi/2/Nviewprot, 'like', dataclass_single);

        % viewangle
        AngleEncoder0 = dataIn.rawhead.AngleEncoder(index_in);
        viewangle = cast(double(AngleEncoder0).*anglepercode + viewangleshift + pi/2, 'like', dataclass_single);
        % viewangle = dataflow.rawhead.viewangle;
        
        % channel interp
        % channelindex = single(1:Npixel_up)';
        image_fix = zeros(NactiveXY, Nimageout, 'like', dataclass_raw);
        for iview = 1:NviewIn
            % current view angle
            theta = viewangle(iview);

            % X-Y to Zeta(no)-Eta
            Eta = -XY(:,1).*sin(theta) + XY(:,2).*cos(theta);

            % to interp on Eta
            % interp on channel direction
            t_chn = Eta./delta_d + midchannel;
            image_fix = image_fix + interp1(data_f(:, :, iview), t_chn, 'linear', 0);
        end
        % normalize by pi/2/Nviewprot
        image_fix = image_fix.*BPnormalize;
        % add to output
        if size(dataOut.image, 2) < max(index_out)
            dataOut.image(:, max(index_out)) = 0;
        end
        dataOut.image(Sxy(:), index_out) = dataOut.image(Sxy(:), index_out) + image_fix;

        % image head 
        if ~pipeline_onoff || plconsol.isshotend
            dataOut.imagehead = reconimagehead(dataOut.imagehead, recon, imageindex, index_out, ishot);
        end
        
        if ~pipeline_onoff
            status.jobdone = true;
        end
    end
end


function [dataflow, prmflow, status] = BPpriostep(dataflow, prmflow, status)
% Axial

% parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);
nextnode = status.pipeline.(nodename).nextnode;
% I know it was rejected while the nextnode is NULL.
pipeprm = nodeprm.pipeline;

Nshot = prmflow.recon.Nshot;
Nslice = prmflow.recon.Nslice;
Nviewprot = prmflow.recon.Nviewprot;
Nimage = prmflow.recon.Nimage;
% iteration
if isfield(prmflow.recon, 'iteration_onoff')
    iteration_onoff = prmflow.recon.iteration_onoff;
else
    iteration_onoff = false;
end

% ishot = dataflow.buffer.(nodename).ishot;
% if ishot==0 || ishot==Nshot
%     if ~iteration_onoff
%         Nimage_ishot = Nslice/2;
%     else
%         Nimage_ishot = Nslice/2 + 1;
%     end
% else
%     if ~iteration_onoff
%         Nimage_ishot = Nslice;
%     else
%         Nimage_ishot = Nslice + 2;
%     end
% end
Nimage_ishot = Nslice;

% ini the flag to run the poststep
status.currentjob.torunpoststep = true;

% prio step #2, the next node and carry node
status.currentjob.nextnode = nextnode;
if ~isempty(dataflow.pipepool.(nextnode))
    if dataflow.pipepool.(nextnode)(1).iscarried
        carrynode = dataflow.pipepool.(nextnode)(1).carrynode;
    else
        carrynode = nextnode;
    end
else
    carrynode = nextnode;
end
status.currentjob.carrynode = carrynode;

% prio step #1, the prio steps of the pipepools
% pass due to nextpool is stucked
nextWritableNumber = dataflow.pipepool.(nextnode)(1).poolsize - dataflow.pipepool.(nextnode)(1).WritePoint + 1;
if (nextWritableNumber < Nimage_ishot) || dataflow.pipepool.(nextnode)(1).WriteStuck
    status.currentjob.pipeline.readnumber = 0;
    status.currentjob.pipeline.writenumber = 0;
    status.currentjob.pipeline.newAvail = 0;
    status.jobdone = 6;
    % keep waking
    % to pass the kernel function
    status.currentjob.topass = true;
    return;
end

% I know the nodetype is A-H.1.G or H-H.1.G

% check shot start 1
% status.currentjob.pipeline.isshotstart = ...
%     dataflow.pipepool.(nodename)(1).ReadPoint == dataflow.pipepool.(nodename)(1).ReadStart;
status.currentjob.pipeline.isshotstart = dataflow.pipepool.(nextnode)(1).isshotstart;
% close it
% dataflow.pipepool.(nextnode)(1).isshotstart = false;

% ini next pool
if status.currentjob.pipeline.isshotstart
    % reset currpool.recycled
    dataflow.pipepool.(nodename)(1).recycled = false;
    % ini the output pools
    dataflow.pipepool.(nextnode)(1).ReadStart = 1;
    dataflow.pipepool.(nextnode)(1).ReadEnd = Nimage_ishot;
    dataflow.pipepool.(nextnode)(1).WriteStart = 1;
    dataflow.pipepool.(nextnode)(1).WriteEnd = Nimage_ishot;
    dataflow.pipepool.(nextnode)(1).ReadPoint = 1;
    dataflow.pipepool.(nextnode)(1).WritePoint = 1;
    dataflow.pipepool.(nextnode)(1).AvailPoint = 0;

    % shot start in iteration recon
    dataflow.pipepool.(nextnode)(1).ReadStart = 1;
    dataflow.pipepool.(nextnode)(1).ReadEnd = Nimage_ishot;
    dataflow.pipepool.(nextnode)(1).WriteStart = 1;
    dataflow.pipepool.(nextnode)(1).WriteEnd = Nimage_ishot;
    dataflow.pipepool.(nextnode)(1).ReadPoint = 1;
    dataflow.pipepool.(nextnode)(1).WritePoint = 1;
    dataflow.pipepool.(nextnode)(1).AvailPoint = 0;
    if iteration_onoff
        % branchs
        viewsubspace = prmflow.recon.viewsubspace;
        for ii = 1: viewsubspace
            % the branch node
            branchnode = status.pipeline.(nodename).branchnextnodes{ii};
            branchpoolindex = status.pipeline.(nodename).branchnextpoolindex(ii);
            if dataflow.pipepool.(branchnode)(branchpoolindex).WriteStuck
                % stuck due to the branchpool
                status.currentjob.pipeline.readnumber = 0;
                status.currentjob.pipeline.writenumber = 0;
                status.currentjob.pipeline.newAvail = 0;
                status.jobdone = 6;
                % to pass the kernel function
                status.currentjob.topass = true;
                % withdraw the initial of next pool
%                 dataflow.pipepool.(nextnode)(1).isshotstart = true;
                return;
            end
            dataflow.pipepool.(branchnode)(branchpoolindex).ReadStart = 1;
            dataflow.pipepool.(branchnode)(branchpoolindex).ReadEnd = Nviewprot / viewsubspace;
            dataflow.pipepool.(branchnode)(branchpoolindex).WriteStart = 1;
            dataflow.pipepool.(branchnode)(branchpoolindex).WriteEnd = Nviewprot / viewsubspace;
            dataflow.pipepool.(branchnode)(branchpoolindex).ReadPoint = 1;
            dataflow.pipepool.(branchnode)(branchpoolindex).WritePoint = 1;
            dataflow.pipepool.(branchnode)(branchpoolindex).AvailPoint = 0;
        end
    end
end

% trace
if status.currentjob.pipeline.isshotstart && status.debug.pooltrace_onoff
    if ~iteration_onoff
        dataflow.pipepool = pooltrace(dataflow.pipepool, nodename, nextnode, 'priostep');
    else
        dataflow.pipepool = pooltrace(dataflow.pipepool, nodename, nextnode, 'priostep', ...
            status.pipeline.(nodename).branchnextnodes, status.pipeline.(nodename).branchnextpoolindex);
    end
end

% check shot end 1 (the input data has reached the end)
Ishotend1 = dataflow.pipepool.(nodename)(1).WritePoint == dataflow.pipepool.(nodename)(1).WriteEnd + 1;

% minlimit
status.currentjob.pipeline.minlimit = pipeprm.inputminlimit;

% n (currAvailNumber), m
currAvailNumber = dataflow.pipepool.(nodename)(1).AvailPoint - dataflow.pipepool.(nodename)(1).ReadPoint + 1;
n = min(pipeprm.inputmaxlimit, currAvailNumber);
m = Nimage_ishot;

if n < status.currentjob.pipeline.minlimit && ~Ishotend1
    % not enough input views
    status.currentjob.pipeline.readnumber = 0;
    status.currentjob.pipeline.writenumber = 0;
    status.currentjob.pipeline.newAvail = 0;
    status.jobdone = 3;
    % to pass the kernel function
    status.currentjob.topass = true;
    % withdraw the initial of next pool
%     dataflow.pipepool.(nextnode)(1).isshotstart = status.currentjob.pipeline.isshotstart;
    return;
end
% we skipped to check if the space of the branchpools are enough which are believed in that.

% check shot end 2 (will output the shot end)
status.currentjob.pipeline.isshotend = Ishotend1 && n == currAvailNumber;

% Index_in, Index_out
status.currentjob.pipeline.Index_in = ...
    [dataflow.pipepool.(nodename)(1).ReadPoint dataflow.pipepool.(nodename)(1).ReadPoint+n-1];
status.currentjob.pipeline.Index_out = ...
    [dataflow.pipepool.(nextnode)(1).WritePoint dataflow.pipepool.(nextnode)(1).WritePoint+m-1];
% Do2i (not use)
status.currentjob.pipeline.Do2i = 0;
% Nexpand
status.currentjob.pipeline.Nexpand = 0;

% readnumber
status.currentjob.pipeline.readnumber = n;

% writenumber, newAvail
if status.currentjob.pipeline.isshotend
    status.currentjob.pipeline.writenumber = Nimage_ishot;
    status.currentjob.pipeline.newAvail = Nimage_ishot;
else
    status.currentjob.pipeline.writenumber = 0;
    status.currentjob.pipeline.newAvail = 0;
end

% Done
if status.currentjob.pipeline.isshotend
    status.jobdone = 1;
elseif n < currAvailNumber
    status.jobdone = 7;
else
    status.jobdone = 4;
end

% if n < currAvailNumber
%     status.jobdone = 7;
% else
%     status.jobdone = 1;
% end

% branchs
if iteration_onoff
    viewsubspace = prmflow.iteration.viewsubspace;
    status.currentjob.pipeline.branchoutput(viewsubspace) = struct();
    for isub = 1 : viewsubspace
        % the branch node
        branchnode = status.pipeline.(nodename).branchnextnodes{isub};
        branchpoolindex = status.pipeline.(nodename).branchnextpoolindex(isub);
        if dataflow.pipepool.(branchnode)(branchpoolindex).iscarried
            carrynode = dataflow.pipepool.(branchnode)(branchpoolindex).carrynode;
            carryindex = dataflow.pipepool.(branchnode)(branchpoolindex).carryindex;
        else
            carrynode = branchnode;
            carryindex = branchpoolindex;
        end
        status.currentjob.pipeline.branchoutput(isub).nextnode = branchnode;
        status.currentjob.pipeline.branchoutput(isub).poolindex = branchpoolindex;
        status.currentjob.pipeline.branchoutput(isub).carrynode = carrynode;
        status.currentjob.pipeline.branchoutput(isub).carryindex = carryindex;
        status.currentjob.pipeline.branchoutput(isub).writenumber = nan;    % to be set
        status.currentjob.pipeline.branchoutput(isub).newAvail = nan;       % to be set
        status.currentjob.pipeline.branchoutput(isub).Index = ...
            [dataflow.pipepool.(branchnode)(branchpoolindex).WritePoint -1];   % to be set, or skip
    end
end



end