function [dataflow, prmflow, status] = reconnode_inverserebin(dataflow, prmflow, status)
% cali node, inverse of the rebin
% [dataflow, prmflow, status] = reconnode_inverserebin(dataflow, prmflow, status);
% use to find out the inverse of the rebin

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
    [dataflow, prmflow, status] = reconnode_inverserebinprepare(dataflow, prmflow, status);
    status.pipeline.(status.nodename).prepared = true;
end

% pipeline_onoff
pipeline_onoff = status.currentjob.pipeline_onoff;

nodename = status.nodename;
% prio
if pipeline_onoff
    % node prio-step
    [dataflow, prmflow, status] = nodepriostep(dataflow, prmflow, status);
    if status.currentjob.topass
        % error or pass
        return;
    end
    carrynode = status.currentjob.carrynode;
end

% main
Nshot = prmflow.raw.Nshot;
if pipeline_onoff
    nextnode = status.pipeline.(status.nodename).nextnode;
    if isempty(nextnode) || strcmpi(nextnode, 'NULL')
        % return;
        status.jobdone = 0;
        status.errorcode = -311;
        status.errormsg = 'The rebin node cannot end in last node.';
        return
    end
    Nshot = 1;
    % skip looping the shots
else
    % create dataflow_redirect to output results
    dataflow_redirect = struct();
    dataflow_redirect.rawhead = struct();
end

% loop the shots
for ishot = 1 : Nshot
    if pipeline_onoff
        dataflow.pipepool.(carrynode)(1).data = ...
            inverserebinKernelfunction(dataflow.pipepool.(carrynode)(1).data, dataflow.pipepool.(nodename).data, ...
            ishot, dataflow.pipepool.(nodename)(1), dataflow.pipepool.(nextnode)(1));
    else
        dataflow_redirect = inverserebinKernelfunction(dataflow_redirect, dataflow, ishot);
    end
end
if ~pipeline_onoff
    % copy the dataflow_redirect to dataflow
    dataflow.rawdata = dataflow_redirect.rawdata;
    dataflow.rawhead = dataflow_redirect.rawhead;
end

% post
if pipeline_onoff
    % post step
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
end
% Done
% Kernel funtion
    function dataOut = inverserebinKernelfunction(dataOut, dataIn, ishot, currpool, nextpool)
        debug = [];

        % parameters to use
        % Nshot = prmflow.rebin.Nshot;
        % focalspot = prmflow.raw.focalspot;
        % focalposition = prmflow.system.focalposition(focalspot, :);
        Nfocal = prmflow.rebin.Nfocal;
        Nviewprot_inv = prmflow.rebin.Nviewprot;
        Nviewprot = Nviewprot_inv / Nfocal;
        Nview = prmflow.raw.Nview;
        % viewpershot = prmflow.raw.viewpershot;
        delta_view_inv = prmflow.rebin.delta_view;
        delta_view = delta_view_inv * Nfocal;
        % detector
        % detector = prmflow.system.detector;
        % Npixel_orig = double(detector.Npixel);
        Nslice = prmflow.rebin.Nslice;
        % mid_U = single(detector.mid_U);
        delta_d = prmflow.rebin.delta_d;
        SID = prmflow.rebin.SID;
        Npixel_orig = prmflow.rebin.Npixel;
        Npixel_reb = prmflow.recon.Npixel;
        midchannel = prmflow.recon.midchannel;
        % I know that is the midchannel after rebin
        % startvindex = prmflow.rebin.startvindex;        % returned from reconnode_rebinprepare
        startvindex = -prmflow.rebin.Nviewrely(1);
        % startvindex = viewrely
        % if isfield(prmflow.rebin, 'Nleft')    % deleted
        %     Nleft = prmflow.rebin.Nleft;
        % else
        %     Nleft = 0;
        % end
        % viewangle
        anglepercode = prmflow.rebin.anglepercode;          % double
        viewangleshift = prmflow.rebin.viewangleshift;      % double

        % NO QDO!

        % fan angles & focal angle(s)
        % [fanangles, focalangle] = detpos2fanangles(detector.position, focalposition);
        fanangles = prmflow.rebin.fanangles;
        focalangle = prmflow.rebin.focalangle;

        if pipeline_onoff
            plconsol = status.currentjob.pipeline;
            index_in = poolindex(currpool, plconsol.Index_in);
            index_out = poolindex(nextpool, plconsol.Index_out - startvindex);
            % isshotend = plconsol.isshotend;
        else
            shotindex = prmflow.raw.startshot + ishot - 1;
            index_in = (1 : Nviewprot) + (shotindex - 1)*Nviewprot;
            index_out = (1 : Nviewprot_inv) + (shotindex - 1)*Nviewprot_inv;
            % isshotend = true;
        end

        % % fan angles (copied from rebinprepare.m)
        % y = detector.position(1:Npixel_orig, 2) - focalposition(:, 2)';
        % x = detector.position(1:Npixel_orig, 1) - focalposition(:, 1)';
        % fanangles = atan2(y, x);
        % % focal angle(s)
        % focalangle = atan2(-focalposition(:, 2), -focalposition(:, 1))';

        % inverse rebin samples on theta-d space
        fv = (fanangles - pi/2)./delta_view + (0:Nfocal-1)./Nfocal;
        fv = reshape(mod(fv(:)+(0:Nviewprot-1), Nviewprot)+1, Npixel_orig, Nslice, Nviewprot_inv);
        dv = SID.*sin(fanangles - focalangle)./delta_d + midchannel;
        dv = reshape(repmat(dv, 1, Nviewprot), Npixel_orig, Nslice, Nviewprot_inv);

        % reshape
        rawdata = reshape(dataIn.rawdata(:, index_in), Npixel_reb, Nslice, Nviewprot);
        % get the index range
        if isfield(dataIn.rawhead, 'IndexRange')
            IndexRange = reshape(dataIn.rawhead.IndexRange(:, index_in), 2, Nviewprot);
        else
            IndexRange = ones(2, Nviewprot);
            IndexRange(2,:,:) = Npixel_reb;
        end

        % ini
        D = zeros(Npixel_orig, Nslice, Nviewprot_inv);
        Idx = zeros(2, Nslice, Nviewprot_inv);
        % loop shots to inversew rebin the rawdata and IndexRange
        % for ishot = 1:Nshot
            % loop slices to do interp2 (low performance method)
            for islice = 1:Nslice
                % interp rawdata
                A = squeeze(rawdata(:, islice, :));
                % A = [A(:, end-startvindex+2:end) A(:, 1:end-startvindex+1)];
                A = [A A(:,1)];
                D(:, islice, :) = interp2(A, squeeze(fv(:, islice, :)), squeeze(dv(:, islice, :)), 'linear', 0);
                % interp index range
                B = zeros(Npixel_reb, Nviewprot);
                index_ii = squeeze(IndexRange(:, :));
                for iview = 1:Nviewprot
                    B(index_ii(1, iview):index_ii(2, iview), iview) = 1;
                end
                % B = [B(:, end-startvindex+2:end) B(:, 1:end-startvindex+1)];
                B = [B B(:,1)];
                B = interp2(B, squeeze(fv(:, islice, :)), squeeze(dv(:, islice, :)), 'linear', 0);
                for iview = 1:Nviewprot_inv
                    s = B(:, iview)>0.999;
                    Idx(1, islice, iview) = find(s, 1, 'first');
                    Idx(2, islice, iview) = find(s, 1, 'last');
                end
            end
        % end
        % reshape
        D = reshape(D, Npixel_orig*Nslice, []);
        % Idx = reshape(Idx, 2*Nslice, []);
        Idx1 = reshape(Idx, 2, Nslice, []);
        Idx2 = zeros(2, Nview);
        Idx2(1,:) = squeeze(max(Idx1(1,:,:),[],2));
        Idx2(2,:) = squeeze(min(Idx1(2,:,:),[],2));
        Idx = Idx2;

        % % inverse the view angle and startviewangle
        % viewangle = dataIn.rawhead.viewangle(index_in);
        % 
        % AngleEncoder0 = dataIn.rawhead.AngleEncoder(index_in);
        % viewangle = cast(double(AngleEncoder0).*anglepercode + viewangleshift + pi/2, 'single');
        % 
        % % viewangle_inv = [viewangle(end-startvindex+2 :end); viewangle(1 : end-startvindex+1)];
        % % I know for multi-shots the startvindex is same for each shot, and the startviewangle are not always equal.
        % % startviewangle = viewangle_inv(1, :);
        % % for DFS
        % viewangle_inv = repelem(viewangle, Nfocal, 1) + repmat((0:Nfocal-1)'.*delta_view_inv, 1, Nviewprot);
        % viewangle_inv = mod(viewangle_inv, pi*2);

        % to return
        dataOut.rawdata(:, index_out) = D;
        dataOut.rawhead = head2head(dataOut.rawhead, dataIn.rawhead, index_out, index_in, Nfocal);
        dataOut.rawhead.IndexRange(:, index_out) = Idx;
        % dataOut.rawhead.viewangle(:, index_out) = viewangle_inv(:)';

        % NOTE: the dataflow.rawhead.refblock can not be inversed, user may call the databackup node before rebin to keep it.

        % % to recover the values in .recon which replaced by reconnode_watergoback no
        % prmflow.recon.Npixel = prmflow.rebin.Nreb;
        % prmflow.recon.midchannel = prmflow.rebin.midU_phi;

        % prmflow.recon.Npixel = Npixel_orig;
        % prmflow.recon.Nviewprot = Nviewprot_inv;
        % prmflow.recon.Nview = prmflow.recon.Nview*Nfocal;
        % prmflow.recon.delta_view = delta_view_inv;
        % prmflow.recon.startviewangle = startviewangle;

        % status
        if ~pipeline_onoff
            % jobdone
            status.jobdone = true;
        end
    end
end

function rawheadOut = head2head(rawheadOut, rawheadIn, index_out, index_in, Nfocal)

for ifield = fieldnames(rawheadIn)'
    if isfield(rawheadOut, ifield{1})
        rawheadOut.(ifield{1})(:, index_out) = repmat(rawheadIn.(ifield{1})(:, index_in), 1, Nfocal);
    end
end

end