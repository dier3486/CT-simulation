function [dataflow, prmflow, status] = reconnode_crosstalkcali(dataflow, prmflow, status)
% crosstalk calibration, odd-symetric style
% [dataflow, prmflow, status] = reconnode_crosstalkcali(dataflow, prmflow, status)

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
    [dataflow, prmflow, status] = reconnode_crosstalkcaliprepare(dataflow, prmflow, status);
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
    if ~status.currentjob.pipeline.isshotend
        % also pass
        status.jobdone = 3;
        return;
    end
end

% use this to find the data
redirect(nodeprm.waternumber * 2) = struct();
if pipeline_onoff
    for iw = 1 : nodeprm.waternumber * 2
        % inverse order
        pooliw = nodeprm.waternumber * 2 - iw + 1;
        carrynode = dataflow.pipepool.(nodename)(pooliw).carrynode;
        carryindex =  dataflow.pipepool.(nodename)(pooliw).carryindex;
        if isempty(carrynode)
            carrynode = nodename;
            carryindex = pooliw;
        end
        redirect(iw).nodename = carrynode;
        redirect(iw).index = carryindex;
    end
else
    for iw = 1 : nodeprm.waternumber * 2
        redirect(iw).rawdataname = sprintf('rawdata_bk%d', iw);
        redirect(iw).rawheadname = sprintf('rawhead_bk%d', iw);
        % I just know that
    end
end
% copy data
dataredirect = cell(1, nodeprm.waternumber * 2);
dataredirect(:) = {struct()};
for iw = 1 : nodeprm.waternumber * 2
    if pipeline_onoff
        dataredirect{iw}.rawhead = dataflow.pipepool.(redirect(iw).nodename)(redirect(iw).index).data.rawhead;
        dataredirect{iw}.rawdata = dataflow.pipepool.(redirect(iw).nodename)(redirect(iw).index).data.rawdata;
    else
        if isfield(dataflow.backup, redirect(iw).rawheadname)
            dataredirect{iw}.rawhead = dataflow.backup.(redirect(iw).rawheadname);
        end
        dataredirect{iw}.rawdata = dataflow.backup.(redirect(iw).rawdataname);
    end
end

% main
crosstalkcaliKernelfunction(dataredirect);

% post
if pipeline_onoff
    % post step
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
end
% Done

    function crosstalkcaliKernelfunction(data)
        debug = [];
        % parameters to use in prmflow
        Npixel = prmflow.raw.Npixel;
        Nslice = prmflow.raw.Nslice;
        Nps = Npixel*Nslice;
        Nview = prmflow.raw.Nview;
        Nfocal = prmflow.raw.Nfocal;

        % parameters to use
        % nodeprm = prmflow.pipe.(status.nodename);
        % nodeprm = [];

        % pixel number per module
        if isfield(nodeprm, 'Npixelpermod')
            Npixelpermod = nodeprm.Npixelpermod;
        elseif isfield(prmflow.system.detector, 'Npixelpermod')
            Npixelpermod = prmflow.system.detector.Npixelpermod;
        else
            % default, 16 pixels in one module on x-direction
            Npixelpermod = 16;
        end
        Nmod = Npixel/Npixelpermod;
        % slice merge in expanding
        if isfield(nodeprm, 'Nmerge')
            Nmerge = nodeprm.Nmerge;
        else
            % defualt to merge 4 slices
            Nmerge = min(4, Nslice);
        end
        % cross talk in intensity or log2
        if isfield(nodeprm, 'istointensity')
            istointensity = nodeprm.istointensity;
        else
            % defualt is to crosstalk in intensity
            istointensity = true;
        end

        % format version of calibration table
        if isfield(nodeprm, 'corrversion')
            corrversion = nodeprm.corrversion;
        else
            corrversion = 'v1.0';
        end
        % echo .
        echo_onoff = true;

        Nbk = nodeprm.waternumber * 2;

        % inverse bh and nl
        if ~pipeline_onoff
            % find out the input data, I know they are rawdata_bk1, rawdata_bk2 ...
            datafields = findfields(dataflow, '^rawdata_bk');
            % Nbk = length(datafields);
            headfields = findfields(dataflow, '^rawhead_bk');
            % in which odd are the original value, even are the ideal value (fitting target)
        end
        
        % I know the air corr is in prmflow.corrtable
        Aircorr = prmflow.corrtable.Air;
        Aircorr.main = reshape(Aircorr.main, Nps, []);
        % I know the beamharden corr is in prmflow.corrtable
        BHcorr = prmflow.corrtable.Beamharden;
        BHcorr.main = reshape(BHcorr.main, Nps, []);
        % I know the nonlinear corr is in dataflow
        if isfield(dataflow.calibration, 'nonlinearcorr')
            NLcorr = dataflow.calibration.nonlinearcorr;
            NLcorr.main = reshape(NLcorr.main, Nps, [], NLcorr.focalnumber);
            % NLcorr.focalnumber shall <= Nfocal
        elseif isfield(prmflow.corrtable, 'Nonlinear')
            NLcorr = prmflow.corrtable.Nonlinear;
            NLcorr.main = reshape(NLcorr.main, Nps, [], NLcorr.focalnumber);
        else
            NLcorr = [];
        end

        % I know
        HCscale = 1000;

        % inverse the ideal data
        for ibk = 2:2:Nbk
            % inverse Hounsfield
            data{ibk}.rawdata = data{ibk}.rawdata./HCscale;
            for ipx = 1:Nps
                % inverse non-linear corr
                if ~isempty(NLcorr)
                    for ifocal = 1:NLcorr.focalnumber
                        data{ibk}.rawdata(ipx, ifocal:NLcorr.focalnumber:end) = ...
                            iterinvpolyval( NLcorr.main(ipx, :, ifocal), ...
                            data{ibk}.rawdata(ipx, ifocal:NLcorr.focalnumber:end));
                    end
                end
                % inverse beamharden
                if istointensity
                    data{ibk}.rawdata(ipx, :) = iterinvpolyval(BHcorr.main(ipx, :), data{ibk}.rawdata(ipx, :));
                end
            end
            %     % inverse air (almost)
            %     data{ibk}.rawdata = data{ibk}.rawdata + airrate;
        end
        % inverse the original data
        for ibk = 1:2:Nbk
            % inverse Hounsfield
            data{ibk}.rawdata = data{ibk}.rawdata./HCscale;
            for ipx = 1:Nps
                % apply the non-linear corr
                %         data{ibk}.rawdata(ipx, :) = iterpolyval(NLcorr.main(ipx, :), data{ibk}.rawdata(ipx, :));
                % inverse beamharden
                if istointensity
                    data{ibk}.rawdata(ipx, :) = iterinvpolyval(BHcorr.main(ipx, :), data{ibk}.rawdata(ipx, :));
                end
            end
            %     % inverse air (almost)
            %     data{ibk}.rawdata = data{ibk}.rawdata + airrate;
        end
        % we should move above codes in another node specially do inverse

        % to intensity
        if istointensity
            for ibk = 1:Nbk
                data{ibk}.rawdata = 2.^(-data{ibk}.rawdata);
            end
        end

        % index range
        index_range = zeros(2, Nview, Nbk/2);
        % for ibk = 1:Nbk/2
        %     index_range(:,:,:, ibk) = reshape(dataflow.(headfields{ibk}).index_range, 2, Nslice, Nview);
        %     % I know the headfields{1} is 'rawhead_bk2' and the headfields{2} is 'rawhead_bk4', because the rawhead_bk1/3/5 
        %     % are not exist.
        % end
        for ibk = 1:Nbk/2
            index_range(:,:, ibk) = data{ibk * 2}.rawhead.IndexRange;
        end

        p_order = 1;    % only order 1 supported yet
        alpha = 2.0;
        viewcut = Nview/4;

        % loop slice
        Pcrs = zeros(Npixel*Nslice, p_order, Nfocal);
        for islice = 1:Nslice
            if echo_onoff, fprintf('.'); end
            % Seff
            Seff = false(Npixel, Nview, Nbk/2);
            for ibk = 1:Nbk/2
                for iview=1:Nview
                    index_ii = index_range(1, iview, ibk) : index_range(2, iview, ibk);
                    Seff(index_ii, iview, ibk) = true;
                end
            end

            if Nbk/2 > 2
                pixavail = (sum(Seff(:,:,2), 2) >= viewcut) & (sum(Seff(:,:,4), 2)>= viewcut);
            else
                pixavail = (sum(Seff(:,:,1), 2) >= viewcut) & (sum(Seff(:,:,2), 2)>= viewcut);
            end
            pixavail(find(pixavail, 1, 'first') : find(pixavail, 1, 'last')) = true;

            % pixavail = sum(Seff, 2) > (Nview*Nbk/2 /3);

            % get the samples
            x = zeros(Npixel, Nview*Nbk/2);
            y = zeros(Npixel, Nview*Nbk/2);
            for ibk = 1:Nbk/2
                ix = ibk*2-1;
                iy = ibk*2;
                viewindex = (1:Nview) + (ibk-1)*Nview;
                x(:, viewindex) = double(data{ix}.rawdata((1:Npixel) + Npixel*(islice-1), :));
                y(:, viewindex) = double(data{iy}.rawdata((1:Npixel) + Npixel*(islice-1), :));
            end
            % diff
            dx = [zeros(1, Nview*Nbk/2); diff(x);];
            dy = [zeros(1, Nview*Nbk/2); diff(y);];
            dx(~Seff) = 0;
            dy(~Seff) = 0;

            % The correction is fix the x_{i,j} by new x"_{i,j} = x_{i,j} + p_i*(x_{i+1,j}-x_{i-1,j}), where i is the pixel index
            % and j is the view index, to make the x"_{i,j}-(x"_{i+1,j}+x"_{i-1,j})/2 approaching to y_{i,j}-(y_{i+1,j}+y_{i-1,j})/2.
            % Base on that the p_i is the solution of the these equations:

            % loop the focals
            p = nan(Npixel, p_order, Nfocal);
            for ifocal = 1:Nfocal
                A = sparse([], [], [], Npixel, Npixel);
                b = zeros(Npixel, 1);
                for iview = ifocal: Nfocal: Nview*Nbk/2
                    Aii = spdiags(([dx(2:end, iview); 0] + dx(1:end, iview))*[-1/2 1 -1/2], [-1 0 1], Npixel, Npixel);
                    %             Wii = spdiags(-log(y(:, iview)), 0, Npixel, Npixel);
                    %             Wii = spdiags(1./(-y(:,iview)./log(y(:,iview))), 0, Npixel, Npixel);
                    %             Wii = spdiags(1./y(:,iview), 0, Npixel, Npixel);
                    %             if iview<=Nview
                    %                 Wii = Wii.*2;
                    %             end
                    %             Wii = spdiags(1./y(:,iview).^2, 0, Npixel, Npixel);
                    Wii = 1.0;
                    A = A + Aii'*Wii*Aii;
                    bii = (dy(:, iview) - [dy(2:end, iview); 0])./2 - (dx(:, iview) - [dx(2:end, iview); 0])./2;
                    b = b + Aii'*Wii*bii;
                end
                b(~pixavail) = 0;
                L = speye(Npixel);
                %         L = spdiags(ones(Npixel, 1)*[-1/2 1 -1/2], [-1 0 1], Npixel, Npixel);
                Lalpha = sqrt(sum(b.^2)./sum(pixavail)) * (alpha/0.1);
                % I konw crosstalk coefficients almost less than 0.1
                p(:, :, ifocal) = (A + L.*Lalpha)\b;
            end

            % remove unavailable pixels
            p(~pixavail) = nan;
            p = reshape(p, Npixelpermod, Nmod, p_order*Nfocal);
            s_unv = any(any(isnan(p),1),3);
            p(:, s_unv, :) = nan;
            pmod = mean(p, 2, 'omitnan');
            p(:, s_unv, :) = repmat(pmod, 1, sum(s_unv));
            %     % try1, replace all module by mean
            %     p = repmat(pmod, 1, Nmod);

            p = reshape(p, Npixel, p_order, Nfocal);
            % %     % try2, smooth
            % 	p(:,1) = p(:,1) - smooth(p(:,1), 0.04, 'loess');
            %     p(:,2) = p(:,2) - smooth(p(:,2), 0.04, 'loess');

            p(1, 1, :) = 0; p(end, end, :) = 0;

            pindex = (1:Npixel) + (islice-1)*Npixel;
            Pcrs(pindex, :, :) = p;
        end

        % slice merge
        Pcrs = reshape(Pcrs, Npixel, Nmerge, []);
        Pcrs = reshape(repmat(mean(Pcrs, 2), 1, Nmerge), [], p_order*Nfocal);

        % % fill zero
        if mod(p_order,2)==0
            %     Pcrs = [Pcrs(:,1:p_order/2) zeros(Nps, 1) Pcrs(:,p_order/2+1:end)];
            index_zz = true(1, (p_order+1)*Nfocal);
            index_zz(p_order/2+1 : p_order+1 : end) = false;
            Pcrs(:, index_zz) = Pcrs;
            Pcrs(:, ~index_zz) = 0;
        end

        % paramters for corr
        crosstalkcorr = caliprmforcorr(prmflow, corrversion);
        % copy results to corr
        crosstalkcorr.Nslice = Nslice;
        crosstalkcorr.order = floor(p_order/2)*2+1;
        crosstalkcorr.istointensity = istointensity;
        crosstalkcorr.mainsize = Nps*crosstalkcorr.order*Nfocal;

        if isfield(prmflow.corrtable, 'Crosstalk')
            crosstalkcorr.main = prmflow.corrtable.Crosstalk.main + Pcrs .* nodeprm.mixweight^2;
        else
            crosstalkcorr.main = Pcrs .* nodeprm.mixweight;
        end

        % to return
        dataflow.calibration.crosstalkcorr = crosstalkcorr;

        % status
        if ~pipeline_onoff
            % jobdone
            status.jobdone = true;
        end

    end

end