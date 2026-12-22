function [dataflow, prmflow, status] = reconnode_nonlinearcali(dataflow, prmflow, status)
% nonlinear calibration, fast version only for poly order = 2.
% [dataflow, prmflow, status] = reconnode_nonlinearcali(dataflow, prmflow, status)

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
    [dataflow, prmflow, status] = reconnode_nonlinearcaliprepare(dataflow, prmflow, status);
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

% main
nonlinearcaliKernelfunction(redirect);

% post
if pipeline_onoff
    % post step
    [dataflow, prmflow, status] = nodepoststep(dataflow, prmflow, status);
end
% Done

    function nonlinearcaliKernelfunction(redirect)
        debug = [];

        % parameters to use in prmflow
        Npixel = prmflow.raw.Npixel;
        Nslice = prmflow.raw.Nslice;
        Nps = Npixel*Nslice;
        Nview = prmflow.raw.Nview;
        Nfocal = prmflow.raw.Nfocal;

        % polynomial
        n_poly = nodeprm.polyorder;
        % The defualt order is 2, plz note that a big order could lay in unstable

        % fit weighting
        if isfield(nodeprm, 'weight')
            fit_weight = nodeprm.weight(:)';
        else
            fit_weight = [];
        end
        % HCscale
        if isfield(nodeprm, 'HCscale')
            HCscale = nodeprm.HCscale;
        else
            HCscale = 1000;
        end
        % coeffiecnt to link the nonlinear polymal
        if isfield(nodeprm, 'minptrans')
            minptrans = nodeprm.minptrans;
        else
            minptrans = 8;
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
        
        % if ~pipeline_onoff
        %     % I know the input data are rawdata_bk1, rawdata_bk2 ...
        %     % find out them
        %     datafields = findfields(dataflow, '^rawdata_bk');
        %     % Nbk = length(datafields);
        %     % I know Nbk must be even
        %     % and the rawhead
        %     headfields = findfields(dataflow, '^rawhead_bk');
        % end

        % index range
        index_range = zeros(2, Nview, Nbk/2);
        % for ibk = 1:Nbk/2
        %     index_range(:,:,:, ibk) = reshape(dataflow.(headfields{ibk}).index_range, 2, Nslice, Nview);
        %     % I know the headfields{1} is 'rawhead_bk2' and the headfields{2} is 'rawhead_bk4', because the rawhead_bk1/3/5 
        %     % are not exist.
        % end
        if pipeline_onoff
            for ibk = 1:Nbk/2
                index_range(:,:, ibk) = dataflow.pipepool.(redirect(ibk * 2).nodename)(redirect(ibk * 2).index). ...
                    data.rawhead.IndexRange;
            end
        else
            for ibk = 1:Nbk/2
                index_range(:,:, ibk) = dataflow.backup.(redirect(ibk * 2).rawheadname).IndexRange;
            end
        end

        % ini the coefficients of the polynomal
        poly_nonl = nan(Npixel, Nslice, n_poly, Nfocal);

        weight = ones(1, Nbk/2);
        % input weight?
        if ~isempty(fit_weight)
            if length(fit_weight)>=Nbk/2
                weight = fit_weight(1:Nbk/2);
            else
                weight(1:length(fit_weight)) = fit_weight;
            end
        end
        % I know weight is in size 1x4 or 1x2
        w = reshape(repmat(weight, Nview, 1), 1, []);

        % view number cuts & transition sections
        viewcut1 = Nview/8;
        viewcut2 = Nview/8;
        viewcut1_cen = Nview/4;
        viewcut2_cen = Nview/4;
        % minptrans = 8;

        % loop the pixels to fit the polynomal for each
        for islice = 1:Nslice
            if echo_onoff, fprintf('.'); end           
            % index range and get data
            pixelindex = (1:Npixel) + (islice-1)*Npixel;
            X = zeros(Npixel, Nview, Nbk/2);
            Y = zeros(Npixel, Nview, Nbk/2);
            % get data
            for ibk = 1:Nbk/2
                
                ix = ibk*2-1;   % 1 3 5 7
                iy = ibk*2;     % 2 4 6 8
                if pipeline_onoff
                    % X is the original data in fitting
                    X(:, :, ibk) = double(dataflow.pipepool.(redirect(ix).nodename)(redirect(ix).index). ...
                        data.rawdata(pixelindex, :)) ./ HCscale;
                    % Y is the target data
                    Y(:, :, ibk) = double(dataflow.pipepool.(redirect(iy).nodename)(redirect(iy).index). ...
                        data.rawdata(pixelindex, :)) ./ HCscale;
                else
                    % X is the original data in fitting
                    X(:, :, ibk) = double(dataflow.backup.(redirect(ix).rawdataname)(pixelindex, :)) ./ HCscale;
                    % Y is the target data
                    Y(:, :, ibk) = double(dataflow.backup.(redirect(iy).rawdataname)(pixelindex, :)) ./ HCscale;
                end
            end
            

            Srange = false(Npixel, Nview, Nbk/2);
            for ibk = 1:Nbk/2
                for iview = 1:Nview
                    Srange(index_range(1, iview, ibk) : index_range(2, iview, ibk), iview, ibk) = true;
                end
            end
            % check a available views number for each pixel
            savail1 = false(Npixel, Nbk/2);
            savail2 = false(Npixel, Nbk/2);
            if Nbk/2 > 2
                savail1(:, 1:2:end) = squeeze(sum(Srange(:,:,1:2:end), 2)>=viewcut1_cen);
                savail1(:, 2:2:end) = squeeze(sum(Srange(:,:,2:2:end), 2)>=viewcut1);
                %         savail2 = squeeze(sum(Srange, 2)>=Nview);
                savail2(:, 1:2:end) = squeeze(sum(Srange(:,:,1:2:end), 2)>=viewcut2_cen);
                savail2(:, 2:2:end) = squeeze(sum(Srange(:,:,2:2:end), 2)>=viewcut2);
            else
                savail1 = squeeze(sum(Srange, 2)>=viewcut1);
                savail2 = squeeze(sum(Srange, 2)>=viewcut2);
            end
            % I know that is only working in small off-center phantoms, and for big off-center also call this,
            for ibk = 1:Nbk/2
                savail1(find(savail1(:, ibk), 1, 'first') : find(savail1(:, ibk), 1, 'last'), ibk) = true;
                savail2(find(savail2(:, ibk), 1, 'first') : find(savail2(:, ibk), 1, 'last'), ibk) = true;
            end

            % I know there will be Nbk/2 steps
            % ini
            p = zeros(Npixel, n_poly, Nbk/2, Nfocal);
            p(:, 2, :, :) = 1.0;
            step_set = false(Nbk/2, Nbk/2);
            for ibk = 1:Nbk/2
                i_avail = find(sum(savail1, 2)>=ibk, 1, 'first');
                step_set(:, ibk) = savail1(i_avail, :)';
            end

            % reshape
            Srange = reshape(Srange, Npixel, []);
            X = reshape(X, Npixel, []);
            Y = reshape(Y, Npixel, []);
            % ^2
            X2 = X.^2;
            %     Y2 = Y.^2;

            % ini b
            b0 = (X - Y./p(:,2,1,1));
            % optimize options
            %     tol_p = [1e-7 1e-5];
            tol_p = [1e-7 1e-5];
            iter_alpha = 1.0;
            Nmax = 40;
            % loop focals
            for ifocal = 1:Nfocal
                % avail_focal = [1 0 1 0...] for 1st focal
                avail_focal = false(Nview*Nbk/2, 1);
                avail_focal(ifocal:Nfocal:end) = true;
                for ibk = 1:Nbk/2
                    % available views of each pixel
                    avail_views = reshape(repmat(step_set(:, ibk)', Nview, 1), [], 1);
                    % to support DFS
                    avail_views = avail_views & avail_focal;
                    % available pixels
                    avial_pixels = all(savail2(:, step_set(:, ibk)), 2);
                    % weight
                    s_ibk = Srange(avial_pixels, avail_views);
                    w_ibk = w(avail_views).*s_ibk;
                    % ini the right vector
                    b = b0(avial_pixels, avail_views);
                    d = 1.0;
                    % ini the p
                    p_ibk = p(avial_pixels, :, ibk);
                    % iteration algorithm to calculate the p
                    for ii = 1:Nmax-1
                        b = b.*w_ibk;
                        %                 d = d.*(w_ibk./max(w_ibk));
                        d = d.*w_ibk;
                        A1 = - X(avial_pixels, avail_views).*d;
                        A2 = -X2(avial_pixels, avail_views).*d;
                        Aelement = [sum(A1.*A1, 2) -sum(A1.*A2, 2) sum(A2.*A2, 2)];
                        Aelement = Aelement./(Aelement(:, 1).*Aelement(:, 3) - Aelement(:, 2).^2);
                        A1 = sum(A1.*b, 2);
                        A2 = sum(A2.*b, 2);
                        dp = [A1.*Aelement(:, 2) + A2.*Aelement(:, 1), A1.*Aelement(:, 3) + A2.*Aelement(:, 2)];

                        p_ibk = p_ibk + dp.*iter_alpha;
                        if all(all(abs(dp)<tol_p))
                            break;
                        end

                        b = X(avial_pixels, avail_views) - Y(avial_pixels, avail_views)./p_ibk(:, 2).*2 ...
                            ./(real(sqrt(Y(avial_pixels, avail_views)./p_ibk(:, 2).^2.*4.*p_ibk(: ,1) + 1)) + 1);
                        d = 1./(p_ibk(:, 2) + X(avial_pixels, avail_views).*p_ibk(:, 1).*2);
                    end
                    p_ibk(:, 1) = p_ibk(:, 1)./p_ibk(:, 2);
                    p(avial_pixels, :, ibk, ifocal) = p_ibk;
                end
                1;
                % link the p
                p(:, :, :, ifocal) = linkpsteps(p(:, :, :, ifocal), Nbk/2, savail1, savail2, minptrans);
            end
            % copy to poly_nonl
            index_avail = sum(savail2, 2) >= 1;
            poly_nonl(index_avail, islice, :, :) = squeeze(p(index_avail, :, end, :));
        end
        % fillup nan
        poly_nonl = reshape(fillmissing(reshape(poly_nonl, Npixel, []), 'nearest'), [], n_poly, Nfocal);

        % mix with provious nonlinear table
        if isfield(prmflow.corrtable, 'Nonlinear')
            % original nonlinearcorr
            poly_prv = reshape(prmflow.corrtable.Nonlinear.main, Nps, [], Nfocal);
            n_poly_prv = size(poly_prv, 2);
            poly_prv = reshape(permute(poly_prv, [1 3 2]), [], n_poly_prv);
            % permute
            poly_nonl = reshape(permute(poly_nonl, [1 3 2]), [], n_poly);
            % merge
            poly_merge = mergeiterpoly3to5(poly_prv, poly_nonl);
            % new poly
            n_poly = min( max(n_poly, n_poly_prv)+1, 5);
            poly_nonl = poly_merge(:, end-n_poly+1:end);
            % permute back
            poly_nonl = permute(reshape(poly_nonl, Nps, Nfocal, n_poly), [1 3 2]);
        end

        % paramters for corr
        nonlinearcorr = caliprmforcorr(prmflow, corrversion);
        % copy results to corr
        nonlinearcorr.Nslice = Nslice;
        nonlinearcorr.order = n_poly;
        nonlinearcorr.mainsize = Nps*n_poly*Nfocal;
        nonlinearcorr.main = poly_nonl;
        % I know the nonlinearcorr.focalnumber=Nfocal, which was sum(dec2bin(focalspot20x(prmflow.protocol.focalspot))=='1').

        % to return
        dataflow.calibration.nonlinearcorr = nonlinearcorr;

        % status
        if ~pipeline_onoff
            % jobdone
            status.jobdone = true;
        end
    end

end


function p = linkpsteps(p, Nstep, savail1, savail2, minptrans)

for istep = Nstep-1:-1:1
    % right part
    index2 = find(sum(savail2, 2)>=istep+1, 1, 'last');
    index1 = min(find(sum(savail1, 2)>=istep+1, 1, 'last'), index2-minptrans);
    m12 = index2-index1;
    intp12 = (0:m12)'./m12;
    index_end = find(sum(savail2, 2)>=istep, 1, 'last');
    mean_up = mean(p(index1:index2, :, end));
    mean_low = mean(p(index1:index2, :, istep));
    p_fix = p(index1:index_end, :, istep) + mean_up - mean_low;
    p_fix(1:m12+1,:) = p_fix(1:m12+1,:).*intp12;
    p(index1:index2, :, end) = p(index1:index2, :, end).*(1-intp12);
    p(index2+1:index_end, :, end) = 0;
    p(index1:index_end, :, end) = p(index1:index_end, :, end) + p_fix;
    % left part
    index2 = find(sum(savail2, 2)>=istep+1, 1, 'first');
    index1 = max(find(sum(savail1, 2)>=istep+1, 1, 'first'), index2+minptrans);
    m12 = index1-index2;
    intp12 = (m12:-1:0)'./m12;
    index_end = find(sum(savail2, 2)>=istep, 1, 'first');
    mean_up = mean(p(index2:index1, :, end));
    mean_low = mean(p(index2:index1, :, istep));
    p_fix = p(index_end:index1, :, istep) + mean_up - mean_low;
    p_fix(end-m12:end,:) = p_fix(end-m12:end,:).*intp12;
    p(index2:index1, :, end) = p(index2:index1, :, end).*(1-intp12);
    p(index_end:index2-1, :, end) = 0;
    p(index_end:index1, :, end) = p(index_end:index1, :, end) + p_fix;
end

end

function r = mergeiterpoly3to5(a, b)
% to merge two polymal only for <=3 order and only output order 1-5

[n, Na] = size(a);
Nb = size(b, 2);

if Na>3
    a = a(:, end-2:end);
elseif Na<3
    tmp = a;
    a = zeros(n, 3);
    a(:,end-Na+1:end) = tmp;
end

if Nb>3
    b = b(:,end-2:end);
elseif Nb<3
    tmp = b;
    b = zeros(n, 3);
    b(:, end-Nb+1:end) = tmp;
end

% I know
% f(r, x) = b1*b2*b3*a1^3*a2^3*a3^3*x^9 + 3*b1*b2*b3*a1^2*a2^3*a3^3*x^8 + 3*b1*b2*b3*a1^2*a2^2*a3^3*x^7 +
%           b2*b3*a1^2*a2^2*a3^2*x^6 + 3*b1*b2*b3*a1*a2^3*a3^3*x^7 + 6*b1*b2*b3*a1*a2^2*a3^3*x^6 + 2*b2*b3*a1*a2^2*a3^2*x^5 +
%           3*b1*b2*b3*a1*a2*a3^3*x^5 + 2*b2*b3*a1*a2*a3^2*x^4 + b3*a1*a2*a3*x^3 + b1*b2*b3*a2^3*a3^3*x^6 +
%           3*b1*b2*b3*a2^2*a3^3*x^5 + b2*b3*a2^2*a3^2*x^4 + 3*b1*b2*b3*a2*a3^3*x^4 + 2*b2*b3*a2*a3^2*x^3 + b3*a2*a3*x^2 +
%           b1*b2*b3*a3^3*x^3 + b2*b3*a3^2*x^2 + b3*a3*x

m = 5;
r = zeros(n , m);
% 1
r(:, m) = a(:,3).*b(:,3);
% 2
c2 = b(:,2).*a(:,3) + a(:,2);
r(:, m-1) = c2;
% 3
c3 = b(:,1).*b(:,2).*a(:,3).^2 + 2.*b(:,2).*a(:,2).*a(:,3) + a(:,1).*a(:,2);
r(:, m-2) = c3./c2;
% 4
c4 = a(:,2).*a(:,3).*b(:,2).*(2.*a(:,1) + a(:,2) + 3.*a(:,3).*b(:,1));
r(:, m-3) = c4./c3;
% 5
c5 = a(:,2).*a(:,3).*b(:,2).*(2.*a(:,1).*a(:,2) + 3.*a(:,1).*a(:,3).*b(:,1) + 3.*a(:,2).*a(:,3).*b(:,1));
r(:, m-4) = c5./c4;

% skip nan
r(~isfinite(r)) = 0;
s = [abs(r(:,1:m-1))>0.5 false(n, 1)];
r(s) = 0;

end
