% function cfg = reconfgfillup(cfgfile, outputfile, level)
% fill up a recon configure file and output in json

% if nargin < 3
%     level = 1;
% end

% test
cfgfile = "Y:\data\WY\CT31#3\recon_conveyor_1.json";
level = 1;


reconcfg = readcfgfile(cfgfile);

reconcfg_ini = reconcfg;

% series
if ~iscell(reconcfg.recon)
    reconcfg.recon = num2cell(reconcfg.recon);
end
Nseries = length(reconcfg.recon);

% who am I
rootpath = fileparts(which('CTrecon'));

% clean path
reconcfg = cleanpath(reconcfg, rootpath, 'path');
reconcfg.path.rootpath = rootpath;
% copy the path to recon{ii}
for ii = 1:Nseries
    reconcfg.recon{ii}.path = reconcfg.path;
end

% ini outputs
dataflow = struct();
prmflow = struct();


status_ini = initialstatus(reconcfg.recon);

for iseries = 1:Nseries
    % initial status
    status = status_ini;
    status.seriesindex = iseries;

    [dataflow, prmflow, status] = reconinitial(dataflow, prmflow, status);

    [prmflow, status] = loadcalitables(prmflow, status);

    if level > 0
        for ifield = fieldnames(prmflow.pipe)'
            if isfield(reconcfg.recon{iseries}.pipe, ifield)
                node = ifield{1};
                if isfield(prmflow.pipe.(node), 'corr')
                    reconcfg.recon{iseries}.pipe.(node).corr = prmflow.pipe.(node).corr;
                end
            end
        end
    end

end

% end