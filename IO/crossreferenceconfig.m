function cfg = crossreferenceconfig(cfg, cfgpath, warnonoff)

if nargin<3
    warnonoff = true;
end

cfgfields = fieldnames(cfg)';

for ifield = cfgfields
    if ~isstruct(cfg.(ifield{1}))
        continue;
    end
    if isfield(cfg.(ifield{1}), 'class') && strcmpi(cfg.(ifield{1}).class, 'Struct')
        if isfield(cfg.(ifield{1}), 'referencecfg')
            referencecfg = cfg.(ifield{1}).referencecfg;
            cfg.(ifield{1}) = rmfield(cfg.(ifield{1}), 'referencecfg');
        else
            referencecfg = [];
        end
        if ~isempty(referencecfg)
            referencecfg = char(referencecfg);
            if isfile(referencecfg)
                % just read it 
                cfg_ifield = readcfgfile(referencecfg);
            else
                [~, ~, fileEXT] = fileparts(referencecfg);
                if isempty(fileEXT) || ~isempty(regexp(fileEXT, '^\.\d+$', 'once'))
                    % fill a default EXT
                    referencecfg = cat(2, referencecfg, '.bin');
                end

                cfgfile = cfgmatchrule(referencecfg, cfgpath);
                if isfile(cfgfile)
                    cfg_ifield = readcfgfile(cfgfile);
                elseif exist(cfgfile, 'file')
                    if warnonoff
                        warning('To load configure file in MATLAB search path! It might be unsafe.');
                    end
                    cfg_ifield = readcfgfile(cfgfile);
                else
                    error('Can not open the cfgfile %s!', referencecfg);
                end
            end
            cfg.(ifield{1}) = structmerge(cfg.(ifield{1}), cfg_ifield, true, true);
        end
    end
    % recurse
    cfg.(ifield{1}) = crossreferenceconfig(cfg.(ifield{1}), cfgpath, warnonoff);
end

end