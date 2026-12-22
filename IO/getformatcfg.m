function cfg = getformatcfg(filename, IOstandard)
% get the format configure by filename
%   cfg = getformatcfg(filename, IOstandard);
% actually it is
%   cfg = crossreferenceconfig(readcfgfile(cfgmatchrule(filename, IOstandard)), IOstandard);
% match, read and cross-reference

if nargin<2
    IOstandard = '';
end

cfg = crossreferenceconfig(readcfgfile(cfgmatchrule(filename, IOstandard)), IOstandard);

end