function bincfg = clearbincfg(bincfg, Sorig, Sprev, Scurr, Snext)
% subfucntion only used in packstruct.m
% bincfg = clearbincfg(bincfg, S)

% is it cleared?
if clearedcheck(bincfg)
    return;
end

% first call
if nargin < 3
    Sprev = [];
end
if nargin < 4
    Scurr = [];
end
if nargin < 5
    Snext = Sorig;
end

% initial offset
offset_cur = 0;

% repeat 
if isscalar(bincfg) && isfield(bincfg, 'repeat')
    bincfg.repeat = decodenumber(bincfg.repeat, Scurr, Sprev, Sorig);
    % repeat the bincfg
    if bincfg.repeat > 1
        bincfg = repmat(bincfg, 1, bincfg.repeat);
    end
end
% to repeat
if ~isscalar(bincfg)
    % kill the bincfg.repeat
    if isfield(bincfg, 'repeat')
        bincfg = rmfield(bincfg, 'repeat');
    end
    % call repeating recurse
    for ii = 1 : length(bincfg)
        if iscell(Snext)
            bincfg(ii) = clearbincfg2(bincfg(ii), Sorig, Sprev, Scurr, Snext{ii});
        elseif size(Snext, 2) > 1
            bincfg(ii) = clearbincfg2(bincfg(ii), Sorig, Sprev, Scurr, Snext(:, ii));
        else
            bincfg(ii) = clearbincfg2(bincfg(ii), Sorig, Sprev, Scurr, Snext(ii));
        end
        % offset
        if ~isavail(bincfg(ii).offset) || (ii > 1 && bincfg(ii).offset <= bincfg(ii-1).offset)
            % fool-proofing
            bincfg(ii).offset = offset_cur;
        end
        offset_cur = double(bincfg(ii).offset) + double(bincfg(ii).size) * double(bincfg(ii).number);
    end
    return;
end

% offset
if isfield(bincfg, 'offset')
    bincfg.offset = decodenumber(bincfg.offset, Scurr, Sprev, Sorig);
else
    bincfg.offset = [];
end
if ~isavail(bincfg.offset)
    bincfg.offset = [];
end
% class
if isfield(bincfg, 'class')
    bincfg.class = decodenumber(bincfg.class, Scurr, Sprev, Sorig);
else
    bincfg.class = '';
end
% size
if isfield(bincfg, 'size')
    bincfg.size = decodenumber(bincfg.size, Scurr, Sprev, Sorig);
else
    bincfg.size = nan;
end
% get size from class
if ~isavail(bincfg.size)
    bincfg.size = classsize(lower(bincfg.class));
    % I know the classsize of struct is nan.
end
% number
if isfield(bincfg, 'number')
    bincfg.number = decodenumber(bincfg.number, Scurr, Sprev, Sorig);
else
    bincfg.number = nan;
end

% the fieldnames of bincfg
cfgfields = setdiff(fieldnames(bincfg), {'repeat', 'offset', 'class', 'size', 'number'}, 'stable');

for field_ii = cfgfields'
    % only for struct
    if ~isstruct(bincfg.(field_ii{1}))
        continue;
    end
    % % the repeat and struct vector can not coexist
    % if ~isscalar(bincfg.(field_ii{1}))
    %     [bincfg.(field_ii{1})(:).repeat] = deal(1);
    % end
    
    % the next Snext, ok
    if isfield(Snext, field_ii{1}) && isstruct(Snext(1).(field_ii{1}))
        nextSnext = Snext(1).(field_ii{1});
    else
        nextSnext = [];
    end
    % to recurse    
    bincfg.(field_ii{1}) = clearbincfg(bincfg.(field_ii{1}), Sorig, Scurr, Snext, nextSnext);
    % offset
    offset_cur = double(bincfg.(field_ii{1})(end).offset) + ...
        double(bincfg.(field_ii{1})(end).size) * double(bincfg.(field_ii{1})(end).number);
end

if ~isavail(bincfg.size)
    bincfg.size = offset_cur;
end
if ~isavail(bincfg.number)
    bincfg.number = length(Scurr(:));
end


end


function r = clearedcheck(bincfg)

if ~isscalar(bincfg)
    for ii = 1 : length(bincfg)
        r = clearedcheck(bincfg(ii));
        if ~r
            return;
        end
    end
end

r = isclean(bincfg, 'offset');
if ~r
    return;
end

r = isclean(bincfg, 'size');
if ~r
    return;
end

r = isclean(bincfg, 'number');
if ~r
    return;
end

if ~isfield(bincfg, 'class') || classsize(bincfg.class)==0
    r = false;
    return;
end

if isfield(bincfg, 'repeat')
    if isnumeric(bincfg.repeat) && isavail(bincfg.repeat)
        if bincfg.repeat > 1
            r = false;
        end
    else
        r = false;
    end
end
if ~r
    return;
end

% to recurse
cfgfields = setdiff(fieldnames(bincfg), {'repeat', 'offset', 'class', 'size', 'number'}, 'stable');
for ifield = cfgfields'
    r = clearedcheck(bincfg.(ifield{1}));
    if ~r
        return;
    end
end

end

function r = isclean(bincfg, field)

r = isfield(bincfg, field) && isnumeric(bincfg.(field)) && isavail(bincfg.(field));

end