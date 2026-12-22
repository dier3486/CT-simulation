function pipeOut = combinenodes(pipeIn)
% to 'combine' the pipeline configure with loopings
%   pipeOut = combinenodes(pipeIn);
% e.g. prmflow.pipe = combinenodes(prmflow.pipe);

pipenodes = fieldnames(pipeIn);
pipeOut = struct();

for ifield = pipenodes(:)'
    nodename_slip = regexp(ifield{1}, '_', 'split');
    currfields = fieldnames(pipeOut);
    Ncf = length(currfields);
    if strcmpi(nodename_slip{1}, 'loop')
        gotonode = pipeIn.(ifield{1}).goto;
        gotoindex = find(strcmp(gotonode, currfields), 1);
        if isempty(gotoindex)
            % to tolerance looped nodes
            % but we strongly suggest user to add the '_00' in the configure file, because which could be _00_00 or more _00s
            % in multi-loop nesting.
            gotoindex = find(strcmp([gotonode '_00'], currfields), 1);
            if isempty(gotoindex)
                continue;
            end
        end
        for ii = 0:pipeIn.(ifield{1}).times-1
            for jj = 0:Ncf-gotoindex
                newfname = [currfields{gotoindex+jj} sprintf('_%02d', ii)];
                pipeOut.(newfname) = pipeOut.(currfields{gotoindex+jj});
            end
        end
        pipeOut = rmfield(pipeOut, currfields(gotoindex : Ncf));
    else
        if isfield(pipeIn.(ifield{1}), 'loop')
            if pipeIn.(ifield{1}).loop > 0
                newfname = [ifield{1} '_00'];
                pipeOut.(newfname) = pipeIn.(ifield{1});
            end
            for ii = 1:pipeIn.(ifield{1}).loop-1
                newfname = [ifield{1} sprintf('_%02d', ii)];
                pipeOut.(newfname) = pipeIn.(ifield{1});
            end
        else
            pipeOut.(ifield{1}) = pipeIn.(ifield{1});
        end
    end
end

end