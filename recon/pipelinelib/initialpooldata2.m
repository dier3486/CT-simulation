function pool = initialpooldata2(pool, gpuDevice)
% to initial the pool.data

if ~(pool.poolsize>=0)
    return
end

for ii = 1 : length(pool.datafields)
    datafield = pool.datafields{ii};
    switch datafield
        case {'rawhead', 'imagehead'}
            pool.data.(datafield) = struct();
        case {'rawdata', 'image'}
            pool.data.([datafield '_datasize']) = pool.datasize;
            pool.data.([datafield '_databasis']) = pool.databasis;
            % initial the pool data
            switch pool.resourcetype
                case 'Matlab'
    %-------------->
    if gpuDevice > 0
        if pool.databasis==2
            % complex
            pool.data.(datafield) = complex(zeros(pool.datasize, pool.poolsize, 'single', 'gpuArray'));
        else % real or databasis>2
            pool.data.(datafield) = zeros(pool.datasize*pool.databasis, pool.poolsize, 'single', 'gpuArray');
        end
    else
        if pool.databasis==2
            % complex
            pool.data.(datafield) = complex(zeros(pool.datasize, pool.poolsize, 'single'));
        else % real or databasis>2
            pool.data.(datafield) = zeros(pool.datasize*pool.databasis, pool.poolsize, 'single');
        end
    end
    %-------------->
                case 'sharedC'
    %-------------->
    if gpuDevice > 0
        % CUDA
        datapoolsize = uint64(pool.datasize * pool.databasis * pool.poolsize * 4);
        if isfield(pool.data, datafield) && isa(pool.data.(datafield), 'lib.pointer')
            % free it before renew
            calllib('CUpipeline', 'cudaworkspaceFree', pool.data.(datafield));
        end
        pool.data.(datafield) = calllib('CUpipeline', 'cudaworkspaceNew', datapoolsize);
    else
        % lib.pointer
        pool.data.(datafield) = libpointer('singlePtr', zeros(pool.datasize*pool.databasis, pool.poolsize));
    end
    %-------------->
                otherwise
            end
            % end of switch the resourcetype
        case 'sparseimage'
            pool.data.image_datasize = pool.datasize;
            pool.data.image_databasis = pool.databasis;
            % initial the pool data
            switch resourcetype
                case 'Matlab'
    %-------------->
    if gpuDevice > 0
        if pool.databasis==2
            % complex
            pool.data.image = complex(zeros(pool.datasize, pool.poolsize, 'single', 'gpuArray'));
        else % rela or databasis>2
            pool.data.image = zeros(pool.datasize*pool.databasis, pool.poolsize, 'single', 'gpuArray');
        end
        pool.data.Sreconact = false(pool.datasize, pool.poolsize, 'gpuArray');
        % or to use CSR
        pool.data.CSR = zeros(pool.datasize, pool.poolsize, 'int32', 'gpuArray');
    else
        if pool.databasis==2
            % complex
            pool.data.image = complex(zeros(pool.datasize, pool.poolsize, 'single'));
        else % real or databasis>2
            pool.data.image = zeros(pool.datasize*pool.databasis, pool.poolsize, 'single');
        end
        % Sreconact
        pool.data.Sreconact = false(pool.datasize, pool.poolsize);
        % or to use CSR (mostly in deployment)
        pool.data.CSR = zeros(pool.datasize, pool.poolsize, 'int32');
    end
    %-------------->
                case 'sharedC'
    %-------------->
    if gpuDevice > 0
        % CUDA
        datapoolsize = uint64(pool.datasize * pool.databasis * pool.poolsize * 4);
        pool.data.image = calllib('CUpipeline', 'cudaworkspaceNew', datapoolsize); % single
        SSRsize = uint64(pool.datasize * pool.poolsize);
        pool.data.Sreconact =  calllib('CUpipeline', 'cudaworkspaceNew', SSRsize); % uint8
        pool.data.CSR = calllib('CUpipeline', 'cudaworkspaceNew', SSRsize * 4); % int32
    else
        % lib.pointer
        pool.data.image = libpointer('singlePtr', zeros(pool.datasize*pool.databasis, pool.poolsize));
        pool.data.Sreconact =  libpointer('uint8Ptr', false(pool.datasize, pool.poolsize));
        pool.data.Sreconact =  libpointer('int32Ptr', false(pool.datasize, pool.poolsize));
    end
    %-------------->
                otherwise
            end
            % end of switch resourcetype
        otherwise
    end
    % end of switch datafield
end
% end of looping the datafields

end
