function corrtable = collimatedcorr(corrtable, corrname, detector)
% collimator exposure of calibration tables
% corrtable = collimatedcorr(corrtable, corrname, detector);
% I know the detector has been slice merged

% max effective slice index
if isfield(corrtable, 'endslice')
    N = max(detector.endslice, corrtable.endslice);
else
    N = detector.endslice;
end

% get slicezebra
if isfield(detector, 'slicezebra')
    slicezebra = detector.slicezebra;
else
    slicezebra = false;
end

% slice number
if isfield(corrtable, 'slicenumber')
    corrslicenum = corrtable.slicenumber;
elseif isfield(corrtable, 'endslice')
    corrslicenum = corrtable.endslice - corrtable.startslice + 1;
else
    corrslicenum = detector.Nslice;
end
% NOTE: corrslicenum is not always equal to corrtable.Nslice
if isfield(corrtable, 'slicemerge') && any(corrtable.slicemerge)
	corrslicemerge = corrtable.slicemerge;
elseif isfield(corrtable, 'mergescale') && corrtable.mergescale>0
    corrslicemerge = repmat(1 : corrslicenum/corrtable.mergescale, corrtable.mergescale, 1);
    if slicezebra
        if corrslicenum/corrtable.mergescale/2 ~= floor(corrslicenum/corrtable.mergescale/2)
            error('The corrslicenum/mergescale shall not be odd while slicezebra!');
        end
        corrslicemerge = permute(reshape(corrslicemerge, corrtable.mergescale, 2, []), [2 1 3]);
    end
    corrslicemerge = corrslicemerge(:)';
else
    corrslicemerge = 1:corrslicenum;
end

if isfield(corrtable, 'Nslice')
    Nslice = corrtable.Nslice;
elseif isfield(corrtable, 'mergescale')
    Nslice = corrslicenum/corrtable.mergescale;
else
    Nslice = corrslicenum;
end

if Nslice == detector.Nslice
    % simple case
    slicemap = (1:Nslice)';
elseif Nslice == 1
    % slice independent
    slicemap = 1;
else
    % to mapping the index
    indexbase = zeros(N, 1);
    indexbase(corrtable.startslice : corrtable.endslice) = corrslicemerge;
    indexbase = indexbase(detector.startslice : detector.endslice);
    slicemap = zeros(Nslice, 1);
    slicemap(indexbase) = detector.slicemerge;
end

Nmergedslice = Nslice;
switch corrname
    case 'air'
        [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, detector.Npixel, Nslice, slicemap, 'mean');
    case 'beamharden'
        [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, detector.Npixel, Nslice, slicemap, 'mean');
        if isfield(corrtable, 'airrate')
            [corrtable.airrate, ~] = detectorslicemerge(corrtable.airrate, detector.Npixel, Nslice, slicemap, 'mean');
        end
    case {'boneharden', 'iteration'}
        if Nslice > 1
            [corrtable.effbeamfilter, Nmergedslice] = detectorslicemerge(corrtable.effbeamfilter, detector.Npixel, Nslice, slicemap, 'mean');
            [corrtable.curvematrix, ~] = detectorslicemerge(corrtable.curvematrix, 1, Nslice, slicemap, 'mean');
        else
            % I know in slice independent method of bone-harden, the Nslice is 1
            Nmergedslice = Nslice;
        end
    case 'crosstalk'
        [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, detector.Npixel, Nslice, slicemap, 'mean');
    case 'nonlinear'
        [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, detector.Npixel, Nslice, slicemap, 'mean');
    case 'offfocal'
        if isfield(corrtable, 'airrate')
            [corrtable.airrate, Nmergedslice] = detectorslicemerge(corrtable.airrate, detector.Npixel, Nslice, slicemap, 'mean');
        end
    case 'idealwater'
        % not support
        % [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, detector.Npixel, Nslice, slicemap, 'mean');
        % [corrtable.indexrange, ~] = detectorslicemerge(corrtable.indexrange, 2, Nslice, slicemap, 'roundmean');
    case 'hounsfield'
        [corrtable.main, Nmergedslice] = detectorslicemerge(corrtable.main, 1, Nslice, slicemap, 'mean');
    otherwise
        % do nothing
        1;
end
corrtable.Nslice = Nmergedslice;

corrtable.startslice = detector.startslice;
corrtable.endslice = detector.endslice;
corrtable.mergescale = detector.mergescale;
corrtable.slicemerge = detector.slicemerge;
    
end