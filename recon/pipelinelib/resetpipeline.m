function [dataflow, prmflow] = resetpipeline(dataflow, prmflow, skipkey)
% reset the dataflow and prmflow

if nargin < 3
    skipkey = {'backup', 'debug'};
end

dataflow = rmfield(dataflow, setdiff(fieldnames(dataflow), skipkey));
prmflow = rmfield(prmflow, setdiff(fieldnames(prmflow), skipkey));

end