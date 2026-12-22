function [dataflow, prmflow, status] = reconnode_multiaxialmeanprepare(dataflow, prmflow, status)
% prepare of mean multi-rotation of rawdata
% [dataflow, prmflow, status] = reconnode_multiaxialmeanprepare(dataflow, prmflow, status);

% reset parameters set in pipe
nodename = status.nodename;
nodeprm = prmflow.pipe.(nodename);

prmflow.pipe.(nodename).nominalnumber = prmflow.raw.Nviewprot;
prmflow.pipe.(nodename).viewskip = 0;
prmflow.pipe.(nodename).overshots = true;

% call datameanprepare
[dataflow, prmflow, status] = reconnode_datameanprepare(dataflow, prmflow, status);

end