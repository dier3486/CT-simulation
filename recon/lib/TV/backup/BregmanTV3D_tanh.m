function [u, b] = BregmanTV3D_tanh(img0, mu, lambda, u0, Crange, Niter, tol, Zbalance, tanhSigma, tanhC)
% Split Bregman method for 3D TV
% u = BregmanTV3D_tanh(f0, mu, lambda, u0, Crange, Niter, tol);
% or u = BregmanTV3D(f0, mu, lambda);
% typicaly, img0 is around 1000 HF, mu=0.1~1, lambda<mu/4


if nargin<4
    u0 = [];
end
if nargin<5 || isempty(Crange)
    Crange = [-inf inf];
    % Crange = 1000+[-100 100];
end
if nargin<6 || isempty(Niter)
    Niter = 100;
end
if nargin<7 || isempty(tol)
    tol = 1e-2;
end
if nargin<8 || isempty(Zbalance)
    Zbalance = 1.0;
end
if nargin<9 || isempty(tanhSigma)
    tanhSigma = 1e-2;
    tanhC = 2.0;
end

Cl = lambda / mu;
[u, b] = BregmanTV(img0, mu, Cl, u0, [], DIM = "3D", Crange = Crange, MaxIter = Niter, tol = tol, ...
    Balance = [1 1 Zbalance], Pursmit = "tanh", PursmitCoeff = [tanhSigma, tanhC], ...
    BoudaryCondX = "mirror", BoudaryCondY = "mirror", BoudaryCondZ = "mirror");

end