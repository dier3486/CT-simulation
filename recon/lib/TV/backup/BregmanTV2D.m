function [u, delta] = BregmanTV2D(img0, mu, Cl, u0, Crange, Niter, tol)
% Split Bregman method for TV
% u = BregmanTV2D(img0, mu, Cl, u0, Crange, Niter, tol)
% or u = BregmanTV2D(f0, mu, Cl);
% the Cl is lambda./mu
% typicaly, img0 is around 1000 HF, mu=0.1~1, lambda<mu/4

% abandoned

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

[u, ~, delta] = BregmanTV(img0, mu, Cl, u0, [], DIM = "2D", Crange = Crange, MaxIter = Niter, tol = tol, ...
    BoudaryCondX = "clamp", BoudaryCondY = "clamp");