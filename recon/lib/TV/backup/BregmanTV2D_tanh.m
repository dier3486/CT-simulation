function u = BregmanTV2D_tanh(img0, mu, lambda, u0, Crange, Niter, tol)
% Split Bregman method (not) for tanh-variant TV

% abandoned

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

Cl = lambda / mu;
u = BregmanTV(img0, mu, Cl, u0, [], DIM = "2D", Crange = Crange, MaxIter = Niter, tol = tol, ...
    Pursmit = "tanh", PursmitCoeff = [1e-3, 0.05], BoudaryCondX = "clamp", BoudaryCondY = "clamp");

end