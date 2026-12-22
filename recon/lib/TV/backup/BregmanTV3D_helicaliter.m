function [u, b] = BregmanTV3D_helicaliter(u, mu, Cl, b0, Crange, Niter, tol, Zbalance)
% Split Bregman method for 3D TV, tmp version for helical iteration recon
% [u, b] = BregmanTV3D_helicaliter(u, mu, Cl, b0, Crange, Niter, tol, Zbalance)
% or u = BregmanTV3D_axialiter(u, mu, Cl);
% where u was u + iGu
% the Cl is lambda./mu
% typicaly, img0 is around 1000 HF, mu=0.1~1, lambda<mu/4

% abandoned, all the BregmanTV* shall go to BregmanTV.m by options

if nargin<4
    b0 = [];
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

if isreal(u)
    u = u + u.*1i;
end

[u_out, b] = BregmanTV(real(u), mu, Cl, imag(u), b0, DIM = "3D", Crange = Crange, MaxIter = Niter, tol = tol, ...
    Balance = [1 1 Zbalance], BoudaryCondX = "mirror", BoudaryCondY = "mirror", BoudaryCondZ = "mirror", ...
    LeftBoundary = true, LeftDim = 3);

u = complex(real(u), u_out);

end