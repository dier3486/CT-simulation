function u = LaplacedTV1D(img0, mu, lambda, laplace, u0, DIM, Crange, Niter, tol)
% TV + Laplace
% u = LaplacedTV1D(img0, mu, lambda, laplace, u0, DIM, Crange, Niter, tol)
% or u = LaplacedTV1D(f0, mu, lambda, laplace);
% typicaly, img0 is around 1000 HF, mu=0.1~1, lambda<mu/4, laplace=0~1

% abandoned

if nargin<5
    u0 = [];
end
if nargin<6 || isempty(DIM)
    DIM = 1;
end
if nargin<7 || isempty(Crange)
    Crange = [-inf inf];
    % Crange = 1000+[-100 100];
end
if nargin<8 || isempty(Niter)
    Niter = 100;
end
if nargin<9 || isempty(tol)
    tol = 1e-2;
end

dimindex = 1 : ndims(img0);
dimindex = [DIM dimindex(dimindex~=DIM)];
img0 = permute(img0, dimindex);
if ~isempty(u0)
    u0 = permute(u0, dimindex);
end

Cl = lambda / mu;
u = BregmanTV(img0, mu, Cl, u0, [], DIM = "1D", Crange = Crange, MaxIter = Niter, tol = tol, ...
    BoudaryCondX = "oddextrap", Kinetic = "Laplace", KineticCoeff = laplace);

u = ipermute(u, dimindex);

end