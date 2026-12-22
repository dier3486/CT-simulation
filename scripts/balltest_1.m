SID = 75;
SDD = 1500;
IDD = SDD - SID;

R = 10;
t0 = 0.1;
z1 = 5.1;

x0 = 0.1;
% y0 = -0.5;
z0 = 0 + 0.7;

x2 = 0 + 0.3;
% y2 = 1.1;
% z2 = 0;

% alpha = 0.05;
theta = 0.03;

c0 = [SID, IDD];
% u1 = [R,t0,z1,x0,y0,z0,x2,y2,theta];
u1 = [R,t0,z1,x0, z0, x2, theta];

Nt = 400;
t = (0:Nt-1)'.*(pi*2/Nt);

% y0 = y0 - SID;
% y2 = y2 + IDD;
% 
% x1 = cos(t+t0).*R;
% y1 = sin(t+t0).*R;
% 
% z = ((y1-y0).*z0 + (y2 - y0).*(z1-z0)) ./ ...
%     ((y1-y0) + (z1-z0).*tan(alpha));
% 
% x = (z-z0)./(z1-z0).*(x1-x0) + x0 - x2;
% 
% z = z.*cos(alpha);
% 
% xz = [x z]*[cos(theta) -sin(theta); sin(theta) cos(theta)];


xz1 = ballproject(t, c0, u1);

u0 = u1.*0;
u0(3) = 5.0;

[pfit, ~, ~, exitflag] = lsqnonlin(@(x) ballproject(t, c0, x) - xz1, u0);

xz2 = ballproject(t, c0, pfit);

function xz = ballproject(t, c0, u)
[SID, IDD] = tac(c0);
% [R,t0,z1,x0,y0,z0,x2,y2,theta] = tac(u);

[R,t0,z1,x0,z0,x2 ,theta] = tac(u);
alpha =0;

% y0 = y0 - SID;
% y2 = y2 + IDD;

y0 = - SID;
y2 = IDD;

x1 = cos(t+t0).*R;
y1 = sin(t+t0).*R;

% z = ((y1-y0).*z0 + (y2 - y0).*(z1-z0)) ./ ...
%     ((y1-y0) + (z1-z0).*tan(alpha));

z = z0 + (y2 - y0).*(z1-z0)./(y1-y0);

x = (z-z0)./(z1-z0).*(x1-x0) + x0 - x2;

z = z.*cos(alpha);

xz = [x z]*[cos(theta) -sin(theta); sin(theta) cos(theta)];

end