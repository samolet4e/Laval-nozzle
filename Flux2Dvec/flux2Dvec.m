clear all; close all;

I = 61; J = 21;
Lx = 3.; Ly = 1.;
[X,Y] = Laval(I,J,Lx,Ly);
%{
I = 301; J = 91;
Lx = 1.; Ly = 0.25;
x = linspace(0,Lx,I);
y = linspace(0,Ly,J);
[X,Y] = meshgrid(x,y);
X = X'; Y = Y';
%}
figure(1);
plot(X,Y,'k-');
hold on;
plot(X',Y','k*-');
grid on;
axis equal

% Cell centroid
Xc = 0.25*(X(1:I-1,1:J-1) + X(1:I-1,2:J) + X(2:I,1:J-1) + X(2:I,2:J));
Yc = 0.25*(Y(1:I-1,1:J-1) + Y(1:I-1,2:J) + Y(2:I,1:J-1) + Y(2:I,2:J));

% Finite volumes
x1 = X(1:I-1,1:J-1); x2 = X(2:I,1:J-1); x3 = X(2:I,2:J); x4 = X(1:I-1,2:J);
y1 = Y(1:I-1,1:J-1); y2 = Y(2:I,1:J-1); y3 = Y(2:I,2:J); y4 = Y(1:I-1,2:J);
% Shoelace formula
O = 0.5*abs(x1.*y2 + x2.*y3 + x3.*y4 + x4.*y1 - y1.*x2 - y2.*x3 - y3.*x4 - y4.*x1);

% ksi = const faces
dx = X(1:I,2:J) - X(1:I,1:J-1);
dy = Y(1:I,2:J) - Y(1:I,1:J-1);
ds_ksi = sqrt(dx.^2 + dy.^2);
nx_ksi = dy./ds_ksi; ny_ksi = -dx./ds_ksi;
cx_ksi = (X(1:I,2:J) + X(1:I,1:J-1))/2.; cy_ksi = (Y(1:I,2:J) + Y(1:I,1:J-1))/2.;

h = quiver(cx_ksi,cy_ksi,nx_ksi,ny_ksi);
set(h,'maxheadsize',0.125,'autoscale','on','autoscalefactor',0.25);

% eta = const faces
dx = X(2:I,1:J) - X(1:I-1,1:J);
dy = Y(2:I,1:J) - Y(1:I-1,1:J);
ds_eta = sqrt(dx.^2 + dy.^2);
nx_eta = -dy./ds_eta; ny_eta = dx./ds_eta;
cx_eta = (X(2:I,1:J) + X(1:I-1,1:J))/2.; cy_eta = (Y(2:I,1:J) + Y(1:I-1,1:J))/2.;

h = quiver(cx_eta,cy_eta,nx_eta,ny_eta);
set(h,'maxheadsize',0.125,'autoscale','on','autoscalefactor',0.25);

% Initial Conditions
rho = zeros(I-1,J-1);
u   = zeros(I-1,J-1);
v   = zeros(I-1,J-1);
p   = zeros(I-1,J-1);

rho(Xc <  Lx/2.) = 1.;
rho(Xc >= Lx/2.) = 0.125;
p(Xc <  Lx/2.) = 1.;
p(Xc >= Lx/2.) = 0.1;

% Physical and simulation parameters
k = 1.4;
CFL = 4.;
t = 0.;
t_end = 1.5;
scaleCubic = min(min(O)); scaleLinear = Lx/(I-1) + Ly/(J-1);

% Conservative variables
Q1 = rho;
Q2 = rho.*u;
Q3 = rho.*v;
Q4 = p/(k - 1.) + 0.5*rho.*(u.^2 + v.^2);

% Main loop
while (t < t_end)

  % Primitive variables
  rho = Q1;
  u   = Q2./rho;
  v   = Q3./rho;
  E   = Q1./rho;
  p   = (k - 1.)*(Q4 - 0.5*rho.*(u.^2 + v.^2));
  a   = sqrt(k*p./rho);

  % Adaptive time step
  max_speed = max(max(sqrt(u.^2 + v.^2) + a));
  dt = CFL*scaleCubic/(max_speed*scaleLinear);
  if t + dt > t_end, dt = t_end - t; end

  % Residuals
  [R1,R2,R3,R4] = computeResidualsVec(Q1,Q2,Q3,Q4,nx_ksi,ny_ksi,nx_eta,ny_eta,ds_ksi,ds_eta,k,I,J);

  % Explicit Time Update (Euler Forward)
  Q1 = Q1 - (dt./O).*R1;
  Q2 = Q2 - (dt./O).*R2;
  Q3 = Q3 - (dt./O).*R3;
  Q4 = Q4 - (dt./O).*R4;

  disp(t);
  t += dt;
endwhile

% Visualize
rho = Q1;
u = Q2./rho;
v = Q3./rho;
E = Q4./rho;
p = (k - 1.)*(rho.*E - 0.5.*rho.*(u.^2 + v.^2));
V = sqrt(u.^2 + v.^2);
a = sqrt(k*p./rho);

figure(2);
hold on
title('Density distribution');

XV = [
    X(1:I-1,1:J-1)(:), ...
    X(2:I,  1:J-1)(:), ...
    X(2:I,  2:J  )(:), ...
    X(1:I-1,2:J  )(:)
];

YV = [
    Y(1:I-1,1:J-1)(:), ...
    Y(2:I,  1:J-1)(:), ...
    Y(2:I,  2:J  )(:), ...
    Y(1:I-1,2:J  )(:)
];

CV = Q1(1:I-1,1:J-1)(:);

patch(XV.',YV.',CV.','EdgeColor','none');

axis equal
grid on
colorbar
colormap turbo
%brighten(-0.5);

figure(3);
plot(Xc(:,floor(J/2)),rho(:,floor(J/2)),'b-o','LineWidth',1.5);
title('Density along tube axis');
grid on

