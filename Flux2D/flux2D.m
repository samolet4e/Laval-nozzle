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

% ksi = const faces
c_ksi = zeros(I,J-1,2); n_ksi = c_ksi; ds_ksi = zeros(I,J-1);
for i = 1:I
  for j = 1:J-1

    dx = X(i,j+1) - X(i,j);
    dy = Y(i,j+1) - Y(i,j);
    ds_ksi(i,j) = sqrt(dx^2 + dy^2);
    n_ksi(i,j,:) = [dy,-dx]/ds_ksi(i,j);
    c_ksi(i,j,:) = [(X(i,j+1) + X(i,j))/2.,(Y(i,j+1) + Y(i,j))/2.];

  endfor
endfor

h = quiver(c_ksi(:,:,1),c_ksi(:,:,2),n_ksi(:,:,1),n_ksi(:,:,2));
set(h,'maxheadsize',0.125,'autoscale','on','autoscalefactor',0.25);

% eta = const faces
c_eta = zeros(I-1,J,2); n_eta = c_eta; ds_eta = zeros(I-1,J);
for i = 1:I-1
  for j = 1:J

    dx = X(i+1,j) - X(i,j);
    dy = Y(i+1,j) - Y(i,j);
    ds_eta(i,j) = sqrt(dx^2 + dy^2);
    n_eta(i,j,:) = [-dy,dx]/ds_eta(i,j);
    c_eta(i,j,:) = [(X(i+1,j) + X(i,j))/2.,(Y(i+1,j) + Y(i,j))/2.];

  endfor
endfor

h = quiver(c_eta(:,:,1),c_eta(:,:,2),n_eta(:,:,1),n_eta(:,:,2));
set(h,'maxheadsize',0.125,'autoscale','on','autoscalefactor',0.25);

% Finite volumes
O = zeros(I-1,J-1);
for i = 1:I-1
  for j = 1:J-1

    x1 = X(i,j); x2 = X(i+1,j); x3 = X(i+1,j+1); x4 = X(i,j+1);
    y1 = Y(i,j); y2 = Y(i+1,j); y3 = Y(i+1,j+1); y4 = Y(i,j+1);

    % Shoelace formula
    O(i,j) = 0.5*abs(x1*y2 + x2*y3 + x3*y4 + x4*y1 - y1*x2 - y2*x3 - y3*x4 - y4*x1);

  endfor
endfor

% Cell centroid
Xc = 0.25*(X(1:end-1, 1:end-1) + X(1:end-1, 2:end) + ...
           X(2:end, 1:end-1)   + X(2:end, 2:end));
Yc = 0.25*(Y(1:end-1, 1:end-1) + Y(1:end-1, 2:end) + ...
           Y(2:end, 1:end-1)   + Y(2:end, 2:end));

% Primitive variables
rho = zeros(I-1,J-1);
u   = zeros(I-1,J-1);
v   = zeros(I-1,J-1);
p   = zeros(I-1,J-1);

for i = 1:I-1
  for j = 1:J-1

    if (Xc(i,j) < Lx/2)
      rho(i,j) = 1.;
        p(i,j) = 1.;
    else
      rho(i,j) = 0.125;
        p(i,j) = 0.1;
    endif

  endfor
endfor

% Conservative variables
Q1 = rho;
Q2 = rho.*u;
Q3 = rho.*v;
k = 1.4;
Q4 = p/(k - 1.) + 0.5*rho.*(u.^2 + v.^2);

% Physical and simulation parameters
t = 0.;
t_end = 1.5;
CFL = 4.;
scaleCubic = min(min(O)); scaleLinear = Lx/(I-1) + Ly/(J-1);

while (t < t_end)

  % Primitive variables
  rho = Q1;
  u   = Q2./rho;
  v   = Q3./rho;
  p   = (k - 1.)*(Q4 - 0.5.*rho.*(u.^2 + v.^2));
  a   = sqrt(k*p./rho);

  % Estimate time step via CFL condition
  max_speed = max(max(sqrt(u.^2 + v.^2) + a));
  dt = CFL*scaleCubic/(max_speed*scaleLinear);
  if t + dt > t_end
    dt = t_end - t;
  endif
%{
  % Third-order strong stability preserving Runge–Kutta (SSPRK3) scheme
  Q1n = Q1;
  Q2n = Q2;
  Q3n = Q3;
  Q4n = Q4;

  [R1,R2,R3,R4] = computeResiduals(Q1,Q2,Q3,Q4,n_ksi,n_eta,ds_ksi,ds_eta,k,I,J);

  Q1 = Q1n - (dt./O).*R1;
  Q2 = Q2n - (dt./O).*R2;
  Q3 = Q3n - (dt./O).*R3;
  Q4 = Q4n - (dt./O).*R4;

  [R1,R2,R3,R4] = computeResiduals(Q1,Q2,Q3,Q4,n_ksi,n_eta,ds_ksi,ds_eta,k,I,J);

  Q1 = 0.75*Q1n + 0.25*(Q1 - (dt./O).*R1);
  Q2 = 0.75*Q2n + 0.25*(Q2 - (dt./O).*R2);
  Q3 = 0.75*Q3n + 0.25*(Q3 - (dt./O).*R3);
  Q4 = 0.75*Q4n + 0.25*(Q4 - (dt./O).*R4);

  [R1,R2,R3,R4] = computeResiduals(Q1,Q2,Q3,Q4,n_ksi,n_eta,ds_ksi,ds_eta,k,I,J);

  Q1 = (1/3)*Q1n + (2/3)*(Q1 - (dt./O).*R1);
  Q2 = (1/3)*Q2n + (2/3)*(Q2 - (dt./O).*R2);
  Q3 = (1/3)*Q3n + (2/3)*(Q3 - (dt./O).*R3);
  Q4 = (1/3)*Q4n + (2/3)*(Q4 - (dt./O).*R4);
%}
  [R1,R2,R3,R4] = computeResiduals(Q1,Q2,Q3,Q4,n_ksi,n_eta,ds_ksi,ds_eta,k,I,J);

  % Explicit Time Update (Euler Forward)
  Q1 = Q1 - (dt./O).*R1;
  Q2 = Q2 - (dt./O).*R2;
  Q3 = Q3 - (dt./O).*R3;
  Q4 = Q4 - (dt./O).*R4;

  % Zero residuals here!
%  R1(:,:) = 0.; R2(:,:) = 0.; R3(:,:) = 0.; R4(:,:) = 0.;

  disp(t);
  t += dt;
endwhile

% Visualize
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
for i = 1:I-1
    for j = 1:J-1

        _X = [X(i,j), X(i+1,j), X(i+1,j+1), X(i,j+1)];
        _Y = [Y(i,j), Y(i+1,j), Y(i+1,j+1), Y(i,j+1)];

        patch(_X, _Y, rho(i,j), 'EdgeColor','none');

    end
end

axis equal
grid on
colorbar
colormap turbo

figure(3);
plot(Xc(:,floor(J/2)),rho(:,floor(J/2)),'b-o','LineWidth',1.5);
grid on

