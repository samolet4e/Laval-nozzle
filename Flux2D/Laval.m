function [X,Y] = Laval(I,J,Lx,Ly)

  Ht = 0.25*Ly; % Throat height

  % Computational coordinates
  xi  = linspace(0,Lx,I);
  eta = linspace(0,1,J);

  % Stretching in eta (wall clustering)
  beta = 2.5; % Stretching factor (0 = uniform)
  etas = 0.5*(1 + tanh(beta*(eta-0.5))/tanh(beta/2));

  % Allocate arrays
  X = zeros(I,J);
  Y = zeros(I,J);

  % Generate mesh
  xt = Lx/2; % throat location
  Lh = Lx/2; % half-length of nozzle

  for i = 1:I

    x = xi(i);
%    H = Ht + (Ly-Ht)*(1 + cos(2*pi*x/Lx))/2;

    if abs(x-xt) <= Lh
      H = 0.5*(Ly+Ht) - 0.5*(Ly-Ht)*cos(pi*(x-xt)/Lh);
    else
      H = Ly;
    endif

    % Bottom and top walls
    yb = 0.5*(Ly - H);
    yt = 0.5*(Ly + H);

    for j = 1:J
      X(i,j) = x;
      % Boundary-fitted mapping
      Y(i,j) = yb + etas(j)*(yt-yb);
    endfor

  endfor
endfunction
%{
figure(1)
clf

plot(X,Y,'k')
hold on
plot(X',Y','k')

axis equal
grid on

xlabel('x')
ylabel('y')
title('Converging-Diverging Channel with Wall Clustering')
%}
