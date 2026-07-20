function [R1,R2,R3,R4] = computeResiduals(Q1,Q2,Q3,Q4,...
                                n_ksi,n_eta,...
                                ds_ksi,ds_eta,...
                                k,I,J)

  % Primitive variables
  rho = Q1;
  u   = Q2./rho;
  v   = Q3./rho;
  p   = (k - 1.)*(Q4 - 0.5.*rho.*(u.^2 + v.^2));
%  a   = sqrt(k*p./rho);

  % Residuals
  R1 = zeros(I-1,J-1);
  R2 = zeros(I-1,J-1);
  R3 = zeros(I-1,J-1);
  R4 = zeros(I-1,J-1);

  % ksi faces
  for i = 1:I
    for j = 1:J-1

      nx = n_ksi(i,j,1); % normal pointing right (+x)
      ny = n_ksi(i,j,2);

      if (i == 1) % transmissive BC
        rhoR = rho(i,j); uR = u(i,j); vR = v(i,j); pR = p(i,j); ER = Q4(i,j);
        rhoL = rhoR; uL = uR; vL = vR; pL = pR; EL = ER;
      elseif (i == I) % transmissive BC
        rhoL = rho(i-1,j); uL = u(i-1,j); vL = v(i-1,j); pL = p(i-1,j); EL = Q4(i-1,j);
        rhoR = rhoL; uR = uL; vR = vL; pR = pL; ER = EL;
      else
        rhoL = rho(i-1,j); uL = u(i-1,j); vL = v(i-1,j); pL = p(i-1,j); EL = Q4(i-1,j);
        rhoR = rho(i,j); uR = u(i,j); vR = v(i,j); pR = p(i,j); ER = Q4(i,j);
      endif

      % sound speeds
      aL = sqrt(k*pL/rhoL);
      aR = sqrt(k*pR/rhoR);

      % physical fluxes
      FL = flux(rhoL, uL, vL, pL, EL, nx, ny);
      FR = flux(rhoR, uR, vR, pR, ER, nx, ny);

      % Rusanov max wave speed dissipation coefficient
      lambda = max(abs(uL*nx + vL*ny) + aL, abs(uR*nx + vR*ny) + aR);

      % Rusanov flux
      F = 0.5*(FL + FR) - 0.5*lambda*[rhoR - rhoL, rhoR*uR - rhoL*uL, rhoR*vR - rhoL*vL, ER - EL];

      % Update residuals
      if (i > 1)

        R1(i-1,j) += F(1)*ds_ksi(i,j);
        R2(i-1,j) += F(2)*ds_ksi(i,j);
        R3(i-1,j) += F(3)*ds_ksi(i,j);
        R4(i-1,j) += F(4)*ds_ksi(i,j);

      endif
      if (i < I)

        R1(i,j) -= F(1)*ds_ksi(i,j);
        R2(i,j) -= F(2)*ds_ksi(i,j);
        R3(i,j) -= F(3)*ds_ksi(i,j);
        R4(i,j) -= F(4)*ds_ksi(i,j);

      endif

    endfor
  endfor

  % eta faces
  for i = 1:I-1
    for j = 1:J

      nx = n_eta(i,j,1); % normal pointing up (+y)
      ny = n_eta(i,j,2);

      if (j == 1) % slip solid wall, bottom
        rhoT = rho(i,j); uT = u(i,j); vT = v(i,j); pT = p(i,j); ET = Q4(i,j);
        % Mirror state reflection
        vn = uT*nx + vT*ny;
        uB = uT - 2*vn*nx; vB = vT - 2*vn*ny;
        rhoB = rhoT; pB = pT; EB = ET;
      elseif (j == J) % slip solid wall, top
        rhoB = rho(i,j-1); uB = u(i,j-1); vB = v(i,j-1); pB = p(i,j-1); EB = Q4(i,j-1);
        % Mirror state reflection
        vn = uB*nx + vB*ny;
        uT = uB - 2*vn*nx; vT = vB - 2*vn*ny;
        rhoT = rhoB; pT = pB; ET = EB;
      else
        rhoT = rho(i,j); uT = u(i,j); vT = v(i,j); pT = p(i,j); ET = Q4(i,j);
        rhoB = rho(i,j-1); uB = u(i,j-1); vB = v(i,j-1); pB = p(i,j-1); EB = Q4(i,j-1);
      endif

      % sound speeds
      aT = sqrt(k*pT/rhoT);
      aB = sqrt(k*pB/rhoB);

      % physical fluxes
      FT = flux(rhoT, uT, vT, pT, ET, nx, ny);
      FB = flux(rhoB, uB, vB, pB, EB, nx, ny);

      % Rusanov max wave speed dissipation coefficient
      lambda = max(abs(uT*nx + vT*ny) + aT, abs(uB*nx + vB*ny) + aB);

      % Russanov flux
      F = 0.5*(FT + FB) - 0.5*lambda*[rhoT - rhoB, rhoT*uT - rhoB*uB, rhoT*vT - rhoB*vB, ET - EB];

      % Update residuals
      if (j > 1)

        R1(i,j-1) += F(1)*ds_eta(i,j);
        R2(i,j-1) += F(2)*ds_eta(i,j);
        R3(i,j-1) += F(3)*ds_eta(i,j);
        R4(i,j-1) += F(4)*ds_eta(i,j);

      endif
      if (j < J)

        R1(i,j) -= F(1)*ds_eta(i,j);
        R2(i,j) -= F(2)*ds_eta(i,j);
        R3(i,j) -= F(3)*ds_eta(i,j);
        R4(i,j) -= F(4)*ds_eta(i,j);

      endif

    endfor
  endfor

endfunction

function F = flux(rho,u,v,p,E,nx,ny)

F = [ ...
    rho.*(u.*nx + v.*ny), ...
    (rho.*u).*(u.*nx + v.*ny) + p.*nx, ...
    (rho.*v).*(u.*nx + v.*ny) + p.*ny, ...
    (E + p).*(u.*nx + v.*ny) ];

end

