function [R1,R2,R3,R4] = computeResidualsVec(Q1,Q2,Q3,Q4, ...
                         nx_ksi,ny_ksi,nx_eta,ny_eta, ...
                         ds_ksi,ds_eta,k,I,J)

  % Primitive variables
  rho = Q1; % 23,7
  u   = Q2./rho;
  v   = Q3./rho;
  E   = Q4; % rho.E
  p   = (k - 1.)*(E - 0.5.*rho.*(u.^2 + v.^2));
  a   = sqrt(k*p./rho);

  % ksi faces, left states, transmissive inlet BC
  rhoL = rho([1,1:I-1],1:J-1); % 24,7
  uL   =   u([1,1:I-1],1:J-1);
  vL   =   v([1,1:I-1],1:J-1);
  pL   =   p([1,1:I-1],1:J-1);
  EL   =   E([1,1:I-1],1:J-1);
  aL   =   a([1,1:I-1],1:J-1);

  % ksi faces, right states, transmissive outlet BC
  rhoR = rho([1:I-1,I-1],1:J-1); % 24,7
  uR   =   u([1:I-1,I-1],1:J-1);
  vR   =   v([1:I-1,I-1],1:J-1);
  pR   =   p([1:I-1,I-1],1:J-1);
  ER   =   E([1:I-1,I-1],1:J-1);
  aR   =   a([1:I-1,I-1],1:J-1);

  % Contravariant velocities
  UL = uL.*nx_ksi + vL.*ny_ksi;
  UR = uR.*nx_ksi + vR.*ny_ksi;

  % Physical fluxes
  FL1 = rhoL.*UL;
  FL2 = rhoL.*uL.*UL + pL.*nx_ksi;
  FL3 = rhoL.*vL.*UL + pL.*ny_ksi;
  FL4 = (EL + pL).*UL;

  FR1 = rhoR.*UR;
  FR2 = rhoR.*uR.*UR + pR.*nx_ksi;
  FR3 = rhoR.*vR.*UR + pR.*ny_ksi;
  FR4 = (ER + pR).*UR;

  % Rusanov max wave speed dissipation coefficient
  lambda = max(abs(UL) + aL, abs(UR) + aR);

  % Dissipation
  diss1 = 0.5*lambda.*[rhoR - rhoL];
  diss2 = 0.5*lambda.*[rhoR.*uR - rhoL.*uL];
  diss3 = 0.5*lambda.*[rhoR.*vR - rhoL.*vL];
  diss4 = 0.5*lambda.*[ER - EL];

  % Rusanov flux
  F1 = (0.5*(FL1 + FR1) - diss1).*ds_ksi; % 24,7
  F2 = (0.5*(FL2 + FR2) - diss2).*ds_ksi;
  F3 = (0.5*(FL3 + FR3) - diss3).*ds_ksi;
  F4 = (0.5*(FL4 + FR4) - diss4).*ds_ksi;

  R1 = zeros(I-1,J-1); R2 = R1; R3 = R1; R4 = R1;
  % Update residuals
  R1 -= F1(1:I-1,1:J-1); R1 += F1(2:I,1:J-1);
  R2 -= F2(1:I-1,1:J-1); R2 += F2(2:I,1:J-1);
  R3 -= F3(1:I-1,1:J-1); R3 += F3(2:I,1:J-1);
  R4 -= F4(1:I-1,1:J-1); R4 += F4(2:I,1:J-1);

  % eta faces, top states, slip solid wall at the top
  rhoT = rho(1:I-1,[1:J-1,J-1]); % 23,8
  uT   =   u(1:I-1,[1:J-1,J-1]);
  vT   =   v(1:I-1,[1:J-1,J-1]);
  pT   =   p(1:I-1,[1:J-1,J-1]);
  ET   =   E(1:I-1,[1:J-1,J-1]);
  aT   =   a(1:I-1,[1:J-1,J-1]);

  r_ = rho(1:I-1,J-1); u_ = u(1:I-1,J-1); v_ = v(1:I-1,J-1); p_ = p(1:I-1,J-1); E_ = E(1:I-1,J-1);
  % Mirror state reflection
  nx = nx_eta(1:I-1,J); ny = ny_eta(1:I-1,J);
  U_ = u_.*nx + v_.*ny;
  uT(1:I-1,J) = u_ - 2.*U_.*nx;
  vT(1:I-1,J) = v_ - 2.*U_.*ny;

  % eta faces, bottom states, slip solid wall at the bottom
  rhoB = rho(1:I-1,[1,1:J-1]); % 23,8
  uB   =   u(1:I-1,[1,1:J-1]);
  vB   =   v(1:I-1,[1,1:J-1]);
  pB   =   p(1:I-1,[1,1:J-1]);
  EB   =   E(1:I-1,[1,1:J-1]);
  aB   =   a(1:I-1,[1,1:J-1]);

  r_ = rho(1:I-1,1); u_ = u(1:I-1,1); v_ = v(1:I-1,1); p_ = p(1:I-1,1); E_ = E(1:I-1,1);
  % Mirror state reflection
  nx = nx_eta(1:I-1,1); ny = ny_eta(1:I-1,1);
  U_ = u_.*nx + v_.*ny;
  uB(1:I-1,1) = u_ - 2.*U_.*nx;
  vB(1:I-1,1) = v_ - 2.*U_.*ny;

  % Contravariant velocities
  UT = uT.*nx_eta + vT.*ny_eta;
  UB = uB.*nx_eta + vB.*ny_eta;

  % Physical fluxes
  FT1 = rhoT.*UT;
  FT2 = rhoT.*uT.*UT + pT.*nx_eta;
  FT3 = rhoT.*vT.*UT + pT.*ny_eta;
  FT4 = (ET + pT).*UT;

  FB1 = rhoB.*UB;
  FB2 = rhoB.*uB.*UB + pB.*nx_eta;
  FB3 = rhoB.*vB.*UB + pB.*ny_eta;
  FB4 = (EB + pB).*UB;

  % Rusanov max wave speed dissipation coefficient
  lambda = max(abs(UT) + aT, abs(UB) + aB);

  % Dissipation
  diss1 = 0.5*lambda.*[rhoT - rhoB];
  diss2 = 0.5*lambda.*[rhoT.*uT - rhoB.*uB];
  diss3 = 0.5*lambda.*[rhoT.*vT - rhoB.*vB];
  diss4 = 0.5*lambda.*[ET - EB];

  % Rusanov flux
  F1 = (0.5*(FT1 + FB1) - diss1).*ds_eta; % 23,8
  F2 = (0.5*(FT2 + FB2) - diss2).*ds_eta;
  F3 = (0.5*(FT3 + FB3) - diss3).*ds_eta;
  F4 = (0.5*(FT4 + FB4) - diss4).*ds_eta;

  % Update residuals
  R1 -= F1(1:I-1,1:J-1); R1 += F1(1:I-1,2:J);
  R2 -= F2(1:I-1,1:J-1); R2 += F2(1:I-1,2:J);
  R3 -= F3(1:I-1,1:J-1); R3 += F3(1:I-1,2:J);
  R4 -= F4(1:I-1,1:J-1); R4 += F4(1:I-1,2:J);

endfunction

