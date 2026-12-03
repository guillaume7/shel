function diag = ComputeDiagnostics(l)
%function ComputeDiagnostics
%
%Computes global:
% volume (m3)
% kinetic energy (J)
% potential energy (J)
% total energy (J)
% vorticity (m2/s)
% enstrophy (J)
% squared normal strain (J)
% squared shear strain (J)
% squared strain (J)
% Okubo-Weiss
% momentum (m^3 * m / s)a
%
%Computes local:
% kinetic energy (J)
% potential energy (J)
% total energy (J)
% curl (1/s)
% divergence (1/s)
% stretch (normal strain) (1/s)
% shear (shear strain) (1/s)
% squared strain (1/s)
% enstrophy (1/s2)
% OkuboWeiss (1/s2)
%

global u_a;
global v_a;
global u;
global v;
global u_t;
global v_t;
global H;
global eta;
global M;
global N;
global dx;
global dy;
global dt;
global rho0;
global g;
global K;
global mask;
global ke;
global pe;
global strechrate_t;
global shearrate_w;
global divergence_t;
global sqstrain_t;
global sqstrechrate_t;
global sqshearrate_w;
global curl_w;
global enstrophy_t;
global enstrophy_w;
global okuboweiss_t;

%Eddy kinetic energy
global gradux;
global graduy;
global gradvx;
global gradvy;
global eke;

%time-dependent global properties
global time;
global volume;
global iKe;
global iPe;
global vtime;
global iVort;
global iEnst;
global iSqStrech;
global iSqShear;
global iSqStrain;
global iOWeiss;
global iMomentumU;
global iMomentumV;
global iEke;

dA = dx * dy; %m2

%Computes the average velocity field
u_a = ((l - 1) * u_a + u ) / l;
v_a = ((l - 1) * v_a + v ) / l;

%Eddy kinetic energy
gradux = (u(2:M+1,:) - u(1:M,:)) / dx;
gradvy = (v(:,2:N+1) - v(:,1:N)) / dy;
graduy(2:M,2:N-2) = (u(2:M,3:N-1) - u(2:M,2:N-2)) / dy;
gradvx(2:M-2,2:N) = (v(3:M-1,2:N) - v(2:M-2,2:N)) / dx;

%Compute diagnostic fields
%Curl
computeCurl_w; % 1 / s

%Strain rate
strechrate_t = mask .* ((u(2:M+1,:) - u(1:M,:)) * dy ...
            - (v(:,2:N+1) - v(:,1:N)) * dx) / dA; % 1 / s
computeShearRate_w % 1 / s

%Growth rate
divergence_t = mask .* ((u(2:M+1,1:N) - u(1:M,1:N)) * dy ...
                + (v(1:M,2:N+1) - v(1:M,1:N)) * dx) / dA; % 1/ s

%Potential vorticity
computePotentialVorticity_w

%This is the so-called scalar of Arakawa-Okubo-Weiss.
%Computes the local enstrophy, squared strain rate and Okubo-Weiss
%parameter %Look for Weiss
%La Jolla Institute Report from 1981.
%Physica D: Nonlinear 1991.
%Look for Okubo-Weiss parameter/function
%Look for Arakawa 1966 paper.
enstrophy_w = .5 * ( curl_w.^2); %1 / s2
enstrophy_t = interpolFtoT(enstrophy_w, mask, M, N);

sqshearrate_w = .5 * shearrate_w.^2;
sqshearrate_t = interpolFtoT(sqshearrate_w, mask, M, N);

sqstrechrate_t = .5 * strechrate_t.^2 .* mask;

sqstrain_t = sqstrechrate_t + sqshearrate_t;

sqdivergence_t = .5 * divergence_t.^2 .* mask;

okuboweiss_w = (sqshearrate_w - enstrophy_w);
okuboweiss_t = interpolFtoT(okuboweiss_w, mask, M, N);
okuboweiss_t = okuboweiss_t + sqstrechrate_t .* mask;
%vers�o do Aires do escalar de Okubo-Weiss
okuboweiss_t = okuboweiss_t  - sqdivergence_t;

%%interpolate from U and V to T cells
u_t = .5 * ( u(1:M,:) + u(2:M+1,:) );
v_t = .5 * ( v(:,1:N) + v(:,2:N+1) );

Hnoland = H;
Hnoland(find(H < -1)) = 0.;

%Volume
%volume(l) = dA * sum(sum(Hnoland)); %m3
%Perturbed volume
volume(l) = dA * sum(sum(eta .* mask)); %m3

%Momentum (actually it's only the integrated velocity)
iMomentumU(l) = dA * sum(sum(u_t .* Hnoland,2)); % kg * m / s
iMomentumV(l) = dA * sum(sum(v_t .* Hnoland,1)); % kg * m / s

%Kinetic energy
ke = .5 * rho0 * dA * (u_t.^2 + v_t.^2) .* Hnoland .* mask; % kg * m * m / s2 = J
iKe(l) = sum(sum(ke)); % kg * m * m / s2 = J

%Potential energy
pe = .5 * rho0 * g * dA .* eta.^2 .* mask; %kg m * m / s2 = J
iPe(l) = sum(sum(pe)); %kg m * m / s2 = J

%Eddy kinetic energy
eke = eke + rho0 * dA * K * 2 * dt * (gradux.^2 + gradvy.^2 + graduy.^2 + gradvx.^2) ...
    .* Hnoland .* mask;
iEke(l) = sum(sum(eke));

%global vorticity
iVort(l) = sum(sum(curl_w)) * dA; % m2 / s

%global enstrophy
iEnst(l) = sum(sum(enstrophy_w)) * dA; % m2 / s2

%global squared strain
iSqShear(l) = sum(sum(sqshearrate_w))* dA;
iSqStrech(l) = sum(sum(sqstrechrate_t)) * dA;
iSqStrain(l) = sum(sum(sqstrain_t)) * dA;

%global Okubo-Weiss
iOWeiss(l) = sum(sum(okuboweiss_t)) * dA; %<--- too large numerical error
%iOWeiss(l) = iSqStrain(l) - iEnst(l);

%time
vtime(l) = time;

diag = [...
        volume(l), ...
        iKe(l), ...
        iPe(l), ...
        iVort(l), ...
        iEnst(l), ...
        iSqStrain(l), ...
        iOWeiss(l) ...
        ];

