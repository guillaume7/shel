function computeShearRate_w
%function computeShearRate_w 1 / s
%

global shearrate_w;
global shearrate_t;
global mask;
global u;
global v;
global M;
global N;
global dy;
global dx;

dA = dx * dy;

%Curl of (-u,v,0)
%interior of the domain...
shearrate_w(2:M,2:N) = ((v(2:M,2:N) - v(1:M-1,2:N)) * dy ...
    + (u(2:M,2:N) - u(2:M,1:N-1)) * dx) / dA;
%bottom-left corner (SW)
shearrate_w(1,1) = ((v(1,1)) * dy ...
    + (u(1,1)) * dx) / dA;
%bottom-right corner (SE)
shearrate_w(1,N+1) = ((v(1,N+1)) * dy ...
    + (- u(1,N)) * dx) / dA;
%top-left corner (NW)
shearrate_w(M+1,1) = ((- v(M,1)) * dy ...
    + (u(M+1,1)) * dx) / dA;
%top-right corner (NE)
shearrate_w(M+1,N+1) = ((- v(M,N+1)) * dy ...
    + (- u(M+1,N)) * dx) / dA;
%western boundary
shearrate_w(2:M,1) = ((v(2:M,1) - v(1:M-1,1)) * dy ...
    + (u(2:M,1)) * dx) / dA;
%eastern boundary
shearrate_w(2:M,N+1) = ((v(2:M,N+1) - v(1:M-1,N)) * dy ...
    + (- u(2:M,N)) * dx) / dA;
%southern boundary
shearrate_w(1,2:N) = ((v(1,2:N)) * dy ...
    + (u(1,2:N) - u(1,1:N-1)) * dx) / dA;
%northern boundary
shearrate_w(M+1,2:N) = ((- v(M,2:N)) * dy ...
    + (u(M+1,2:N) - u(M+1,1:N-1)) * dx) / dA;
% interpolate from F-cell to a T-cell
shearrate_t = interpolFtoT(shearrate_w, mask, M, N);

