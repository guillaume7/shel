function computePotentialVorticity_w
%function computePotentialVorticity_w % 1 / s / m
%

global potvorticity_t;
global mask;
global curl_w;
global potvorticity_w;
global coriolis;
global f;
global H;
global M;
global N;

%Adding coriolis
if coriolis
  potvorticity_w = curl_w + f; % ??? curl_w * dA  + f???
end

%potential vorticity
%within the domain...
potvorticity_w(2:M,2:N) = potvorticity_w(2:M,2:N) * 4. ./ ...
    (H(2:M,2:N) + H(1:M-1,2:N) + H(1:M-1,1:N-1) + H(2:M,1:N-1));
%bottom-left corner (SW)
potvorticity_w(1,1) = potvorticity_w(1,1) / ...
    (H(1,1));
%bottom-right corner (SE)
potvorticity_w(1,N+1) = potvorticity_w(1,N+1)/ ...
    (H(1,N));
%top-left corner (NW)
potvorticity_w(M+1,1) = potvorticity_w(M+1,1) / ...
    (H(M,1));
%top-right corner (NE)
potvorticity_w(M+1,N+1) = potvorticity_w(M+1,N+1) / ...
    (H(M,1));
%western boundary
potvorticity_w(2:M,1) = potvorticity_w(2:M,1) * 2. ./ ...
    (H(2:M,1) + H(1:M-1,1));
%eastern boundary
potvorticity_w(2:M,N+1) = potvorticity_w(2:M,N+1) * 2. ./ ...
    (H(1:M-1,N) + H(2:M,N));
%southern boundary
potvorticity_w(1,2:N) = potvorticity_w(1,2:N) * 2. ./ ...
    (H(1,2:N) + H(1,1:N-1));
%northern boundary
potvorticity_w(M+1,2:N) = potvorticity_w(M+1,2:N) * 2. ./ ...
    (H(M,2:N) + H(M,1:N-1));
%interpolate from an F-cell to a T-cell
potvorticity_t = interpolFtoT( potvorticity_w, mask, M, N);

