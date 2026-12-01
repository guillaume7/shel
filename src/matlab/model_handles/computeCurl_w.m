function computeCurl_w
%function computeCurl_w % 1 / s

global curl_w;
global curl_t;
global mask;
global mask_v;
global mask_u,
global u;
global v;
global M;
global N;
global dy;
global dx;

dA = dx .* dy;

%Curl of velocity in the interior...
curl_w(2:M,2:N) = ((mask_v(2:M,2:N) .* v(2:M,2:N) ...
    - mask_v(1:M-1,2:N) .* v(1:M-1,2:N)) .* dy ...
    - (mask_u(2:M,2:N) .* u(2:M,2:N) ...
    - mask_u(2:M,1:N-1) .* u(2:M,1:N-1)) .* dx) ./ dA; % 1 / s
%... at the corners %Thank you for the conversation with F.L.!
%lower-left SW
curl_w(1,1) = ((mask_v(1,1) * v(1,1)) * dy ...
    - (mask_u(1,1) * u(1,1)) * dx)/dA; % 1 / s
%lower-right SE
curl_w(1,N+1) = ((mask_v(1,N+1) * v(1,N+1)) * dy ...
    - ( - mask_u(1,N) * u(1,N)) * dx)/dA; % 1 / s
%top-left NW
curl_w(M+1,1) = (( - mask_v(M,1) * v(M,1)) * dy ...
    - (mask_u(M+1,1) * u(M+1,1)) * dx)/dA; % 1 / s
%top-right NE
curl_w(M+1,N+1) = ((- mask_v(M,N+1) * v(M,N+1)) * dy ...
    - (- mask_u(M+1,N) * u(M+1,N)) * dx)/dA; % 1 / s
%... at the western boundary
curl_w(2:M,1) = ((mask_v(2:M,1) .* v(2:M,1) - mask_v(1:M-1,1) .* v(1:M-1,1)) * dy ...
    - (mask_u(2:M,1) .* u(2:M,1)) * dx)/dA; % 1 / s
%... at the eastern boundary
curl_w(2:M,N+1) = ((mask_v(2:M,N+1) .* v(2:M,N+1) - mask_v(1:M-1,N+1) .* v(1:M-1,N+1)) * dy ...
    - (- mask_u(2:M,N) .* u(2:M,N)) * dx)/dA; % 1 / s
%... at the southern boundary
curl_w(1,2:N) = ((mask_v(1,2:N) .* v(1,2:N)) * dy ...
    - (mask_u(1,2:N) .* u(1,2:N) - mask_u(1,1:N-1) .* u(1,1:N-1)) * dx)/dA; % 1 / s
%... at the northern boundary
curl_w(M+1,2:N) = ((- mask_v(M,2:N) .* v(M,2:N)) * dy ...
    - (mask_u(M+1,2:N) .* u(M+1,2:N) - mask_u(M+1,1:N-1) .* u(M+1,1:N-1)) * dx)/dA; % 1 / s
% interpolation from the {Z,W,F}-cell to the T-Cell
curl_t = interpolFtoT(curl_w, mask, M, N);

