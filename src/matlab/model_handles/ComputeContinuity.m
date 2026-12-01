function RHSeta = ComputeContinuity(H, eta, u, v, mask)
%function ComputeContinuity
%Shallow-water equations solver

% global H; 
% global eta; 
% global u; 
% global v; 
% global mask; 
% global RHSeta;
global dx; 
global dy; 

[M,N] = size(eta);
RHSeta = zeros(M,N); 

%Compute along U then along V
RHSeta(2:M-1,2:N-1) = - mask(2:M-1,2:N-1) .* ( ...
    ComputeContinuityU(H,u,mask,dx) + ComputeContinuityU(H',v',mask',dy)' ...
);

