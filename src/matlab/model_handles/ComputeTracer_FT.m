function [Tr, dttr] = ComputeTracer_FT(Tr, K_L)
%Advection-diffusion tracer equation solver
%Explicit forward in time and upwind
%
global dx;
global dy;
global dt;
 
%T-cells
global H;
global H_new;
global mask;
 
%U-cells
global u_a;
global mask_u;

%V-cells
global v_a;
global mask_v;

%% Solve the tracer spatial scheme in the whole of the domain
    RHSt = mask .* ( ...
        ComputeSpaceT_UP_U(H,u_a,mask_u, Tr, K_L, dx) ... %Along U
       + ComputeSpaceT_UP_U(H',v_a',mask_v',Tr',K_L,dy)' ... %then along V
    );

%% FIND THE OPTIMAL TRACER DT AS A MULTIPLE OF MOMENTUM DT
% within the reasonable limit of maximum 100 * dt.
    minRHSt  = min(min(RHSt));
    ind = find(RHSt == minRHSt);
    dttr = min( floor( abs(- H(ind) .* Tr(ind) ./ minRHSt) / dt ), 1000) ...
        * dt;

%% TRACER FORWARD-IN-TIME SCHEME
    Tr_new = mask .* (H .* Tr + dttr * RHSt) ./ H_new;

%% Update matrices
    Tr = Tr_new;

