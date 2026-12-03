function kernel_SHEL(l)
%function kernel_SHEL (old ComputeModel)

%Explicit leapfrog scheme
%combined with Asselin-Roberts filter
%(the filter supresses the computational mode
%and prevents decoupling between odd/even timesteps)
%
%         Arakawa C staggered grid (Arakawa 1966)
%
%    --j y
%   |           --- V ---           V ------- V         U -- T -- U
%   i          |         |          |         |         |         |
%   x          U    T    U          T    U    T         |    V    |
%              |         |          |         |         |         |
%               --- V ---           V ------- V         U -- T -- U
%                 T-cell               U-cell              V-cell
%                  M x N               M+1 x N             M x N+1
%       T(eta, H, tr, d, f, mask,   U(u, mask_u         V(v, mask_v
%           x, y, wind and bottom      x_u, y_u)           x_v, y_v)
%            stress, curl(v,u,0))
%
%    --j y
%   |           --- U ---  
%   i          |         | 
%   x          V    W    V 
%              |         | 
%               --- U ---  
%                 T-cell
%                M+1 x N+1
%       W( curl(u,v,0) )
%        (deformation rate = curl(-u,v,0)
%%%

%Time parameters and output parameters
global dt;
global time;
global timetr;
global ltr;

%tracer parameters
global tracer;
global Tr;
global K;
   
    %Update the time
    time = time + dt;
    
    %Compute the time scheme of the momentum+continuity model
    ComputeLeapfrog;

    %Compute all the tracers
    if tracer
        if timetr <= time
            [Tr, dttr] = ComputeTracer_FT(Tr, K);
            timetr = time + dttr;
            ltr = ltr + 1;
        end
    end
    
    %Numerics to compute the diagnostic variables
    ComputeDiagnostics(l);

