function u_L = windstress(u_L, v_L, rho0, rho_air) 
%% Wind stress            
%function tv_L = windstress(v_L) 

    vmod_L = sqrt( u_L .* u_L + v_L .* v_L );

    if vmod_L < 6.
        Cd_L = -.26097 .* vmod_L +  2.4316;
    else
        Cd_L = .064986 .* vmod_L + .44053;
    end

    Cd_L = Cd_L * .001;

    u_L = Cd_L .* rho_air / rho0 .* vmod_L .* u_L;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Here starts the diagnostics part
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
