function tb_L = bottomstress( u_L, v_L, H_L, lb, karman) 
% Bottom stress        
%function tb_L = bottomstress( u_L, v_L, H_L ) 
% 
%H_L is the total depth height 
     
    cd_L = karman / log( ( 0.5 .* H_L + lb ) / lb ) ; 
    % Checked-out Blumberg and Mellor 1987 
    % Double-checked with Pietrzak 2002 
    cd_L = max(cd_L .* cd_L, 0.0025); 
    tb_L = cd_L .* sqrt ( u_L .* u_L + v_L .* v_L ) .* u_L; 

