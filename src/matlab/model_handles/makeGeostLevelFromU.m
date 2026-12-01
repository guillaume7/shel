function makeGeostLevelFromU

    global eta_old
    global eta
    global eta_new
    global d
    global H_old
    global H
    global H_new
    global f
    global g
    global mask
    global mask_u
    global dy
    global u
    global M
    global N

    for j=2:N
    for i=1:M
        eta(i,j) = eta(i,j-1) * mask(i,j-1) - dy * f/g * (...
            mask_u(i,j) * u(i,j) + mask_u(i+1,j) * u(i+1,j) ...
            + mask_u(i,j-1) * u(i,j-1) + mask_u(i+1,j-1) * u(i+1,j-1) ...
            ) / ( ...
            mask_u(i,j) + mask_u(i+1,j) + mask_u(i,j-1) + mask_u(i+1,j-1) ...
            );
        eta(i,j) = mask(i,j) * eta(i,j);
    end
    end

    eta_old = eta;
    eta_new = eta;

    H_old = eta_old + d;
    H =H_old;
    H_new = H_old;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Here starts the model Outputs part
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

