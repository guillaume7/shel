function vgeo_L = vgeo(eta_L)
%function vgeo_L = vgeo(eta_L)
    global M;
    global N;
    global g;
    global f;
    i_L = floor(M/2)+1;
    sig_L = 1.;
    vg_L = zeros(M,N);
    
    for i=1:M
    for j=1:N
        vg_L(i,j) = - g / f * ( i - i_L ) / sig_L^2 * eta_L(i,j);
    end
    end
    vgeo_L = InterpolTV(vg_L);

