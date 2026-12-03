function ugeo_L = ugeo(eta_L)
%function ugeo_L = ugeo(eta_L)

    global M;
    global N;
    global g;
    global f;
    
    j_L = floor(N/2)+1;
    sig_L = 1.;
    ug_L = zeros(M,N);
    
    for i=1:M
    for j=1:N
        ug_L(i,j) = g / f * ( j - j_L ) / sig_L^2 * eta_L(i,j);
    end
    end
    ugeo_L = InterpolTU(ug_L);

