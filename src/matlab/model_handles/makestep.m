function bath = makestep(bath,depth)
%function bath = makestep(bath,depth)
%Creates a stepped bathymetry
    sz = size(bath);
    M = sz(1);
    N = sz(2);
    j0 = N/5;
    
    for i = 1:M
    for j = 1:N
        if j < 0.9 * i + j0
            bath(i,j) = depth;
        end
    end
    end

