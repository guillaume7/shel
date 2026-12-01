function depth = makeisland(depth, x_L, y_L, r)
%function depth = makeisland(depth, x_L, y_L, r)

    global M;
    global N;
    global x;
    global y;
    global land;
    
    for i = 1:M
    for j = 1:N
        if r^2 > ( x(i,j) - x_L )^2 + ( y(i,j) - y_L )^2
            depth(i,j) = land;
        end
    end
    end

