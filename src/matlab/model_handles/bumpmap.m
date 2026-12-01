function map_L = bumpmap(l, sx, sy, x_L, y_L)

    global M;
    global N;
    global x;
    global y;
       
    map_L = zeros(M,N);   
    
    for i = 1:M
    for j = 1:N
        map_L(i,j) = l * exp( - ( ( x(i,j) - x_L )^2 / sx^2 + ( y(i,j) - y_L )^2 / sy^2 ) );
    end
    end
        
