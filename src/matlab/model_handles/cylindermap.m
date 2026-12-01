function map_L = cylindermap(map_L, l, sx, sy, x_L, y_L)

    global x;
    global y;
       
    ind = find ( (x - x_L).^2 / sx^2 + (y - y_L).^2 / sy^2 < 1. );
    map_L(ind) = l;
    
%bump test-case field
