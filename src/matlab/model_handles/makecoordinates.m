function makecoordinates
%function makecoordinates

global dx;
global dy;
global M;
global N;
global x0;
global y0;

global x; %x-component of the T-grid coordinates. Real matrix.
global y; %y-component of the T-grid coordinates. Real matrix.

global x_u; %x-component of the U-grid coordinates. Real matrix.
global y_u; %y-component of the U-grid coordinates. Real matrix.

global x_v; %x-component of the V-grid coordinates. Real matrix.
global y_v; %y-component of the V-grid coordinates. Real matrix.

global x_w; %x-component of the W-grid coordinates. Real matrix.
global y_w; %y-component of the W-grid coordinates. Real matrix.

global loadbathymetry;
global bathymetryfile;
global varsinfile;

if loadbathymetry
    varsinfile = who('-file',bathymetryfile);
    if ~isempty(varsinfile)
        load(bathymetryfile, 'd');
        siz = size(d);
        M = siz(1);
        N = siz(2);
    end
end

x0 = dx/2;
y0 = dy/2;

%T-cell
x = (1:M)' * (1:N);
y = (1:M)' * (1:N);
for j = 1:N
    x(:,j) = x0 + (x(:,j)/j - 1) * dx;
end
for i = 1:M
    y(i,:) = y0 + (y(i,:)/i - 1) * dy;
end

%U-cell
x_u = (1:M+1)' * (1:N);
y_u = (1:M+1)' * (1:N);
for j = 1:N
    x_u(:,j) = x0 + (x_u(:,j)/j - 1) * dx - dx/2;
end
for i = 1:M
    y_u(i,:) = y0 + (y_u(i,:)/i - 1) * dy;
end

%V-cell
x_v = (1:M)' * (1:N+1);
y_v = (1:M)' * (1:N+1);
for j = 1:N
    x_v(:,j) = x0 + (x_v(:,j)/j - 1) * dx;
end
for i = 1:M
    y_v(i,:) = y0 + (y_v(i,:)/i - 1) * dy - dy/2;
end

%W-cell
x_w = (1:M)' * (1:N);
y_w = (1:M)' * (1:N);
for j = 1:N
    x_w(:,j) = x0 + (x_w(:,j)/j - 1) * dx - dx/2;
end
for i = 1:M
    y_w(i,:) = y0 + (y_w(i,:)/i - 1) * dy - dy/2;
end

