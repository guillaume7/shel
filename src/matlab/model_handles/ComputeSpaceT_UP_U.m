function RHSt = ComputeSpaceT_UP_U(H, u, mask_u, Tr, K_L, dx_L)
%function RHSt = ComputeSpaceT_UP_U(H, u, mask_u, Tr, K, dx)
%
%UPWIND
%
    global nullgrad;
    nullgrad = false;
    
    [M,N]=size(H);
    Hm = zeros(M+1,N);
    TrUm = zeros(M+1,N);
    TrUp = zeros(M+1,N);
    TrDif = zeros(M+1,N);

    %Computing quantities for the interior of the domain
    TrUm(1:M,:) = .5 * (abs(u(1:M,:)) - u(1:M,:)) .* Tr;
    TrUp(2:M+1,:) = .5 * (abs(u(2:M+1,:)) + u(2:M+1,:)) .* Tr;
    TrDif(2:M,:) = Tr(1:M-1,:) - Tr(2:M,:);
    Hm(2:M,:) = .5 * ( H(1:M-1,:) + H(2:M,:) );
    
    %Computing the quantities for the boundaries
    if nullgrad %Considering null-gradient:
        TrUm(M+1,:) = .5 * (abs(u(M+1,:)) - u(M+1,:)) .* Tr(M,:);
        TrUp(1,:) = .5 * (abs(u(1,:)) + u(1,:)) .* Tr(1,:);
        TrDif(1:M:M+1,:) = 0.;
    else %else null value is considered
        TrUm(M+1,:) = .5 * (abs(u(M+1,:)) - u(M+1,:)) * 0.;
        TrUp(1,:) = .5 * (abs(u(1,:)) + u(1,:)) * 0.;
        TrDif(1,:) = - Tr(1,:);
        TrDif(M+1,:) = Tr(M,:);
    end
    
    %This algo considers that the bathymetry has always a null gradient
    %at the boundary:
    Hm(1:M:M+1,:) = H(1:M-1:M,:);

    %Computing the fluxes at each face of the M+1 faces
    FFluxU = ComputeFaceFluxT_UP(Hm, TrUp, TrUm, TrDif, dx_L, K_L);
    
    %The T-cell increment is the flux balance.
    RHSt = mask_u(1:M,:) .* FFluxU(1:M,:) ...
         - mask_u(2:M+1,:) .* FFluxU(2:M+1,:);

