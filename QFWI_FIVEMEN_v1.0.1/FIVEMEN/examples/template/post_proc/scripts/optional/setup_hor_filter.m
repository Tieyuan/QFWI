function [kfilter] = setup_hor_filter(nx, nz, kcx, kcz, kx, kz)

eps_hor = 0.5;

kcx1 = kcx * eps_hor;
kcx2 = kcx;

kcz1 = kcz * eps_hor;
kcz2 = kcz;

fkx = ones(nx, 1);
fkz = ones(nz, 1);

for ix = 1 : nx
    if kx(ix) < (-kcx2)
        fkx(ix) = 0;
    elseif ((kx(ix) >= (-kcx2)) && (kx(ix) < (-kcx1)))
        k1 = -kcx1; k2 = -kcx2;
        p = pi / (k2 - k1); q = -pi * k1 / (k2 - k1);
        fkx(ix) = 1/2 * cos(p * kx(ix) + q) + .5;
    elseif ((kx(ix) >= -kcx1) && (kx(ix) < kcx1))
        fkx(ix) = 1.;
    elseif ((kx(ix) >= kcx1) && (kx(ix) < kcx2))
        k1 = kcx1; k2 = kcx2;
        p = pi / (k2 - k1); q = -pi * k1 / (k2 - k1);
        fkx(ix) = 1/2 * cos(p * kx(ix) + q) + .5;
    else
        fkx(ix) = 0.;
    end
end


for iz = 1 : nz
    if kz(iz) < (-kcz2)
        fkz(iz) = 0.;
    elseif ((kz(iz) >= (-kcz2)) && (kz(iz) < (-kcz1)))
        k1 = -kcz1; k2 = -kcz2;
        p = pi / (k2 - k1); q = -pi * k1 / (k2 - k1);
        fkz(iz) = 1/2 * cos(p * kz(iz) + q) + .5;
    elseif ((kz(iz) >= -kcz1) && (kz(iz) < kcz1))
        fkz(iz) = 1.;
    elseif ((kz(iz) >= kcz1) && (kz(iz) < kcz2))
        k1 = kcz1; k2 = kcz2;
        p = pi / (k2 - k1); q = -pi * k1 / (k2 - k1);
        fkz(iz) = 1/2 * cos(p * kz(iz) + q) + .5;
    else
        fkz(iz) = 0.;
    end
end

kfilter = zeros(nz, nx);

for ix = 1 : nx
    for iz = 1 : nz
        kfilter(iz, ix) = fkx(ix) * fkz(iz);
    end
end
        

        
        
        