function [E_overall, beta_local, theta_impact] = beta_new(V_inf, R, rho_air, mu_air, d_drop)

r     = R;
sizex = 5 * r;
sizey = 3 * r;
xmax  = sizex / 2;
ymax  = sizey / 2;
n_g   = 501;

Ug = zeros(n_g, n_g);
Vg = zeros(n_g, n_g);
for i = 1:n_g
    for j = 1:n_g
        xs = (i-1)/(n_g-1)*sizex - xmax;
        ys = (j-1)/(n_g-1)*sizey - ymax;
        if xs^2 + ys^2 >= r^2
            d2     = (xs^2 + ys^2)^2;
            Ug(i,j) = V_inf * (1 - r^2*(xs^2-ys^2)/d2);
            Vg(i,j) = -V_inf * (2*r^2*xs*ys/d2);
        end
    end
end

rd       = d_drop / 2;
rho_drop = 1000;
m_drop   = rho_drop * (4/3) * pi * rd^3;
dt       = 2*r / V_inf * 1e-4;
tmax     = ceil(2*sizex / (V_inf * dt)) + 10;

nd      = 201;
y0_list = linspace(0, r, nd);

hit_flag  = false(nd, 1);
theta_hit = NaN(nd, 1);

for p = 1:nd
    xi0 = max(1, min(round((-xmax+xmax)/xmax*0.5*(n_g-1)+1), n_g));
    yi0 = max(1, min(round((y0_list(p)+ymax)/ymax*0.5*(n_g-1)+1), n_g));

    xp_prev = -xmax;
    yp_prev = y0_list(p);
    xp      = xp_prev + Ug(xi0,yi0)*dt;
    yp      = yp_prev + Vg(xi0,yi0)*dt;

    hit = false;
    for q = 1:tmax
        if xp^2 + yp^2 <= r^2
            hit          = true;
            theta_hit(p) = atan2(yp, xp);
            break;
        end
        if xp > xmax || abs(yp) > ymax
            break;
        end

        xi = max(1, min(round((xp+xmax)/xmax*0.5*(n_g-1)+1), n_g));
        yi = max(1, min(round((yp+ymax)/ymax*0.5*(n_g-1)+1), n_g));

        vx_est = (xp - xp_prev) / dt;
        vy_est = (yp - yp_prev) / dt;

        Vrelx = Ug(xi,yi) - vx_est;
        Vrely = Vg(xi,yi) - vy_est;
        Vrel  = max(sqrt(Vrelx^2 + Vrely^2), 1e-10);

        Re_d = max(rho_air * Vrel * 2*rd / mu_air, 1e-6);
        Cd   = 24*(1 + 0.15*Re_d^0.687) / Re_d;

        Fd  = 0.5 * Cd * rho_air * pi*rd^2 * Vrel^2;
        Fdx = Fd * Vrelx / Vrel;
        Fdy = Fd * Vrely / Vrel;

        xp_new = 2*xp - xp_prev + (Fdx/m_drop)*dt^2;
        yp_new = 2*yp - yp_prev + (Fdy/m_drop)*dt^2;

        xp_prev = xp;  yp_prev = yp;
        xp      = xp_new;  yp = yp_new;
    end

    hit_flag(p) = hit;
end

hitting = find(hit_flag);
if isempty(hitting)
    warning('beta_new: no droplets hit the cylinder.');
    E_overall = 0;  beta_local = [];  theta_impact = [];
    return;
end

E_overall = max(y0_list(hitting)) / r;

[theta_impact, si] = sort(theta_hit(hitting));
y0_sorted = y0_list(hitting);
y0_sorted = y0_sorted(si);
s_arc_hit = r * (pi - theta_impact);

if length(s_arc_hit) > 2
    beta_local = abs(gradient(y0_sorted, s_arc_hit));
else
    beta_local = abs(y0_sorted ./ (s_arc_hit + eps));
end

end
