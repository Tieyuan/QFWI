function [m_f, m_hist] = CF_opt(fun_g, fun_P, m0, l, itermax, tol, el, iopt)
% Coding-freiendly optimization
% iopt = 1    PSD
% iopt = 2    PCG-FR
% iopt = 3    PCG-PR
% iopt = 4    L-BFGS

m = m0;
delta1 = 1e-9;

n = length(m0);
m_hist = zeros(n, itermax + 1);

if (iopt == 4)
    ss = zeros(n, l);
    yy = zeros(n, l);
    r = zeros(1, l);
    a = zeros(1, l);
end

for iter = 0 : 1 : itermax
    m_hist(:, iter + 1) = m;
    g = fun_g(m);
    
    switch iopt
        
        case 1  % PSD
            P = fun_P(m);
            y = P .* g;
            delta1 = g' * y;
            p = -y;
            
        case 2  % PCG-FR
            P = fun_P(m);
            delta0 = delta1;
            y = P .* g;
            delta1 = g' * y;
            if iter == 0
                p = -y;
            else
                beta = delta1 / delta0;
                p = -y + beta * p;
            end
            
        case 3  % PCG-PR
            P = fun_P(m);
            delta0 = delta1;
            if (iter > 0)
                deltam = g' * y;
            end
            y = P .* g;
            delta1 = g' * y;
            if iter == 0
                p = -y;
            else
                beta = (delta1 - deltam) / delta0;
                p = -y + beta * p;
            end
            
        case 4  % L-BFGS
            j = min(iter, l);
%             delta1 = g' * g;

            if (iter == 0)
                p = -g;
                g0 = g;
            else
                if (iter > l)
                    for i = 1 : (l - 1)
                        yy(:, i) = yy(:, i + 1);
                        r(i)    = r(i + 1);
                    end
                end
                yy(:, j) = g - g0;
                r(j)    = 1 / (yy(:, j)' * ss(:, j));

                q = g;
                g0 = g;

                for i = j : (-1) : 1
                    a(i) = r(i) * ss(:, i)' * q;
                    q = q - a(i) * yy(:, i);
                end

                gamma = ss(:, j)' * yy(:, j) / (yy(:, j)' * yy(:, j));
                q = gamma * q;

                for i = 1 : j
                    beta = r(i) * yy(:, i)' * q;
                    q = q + ss(:, i) * (a(i) - beta);
                end

                p = -q;
            end
    end

    % Line search
    pmax = max(abs(p(:)));
    dm = el / pmax * p;
    m_pert = m + dm;
    g_pert = fun_g(m_pert);
    alpha = -(g' * dm) / ((g_pert - g)' * dm);
    
    if (iopt == 4)
        if (iter + 1 > l)
            for i = 1 : (l - 1)
                ss(:, i) = ss(:, i + 1);
            end
            ss(:, j) = alpha * dm;
        else
            ss(:, j + 1) = alpha * dm;
        end
    end
    
    m = m + alpha * dm;
    if (alpha <= tol)
        break;
    end
end

iter_conv = iter + 1;
m_hist = m_hist(:, 1 : (iter_conv));
m_f = m;