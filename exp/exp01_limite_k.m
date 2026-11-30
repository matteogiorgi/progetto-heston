function exp01_limite_k()
    % EXP01_LIMITE_K  Limite k -> 0: Heston tende a Black-Scholes.
    %
    % Con k = 0 la varianza e' deterministica e il prezzo e' quello di
    % Black-Scholes con sigma^2 pari alla media di V(t) su [0, T]. Si misura
    % lo scarto massimo sugli strike al calare di k, con rho = 0 e rho < 0.
    % Per k molto piccolo la formula perde cifre per cancellazione: beta - d
    % e' O(k^2) e viene diviso per k^2.

    par = parametri();
    par.V0 = 0.09;  % V0 diversa da theta: la varianza non e' costante
    E = [60, 80, 100, 120, 160];
    kv = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5];
    rhov = [0, par.rho];

    bs = par;
    gT = par.gamma * par.T;
    vMedia = par.theta + (par.V0 - par.theta) * (1 - exp(-gT)) / gT;
    bs.sig = sqrt(vMedia);
    rif = zeros(size(E));
    for j = 1:numel(E)
        bs.E = E(j);
        rif(j) = bs_esatta('call', bs.S0, bs);
    end

    err = zeros(numel(kv), numel(rhov));
    statoWarn = warning('off', 'all');  % quadgk avvisa per k piccolo
    for a = 1:numel(kv)
        for b = 1:numel(rhov)
            p = par;
            p.k = kv(a);
            p.rho = rhov(b);
            err(a, b) = max(abs(heston_prezzo('call', E, p) - rif));
        end
    end
    warning(statoWarn);

    fprintf('\nexp01: limite k -> 0 (V0 = %.2f, sigma media = %.6f)\n', par.V0, bs.sig);
    fprintf('%8s | %12s %8s | %12s %8s\n', 'k', 'rho = 0', 'rapp.', 'rho = -0.7', 'rapp.');
    for a = 1:numel(kv)
        if a == 1
            fprintf('%8.0e | %12.3e %8s | %12.3e %8s\n', kv(a), err(a, 1), '', err(a, 2), '');
        else
            r = err(a - 1, :) ./ err(a, :);
            riga = [kv(a), err(a, 1), r(1), err(a, 2), r(2)];
            fprintf('%8.0e | %12.3e %8.1f | %12.3e %8.1f\n', riga);
        end
    end
end
