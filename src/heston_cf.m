function phi = heston_cf(u, par, tau, formulazione)
    % HESTON_CF  Funzione caratteristica di ln S(tau) nel modello di Heston.
    %
    % phi = heston_cf(u, par, tau, formulazione)
    %
    % u:            vettore di punti (anche complessi) in cui valutarla
    % par:          struttura dei parametri (vedi parametri.m)
    % tau:          tempo alla scadenza (se omesso, tau = par.T)
    % formulazione: 'stabile' (default) oppure 'originale'
    %
    % phi(u) = E[exp(i u ln S(tau))] = exp(C(u) + D(u) V0 + i u ln S0).
    %
    % Le due formulazioni sono algebricamente equivalenti, ma differiscono
    % per il ramo del logaritmo complesso. Nella 'originale' (Heston, 1993)
    % il logaritmo puo' attraversare il taglio sul semiasse negativo al
    % crescere di u o di tau, e allora phi salta. La 'stabile' (Albrecher e
    % altri, 2007) usa exp(-d tau) al posto di exp(d tau) e non salta.

    if nargin < 3
        tau = par.T;
    end
    if nargin < 4
        formulazione = 'stabile';
    end

    k = par.k;
    rho = par.rho;
    g0 = par.gamma;
    iu = 1i * u;

    beta = g0 - rho * k * iu;
    d = sqrt(beta.^2 + k^2 * (iu + u.^2));

    switch formulazione
        case 'stabile'
            bm = beta - d;
            g = bm ./ (beta + d);
            e = exp(-d * tau);
            logTerm = log((1 - g .* e) ./ (1 - g));
            D = bm / k^2 .* (1 - e) ./ (1 - g .* e);
        case 'originale'
            bm = beta + d;
            g = bm ./ (beta - d);
            e = exp(d * tau);
            logTerm = log((1 - g .* e) ./ (1 - g));
            D = bm / k^2 .* (1 - e) ./ (1 - g .* e);
        otherwise
            error('heston_cf: formulazione "%s" non riconosciuta', formulazione);
    end

    C = (par.r - par.q) * iu * tau + par.theta * g0 / k^2 * (bm * tau - 2 * logTerm);
    phi = exp(C + D * par.V0 + iu * log(par.S0));

    % Nella 'originale', per u grande exp(d tau) va in overflow e phi viene
    % NaN; il valore vero li' e' trascurabile (sotto 1e-60 nei casi
    % provati), quindi lo si pone a zero.
    if strcmp(formulazione, 'originale')
        phi(~isfinite(phi)) = 0;
    end
end
