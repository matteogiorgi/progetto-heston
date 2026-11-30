function [V, es, info] = heston_mc(par, E, tau, Nt, Nmc, schemi, seme)
    % HESTON_MC  Prezzo Monte Carlo di una call europea (Heston, Eulero).
    %
    % [V, es, info] = heston_mc(par, E, tau, Nt, Nmc, schemi, seme)
    %
    % par:    struttura dei parametri (vedi parametri.m)
    % E:      vettore degli strike (se vuoto, E = par.E)
    % tau:    tempo alla scadenza (se vuoto, tau = par.T)
    % Nt:     numero di passi temporali (dt = tau / Nt)
    % Nmc:    numero di traiettorie
    % schemi: cell array di rimedi a V < 0 (vedi sotto); default: tutti
    % seme:   seme del generatore (default 1)
    %
    % V, es:  prezzi e errori standard, una riga per schema e una colonna
    % per strike
    % info:   struttura con il campo negativi: frazione dei passi in cui
    % il valore di Eulero di V e' negativo, uno per schema
    %
    % Eulero su (ln S, V), con normali correlate generate con Cholesky come
    % nelle slide sul basket:
    % dW  = sqrt(dt) Z1,  dW2 = sqrt(dt) (rho Z1 + sqrt(1 - rho^2) Z2)
    % ln S <- ln S + (r - q - V+/2) dt + sqrt(V+) dW
    % V~   <- f1(V) + gamma (theta - f2(V)) dt + k sqrt(f3(V)) dW2
    % V    <- f3(V~)
    % con V+ = f3(V). I rimedi (schema unificato di Lord e altri, 2010):
    % 'assorbimento'  f1 = f2 = f3 = max(x, 0)
    % 'riflessione'   f1 = f2 = f3 = |x|   (il valore assoluto delle slide)
    % 'tronc_parz'    f1 = f2 = x,  f3 = max(x, 0)
    % 'tronc_tot'     f1 = x,  f2 = f3 = max(x, 0)
    % Il passo su ln S e' lo schema logaritmico delle slide sul CEV: S resta
    % positivo e, dato V+, e' esatto sul passo.
    %
    % Tutti gli schemi usano le stesse normali (numeri casuali comuni): le
    % differenze fra schemi non dipendono dal rumore del campione. Le
    % traiettorie sono simulate a blocchi per limitare la memoria.

    if isempty(E)
        E = par.E;
    end
    if isempty(tau)
        tau = par.T;
    end
    if nargin < 6 || isempty(schemi)
        schemi = {'assorbimento', 'riflessione', 'tronc_parz', 'tronc_tot'};
    end
    if nargin < 7
        seme = 1;
    end

    rng(seme);
    E = E(:)';
    ns = numel(schemi);
    dt = tau / Nt;
    sdt = sqrt(dt);
    rhoC = sqrt(1 - par.rho^2);
    blocco = 1e5;

    somma = zeros(ns, numel(E));
    somma2 = zeros(ns, numel(E));
    negativi = zeros(ns, 1);
    fatte = 0;

    while fatte < Nmc
        n = min(blocco, Nmc - fatte);
        X = log(par.S0) * ones(n, ns);  % ln S, una colonna per schema
        V = par.V0 * ones(n, ns);
        for j = 1:Nt
            Z1 = randn(n, 1);
            Z2 = par.rho * Z1 + rhoC * randn(n, 1);
            for s = 1:ns
                [x, v, neg] = passo(schemi{s}, X(:, s), V(:, s), Z1, Z2, par, dt, sdt);
                X(:, s) = x;
                V(:, s) = v;
                negativi(s) = negativi(s) + neg;
            end
        end
        ST = exp(X);
        for s = 1:ns
            g = max(ST(:, s) - E, 0);  % n x numel(E)
            somma(s, :) = somma(s, :) + sum(g, 1);
            somma2(s, :) = somma2(s, :) + sum(g.^2, 1);
        end
        fatte = fatte + n;
    end

    sconto = exp(-par.r * tau);
    media = somma / Nmc;
    varianza = (somma2 / Nmc - media.^2) * Nmc / (Nmc - 1);
    V = sconto * media;
    es = sconto * sqrt(varianza / Nmc);
    info.negativi = negativi / (Nmc * Nt);
end

function [x, v, neg] = passo(schema, x, v, Z1, Z2, par, dt, sdt)
    % Un passo di Eulero per (ln S, V) con il rimedio indicato.
    switch schema
        case 'assorbimento'
            vf = max(v, 0);
            vt = vf + par.gamma * (par.theta - vf) * dt + par.k * sqrt(vf) * sdt .* Z2;
        case 'riflessione'
            vf = abs(v);
            vt = vf + par.gamma * (par.theta - vf) * dt + par.k * sqrt(vf) * sdt .* Z2;
        case 'tronc_parz'
            vf = max(v, 0);
            vt = v + par.gamma * (par.theta - v) * dt + par.k * sqrt(vf) * sdt .* Z2;
        case 'tronc_tot'
            vf = max(v, 0);
            vt = v + par.gamma * (par.theta - vf) * dt + par.k * sqrt(vf) * sdt .* Z2;
        otherwise
            error('heston_mc: schema "%s" non riconosciuto', schema);
    end
    x = x + (par.r - par.q - 0.5 * vf) * dt + sqrt(vf) * sdt .* Z1;
    neg = sum(vt < 0);
    switch schema
        case 'assorbimento'
            v = max(vt, 0);
        case 'riflessione'
            v = abs(vt);
        otherwise
            v = vt;  % i troncamenti tengono V~ e troncano dove serve
    end
end
