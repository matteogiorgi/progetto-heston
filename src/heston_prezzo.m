function V = heston_prezzo(tipo, E, par, tau, metodo, formulazione)
    % HESTON_PREZZO  Prezzo semi-analitico di call e put europee (Heston).
    %
    % V = heston_prezzo(tipo, E, par, tau, metodo, formulazione)
    %
    % tipo:         'call' oppure 'put'
    % E:            vettore degli strike (se vuoto, E = par.E)
    % par:          struttura dei parametri (vedi parametri.m)
    % tau:          tempo alla scadenza (se omesso o vuoto, tau = par.T)
    % metodo:       'p1p2' (default) oppure 'lewis' (vedi prezzo_fourier.m)
    % formulazione: 'stabile' (default) oppure 'originale' (vedi heston_cf.m)

    if nargin < 2 || isempty(E)
        E = par.E;
    end
    if nargin < 4 || isempty(tau)
        tau = par.T;
    end
    if nargin < 5
        metodo = 'p1p2';
    end
    if nargin < 6
        formulazione = 'stabile';
    end

    cf = @(u) heston_cf(u, par, tau, formulazione);
    V = prezzo_fourier(tipo, cf, E, par.S0, par.r, par.q, tau, metodo);
end
