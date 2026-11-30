function [sig, it] = vol_implicita(tipo, prezzo, E, par, tau, sigB, epsi)
    % VOL_IMPLICITA  Volatilita' implicita con il metodo di bisezione.
    %
    % [sig, it] = vol_implicita(tipo, prezzo, E, par, tau, sigB, epsi)
    %
    % tipo:   'call' oppure 'put'
    % prezzo: vettore dei prezzi osservati, uno per strike
    % E:      vettore degli strike
    % par:    struttura con S0, r, q (vedi parametri.m)
    % tau:    tempo alla scadenza (se vuoto, tau = par.T)
    % sigB:   estremo destro dell'intervallo iniziale [0, sigB] (default 2)
    % epsi:   tolleranza sull'ampiezza dell'intervallo (default 1e-8)
    %
    % sig:    volatilita' implicite (NaN se il prezzo non e' compreso fra
    % i prezzi di Black-Scholes con sigma = 0 e sigma = sigB)
    % it:     numero di iterazioni
    %
    % Come nelle slide: si cerca lo zero di f(sigma) = C_BS(sigma) - prezzo
    % dimezzando [sigA, sigB] e tenendo la meta' ai cui estremi f ha segni
    % opposti, finche' sigB - sigA <= epsi; poi sig = (sigA + sigB) / 2, con
    % errore al piu' epsi / 2. Il prezzo di Black-Scholes e' crescente in
    % sigma (Vega > 0), quindi lo zero, se c'e', e' unico.
    %
    % Con sigma = 0 il prezzo e' il valore intrinseco scontato del forward,
    % max(S0 e^(-q tau) - E e^(-r tau), 0) per la call; lo si calcola a
    % parte perche' la formula di Black-Scholes dividerebbe per zero.

    if nargin < 5 || isempty(tau)
        tau = par.T;
    end
    if nargin < 6 || isempty(sigB)
        sigB = 2;
    end
    if nargin < 7 || isempty(epsi)
        epsi = 1e-8;
    end

    sig = NaN(size(E));
    it = ceil(log2(sigB / epsi));
    for j = 1:numel(E)
        f = @(s) prezzo_bs(tipo, s, E(j), par, tau) - prezzo(j);
        a = 0;
        b = sigB;
        fa = f(a);
        if fa * f(b) > 0
            continue;  % nessun cambio di segno: sig resta NaN
        end
        while (b - a) > epsi
            m = 0.5 * (a + b);
            fm = f(m);
            if fm * fa > 0  % stesso segno: zero in [m, b]
                a = m;
                fa = fm;
            else  % segni opposti: zero in [a, m]
                b = m;
            end
        end
        sig(j) = 0.5 * (a + b);
    end
end

function V = prezzo_bs(tipo, s, E, par, tau)
    % Prezzo di Black-Scholes, con il limite per sigma = 0.
    if s == 0
        Sd = par.S0 * exp(-par.q * tau);
        Ed = E * exp(-par.r * tau);
        if strcmp(tipo, 'call')
            V = max(Sd - Ed, 0);
        else
            V = max(Ed - Sd, 0);
        end
        return;
    end
    bs = par;
    bs.E = E;
    bs.sig = s;
    V = bs_esatta(tipo, par.S0, bs, tau);
end
