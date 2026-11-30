function test_tutti()
    % TEST_TUTTI  Controlli di correttezza del codice in src/.
    %
    % Si lancia dalla radice del progetto (main.m aggiunge i percorsi).
    % Ogni test stampa OK oppure si ferma con un errore.

    par = parametri();
    E = [60, 80, 100, 120, 160];

    %% 1. L'integrazione di Fourier riproduce la formula di Black-Scholes
    % Con la funzione caratteristica lognormale entrambe le formule
    % devono dare il prezzo esatto: si controlla l'integrazione numerica
    % separatamente dal modello di Heston.
    bs = par;
    bs.sig = 0.2;
    mu = log(bs.S0) + (bs.r - bs.q - 0.5 * bs.sig^2) * bs.T;
    cfBs = @(u) exp(1i * u * mu - 0.5 * bs.sig^2 * bs.T * u.^2);
    for metodo = {'p1p2', 'lewis'}
        for tipo = {'call', 'put'}
            err = 0;
            for j = 1:numel(E)
                bs.E = E(j);
                esatto = bs_esatta(tipo{1}, bs.S0, bs);
                V = prezzo_fourier(tipo{1}, cfBs, E(j), bs.S0, bs.r, bs.q, bs.T, metodo{1});
                err = max(err, abs(V - esatto));
            end
            controlla(['Fourier = Black-Scholes (', metodo{1}, ', ', tipo{1}, ')'], err, 1e-12);
        end
    end

    %% 2. Funzione caratteristica: cf(0) = 1 e cf(-i) = forward
    F = par.S0 * exp((par.r - par.q) * par.T);
    controlla('cf(0) = 1', abs(heston_cf(0, par) - 1), 1e-14);
    controlla('cf(-i) = forward (martingala)', abs(heston_cf(-1i, par) / F - 1), 1e-14);

    %% 3. Le due formule di prezzo concordano (cf usata in punti diversi)
    for caso = {'base', 'feller'}
        p = parametri(caso{1});
        a = heston_prezzo('call', E, p, [], 'p1p2');
        b = heston_prezzo('call', E, p, [], 'lewis');
        controlla(['Heston p1p2 = lewis (', caso{1}, ')'], max(abs(a - b)), 1e-8);
    end

    %% 4. Limite k -> 0: Black-Scholes con la varianza media
    % Con k = 0 la varianza e' deterministica, V(t) = theta + (V0 - theta)
    % e^(-gamma t), e il prezzo e' quello di Black-Scholes con sigma^2 pari
    % alla media di V(t) su [0, T]. Con rho = 0 lo scarto e' O(k^2).
    p = par;
    p.V0 = 0.09;
    p.rho = 0;
    p.k = 1e-3;
    bs = p;
    vMedia = p.theta + (p.V0 - p.theta) * (1 - exp(-p.gamma * p.T)) / (p.gamma * p.T);
    bs.sig = sqrt(vMedia);
    err = 0;
    for j = 1:numel(E)
        bs.E = E(j);
        err = max(err, abs(heston_prezzo('call', E(j), p) - bs_esatta('call', bs.S0, bs)));
    end
    controlla('k -> 0: Black-Scholes con varianza media', err, 1e-5);

    %% 5. Le due formulazioni coincidono lontano dal taglio del logaritmo
    u = linspace(0.01, 30, 3000);
    scarto = heston_cf(u, par, 1, 'stabile') - heston_cf(u, par, 1, 'originale');
    controlla('cf stabile = originale (caso base, T = 1)', max(abs(scarto)), 1e-13);

    %% 6. Vincoli di non arbitraggio sulla call
    % max(S0 e^(-qT) - E e^(-rT), 0) <= C <= S0 e^(-qT); C decrescente e
    % convessa in E.
    Eg = 40:10:200;
    for caso = {'base', 'feller'}
        p = parametri(caso{1});
        C = heston_prezzo('call', Eg, p);
        Sd = p.S0 * exp(-p.q * p.T);
        limInf = max(Sd - Eg * exp(-p.r * p.T), 0);
        viol = max([limInf - C, C - Sd, incr(C), -incr(incr(C)), 0]);
        controlla(['non arbitraggio (', caso{1}, ')'], viol, 1e-10);
    end

    %% 7. Monte Carlo: con V quasi costante i rimedi non intervengono
    % Con V0 = theta e k piccolo V resta vicina a theta e non diventa mai
    % negativa: i quattro schemi, sulle stesse normali, coincidono, e il
    % prezzo e' quello di Black-Scholes con sigma^2 = theta entro l'errore
    % statistico (lo schema logaritmico e' esatto per V costante).
    p = par;
    p.k = 1e-3;
    [V, es, info] = heston_mc(p, E, [], 8, 1e5, [], 3);
    controlla('MC: schemi uguali se V > 0', max(max(abs(V - V(1, :)))), 1e-10);
    controlla('MC: nessun V < 0 se V quasi costante', max(info.negativi), 0);
    bs = p;
    bs.sig = sqrt(p.theta);
    z = 0;
    for j = 1:numel(E)
        bs.E = E(j);
        z = max(z, abs(V(1, j) - bs_esatta('call', bs.S0, bs)) / es(1, j));
    end
    controlla('MC = Black-Scholes (scarto in errori standard)', z, 4);

    %% 8. Bisezione: ritrova la sigma di prezzi di Black-Scholes
    % L'errore deve stare entro epsi / 2 (default epsi = 1e-8).
    bs = par;
    bs.sig = 0.25;
    Eb = [50, 80, 100, 120, 200];
    for tipo = {'call', 'put'}
        c = zeros(size(Eb));
        for j = 1:numel(Eb)
            bs.E = Eb(j);
            c(j) = bs_esatta(tipo{1}, bs.S0, bs);
        end
        s = vol_implicita(tipo{1}, c, Eb, par);
        controlla(['bisezione su Black-Scholes (', tipo{1}, ')'], max(abs(s - bs.sig)), 5e-9);
    end

    %% 9. Bisezione: NaN se il prezzo e' fuori dall'intervallo
    % Una call non puo' valere piu' di S0 e^(-qT): nessun sigma la produce.
    s = vol_implicita('call', par.S0, par.E, par);
    controlla('bisezione: NaN fuori intervallo', double(~isnan(s)), 0);

    %% 10. Con rho = 0 lo smile e' simmetrico in ln(E / F)
    % Con rho = 0 la volatilita' implicita risulta una funzione pari del
    % log-moneyness ln(E / F): qui lo si constata, non lo si dimostra.
    p = par;
    p.rho = 0;
    F = p.S0 * exp((p.r - p.q) * p.T);
    x = [0.1, 0.2, 0.4, 0.6];
    sSu = smile_heston(F * exp(x), p);
    sGiu = smile_heston(F * exp(-x), p);
    controlla('smile simmetrico con rho = 0', max(abs(sSu - sGiu)), 1e-7);
end

function d = incr(x)
    d = x(2:end) - x(1:end - 1);
end

function controlla(nome, valore, tol)
    if ~(valore <= tol)
        error('FALLITO: %s (%.3e > %.1e)', nome, valore, tol);
    end
    fprintf('OK   %-50s %.2e\n', nome, valore);
end
