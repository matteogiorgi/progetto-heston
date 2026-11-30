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
