function exp06_limiti_iv()
    % EXP06_LIMITI_IV  Dove la volatilita' implicita smette di avere senso.
    %
    % La bisezione trova sempre lo zero se c'e', con errore epsi / 2. Il
    % limite e' il prezzo: lontano dal denaro e' piccolissimo, e l'errore
    % del prezzo calcolato diventa confrontabile con il prezzo stesso.
    % L'errore sulla volatilita' implicita e' circa errore sul prezzo / Vega,
    % e la Vega li' e' minuscola.
    %
    % Come stima dell'errore sul prezzo si usa lo scarto fra le due formule
    % indipendenti (P1/P2 e Lewis). Non si usa la tolleranza assoluta della
    % quadratura: le formule sommano termini grandi che si cancellano (per
    % la call, (S0 e^(-qT) - E e^(-rT)) / 2 e l'integrale), e l'errore lo
    % detta la tolleranza relativa sull'integrale. Caso base, T = 0.25.

    p = parametri();
    tau = 0.25;
    E = [20, 30, 40, 50, 150, 200, 250, 300, 500, 1000];

    [s, pr] = smile_heston(E, p, tau);
    F = p.S0 * exp((p.r - p.q) * tau);

    fprintf('\nexp06: limiti della volatilita'' implicita (T = %g, F = %.2f)\n', tau, F);
    colonne = {'E', 'tipo', 'prezzo', '|p1p2-lewis|', 'vol. impl.', 'Vega', 'err. vol.'};
    fprintf('%6s %5s %11s %13s %10s %11s %11s\n', colonne{:});
    for j = 1:numel(E)
        if E(j) < F
            tipo = 'put';
        else
            tipo = 'call';
        end
        prL = heston_prezzo(tipo, E(j), p, tau, 'lewis');
        errPrezzo = abs(pr(j) - prL);
        if isnan(s(j))
            vega = NaN;
        else
            bs = p;
            bs.E = E(j);
            bs.sig = s(j);
            [~, ~, ~, ~, vega] = bs_esatta(tipo, p.S0, bs, tau);
        end
        riga = [pr(j), errPrezzo, s(j), vega, errPrezzo / vega];
        fprintf('%6d %5s %11.3e %13.3e %10.4f %11.3e %11.3e\n', E(j), tipo, riga);
    end
end
