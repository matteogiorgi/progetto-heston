function exp04_verifica_mc()
    % EXP04_VERIFICA_MC  Verifica indipendente del prezzo semi-analitico.
    %
    % Il Monte Carlo con troncamento totale e passo piccolo deve dare, entro
    % l'errore statistico, lo stesso prezzo della formula semi-analitica.
    % Si controllano le scadenze della tabella di exp02, dove la
    % formulazione originale della cf sbaglia, nei due casi. Il passo e'
    % 1/256 nel caso base e 1/1024 con Feller violata, dove il bias della
    % discretizzazione decresce piu' lentamente (exp03).

    Tv = [1, 2, 5];
    casi = {'base', 'feller'};
    passiAnno = [256, 1024];
    Nmc = 5e5;

    fprintf('\nexp04: Monte Carlo (troncamento totale) contro semi-analitico\n');
    colonne = {'caso', 'T', 'Nt', 'stabile', 'MC', 'es', 'scarto/es', 'originale'};
    fprintf('%7s %5s %6s | %10s %10s %8s | %8s | %10s\n', colonne{:});
    for c = 1:numel(casi)
        p = parametri(casi{c});
        for t = 1:numel(Tv)
            Nt = passiAnno(c) * Tv(t);
            Cs = heston_prezzo('call', [], p, Tv(t));
            Co = heston_prezzo('call', [], p, Tv(t), 'p1p2', 'originale');
            [V, es] = heston_mc(p, [], Tv(t), Nt, Nmc, {'tronc_tot'}, 2);
            riga = [Tv(t), Nt, Cs, V, es, (V - Cs) / es, Co];
            fprintf('%7s %5.0f %6d | %10.5f %10.5f %8.5f | %+8.2f | %10.5f\n', casi{c}, riga);
        end
    end
end
