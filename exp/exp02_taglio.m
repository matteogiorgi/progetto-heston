function exp02_taglio()
    % EXP02_TAGLIO  Formulazione originale contro stabile della cf di Heston.
    %
    % Le due formulazioni sono algebricamente equivalenti, ma l'originale
    % usa il ramo principale di un logaritmo complesso che, al crescere di u
    % o di T, attraversa il taglio sul semiasse negativo: la cf salta e il
    % prezzo e' sbagliato. Si misura lo scarto sulla cf e sul prezzo della
    % call at the money, nel caso base e con la condizione di Feller violata.
    % Il prezzo di riferimento e' quello della formulazione stabile.

    Tv = [0.25, 0.5, 1, 2, 5, 10];
    casi = {'base', 'feller'};
    u = linspace(0.01, 30, 3000);

    fprintf('\nexp02: formulazione originale contro stabile\n');
    fprintf('%6s', 'T');
    for c = 1:numel(casi)
        fprintf(' | %-34s', ['caso ', casi{c}]);
    end
    fprintf('\n%6s', '');
    for c = 1:numel(casi)
        fprintf(' | %10s %11s %11s', 'max|dcf|', 'C stabile', 'C orig - C');
    end
    fprintf('\n');
    for t = 1:numel(Tv)
        fprintf('%6.2f', Tv(t));
        for c = 1:numel(casi)
            p = parametri(casi{c});
            cfS = heston_cf(u, p, Tv(t), 'stabile');
            cfO = heston_cf(u, p, Tv(t), 'originale');
            dcf = max(abs(cfS - cfO));
            Cs = heston_prezzo('call', [], p, Tv(t));
            Co = heston_prezzo('call', [], p, Tv(t), 'p1p2', 'originale');
            fprintf(' | %10.2e %11.6f %11.2e', dcf, Cs, Co - Cs);
        end
        fprintf('\n');
    end
end
