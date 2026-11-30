function exp03_bias()
    % EXP03_BIAS  Bias dei rimedi a V < 0 al variare di dt (Monte Carlo).
    %
    % Call at the money, T = 1, nel caso base (Feller rispettata) e con
    % Feller violata. Per ogni numero di passi Nt si stima il prezzo con i
    % quattro rimedi, sulle stesse normali, e lo si confronta con il prezzo
    % semi-analitico. Si stampa anche la frazione dei passi in cui il valore
    % di Eulero di V e' negativo. La figura riporta |bias| contro dt, con il
    % livello del rumore (2 errori standard); i punti sotto quel livello non
    % sono disegnati.

    Ntv = [4, 8, 16, 32, 64, 128, 256];
    Nmc = 5e5;
    schemi = {'assorbimento', 'riflessione', 'tronc_parz', 'tronc_tot'};
    casi = {'base', 'feller'};

    f = figure('visible', 'off', 'position', [100, 100, 1000, 380]);
    for c = 1:numel(casi)
        p = parametri(casi{c});
        rif = heston_prezzo('call', [], p);
        bias = zeros(numel(Ntv), numel(schemi));
        es = bias;
        neg = bias;
        for j = 1:numel(Ntv)
            [V, e, info] = heston_mc(p, [], [], Ntv(j), Nmc, schemi, 1);
            bias(j, :) = V' - rif;
            es(j, :) = e';
            neg(j, :) = info.negativi';
        end

        intest = '\nexp03: bias dei rimedi a V < 0, caso %s (C = %.6f, Nmc = %d)\n';
        fprintf(intest, casi{c}, rif, Nmc);
        fprintf('%5s', 'Nt');
        for s = 1:numel(schemi)
            fprintf(' | %-24s', schemi{s});
        end
        fprintf('\n%5s', '');
        for s = 1:numel(schemi)
            fprintf(' | %9s %7s %6s', 'bias', 'es', 'V<0');
        end
        fprintf('\n');
        for j = 1:numel(Ntv)
            fprintf('%5d', Ntv(j));
            for s = 1:numel(schemi)
                fprintf(' | %+9.4f %7.4f %6.3f', bias(j, s), es(j, s), neg(j, s));
            end
            fprintf('\n');
        end

        % i punti sotto 2 errori standard sono rumore: non si disegnano
        subplot(1, 2, c);
        dtv = 1 ./ Ntv;
        visibile = abs(bias);
        visibile(visibile < 2 * es) = NaN;
        loglog(dtv, visibile, 'o-', 'LineWidth', 1.2);
        hold on;
        loglog(dtv, 2 * max(es, [], 2), 'k:', 'LineWidth', 1);
        loglog(dtv, 4 * dtv, 'k--');  % pendenza 1
        hold off;
        grid on;
        xlim([2e-3, 0.5]);
        ylim([1e-2, 10]);
        xlabel('\Delta t');
        ylabel('|bias|');
        title(sprintf('caso %s', casi{c}));
        if c == 2
            voci = {'assorbimento', 'riflessione', 'tronc. parziale', 'tronc. totale'};
            voci(end + 1:end + 2) = {'2 err. std', 'pendenza 1'};
            legend(voci{:}, 'location', 'eastoutside');
        end
    end
    salva_figura(f, 'exp03_bias.png');
end
