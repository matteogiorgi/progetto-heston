function exp05_smile()
    % EXP05_SMILE  Smile della volatilita' implicita nel modello di Heston.
    %
    % Volatilita' implicita (bisezione) dei prezzi semi-analitici al variare
    % dello strike. Partendo dal caso base si fa variare un parametro alla
    % volta: rho (inclinazione), k (curvatura), T (scadenza). Con Black-
    % Scholes la curva sarebbe piatta. I punti con prezzo sotto 1e-9 sono
    % scartati: li' il prezzo non e' affidabile (vedi exp06).

    base = parametri();
    E = 60:2:160;
    soglia = 1e-9;
    Etab = [70, 85, 100, 115, 130];

    varianti = {
        'rho', [-0.7, 0, 0.7]
        'k', [0.1, 0.3, 1]
        'T', [0.25, 1, 5]
    };
    titoli = {'correlazione \rho', 'vol. della varianza k', 'scadenza T'};

    f = figure('visible', 'off', 'position', [100, 100, 1100, 360]);
    intest = '\nexp05: smile della volatilita'' implicita (base: rho = %.1f, k = %.1f, T = %g)\n';
    fprintf(intest, base.rho, base.k, base.T);
    fprintf('%-10s', 'variante');
    fprintf(' %8s', sprintf('E=%d', Etab(1)));
    fprintf('    E=%d', Etab(2:end));
    fprintf('\n');
    for v = 1:size(varianti, 1)
        nome = varianti{v, 1};
        valori = varianti{v, 2};
        subplot(1, 3, v);
        hold on;
        for j = 1:numel(valori)
            p = base;
            p.(nome) = valori(j);
            [s, pr] = smile_heston(E, p, p.T);
            s(pr < soglia) = NaN;
            plot(E, s, 'LineWidth', 1.2);
            st = smile_heston(Etab, p, p.T);
            fprintf('%-10s', sprintf('%s=%g', nome, valori(j)));
            fprintf(' %8.4f', st);
            fprintf('\n');
        end
        plot(E([1, end]), sqrt(base.theta) * [1, 1], 'k:');
        hold off;
        grid on;
        box on;
        xlabel('strike E');
        ylabel('volatilita'' implicita');
        title(titoli{v});
        voci = arrayfun(@(x) sprintf('%s = %g', nome, x), valori, 'UniformOutput', false);
        voci{end + 1} = 'sqrt(\theta)';
        legend(voci{:}, 'location', 'northeast');
    end
    salva_figura(f, 'exp05_smile.png');
end
