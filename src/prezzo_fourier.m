function V = prezzo_fourier(tipo, cf, E, S0, r, q, tau, metodo)
    % PREZZO_FOURIER  Prezzo europeo da una funzione caratteristica.
    %
    % V = prezzo_fourier(tipo, cf, E, S0, r, q, tau, metodo)
    %
    % tipo:   'call' oppure 'put'
    % cf:     handle, cf(u) = E[exp(i u ln S(tau))] sotto la misura neutrale
    % al rischio; deve accettare vettori di u complessi
    % E:      vettore degli strike
    % S0, r, q, tau: prezzo corrente, tasso, dividendo, tempo alla scadenza
    % metodo: 'p1p2' (default) oppure 'lewis'
    %
    % 'p1p2' (Heston, 1993): C = S0 e^(-q tau) P1 - E e^(-r tau) P2, con le
    % due probabilita' scritte come integrali di cf; qui i due integrali sono
    % riuniti in uno solo,
    % C = (S0 e^(-q tau) - E e^(-r tau)) / 2
    % + e^(-r tau) / pi * int_0^inf Re[e^(-i u lnE)
    % (cf(u - i) - E cf(u)) / (i u)] du.
    % 'lewis' (Lewis, 2000): con F = S0 e^((r - q) tau) e X = ln(F / E),
    % C = S0 e^(-q tau) - sqrt(F E) e^(-r tau) / pi
    % * int_0^inf Re[e^(i u X) cf(u - i/2) / F^(i u + 1/2)]
    % / (u^2 + 1/4) du.
    % Le due formule usano cf in punti diversi: il loro accordo e' un
    % controllo indipendente sull'integrazione numerica.
    %
    % La put si ottiene dalla parita' put-call.

    if nargin < 8
        metodo = 'p1p2';
    end

    opzioni = {'AbsTol', 1e-12, 'RelTol', 1e-10, 'MaxIntervalCount', 2000};
    F = S0 * exp((r - q) * tau);
    V = zeros(size(E));

    for j = 1:numel(E)
        K = E(j);
        switch metodo
            case 'p1p2'
                f = @(u) real(exp(-1i * u * log(K)) .* (cf(u - 1i) - K * cf(u)) ./ (1i * u));
                integ = quadgk(f, 0, Inf, opzioni{:});
                C = (S0 * exp(-q * tau) - K * exp(-r * tau)) / 2 + exp(-r * tau) / pi * integ;
            case 'lewis'
                X = log(F / K);
                f = @(u) integranda_lewis(u, cf, F, X);
                integ = quadgk(f, 0, Inf, opzioni{:});
                C = S0 * exp(-q * tau) - sqrt(F * K) * exp(-r * tau) / pi * integ;
            otherwise
                error('prezzo_fourier: metodo "%s" non riconosciuto', metodo);
        end
        switch tipo
            case 'call'
                V(j) = C;
            case 'put'
                V(j) = C - S0 * exp(-q * tau) + K * exp(-r * tau);
            otherwise
                error('prezzo_fourier: tipo "%s" non riconosciuto', tipo);
        end
    end
end

function y = integranda_lewis(u, cf, F, X)
    % cf di ln(S / F), cioe' del log-prezzo normalizzato con il forward
    v = u - 0.5i;
    cfNorm = cf(v) .* exp(-1i * v * log(F));
    y = real(exp(1i * u * X) .* cfNorm) ./ (u.^2 + 0.25);
end
