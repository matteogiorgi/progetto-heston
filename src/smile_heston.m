function [sig, prezzo] = smile_heston(E, par, tau)
    % SMILE_HESTON  Volatilita' implicita dei prezzi di Heston.
    %
    % [sig, prezzo] = smile_heston(E, par, tau)
    %
    % E:      vettore degli strike
    % par:    struttura dei parametri (vedi parametri.m)
    % tau:    tempo alla scadenza (se omesso o vuoto, tau = par.T)
    %
    % sig:    volatilita' implicite, una per strike
    % prezzo: prezzi di Heston usati (put per E < F, call per E >= F)
    %
    % Per ogni strike si usa l'opzione fuori dal denaro rispetto al forward
    % F = S0 e^((r - q) tau): la put sotto F, la call sopra. Per la parita'
    % put-call la volatilita' implicita e' la stessa, ma l'opzione fuori dal
    % denaro ha il prezzo piccolo e quindi calcolato con errore assoluto
    % piu' piccolo.

    if nargin < 3 || isempty(tau)
        tau = par.T;
    end

    F = par.S0 * exp((par.r - par.q) * tau);
    sig = zeros(size(E));
    prezzo = zeros(size(E));
    sotto = E < F;
    if any(sotto)
        prezzo(sotto) = heston_prezzo('put', E(sotto), par, tau);
        sig(sotto) = vol_implicita('put', prezzo(sotto), E(sotto), par, tau);
    end
    if any(~sotto)
        prezzo(~sotto) = heston_prezzo('call', E(~sotto), par, tau);
        sig(~sotto) = vol_implicita('call', prezzo(~sotto), E(~sotto), par, tau);
    end
end
