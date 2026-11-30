function par = parametri(caso)
    % PARAMETRI  Dati del problema test nel modello di Heston.
    %
    % par = parametri()          caso base (condizione di Feller rispettata)
    % par = parametri('feller')  stesso caso con k grande (Feller violata)
    %
    % Il modello, sotto la misura neutrale al rischio (mu = r - q):
    % dS = (r - q) S dt + sqrt(V) S dW
    % dV = gamma (theta - V) dt + k sqrt(V) dW2,  corr(dW, dW2) = rho
    %
    % Campi di par:
    % S0    prezzo corrente del sottostante
    % E     strike
    % r     tasso di interesse privo di rischio
    % q     rateo di dividendo
    % T     tempo alla scadenza
    % V0    varianza iniziale
    % theta media di lungo periodo della varianza
    % gamma velocita' di ritorno verso la media
    % k     volatilita' della varianza
    % rho   correlazione fra i due processi di Wiener
    %
    % I parametri della varianza sono quelli della figura della dispensa
    % (gamma = 2, theta = 0.04, k = 0.3), con V0 = theta.

    if nargin < 1
        caso = 'base';
    end

    par.S0 = 100;
    par.E = 100;
    par.r = 0.05;
    par.q = 0.03;
    par.T = 1;
    par.V0 = 0.04;
    par.theta = 0.04;
    par.gamma = 2;
    par.k = 0.3;
    par.rho = -0.7;

    switch caso
        case 'base'
            % 2 gamma theta = 0.16 >= k^2 = 0.09
        case 'feller'
            % 2 gamma theta = 0.16 < k^2 = 1
            par.k = 1;
        otherwise
            error('parametri: caso "%s" non riconosciuto', caso);
    end
end
