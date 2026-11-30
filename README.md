# Il modello di Heston: prezzo semi-analitico e Monte Carlo

Progetto per l'esame di Matematica finanziaria (prof. L. V. Ballestra).

Approfondimento del modello di Heston, introdotto alla fine delle slide
05 (Complementi al modello di Black-Scholes):

$$
dS = (r - q) S\, dt + \sqrt{V} S\, dW, \qquad
dV = \gamma(\theta - V)\, dt + k \sqrt{V}\, dW^{(2)}, \qquad
\mathrm{Corr}(dW, dW^{(2)}) = \rho .
$$

Le slide dicono che le formule semi-analitiche per call e put europee
"coinvolgono integrali complessi e non sono facili da calcolare". Il
progetto:

1. calcola quegli integrali e ne fa il riferimento esatto (fase 1);
2. prezza con il Monte Carlo e la discretizzazione di Eulero, come per
   il CEV nelle slide 06, e misura il bias dei rimedi a $V < 0$, fra
   cui il valore assoluto delle slide, con la condizione di Feller
   rispettata e violata (fase 2);
3. ricava lo smile della volatilità implicita con la bisezione delle
   slide 05 (fase 3).

## Stato

- Fase 1 (prezzo semi-analitico): fatta, con i test.
- Fase 2 (Monte Carlo e rimedi a $V < 0$): fatta, con i test.
- Fase 3 (smile): fatta, con i test.

## Struttura

```text
main.m              punto di ingresso: test, poi esperimenti
registro.md         diario del progetto: fatti, decisioni, errori,
                    questioni aperte (si aggiorna a ogni passo)
src/                funzioni (una per file)
  parametri.m         dati del problema test: caso base e caso con
                      Feller violata
  heston_cf.m         funzione caratteristica di ln S(T), formulazione
                      stabile (Albrecher e altri) e originale (Heston)
  prezzo_fourier.m    prezzo europeo da una funzione caratteristica:
                      formula P1/P2 e formula di Lewis
  heston_prezzo.m     prezzo semi-analitico di call e put (Heston)
  bs_esatta.m         prezzo e greche di Black-Scholes (dal progetto
                      Crank-Nicolson)
  stampa_tabella.m    tabella di errori e rapporti (idem)
  salva_figura.m      salva una figura in fig/ (idem)
  heston_mc.m         Monte Carlo con Eulero su (ln S, V) e quattro
                      rimedi a V < 0, sulle stesse normali
  vol_implicita.m     volatilita' implicita con la bisezione (slide 05)
  smile_heston.m      volatilita' implicita dei prezzi di Heston
exp/                uno script per esperimento, salva le figure in fig/
  exp01_limite_k.m    limite k -> 0: Heston tende a Black-Scholes
  exp02_taglio.m      formulazione originale contro stabile della cf
  exp03_bias.m        bias dei rimedi a V < 0 contro dt (circa 3 min)
  exp04_verifica_mc.m Monte Carlo contro prezzo semi-analitico
  exp05_smile.m       smile al variare di rho, k e T
  exp06_limiti_iv.m   limiti della volatilita' implicita lontano dal
                      denaro
test/test_tutti.m   controlli di correttezza
fig/                figure generate (non versionate)
relazione/          relazione in LaTeX: versione estesa di lavoro
                    (relazione.pdf) e finale di 6 pagine (finale.pdf),
                    stesso sorgente con il flag \ifestesa; si compila
                    con latexmk; output-main.txt e' l'output di main.m
                    da cui vengono i numeri delle tabelle
```

## Test

`test/test_tutti.m` controlla:

1. con la funzione caratteristica lognormale, le due formule di Fourier
   riproducono Black-Scholes (errore circa $10^{-14}$): l'integrazione
   numerica è verificata da sola, fuori dal modello di Heston;
2. $\varphi(0) = 1$ e $\varphi(-i) = S_0 e^{(r - q)T}$ (il prezzo
   scontato è una martingala);
3. le formule P1/P2 e di Lewis, che usano $\varphi$ in punti diversi,
   concordano (scarto massimo circa $4 \cdot 10^{-10}$);
4. per $k \to 0$ si ritrova Black-Scholes con $\sigma^2$ uguale alla
   media della varianza deterministica su $[0, T]$; lo scarto è
   $O(k^2)$ con $\rho = 0$ e $O(k)$ con $\rho \neq 0$;
5. le due formulazioni di $\varphi$ coincidono lontano dal taglio del
   logaritmo complesso (caso base, $T = 1$);
6. la call rispetta i vincoli di non arbitraggio ed è decrescente e
   convessa nello strike;
7. Monte Carlo: con $V$ quasi costante i quattro rimedi coincidono,
   $V$ non diventa mai negativa e il prezzo è quello di Black-Scholes
   entro l'errore statistico;
8. la bisezione ritrova la $\sigma$ di prezzi di Black-Scholes, dà
   `NaN` per prezzi impossibili, e con $\rho = 0$ lo smile è simmetrico
   in $\ln(E/F)$.

## Note

- I parametri sono intesi sotto la misura neutrale al rischio. Le slide
  scrivono il modello con $\mu$ e non trattano il passaggio di misura
  per la varianza (il prezzo di mercato del rischio di volatilità).
- La formulazione originale di $\varphi$ sbaglia quando il logaritmo
  attraversa il taglio: nel caso base da $T = 2$, con la condizione di
  Feller violata già a $T = 1$, fino a dare prezzi negativi
  (`exp02_taglio.m`).

## Come si esegue

Dalla radice del progetto:

```text
MATLAB:  >> main
Octave:  $ octave --no-gui --no-init-file main.m
```

L'esecuzione completa dura circa 6 minuti, quasi tutti per il Monte
Carlo (`exp03_bias`, `exp04_verifica_mc`).

Per aggiornare l'output da cui vengono le tabelle della relazione:

```text
$ octave --no-gui --quiet --no-init-file main.m > relazione/output-main.txt
$ cd relazione && latexmk
```
