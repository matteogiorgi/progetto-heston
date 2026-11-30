# Registro del progetto

Diario cronologico: cosa è stato fatto, le decisioni con le
alternative e il perché, gli errori, le questioni aperte. Si aggiorna
a ogni passo. La relazione (`relazione/`) è ordinata per argomento e
riprende da qui; il registro resta il documento completo.

Formato di ogni voce: data, poi le sezioni che servono fra *Fatto*,
*Decisioni*, *Risultati*, *Problemi*, *Aperto*.

## 2026-11-30: scelta di Heston

### Fatto

- Il prof ha introdotto Heston a lezione e ha detto che
  approfondirlo e implementarlo sarebbe un buon progetto. Sul modello
  non ha aggiunto nulla rispetto a slide 05 e dispensa (cap. 5).
- Ripresa l'analisi della scelta del 19 novembre (sette proposte, in
  `../progetto-crank-nicolson/relazione/sezioni/A-origine.tex`):
  Heston era la n. 7, rischio medio-alto.

### Decisioni

- **Si passa a Heston.** Il colloquio è con il prof, e la sua
  indicazione pesa più del vantaggio di avere Crank-Nicolson quasi
  finito. Inoltre Heston riprende buona parte del corso:
  - bias del valore assoluto (slide 06, CEV), che qui si applica a $V$;
  - trasformazione logaritmica (slide 06);
  - normali correlate con Cholesky (slide 07);
  - volatilità implicita con la bisezione e smile (slide 05);
  - "formule semi-analitiche non facili da calcolare" (slide 05), che
    diventano il riferimento.

  Assorbe anche la proposta n. 4 (bias del Monte Carlo "riparato" nel
  CEV), la più originale delle sette.
- **Crank-Nicolson resta com'è**, non si tocca; forse finirà su GitHub
  e sulla pagina personale come progetto personale.
- **Nucleo in tre fasi**, ognuna con la precedente come riferimento:
  1. prezzo semi-analitico;
  2. Monte Carlo con Eulero e rimedi a $V < 0$, bias con Feller
     rispettata e violata;
  3. smile con la bisezione.

  Estensioni (al massimo una, a nucleo finito): schema QE di
  Andersen, variabile di controllo Black-Scholes, PDE 2D con ADI
  (sconsigliata: pesante). Calibrazione esclusa (fragile).
- **Consegna**: il piano (circa 2 settimane) è pensato per la consegna
  anticipata (discussione 12-15 giorni prima dell'orale); se slitta,
  si porta all'orale.
- **Cartella** `progetto-heston/` dentro `brain/`, esclusa da git con
  `.git/info/exclude`, come Crank-Nicolson.
- **Traccia del lavoro**: questo registro più la relazione estesa con
  `\ifestesa` (versione di lavoro completa, errori compresi, ma non
  20-30 pagine; poi la versione finale di 6 pagine).

## 2026-11-30: fase 1, prezzo semi-analitico

### Fatto

- `src/heston_cf.m`: funzione caratteristica di $\ln S(T)$, in due
  formulazioni.
- `src/prezzo_fourier.m`: prezzo europeo da una funzione caratteristica
  qualsiasi, con due formule (P1/P2 di Heston riunita in un solo
  integrale; Lewis).
- `src/heston_prezzo.m`: prezzo di call e put.
- `src/parametri.m`: caso base e caso `'feller'`.
- `test/test_tutti.m`: 12 test, tutti superati.
- `exp/exp01_limite_k.m`, `exp/exp02_taglio.m`.
- Relazione: scheletro e sezione 2 (prezzo semi-analitico) scritta;
  introduzione in bozza.

### Decisioni

Decisioni tecniche prese da Claude durante l'implementazione, non
discusse prima: da confermare.

- **Misura neutrale al rischio**: parametri sotto Q, con $\mu = r - q$.
  Le slide scrivono $\mu$ e non parlano del cambio di misura per la
  varianza. Da dire all'orale.
- **Parametri**: varianza come nella figura della dispensa
  ($\gamma = 2$, $\theta = 0{,}04$, $k = 0{,}3$), $V_0 = \theta$,
  $\rho = -0{,}7$; $S_0 = E = 100$, $r = 0{,}05$, $q = 0{,}03$, $T = 1$
  come in Crank-Nicolson. Feller: $2\gamma\theta = 0{,}16 \ge 0{,}09$.
  Caso `'feller'`: $k = 1$ ($0{,}16 < 1$).
- **Formulazione stabile** (Albrecher e altri, 2007) della funzione
  caratteristica; l'originale di Heston tenuta solo per confronto.
- **Due formule di prezzo** invece di una: usano $\varphi$ in punti
  diversi, quindi il loro accordo controlla l'integrazione.
- **Integrazione** con `quadgk` su $[0, \infty)$ (AbsTol $10^{-12}$,
  RelTol $10^{-10}$), senza troncare l'intervallo a mano.
  Alternativa scartata: FFT (Carr-Madan), più veloce su tanti strike
  ma con parametri di griglia da scegliere; qui gli strike sono pochi.
- **Put dalla parità put-call**, quindi la parità non è un test.
- `bs_esatta.m` e `stampa_tabella.m` copiati da Crank-Nicolson, non
  collegati: il progetto CN non si tocca.

### Risultati

- Fourier con la cf lognormale = Black-Scholes esatta: errore
  $\approx 4 \cdot 10^{-14}$, entrambe le formule, call e put.
- $\varphi(0) = 1$, $\varphi(-i) = F$: esatti.
- P1/P2 = Lewis su Heston: $4 \cdot 10^{-10}$ (base, il massimo su
  $E = 60$), $4 \cdot 10^{-12}$ (Feller).
- Non arbitraggio, monotonia e convessità in $E$: rispettati.
- Limite $k \to 0$ (exp01, $V_0 = 0{,}09$): scarto da Black-Scholes con
  varianza media $O(k^2)$ con $\rho = 0$ (rapporti 99,5 e 100,0),
  $O(k)$ con $\rho = -0{,}7$ (10,6 e 10,1). Spiegazione del $k^2$: con
  $\rho = 0$ il prezzo è pari in $k$ ($W^{(2)} \to -W^{(2)}$ ha la
  stessa legge).
- Taglio del logaritmo (exp02): la formulazione originale coincide con
  la stabile nel caso base fino a $T = 1$ e sbaglia da $T = 2$; con
  Feller violata sbaglia già a $T = 1$ (+2,53 sulla call ATM) e da
  $T = 2$ dà prezzi negativi (10,57 − 11,4). Nel caso base a $T = 10$
  la cf sbaglia di ordine 1 ma il prezzo solo di 0,14: l'errore può
  passare inosservato.

### Problemi

- La formulazione originale dava `NaN` anche a $T = 1$: non per il
  taglio ma per overflow di $e^{dT}$ a $u$ grande ($\infty/\infty$).
  Lì $\varphi$ vera è sotto $10^{-60}$: posta a zero.
- Per $k \le 10^{-4}$ la formula perde cifre per cancellazione
  ($\beta - d = O(k^2)$ diviso per $k^2$) e `quadgk` non raggiunge la
  tolleranza. Irrilevante per $k = 0{,}3$ e $k = 1$; il test usa
  $k = 10^{-3}$.
- Avvisi del pacchetto statistics da `~/.octaverc`: si esegue con
  `--no-init-file`.
- Nel test, una variabile chiamata `diff` oscurava la funzione
  predefinita: rinominata.

### Aperto

- Il riferimento è verificato solo internamente; in particolare i
  prezzi stabili per $T \ne 1$ non sono controllati da nessun'altra
  parte. Verifica indipendente: il Monte Carlo della fase 2. Utile
  anche un confronto con valori pubblicati.
- Le tabelle della relazione sono copiate a mano da
  `relazione/output-main.txt`; se crescono, script come in CN.

## 2026-11-30: repo git del progetto

### Decisioni

- **Repo git proprio** dentro `progetto-heston/` (e anche in
  `progetto-crank-nicolson/` e `materiale_matefin/dispensa/`), invece
  di aggiungere le cartelle al repo `brain`. Motivi: `brain` va su
  GitHub (slide e materiale del corso non sono dell'utente); i PDF
  rigenerati gonfierebbero la sua storia in modo permanente; l'archivio
  è per le note. Le cartelle restano ignorate da `brain`; spostarle
  fuori in futuro non richiede nulla, la storia viaggia con il `.git`.
- **`.gitignore`**: esclusi `fig/`, `relazione/build/` e i PDF della
  relazione, tutti rigenerabili (`main.m`, poi `latexmk`).
- Commit e remote li fa l'utente; per il backup fuori dal disco serve
  un remote (privato).
