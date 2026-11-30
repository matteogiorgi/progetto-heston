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

## 2026-11-30: fase 2, Monte Carlo

### Fatto

- `src/heston_mc.m`: Eulero su $(\ln S, V)$, normali correlate con
  Cholesky (come `es_basket.m` della dispensa), quattro rimedi a
  $V < 0$, prezzo ed errore standard per più strike, frazione dei
  passi con $V$ di Eulero negativa.
- `src/salva_figura.m` copiato da Crank-Nicolson.
- Test 13-15: con $V$ quasi costante i quattro schemi coincidono,
  $V$ non è mai negativa e il prezzo è Black-Scholes entro l'errore
  statistico (0,63 errori standard).
- `exp/exp03_bias.m` (bias contro $\Delta t$, figura) e
  `exp/exp04_verifica_mc.m` (verifica indipendente del riferimento).

### Decisioni

Prese da Claude, da confermare.

- **Rimedi**: assorbimento, riflessione (il valore assoluto delle slide
  06), troncamento parziale e totale, nello schema unificato di Lord e
  altri (2010). Escluso lo schema di Higham-Mao ($f_3 = |x|$ solo nella
  diffusione): non aggiunge molto al confronto.
- **Passo su $\ln S$**: lo schema logaritmico delle slide 06, con
  $V^+ = f_3(V)$. Dato $V^+$ è esatto sul passo, quindi il bias misurato
  è quello della varianza.
- **Numeri casuali comuni**: tutti gli schemi usano le stesse normali,
  così le differenze fra schemi non dipendono dal rumore.
- **Tante traiettorie, a blocchi di $10^5$**: nell'esempio CEV della
  dispensa (40 000 traiettorie) il rumore copre il bias (12,19 con 52
  passi, 12,43 con 252). Qui $5 \cdot 10^5$ traiettorie, errore standard
  circa 0,02 sulla call ATM.
- **Verifica del riferimento** con il troncamento totale (il rimedio
  meno distorto nella prova esplorativa) e passo $1/256$ (base) o
  $1/1024$ (Feller violata).

### Risultati (prova esplorativa, $2 \cdot 10^5$ traiettorie, $T = 1$)

- Caso base: bias di tutti i rimedi sotto il rumore da 16 passi. Con 4
  passi $V$ di Eulero è negativa nell'8% dei passi anche se Feller è
  rispettata: Feller garantisce la positività del processo continuo,
  non dello schema.
- Feller violata, 64 passi: riflessione +2,40 su 7,14 (34%),
  assorbimento +1,19, troncamento parziale +0,17, totale +0,08.

### Problemi

- `octfmt` unisce le righe spezzate con `...`: righe lunghe spezzate
  con variabili intermedie (come previsto).

### Risultati definitivi ($5 \cdot 10^5$ traiettorie; `relazione/output-main.txt`)

- **Riferimento verificato** (exp04): il Monte Carlo con troncamento
  totale ($\Delta t = 1/256$ base, $1/1024$ Feller) coincide con il
  semi-analitico entro 1 errore standard (scarti da −0,52 a +0,82) per
  $T = 1, 2, 5$, nei due casi. La questione aperta della fase 1 è
  chiusa. La formulazione originale sbaglia dove previsto (Feller,
  $T = 2$: −0,87, prezzo negativo).
- **Caso base** (exp03): bias visibile solo fino a 8 passi (con 4:
  riflessione +0,26, troncamento totale +0,09); da 16 passi tutti
  sotto il rumore (2 es ≈ 0,03).
- **Feller violata** (exp03): con 256 passi riflessione +1,62 (23% del
  prezzo), assorbimento +0,85, troncamento parziale +0,059, totale
  +0,038. Ordine empirico circa 0,25 per riflessione e assorbimento
  (il bias cala del 15-20% a ogni dimezzamento), circa 1 per i
  troncamenti. Bias sempre positivo.
- Tempo: `main.m` completo circa 6 minuti, quasi tutto exp03 (3 min)
  ed exp04.

### Decisioni

- **Figura di exp03**: i punti con |bias| sotto 2 errori standard non
  si disegnano (erano rumore: nel caso base un punto scendeva a
  $10^{-5}$ per caso); aggiunta la retta di pendenza 1. Scelta di
  Claude, da confermare.
- **Spiegazione del bias positivo** (riflessione e assorbimento
  aggiungono varianza; i troncamenti lasciano che la deriva riporti su
  $\tilde V$): scritta nella relazione come interpretazione di Claude,
  non verificata. Verifica possibile: varianza media simulata contro
  $\mathbb{E}[V(t)]$.

### Problemi

- Troncamento totale: bias a 256 passi uguale a quello a 128 (0,038)
  invece di dimezzarsi; circa 1,5 errori standard di scarto, quindi
  rumore. Con $5 \cdot 10^5$ traiettorie non si risolvono bias sotto
  0,03.
- La versione finale della relazione è già a 6 pagine senza smile e
  conclusioni: andrà tagliata (tabella dei rimedi, tabella di verifica
  ridotta, figure più basse).

### Aperto

- Fase 3: smile.
- Confronto con valori pubblicati (facoltativo).

## 2026-11-30: fase 3, smile

### Fatto

- `src/vol_implicita.m`: bisezione come nelle slide 05 (intervallo
  $[0, \sigma_B]$, arresto su $\sigma_B - \sigma_A \le \varepsilon$,
  punto medio finale), con il prezzo per $\sigma = 0$ calcolato a parte
  (valore intrinseco scontato del forward).
- `src/smile_heston.m`: volatilità implicita dei prezzi di Heston.
- Test 16-19: bisezione su prezzi Black-Scholes (call e put, errore
  $3{,}7 \cdot 10^{-9}$), `NaN` fuori intervallo, smile simmetrico in
  $\ln(E/F)$ con $\rho = 0$.
- `exp/exp05_smile.m` (figura e tabella: $\rho$, $k$, $T$),
  `exp/exp06_limiti_iv.m` (limiti lontano dal denaro).
- Relazione: sezione 4.

### Decisioni

Prese da Claude, da confermare.

- **Intervallo $[0, 2]$ e $\varepsilon = 10^{-8}$**: le slide usano
  $[0; 0{,}6]$ "o anche più grande (es. $[0, 2]$)" e $10^{-6}$. Con
  $[0; 0{,}6]$ alcuni casi ($k = 1$, strike bassi) sarebbero vicini al
  bordo; $10^{-8}$ costa 28 iterazioni invece di 20.
- **`NaN` se $f$ non cambia segno**, invece di restituire un numero
  (le slide non trattano il caso).
- **Opzione fuori dal denaro** per ogni strike (put sotto il forward,
  call sopra): stessa volatilità per la parità put-call, errore
  assoluto più piccolo.
- **Varianti dello smile**: un parametro alla volta rispetto al caso
  base: $\rho \in \{-0{,}7, 0, 0{,}7\}$, $k \in \{0{,}1; 0{,}3; 1\}$,
  $T \in \{0{,}25; 1; 5\}$, strike da 60 a 160.
- **Soglia $10^{-9}$ sul prezzo** per disegnare un punto (vedi
  exp06).

### Risultati

- Caso base: volatilità implicita da 0,2429 ($E = 70$) a 0,1587
  ($E = 130$): skew dovuto a $\rho < 0$.
- $\rho$ decide il verso dell'inclinazione; $\rho = 0$ smile simmetrico.
- $k$ amplifica: con $k = 1$ minimo marcato intorno a $E = 118$
  (0,1226 a $E = 115$, 0,1289 a 130); $k = 0{,}1$ quasi piatto.
- $T$ appiattisce verso $\sqrt{\theta} = 0{,}2$ ($T = 5$: da 0,2128 a
  0,1851).
- Limiti (exp06, $T = 0{,}25$): volatilità implicita accurata
  (errore < $10^{-6}$) finché il prezzo supera circa $10^{-8}$; sotto,
  il prezzo è dell'ordine del proprio errore ($10^{-11}$-$10^{-10}$):
  errore $10^{-2}$ a $E = 20$ e $200$, valore privo di senso a
  $E = 1000$ (0,68 per un prezzo vero nullo), prezzi negativi (quindi
  `NaN`) a $E = 250$-$500$.

### Problemi

- **Stima sbagliata dell'errore sul prezzo** (Claude): prima versione
  di exp06 con $10^{-12}$ (tolleranza assoluta della quadratura). A
  $E = 1000$ il prezzo calcolato era $8 \cdot 10^{-11}$: le formule
  sommano termini grandi che si cancellano, e conta la tolleranza
  relativa sull'integrale ($10^{-10}$). Sostituita con lo scarto fra
  P1/P2 e Lewis.
- **Collegamento sbagliato** (Claude): nella prima stesura la
  simmetria dello smile con $\rho = 0$ era motivata con la parità in
  $k$ del prezzo, che non la implica. Corretto: la simmetria è solo
  constatata numericamente.
- Lo scarto del test di simmetria è esattamente zero: non è un caso
  sospetto, la bisezione restituisce punti medi della stessa
  suddivisione di $[0, 2]$.
- Costrutto valido solo in Octave (`arrayfun(...){:}`) in exp05:
  sostituito, per restare compatibili con MATLAB.

### Aperto

- Il nucleo (fasi 1-3) è completo. Restano: decisioni da confermare,
  estensione sì/no, relazione (introduzione, conclusioni, taglio a 6
  pagine), bibliografia da controllare, preparazione al colloquio.
