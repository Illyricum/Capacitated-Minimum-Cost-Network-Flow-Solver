# Network Simplex Solver

Calcolatrice interattiva da riga di comando scritta in **C++20** (senza dipendenze esterne) per risolvere e verificare passo-passo esercizi di **Flusso di Costo Minimo** tramite l'**Algoritmo del Simplesso su Reti Capacitato** (corso di *Ricerca Operativa*).

## Funzionalità

- **Calcolo esatto di flussi e potenziali:** risoluzione del sistema sull'albero di copertura $T$ tramite visita/peeling delle foglie e calcolo dei potenziali $\pi$ ai nodi.
- **Analisi di ottimalità e degenerazione:** calcolo dei costi ridotti $c^\pi_{ij}$ sugli archi fuori base ($L$ e $U$) e verifica automatica di degenerazione primale (flussi al bordo in $T$) e duale ($c^\pi = 0$ fuori base).
- **Pivoting passo-passo:** individuazione del ciclo fondamentale, calcolo di $\theta^+$, $\theta^-$ e $\theta = \min(\theta^+, \theta^-)$, gestione dei *bound flip* ($e_{\text{out}} = e_{\text{in}}$) e aggiornamento delle partizioni $(T, U, L)$.
- **Regola anticiclo di Bland completa:** ordinamento lessicografico degli archi $(u, v)$ applicato sia alla scelta dell'arco entrante (con possibilità di scelta manuale) sia allo spareggio dell'arco uscente in caso di parità su $\theta$.
- **Modalità d'uso:** inserimento manuale di reti arbitrarie oppure esecuzione diretta del preset di test integrato.

## Convenzioni adottate

| Grandezza | Convenzione |
| :--- | :--- |
| **Bilancio al nodo $i$** | $\text{flusso entrante} - \text{flusso uscente} = b_i$ ($b_i < 0$ sorgente, $b_i > 0$ pozzo, $\sum b_i = 0$) |
| **Potenziali $\pi$** | $\pi_1 = 0$, con $\pi_j - \pi_i = c_{ij}$ per ogni arco $(i,j) \in T$ |
| **Costo ridotto** | $c^\pi_{ij} = c_{ij} + \pi_i - \pi_j$ |
| **Condizioni di ottimalità** | $c^\pi_{ij} \ge 0 \;\forall (i,j) \in L$ e $c^\pi_{ij} \le 0 \;\forall (i,j) \in U$ |

## Compilazione ed esecuzione

Richiede un compilatore con supporto **C++20** (`g++ >= 11`, `clang++ >= 14` o MSVC).

### Da terminale (`g++`)

```bash
g++ -std=c++20 -O2 es1_simplesso_reti_cpp20-v2.cpp -o simplesso_reti
./simplesso_reti
```
