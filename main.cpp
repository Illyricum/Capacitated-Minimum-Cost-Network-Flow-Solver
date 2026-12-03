#include <algorithm>
#include <cmath>
#include <concepts>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace rng = std::ranges;

struct Arco {
    int u{};
    int v{};
    double costo{};
    double cap{};
};

constexpr double EPS = 1e-7;

[[nodiscard]] constexpr bool isZero(double x) noexcept {
    return std::fabs(x) < EPS;
}

[[nodiscard]] bool contiene(std::span<const int> vec, int val) {
    return rng::find(vec, val) != vec.end();
}

[[nodiscard]] std::optional<int> trovaArco(std::span<const Arco> archi, int u, int v) {
    auto it = rng::find_if(archi, [u, v](const Arco& a) {
        return a.u == u && a.v == v;
    });
    if (it == archi.end()) return std::nullopt;
    return static_cast<int>(std::distance(archi.begin(), it));
}

[[nodiscard]] bool verificaAlbero(int n, std::span<const Arco> archi, std::span<const int> T) {
    if (static_cast<int>(T.size()) != n - 1) return false;
    std::vector<std::vector<int>> adj(n + 1);
    for (int idx : T) {
        adj[archi[idx].u].push_back(archi[idx].v);
        adj[archi[idx].v].push_back(archi[idx].u);
    }
    std::vector<bool> vis(n + 1, false);
    std::queue<int> q;
    q.push(1);
    vis[1] = true;
    int count = 0;
    while (!q.empty()) {
        int curr = q.front();
        q.pop();
        ++count;
        for (int nxt : adj[curr]) {
            if (!vis[nxt]) {
                vis[nxt] = true;
                q.push(nxt);
            }
        }
    }
    return count == n;
}

// Convenzione del corso: entranti - uscenti = b_i (b_i < 0 sorgente, b_i > 0 pozzo)
[[nodiscard]] std::vector<double> calcolaFlussi(
    int n,
    std::span<const Arco> archi,
    std::span<const double> b,
    std::span<const int> T,
    std::span<const int> U
) {
    std::vector<double> x(archi.size(), 0.0);
    std::vector<double> b_res(b.begin(), b.end());

    for (int idx : U) {
        x[idx] = archi[idx].cap;
        b_res[archi[idx].u] += x[idx];
        b_res[archi[idx].v] -= x[idx];
    }

    struct EdgeAdj {
        int to;
        int idx;
        int dir; // +1 esce dal nodo, -1 entra nel nodo
    };

    std::vector<std::vector<EdgeAdj>> adj(n + 1);
    std::vector<int> deg(n + 1, 0);
    for (int idx : T) {
        int u = archi[idx].u;
        int v = archi[idx].v;
        adj[u].push_back({.to = v, .idx = idx, .dir = +1});
        adj[v].push_back({.to = u, .idx = idx, .dir = -1});
        ++deg[u];
        ++deg[v];
    }

    std::queue<int> foglie;
    std::vector<bool> rimosso(n + 1, false);
    for (int i : std::views::iota(1, n + 1)) {
        if (deg[i] == 1) foglie.push(i);
    }

    while (!foglie.empty()) {
        int leaf = foglie.front();
        foglie.pop();
        if (rimosso[leaf] || deg[leaf] == 0) continue;
        rimosso[leaf] = true;

        for (const auto& e : adj[leaf]) {
            if (!rimosso[e.to]) {
                double flow = (e.dir == +1) ? -b_res[leaf] : b_res[leaf];
                if (std::fabs(flow) < 1e-12) flow = 0.0;
                x[e.idx] = flow;
                b_res[e.to] += (e.dir == +1) ? -flow : +flow;
                if (--deg[e.to] == 1) foglie.push(e.to);
                break;
            }
        }
    }
    return x;
}

// Potenziali pi: pi[1] = 0, pi[v] - pi[u] = c_{uv} per (u,v) in T
[[nodiscard]] std::vector<double> calcolaPotenziali(
    int n,
    std::span<const Arco> archi,
    std::span<const int> T
) {
    struct EdgeAdj {
        int to;
        double delta;
    };
    std::vector<std::vector<EdgeAdj>> adj(n + 1);
    for (int idx : T) {
        adj[archi[idx].u].push_back({.to = archi[idx].v, .delta = +archi[idx].costo});
        adj[archi[idx].v].push_back({.to = archi[idx].u, .delta = -archi[idx].costo});
    }

    std::vector<double> pi(n + 1, 0.0);
    std::vector<bool> vis(n + 1, false);
    std::queue<int> q;
    q.push(1);
    vis[1] = true;
    while (!q.empty()) {
        int curr = q.front();
        q.pop();
        for (const auto& e : adj[curr]) {
            if (!vis[e.to]) {
                vis[e.to] = true;
                pi[e.to] = pi[curr] + e.delta;
                q.push(e.to);
            }
        }
    }
    return pi;
}

struct ArcoCiclo {
    int idx;
    int orient; // +1 concorde, -1 discorde
};

[[nodiscard]] std::vector<ArcoCiclo> trovaCiclo(
    int n,
    std::span<const Arco> archi,
    std::span<const int> T,
    int e_in,
    bool da_L
) {
    struct EdgeAdj {
        int to;
        int idx;
        int orient;
    };
    std::vector<std::vector<EdgeAdj>> adj(n + 1);
    for (int idx : T) {
        adj[archi[idx].u].push_back({.to = archi[idx].v, .idx = idx, .orient = +1});
        adj[archi[idx].v].push_back({.to = archi[idx].u, .idx = idx, .orient = -1});
    }

    int start  = da_L ? archi[e_in].v : archi[e_in].u;
    int target = da_L ? archi[e_in].u : archi[e_in].v;

    std::vector<int> parent(n + 1, -1);
    std::vector<int> parentEdge(n + 1, -1);
    std::vector<int> parentOrient(n + 1, 0);

    std::queue<int> q;
    q.push(start);
    parent[start] = start;

    while (!q.empty()) {
        int curr = q.front();
        q.pop();
        if (curr == target) break;
        for (const auto& e : adj[curr]) {
            if (parent[e.to] == -1) {
                parent[e.to] = curr;
                parentEdge[e.to] = e.idx;
                parentOrient[e.to] = e.orient;
                q.push(e.to);
            }
        }
    }

    std::vector<ArcoCiclo> ciclo;
    for (int curr = target; curr != start; curr = parent[curr]) {
        ciclo.push_back({.idx = parentEdge[curr], .orient = parentOrient[curr]});
    }
    rng::reverse(ciclo);
    return ciclo;
}

void eseguiSimplessoReti(
    int n,
    const std::vector<Arco>& archi,
    const std::vector<double>& b,
    std::vector<int> T,
    std::vector<int> U,
    int max_passi,
    bool scelta_manuale
) {
    const int m = static_cast<int>(archi.size());
    std::vector<int> L;
    for (int i : std::views::iota(0, m)) {
        if (!contiene(T, i) && !contiene(U, i)) L.push_back(i);
    }

    if (!verificaAlbero(n, archi, T)) {
        std::cout << "\n[ERRORE] Gli archi inseriti per T NON formano un albero di copertura valido!\n";
        return;
    }

    for (int iter : std::views::iota(1, max_passi + 2)) {
        std::cout << "\n============================================================\n";
        std::cout << "                    ITERAZIONE " << iter << "\n";
        std::cout << "============================================================\n";

        auto x  = calcolaFlussi(n, archi, b, T, U);
        auto pi = calcolaPotenziali(n, archi, T);

        auto stampaInsieme = [&](std::string_view nome, std::span<const int> s) {
            std::cout << "Archi in " << nome << ": ";
            if (s.empty()) std::cout << "(nessuno)";
            for (int i : s) std::cout << "(" << archi[i].u << "," << archi[i].v << ") ";
            std::cout << "\n";
        };
        stampaInsieme("T", T);
        stampaInsieme("U", U);
        stampaInsieme("L", L);
        std::cout << "\n";

        bool ammissibile = true;
        double costo_tot = 0.0;
        std::cout << "Flusso x = ( ";
        for (int i : std::views::iota(0, m)) {
            std::cout << x[i] << (i + 1 < m ? ", " : " ");
            costo_tot += archi[i].costo * x[i];
            if (x[i] < -EPS || x[i] > archi[i].cap + EPS) ammissibile = false;
        }
        std::cout << ")\nCosto totale del flusso: " << costo_tot << "\n";
        if (!ammissibile) {
            std::cout << "[ATTENZIONE] Il flusso corrente NON e' ammissibile (viola 0 <= x_e <= u_e)!\n";
        }

        std::cout << "Potenziali pi = ( ";
        for (int i : std::views::iota(1, n + 1)) {
            std::cout << pi[i] << (i < n ? ", " : " ");
        }
        std::cout << ")\n\n";

        std::vector<double> c_pi(m, 0.0);
        std::vector<int> violanti;
        bool pot_degenere = false;

        std::cout << "Costi ridotti archi fuori base (c_pi = c_ij + pi_i - pi_j):\n";
        for (int i : std::views::iota(0, m)) {
            c_pi[i] = archi[i].costo + pi[archi[i].u] - pi[archi[i].v];
            bool inL = contiene(L, i);
            bool inU = contiene(U, i);
            if (inL || inU) {
                std::cout << "  [" << i + 1 << "] (" << archi[i].u << "," << archi[i].v << ") in "
                          << (inL ? "L" : "U") << " -> c_pi = " << std::setw(6) << c_pi[i];
                if (isZero(c_pi[i])) {
                    pot_degenere = true;
                    std::cout << "  [DEGENERE = 0]";
                }
                if ((inL && c_pi[i] < -EPS) || (inU && c_pi[i] > EPS)) {
                    violanti.push_back(i);
                    std::cout << "  <-- VIOLA OTTIMALITA'";
                }
                std::cout << "\n";
            }
        }

        auto isAlBordo = [&](int idx) {
            return isZero(x[idx]) || isZero(x[idx] - archi[idx].cap);
        };
        bool flusso_degenere = rng::any_of(T, isAlBordo);

        std::cout << "\nFlusso degenere?     " << (flusso_degenere ? "SI" : "NO");
        if (flusso_degenere) {
            std::cout << " (archi di T al bordo: ";
            for (int idx : T | std::views::filter(isAlBordo)) {
                std::cout << "(" << archi[idx].u << "," << archi[idx].v << ")=" << x[idx] << " ";
            }
            std::cout << ")";
        }
        std::cout << "\nPotenziali degeneri? " << (pot_degenere ? "SI" : "NO") << "\n";

        if (violanti.empty()) {
            std::cout << "\n>>> FLUSSO OTTIMO RAGGIUNTO! <<<\n";
            break;
        }
        if (iter == max_passi + 1) {
            std::cout << "\n(Completati i " << max_passi << " passi richiesti.)\n";
            break;
        }

        // Regola di Bland per arco entrante: indice minimo (ordine lessicografico)
        int e_in = violanti.front();
        if (scelta_manuale && violanti.size() > 1) {
            std::cout << "\nArchi candidati ad entrare:\n";
            for (int k : std::views::iota(0, static_cast<int>(violanti.size()))) {
                int idx = violanti[k];
                std::cout << "  " << k + 1 << ") (" << archi[idx].u << "," << archi[idx].v
                          << ") [c_pi = " << c_pi[idx] << "]\n";
            }
            std::cout << "Scegli quale arco far entrare (1-" << violanti.size() << ", 0 per Bland): ";
            int sc = 0;
            std::cin >> sc;
            if (sc >= 1 && sc <= static_cast<int>(violanti.size())) e_in = violanti[sc - 1];
        }

        bool da_L = contiene(L, e_in);
        std::cout << "\nArco entrante (Bland): (" << archi[e_in].u << "," << archi[e_in].v
                  << ") da " << (da_L ? "L" : "U") << " (c_pi = " << c_pi[e_in] << ")\n";

        auto ciclo = trovaCiclo(n, archi, T, e_in, da_L);
        std::cout << "Ciclo fondamentale:\n";
        std::cout << "  (" << archi[e_in].u << "," << archi[e_in].v << ") ["
                  << (da_L ? "+" : "-") << " entrante, cap=" << archi[e_in].cap << "]\n";
        for (const auto& [idx, orient] : ciclo) {
            std::cout << "  (" << archi[idx].u << "," << archi[idx].v << ") ["
                      << (orient > 0 ? "+ concorde" : "- discorde")
                      << ", x=" << x[idx] << ", u=" << archi[idx].cap << "]\n";
        }

        double theta_plus  = da_L ? archi[e_in].cap : std::numeric_limits<double>::infinity();
        double theta_minus = da_L ? std::numeric_limits<double>::infinity() : archi[e_in].cap;

        for (const auto& [idx, orient] : ciclo) {
            if (orient > 0) {
                theta_plus = std::min(theta_plus, archi[idx].cap - x[idx]);
            } else {
                theta_minus = std::min(theta_minus, x[idx]);
            }
        }

        double theta = std::min(theta_plus, theta_minus);
        std::cout << "theta+ = " << theta_plus << "\n";
        std::cout << "theta- = " << theta_minus << "\n";
        std::cout << "theta  = " << theta << "\n";

        // Regola di Bland COMPLETA per arco uscente:
        // raccoglie tutti gli archi bloccanti (che raggiungono theta) e sceglie quello di indice minimo.
        struct CandidatoUscente {
            int idx;
            bool in_L; // true -> va in L, false -> va in U
        };

        std::vector<CandidatoUscente> blocchi;
        if (std::fabs(archi[e_in].cap - theta) < EPS) {
            blocchi.push_back({.idx = e_in, .in_L = !da_L});
        }
        for (const auto& [idx, orient] : ciclo) {
            double margine = (orient > 0) ? (archi[idx].cap - x[idx]) : x[idx];
            if (std::fabs(margine - theta) < EPS) {
                blocchi.push_back({.idx = idx, .in_L = (orient < 0)});
            }
        }

        if (blocchi.size() > 1) {
            std::cout << "Parita' su theta tra archi bloccanti: ";
            for (const auto& b_cand : blocchi) {
                std::cout << "(" << archi[b_cand.idx].u << "," << archi[b_cand.idx].v << ") ";
            }
            std::cout << "-> spareggio con Bland (indice minimo).\n";
        }

        auto [e_out, esce_in_L] = *rng::min_element(blocchi, {}, &CandidatoUscente::idx);

        std::cout << "Arco uscente (Bland): (" << archi[e_out].u << "," << archi[e_out].v
                  << ") -> va in " << (esce_in_L ? "L" : "U") << "\n";

        if (e_out == e_in) {
            if (da_L) { std::erase(L, e_in); U.push_back(e_in); }
            else      { std::erase(U, e_in); L.push_back(e_in); }
        } else {
            std::erase(T, e_out);
            T.push_back(e_in);
            if (da_L) std::erase(L, e_in); else std::erase(U, e_in);
            if (esce_in_L) L.push_back(e_out); else U.push_back(e_out);
        }
        rng::sort(T);
        rng::sort(U);
        rng::sort(L);
    }
}

void inserimentoManuale() {
    int n{}, m{};
    std::cout << "\nNumero di nodi (n): ";
    std::cin >> n;
    std::vector<double> b(n + 1, 0.0);
    std::cout << "Inserisci i bilanci b_i per i nodi 1.." << n
              << " (negativo=sorgente, positivo=pozzo):\n";
    double somma = 0.0;
    for (int i : std::views::iota(1, n + 1)) {
        std::cout << "  b[" << i << "] = ";
        std::cin >> b[i];
        somma += b[i];
    }
    if (!isZero(somma)) {
        std::cout << "[ATTENZIONE] La somma dei bilanci e' " << somma << " != 0!\n";
    }

    std::cout << "\nNumero di archi (m): ";
    std::cin >> m;
    std::vector<Arco> archi(m);
    std::cout << "Inserisci per ogni arco: partenza arrivo costo capacita'\n";
    for (int i : std::views::iota(0, m)) {
        std::cout << "  Arco " << i + 1 << " (u v c cap): ";
        std::cin >> archi[i].u >> archi[i].v >> archi[i].costo >> archi[i].cap;
    }

    // Ordinamento lessicografico per (u, v) per garantire ordine standard di Bland e del vettore x
    rng::sort(archi, [](const Arco& a, const Arco& b) {
        return std::tie(a.u, a.v) < std::tie(b.u, b.v);
    });

    std::cout << "\nArchi ordinati lessicograficamente (ordine del vettore flusso x e di Bland):\n";
    for (int i : std::views::iota(0, m)) {
        std::cout << "  [" << i + 1 << "] (" << archi[i].u << "," << archi[i].v
                  << ")  c=" << archi[i].costo << ", cap=" << archi[i].cap << "\n";
    }

    std::vector<int> T;
    std::cout << "\nInserisci i " << n - 1 << " archi dell'albero T come coppie 'u v':\n";
    while (static_cast<int>(T.size()) < n - 1) {
        int u{}, v{};
        std::cout << "  Arco T " << T.size() + 1 << " (u v): ";
        std::cin >> u >> v;
        if (auto idx = trovaArco(archi, u, v)) {
            T.push_back(*idx);
        } else {
            std::cout << "  [Errore] Arco (" << u << "," << v << ") non esistente! Riprova.\n";
        }
    }

    int kU{};
    std::cout << "\nQuanti archi sono inizialmente in U (saturi)? ";
    std::cin >> kU;
    std::vector<int> U;
    while (static_cast<int>(U.size()) < kU) {
        int u{}, v{};
        std::cout << "  Arco U " << U.size() + 1 << " (u v): ";
        std::cin >> u >> v;
        if (auto idx = trovaArco(archi, u, v)) {
            U.push_back(*idx);
        } else {
            std::cout << "  [Errore] Arco non esistente! Riprova.\n";
        }
    }

    int passi{};
    char man{};
    std::cout << "\nQuanti passi del simplesso vuoi eseguire? ";
    std::cin >> passi;
    std::cout << "Vuoi scegliere manualmente l'arco entrante in caso di piu' candidati? (s/n): ";
    std::cin >> man;

    rng::sort(T);
    rng::sort(U);
    eseguiSimplessoReti(n, archi, b, std::move(T), std::move(U), passi, (man == 's' || man == 'S'));
}

void caricaEsempio() {
    constexpr int n = 6;
    const std::vector<double> b = {0, -5, -3, -6, 4, 4, 6};
    const std::vector<Arco> archi = {
        {.u = 1, .v = 2, .costo = 8, .cap = 12},
        {.u = 1, .v = 3, .costo = 8, .cap = 5},
        {.u = 2, .v = 3, .costo = 4, .cap = 11},
        {.u = 2, .v = 4, .costo = 3, .cap = 5},
        {.u = 2, .v = 6, .costo = 4, .cap = 11},
        {.u = 3, .v = 4, .costo = 8, .cap = 11},
        {.u = 3, .v = 5, .costo = 9, .cap = 8},
        {.u = 3, .v = 6, .costo = 7, .cap = 8},
        {.u = 4, .v = 6, .costo = 4, .cap = 12},
        {.u = 5, .v = 6, .costo = 8, .cap = 4}
    };
    std::cout << "\nCaricato esempio Fac-simile 2-12-26 (Esercizio 1, 2 passi, regola Bland completa).\n";
    eseguiSimplessoReti(n, archi, b, {0, 2, 5, 6, 8}, {1}, 2, false);
}

int main() {
    while (true) {
        std::cout << "\n========================================\n";
        std::cout << "  CALCOLATRICE ES 1: SIMPLESSO SU RETI\n";
        std::cout << "========================================\n";
        std::cout << "1. Inserisci nuova rete manualmente\n";
        std::cout << "2. Esegui esempio Fac-simile (2-12-26)\n";
        std::cout << "0. Esci\n";
        std::cout << "Scelta: ";
        int sc{};
        if (!(std::cin >> sc) || sc == 0) break;
        if (sc == 1) inserimentoManuale();
        else if (sc == 2) caricaEsempio();
    }
    return 0;
}