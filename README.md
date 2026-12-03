# Network Simplex Solver

An interactive command-line calculator written in **C++20** (with no external dependencies) to solve and verify **Minimum-Cost Network Flow (MCNF)** problems step-by-step using the **Capacitated Network Simplex Algorithm** (*Operations Research* course).

## Features

- **Exact flow and node potential calculation:** Solves the system on the spanning tree $T$ via leaf peeling/traversal and computes node potentials $\pi$.
- **Optimality and degeneracy analysis:** Computes reduced costs $c^\pi_{ij}$ for non-basic arcs ($L$ and $U$) and automatically checks for primal degeneracy (flows at bounds in $T$) and dual degeneracy ($c^\pi = 0$ out of basis).
- **Step-by-step pivoting:** Identifies the fundamental cycle, calculates $\theta^+$, $\theta^-$, and $\theta = \min(\theta^+, \theta^-)$, handles *bound flips* ($e_{\text{out}} = e_{\text{in}}$), and updates the $(T, U, L)$ partition.
- **Full Bland's anti-cycling rule:** Applies lexicographical ordering of arcs $(u, v)$ both when selecting the entering arc (with optional manual selection) and when breaking ties for the leaving arc on $\theta$.
- **Usage modes:** Supports manual input for arbitrary networks as well as direct execution of a built-in test preset.

## Conventions

| Quantity | Convention |
| :--- | :--- |
| **Flow balance at node $i$** | $\text{inflow} - \text{outflow} = b_i$ ($b_i < 0$ supply/source, $b_i > 0$ demand/sink, $\sum b_i = 0$) |
| **Node potentials $\pi$** | $\pi_1 = 0$, with $\pi_j - \pi_i = c_{ij}$ for every arc $(i,j) \in T$ |
| **Reduced cost** | $c^\pi_{ij} = c_{ij} + \pi_i - \pi_j$ |
| **Optimality conditions** | $c^\pi_{ij} \ge 0 \;\forall (i,j) \in L$ and $c^\pi_{ij} \le 0 \;\forall (i,j) \in U$ |

## Build and Run

Requires a compiler with **C++20** support (`g++ >= 11`, `clang++ >= 14`, or MSVC).

### From terminal (`g++`)

```bash
g++ -std=c++20 -O2 es1_simplesso_reti_cpp20-v2.cpp -o network_simplex
./network_simplex
```
