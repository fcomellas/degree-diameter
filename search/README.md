# Search for a (8,4)-graph with more than 1100 vertices

Current record in the degree/diameter table: **(Δ,D) = (8,4), order 1100**
(Loz_1100, voltage graph on Z20 ⋊ Z55, E. Loz 2006; Cayley versions F. Comellas 2023).
Moore bound: 3201.

## Method

Cayley graphs Cay(G,S) with |S| = 8 (S = S⁻¹, involutions count once) on
metacyclic groups G = Z_m ⋊_r Z_n, (x,y)(u,v) = (x+u mod m, y·r^u + v mod n).
Cayley graphs are vertex-transitive, so one BFS from the identity gives the
diameter.

* `cayley_search.c`: random sampling of generator sets.
* `cayley_climb.c`: hill-climbing, with optional simulated annealing, on the
  number of vertices within distance 4 of the identity. A move replaces one
  generator (an involution or an {a, a⁻¹} pair).
* `cayley_tabu.c`: tabu search. Each step tries all 4·N single-generator
  replacements, using a precomputed multiplication table. Ties are broken by the
  size of the radius-3 ball. It finds the 1100 graph on Z20 ⋊₂ Z55 in about 9 s.
* `lift_tabu.c`: tabu search over the voltages of a regular voltage lift of a
  small base multigraph (loops allowed) on Z_m ⋊ Z_n. It runs one BFS per
  fibre root, and spanning-tree voltages are fixed to the identity.
  Usage: `./lift_tabu "k:s-t,..." m n r seconds seed [tenure] [restart_after]`.
* `run_lift.sh`: runs `lift_tabu` over a slice of a group list.
* `groups.py`: lists metacyclic groups of order N up to the choice of ⟨r⟩.
* `run_slice.sh`: runs `cayley_climb` over a slice of the group list.

```
gcc -O3 -march=native -o cayley_climb cayley_climb.c -lm
./cayley_climb 20 55 2 60 1          # m n r seconds seed [stall] [T]
```

## Calibration

`cayley_climb` finds diameter-4 Cayley graphs of order 1100 on Z20 ⋊₂ Z55 and
Z20 ⋊₃ Z55 within seconds, so it can reach the current record:

```
N=1100 m=20 n=55 r=2 gens: (9,2) (11,29) (8,1) (12,29) (4,28) (16,12) (19,41) (1,28)
N=1100 m=20 n=55 r=3 gens: (12,38) (8,52) (11,46) (9,47) (19,17) (1,4) (12,54) (8,16)
```

## Results (December 2026): no improvement

* All 1156 metacyclic groups (up to ⟨r⟩) of order 1101–1200 were screened
  with 2–3 s of hill-climbing each. There were **no hits**.
* The 8 closest groups got 135 s each, and the two best also got 270 s of
  annealing (stall 20000, T = 1.5). There were **no hits**.

Closest near-misses (vertices within distance 4 of the identity):

| N    | group         | best reached |
|------|---------------|--------------|
| 1140 | Z12 ⋊₈ Z95    | 1138 / 1140  |
| 1143 | Z9 ⋊₂₂ Z127   | 1137 / 1143  |
| 1134 | Z18 ⋊₄₀ Z63   | 1129 / 1134  |
| 1155 | Z15 ⋊₄ Z77    | 1149 / 1155  |
| 1134 | Z6 ⋊₇₃ Z189   | 1128 / 1134  |

`screening_summary.txt` has the columns: missing vertices, N, m, n, r, best.

## Second round (21 Dec 2026): longer runs, still no improvement

| Group | Method, time | Best reached |
|---|---|---|
| Z12 ⋊_r Z95, all 11 classes of r | hill-climbing, 80 s each | 1138/1140 (r=8), 1136 (r=7) |
| Z12 ⋊₈ Z95 | hill-climbing 9 min + annealing 9 min | 1138/1140 |
| Z12 ⋊₈ Z95 | tabu, 1.5 min + 9 min | 1138/1140 |
| Z12 ⋊₇ Z95 | tabu, 9 min | 1136/1140 |
| Z9 ⋊₂₂ Z127 | tabu, 9 min | 1137/1143 |
| Z15 ⋊₄ Z77 | tabu, 9 min | 1151/1155 |

Every method stalls at exactly 1138/1140 on Z12 ⋊₈ Z95, which suggests that
this group may not have a diameter-4 Cayley graph of degree 8. Z15 ⋊₄ Z77 got
closer under tabu search (4 missing, down from 6).

## Third round (21 Dec 2026): voltage lifts, no improvement

The score is the sum over fibre roots of |B4| (target: k·|lift|), so the gap
counts missing (root, vertex) pairs.

| Base graph (degree 8) | Groups screened | Lift orders | Best gap |
|---|---|---|---|
| 2 vertices, 2 loops each + 4 parallel edges | 171 groups of order 552–570, 10 s each | 1104–1140 | 14 (558: Z9 ⋊₅ Z62; 570: Z6 ⋊₁₁ Z95) |
| 2 vertices, 1 loop each + 6 parallel edges | top 4 groups, 40 s | 1110–1140 | 10 (555: Z15 ⋊₁₀ Z37) |
| 2 vertices, 3 loops each + 2 parallel edges | top 4, 40 s | | 14 |
| 2 vertices, 8 parallel edges (bipartite) | top 4, 40 s | | > 400 |
| 3 vertices, 1 loop each + triple edges | 106 groups of order 368–380, 9–10 s | 1104–1140 | 21 |
| 4 vertices, 1 loop each + double edges (2K4) | 107 groups of order 276–290, 9–10 s | 1104–1160 | 40 |

Nine-minute tabu runs on the two best 2-vertex lifts got to gaps of 12
(Z15 ⋊ Z37, 1-loop base) and 12 (Z6 ⋊₁₁ Z95, 2-loop base). With these base
graphs and metacyclic groups, lifts are not closer than the Cayley search
(best: 2 vertices missing at 1140). The calibration run on a 2-vertex lift with
Γ = Z10 ⋊₄ Z55 (order 1100) reached 2187/2200 in 15 s but did not close the gap.

## Next steps

* Run longer and with more seeds on Z12 ⋊ Z95 (all ⟨r⟩), Z9 ⋊ Z127 and Z15 ⋊ Z77.
* Widen the group families: direct products with metacyclic groups,
  Z_a ⋊ (Z_b × Z_c), and groups from GAP's SmallGroups library where that is available.
* Use voltage lifts (non-Cayley), as in Loz_1100: a small base graph with
  voltages in a group of order about 1100/|V(base)|.
