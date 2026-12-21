# Large Cayley graphs of degree 13 and diameter 3

New largest known Cayley graphs for the degree–diameter problem with degree Δ = 13 and diameter D = 3,
found by computer search on 2026-12-20/21. Previous Cayley record: 684 vertices.
The largest known (13,3) graph overall has 856 vertices (Pelekhaty 2021, not a Cayley graph).
Moore bound: 2042.

| Order | Group | Structure | Involutions in S | Distance distribution | Edge list |
|------:|-------|-----------|:----------------:|-----------------------|-----------|
| **816** | `SmallGroup(816,191)` | C6 × (C17 ⋊ C8) | 3 | 1, 13, 156, 646 | [`graphs/edges_13_3_816.txt`](graphs/edges_13_3_816.txt) |
| 810 | `SmallGroup(810,23)` | C5 × (((C9 × C3) ⋊ C3) ⋊ C2) | 1 | 1, 13, 152, 644 | [`graphs/edges_13_3_810.txt`](graphs/edges_13_3_810.txt) |
| 800 | `SmallGroup(800,517)` | (C5 × C5) ⋊ (C16 ⋊ C2) | 5 | 1, 13, 152, 634 | [`graphs/edges_13_3_800.txt`](graphs/edges_13_3_800.txt) |
| 798 | `SmallGroup(798,2)` | D14 × (C19 ⋊ C3) = Z133 ⋊ Z6 | 1 | 1, 13, 152, 632 | [`graphs/edges_13_3_798.txt`](graphs/edges_13_3_798.txt) |
| 780 | `SmallGroup(780,18)` | C5 ⋊ (C13 ⋊ C12) = Z65 ⋊ Z12 | 1 | 1, 13, 148, 618 | [`graphs/edges_13_3_780.txt`](graphs/edges_13_3_780.txt) |

All five graphs are 13-regular with diameter 3. Each was checked twice: in GAP, by breadth-first search
over the group from the identity, and on the edge list, by breadth-first search from every vertex
(`tools/check_edges.py`). The order-800 graph has automorphism group of order exactly 800 (nauty), so it is a
graphical regular representation: a Cayley graph of `SmallGroup(800,517)` and of no other group.
The order-810 graph has automorphism group of order 2430 = 3 · 810, so it is not a GRR.
The order-816 graph has automorphism group of order exactly 816, so it is a GRR of `SmallGroup(816,191)`.

## Generating sets

`S` is the inverse-closed set of 13 generators. It is listed through `S0`: the first `t` entries of `S0` are
involutions, and every other entry `x` contributes both `x` and `x^-1`. Elements are given in two ways:

* **indices**: 0-based positions in `AsSSortedList(SmallGroup(n,i))`;
* **pc-words** in the generators `f1, f2, ...` of `Pcgs(SmallGroup(n,i))`
  (GAP 4.12.1, SmallGrp library 1.5.3).

### Order 816: `SmallGroup(816,191)`, t = 3
relative orders of the pcgs: `[2, 2, 3, 2, 2, 17]`
```
indices:  [5, 274, 562, 618, 111, 90, 249, 310]
pc-words: [ f5, f2*f5*f6^6, f2*f5*f6^12, f3*f5*f6^13, f1*f3^2*f6^2, f3*f4*f6^2, f1*f2*f4*f6^5, f1*f5*f6^7 ]
```
The group has 35 involutions and centre of order 6. The graph was found in a 60 s tabu run at t = 3 during a
deeper re-screen of orders 812–830 (see Method).

### Order 810: `SmallGroup(810,23)`, t = 1
relative orders of the pcgs: `[2, 3, 5, 3, 3, 3]`
```
indices:  [1, 58, 257, 494, 481, 118, 11]
pc-words: [ f1, f3^2*f5, f3^2*f4*f6^2, f2^2*f3*f4^2*f6^2, f2^2*f3^3*f4*f6, f2*f3*f4^2, f1*f6 ]
```
All 101 generating sets found for this group give isomorphic graphs (class 1 in the order-810 classification below).

### Order 800: `SmallGroup(800,517)`, t = 5
relative orders of the pcgs: `[2, 2, 2, 2, 2, 5, 5]`

```
indices:  [694, 333, 597, 756, 210, 12, 641, 446, 82]
pc-words: [ f2*f3*f4*f6^2*f7^4, f2*f3*f4*f5*f6*f7, f2*f3*f4*f6^4*f7, f2*f3*f4*f6^3*f7^4, f2*f3*f4*f6^2,
            f1*f6, f1*f2*f3*f4*f5*f6^3*f7, f1*f3*f5*f6*f7^3, f1*f2*f3*f6 ]
```
A second generating set, found independently, gives an isomorphic graph (same nauty canonical form);
its edge list is [`graphs/edges_13_3_800_b.txt`](graphs/edges_13_3_800_b.txt):
```
indices:  [599, 593, 114, 693, 212, 537, 460, 46, 407]
pc-words: [ f2*f3*f4*f6^2*f7^3, f2*f3*f4*f5*f6^3*f7, f2*f3*f4*f7, f2*f3*f4*f6^3*f7^3, f2*f3*f4*f7^2,
            f1*f2*f3*f4*f6*f7^3, f1*f4*f6*f7^4, f1*f6*f7, f1*f2*f3*f5*f6^3 ]
```

### Order 798: `SmallGroup(798,2)`, t = 1
relative orders of the pcgs: `[2, 3, 7, 19]`
```
indices:  [34, 85, 206, 672, 572, 61, 470]
pc-words: [ f1*f3^3, f1*f2*f4^4, f1*f3^3*f4^5, f2^2*f3^4*f4^14, f1*f2^2*f3*f4^14, f1*f4^4, f2*f3^5*f4^9 ]
```

### Order 780: `SmallGroup(780,18)`, t = 1
relative orders of the pcgs: `[2, 3, 2, 5, 13]`
```
indices:  [70, 196, 577, 582, 35, 233, 659]
pc-words: [ f3*f4^3, f1*f2*f4^3*f5^2, f2^2*f4^2*f5^9, f2*f3*f4^2*f5^9, f2*f5^2, f3*f4*f5^5, f1*f2^2*f4^4*f5^8 ]
```

## Edge lists

One edge per line, `u v` with `u < v`. Vertices are numbered `0 .. N-1`, and vertex `i` is the group element
`AsSSortedList(G)[i+1]`. Vertex `u` is joined to `u*s` for every `s` in `S`.

## Checking a graph in GAP

```gap
Read("tools/verify.g");
Verify(800, 517, [694,333,597,756,210,12,641,446,82], 5);
# SmallGroup(800,517) = (C5 x C5) : (C16 : C2)  |S| = 13 ...
# distance distribution from identity: [ 1, 13, 152, 634 ]  diameter = 3  covered 800/800
```
`tools/edges.g` (`WriteEdges`) regenerates the edge lists, and `python3 tools/check_edges.py FILE` checks one.

## Order 800: classification

All 1197 non-abelian groups of order 800 were screened for 4 s each. The 56 groups that ended within 4
vertices of diameter 3 then got 240 s runs that logged every solution found (2026-12-20/21). The solutions
fall into **5 isomorphism classes**, from **3 groups** (nauty canonical forms, `tools/classify.py`).
The other 53 groups gave no solution. Every class has `|Aut(Γ)| = 800` (it is a graphical regular
representation), so it is a Cayley graph of its own group only.

| Class | Group | Structure | Involutions in S | Distance distribution | Solutions found | Edge list | Generating sets |
|------:|-------|-----------|:---:|-----------------------|:---:|-----------|-----------------|
| 1 | `SmallGroup(800,517)` | (C5 × C5) ⋊ (C16 ⋊ C2) | 5 | 1, 13, 152, 634 | 7 | [`class1_edges.txt`](order800/class1_edges.txt) | [`class1_gensets.txt`](order800/class1_gensets.txt) |
| 2 | `SmallGroup(800,515)` | (C5 × C5) ⋊ ((C8 ⋊ C2) ⋊ C2) | 3 | 1, 13, 154, 632 | 4 | [`class2_edges.txt`](order800/class2_edges.txt) | [`class2_gensets.txt`](order800/class2_gensets.txt) |
| 3 | `SmallGroup(800,432)` | (C5 × C5) ⋊ (C4 . D8) | 5 | 1, 13, 148, 638 | 14 | [`class3_edges.txt`](order800/class3_edges.txt) | [`class3_gensets.txt`](order800/class3_gensets.txt) |
| 4 | `SmallGroup(800,432)` | (C5 × C5) ⋊ (C4 . D8) | 5 | 1, 13, 150, 636 | 5 | [`class4_edges.txt`](order800/class4_edges.txt) | [`class4_gensets.txt`](order800/class4_gensets.txt) |
| 5 | `SmallGroup(800,432)` | (C5 × C5) ⋊ (C4 . D8) | 5 | 1, 13, 152, 634 | 32 | [`class5_edges.txt`](order800/class5_edges.txt) | [`class5_gensets.txt`](order800/class5_gensets.txt) |

Class 1 is the graph in `graphs/edges_13_3_800.txt` (both earlier generating sets belong to it). Each line of
a `classK_gensets.txt` file is `800 <SmallGroup id> t=<t> units: <S0 as indices>`, in the same index
convention as above. Edge lists in `order800/` use the same vertex numbering for their own group. Every class
was checked by BFS from every vertex of its edge list, and one generating set per class was checked in GAP.

A further 46 solutions in `SmallGroup(800,432)` (three 300–400 s runs with t = 5) all fell into classes
3–5, which have now been hit 14, 5 and 32 times. The "Solutions found" column counts distinct generating
sets, 62 in total.

This is a heuristic search, **not a proof of completeness**. Groups that need more than 240 s, or that did
not come within 4 vertices in the 4 s screen, could have been missed.

## Order 810: classification

The 108 non-abelian groups of order 810 were screened for 3 s at each number t = 1, 3, 5, 7 of involutions
in S. The 68 (group, t) pairs that ended within 8 vertices of diameter 3 got 120 s runs that logged every
solution; the 15 pairs then within 2 vertices got 600 s. The solvable groups got more runs: 600 s at their
t, 300 s at the other t values, and 20 min for groups 21, 44 and 45. The 122 solutions fall into
**4 isomorphism classes**, from **4 groups**:

| Class | Group | Structure | Involutions in G | t | Distance distribution | \|Aut(Γ)\| | Solutions found | Edge list | Generating sets |
|------:|-------|-----------|:---:|:---:|-----------------------|:---:|:---:|-----------|-----------------|
| 1 | `SmallGroup(810,23)` | C5 × (((C9 × C3) ⋊ C3) ⋊ C2) | 9 | 1 | 1, 13, 152, 644 | 2430 | 101 | [`class1_edges.txt`](order810/class1_edges.txt) | [`class1_gensets.txt`](order810/class1_gensets.txt) |
| 2 | `SmallGroup(810,44)` | C5 × (((C9 × C3) ⋊ C3) ⋊ C2) | 27 | 3 | 1, 13, 154, 642 | 810 | 8 | [`class2_edges.txt`](order810/class2_edges.txt) | [`class2_gensets.txt`](order810/class2_gensets.txt) |
| 3 | `SmallGroup(810,45)` | C5 × (((C9 × C3) ⋊ C3) ⋊ C2) | 27 | 3 | 1, 13, 156, 640 | 810 | 8 | [`class3_edges.txt`](order810/class3_edges.txt) | [`class3_gensets.txt`](order810/class3_gensets.txt) |
| 4 | `SmallGroup(810,21)` | C5 × (((C3 × C3 × C3) ⋊ C3) ⋊ C2) | 9 | 1 | 1, 13, 152, 644 | 810 | 5 | [`class4_edges.txt`](order810/class4_edges.txt) | [`class4_gensets.txt`](order810/class4_gensets.txt) |

* Groups 23, 44 and 45 have the same GAP structure description but are pairwise non-isomorphic.
* Classes 2–4 are GRRs. The automorphism group of class 1 (order 2430) has exactly 3 regular subgroups of
  order 810, all isomorphic to `SmallGroup(810,23)`. So every class is a Cayley graph of one group only.
* Class 1 is the record graph in `graphs/edges_13_3_810.txt`. Classes 1 and 4 have the same distance
  distribution but are not isomorphic.
* Files follow the same conventions as for order 800. Every class was checked by BFS from every vertex of
  its edge list, and one generating set per class was checked in GAP.
* The last 12 solutions (20 min runs) all fell into known classes. Pairs still 2 vertices short after
  600 s: groups 10, 11, 12, 25 (t = 1), 20, 22, 26, 43, 46 (t = 3), 34 (t = 5), 101 (t = 3, 5), and 44 at t = 1.
  This is a heuristic search, **not a proof of completeness**.

## Order 816: classification

All 200 non-abelian groups of order 816 were screened for 5 s at each t = 1, 3, 5, 7 (675 (group, t) pairs).
The 76 pairs within 10 vertices of diameter 3 (or within 8 in an earlier 60 s screen) got 120 s runs that logged
every solution; the 8 pairs then within 2 got 600 s, and `SmallGroup(816,191)` got 2 × 600 s at t = 3.
Five more generating sets came from an exhaustive search of all lifts of the record's coset pattern modulo
G' = C17 (`tools/liftsearch.c`). The 8 distinct generating sets found give **1 isomorphism class**:

| Class | Group | Structure | Involutions in G | t | Distance distribution | \|Aut(Γ)\| | Generating sets found | Edge list | Generating sets |
|------:|-------|-----------|:---:|:---:|-----------------------|:---:|:---:|-----------|-----------------|
| 1 | `SmallGroup(816,191)` | C6 × (C17 ⋊ C8) | 35 | 3 | 1, 13, 156, 646 | 816 | 8 | [`class1_edges.txt`](order816/class1_edges.txt) | [`class1_gensets.txt`](order816/class1_gensets.txt) |

* Class 1 is the record graph: `order816/class1_edges.txt` has the same edge set as `graphs/edges_13_3_816.txt`.
* Solutions are rare even in group 191: none in 120 s runs at any t, 2 in 2 × 600 s at t = 3.
* Closest unsolved pairs after 600 s: group 188 ≅ C17 ⋊ (A4 ⋊ C4) at t = 5 (1 vertex short); groups 108, 185,
  192, 91 (t = 3), 186 (t = 1, 3) and 187 (t = 7) (2 short).
  This is a heuristic search, **not a proof of completeness**.

## Method

* Every group of the given order is exported from the GAP SmallGroups library as a right-regular permutation
  representation (`tools/export.g`); split metacyclic groups Z_m ⋊ Z_n can also be generated directly
  (`tools/genmeta.py`).
* `tools/search2.c` builds the multiplication table and runs a tabu search over inverse-closed 13-element
  generating sets with a fixed number `t` of involutions. The objective is the number of group elements that
  are products of at most 3 generators. Replacing one generator is evaluated incrementally.
* Abelian groups are excluded by counting: a degree-13 abelian Cayley graph has at most 462 vertices within
  distance 3. Odd orders are impossible because the degree is odd, so `S` must contain an involution.
* Search coverage above 780: non-abelian groups of every even order from 782 to 860 were screened for
  2–4 s each. Orders with more than 60–80 groups were randomly sampled (order 800: all 1197 non-abelian
  groups). About 330 split metacyclic groups of orders 820–1000 were also screened. The closest misses in that first pass were orders 820 (one vertex short) and 816, 840 (two short), even after
  300 s runs.
* Deeper re-screen (order 816 found here): every non-abelian group of order 812–830 that came within 25 vertices
  in the short screens got 60 s at each t = 1, 3, 5 (restarts every 15 s, `search2` mode 4). The order-816 graph
  turned up in `SmallGroup(816,191)` at t = 3, a group that was 8 short in its earlier 4 s screen.
* Search above 816: the non-abelian groups of orders 818–830 within 25, and of orders 831–860 within 14, in the
  short screens got 60 s at each t = 1, 3, 5 (about half of the 831–860 groups within 15–20 as well). The closest
  misses, `SmallGroup(832,181)` ≅ C16 × (C13 ⋊ C4) at t = 1 (best 1 vertex short over about 200 runs of
  15–20 s) and groups 832#248, 832#1076, 840#140, 840#178 (2 short), got 900 s runs without success.
* `tools/liftsearch.c` enumerates every generating set with a given image in G/K (K a small normal subgroup,
  e.g. G' = C13 or C17), modulo the automorphisms of G that fix every coset of K (`tools/liftexport.g`).
  On the tabu search's near misses it never improved the tabu result, so the tabu search already finds the best
  lift of the coset pattern it reaches.
* All of this is heuristic: no search here proves that a larger Cayley graph does not exist.

## Tools

| File | Purpose |
|------|---------|
| `tools/search2.c` | tabu search, solution collection, graph6 output |
| `tools/export.g` | export SmallGroups as regular permutation representations |
| `tools/genmeta.py` | generate split metacyclic groups Z_m ⋊_r Z_n |
| `tools/verify.g` | independent check of a generating set in GAP |
| `tools/edges.g` | write an edge list from a generating set in GAP |
| `tools/check_edges.py` | check regularity and diameter of an edge list (BFS from every vertex) |
| `tools/classify.py` | sort solutions into isomorphism classes with nauty (`labelg`, `dreadnaut`) |
| `tools/g6check.py` | decode and check graph6 output |
| `tools/liftsearch.c` | exhaustive search of all lifts of a coset pattern modulo a normal subgroup K |
| `tools/liftexport.g` | export coset labels and the automorphisms fixing every coset of K (for `liftsearch.c`) |
