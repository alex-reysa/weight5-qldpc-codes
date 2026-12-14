# Weight-five quantum memories from cyclic products and masked lifts

## V2 findings

The strongest data score \(Q=kd^2/n\) we certified through 300 sites is **128/21 = 6.0952**. Through 420 sites it is **22/3 = 7.3333**. Our comparison uses the [4,996 archived codes](public_census.csv) at [commit 1bb55bfb](https://github.com/unitaryfoundation/qldpc-challenge/tree/1bb55bfb58f953770019f626afde8ff22e33054a). Of these, 88 have maximum check weight at most five and reported distance at least 12. Their reported distances are labelled as upper bounds. We retain those values, and recompute exact distances for our selected controls. The best prior score under these filters is 50/9 for [[288,4,20]].

| Construction | Score | Change from 50/9 | Physical qubits without flags | Ticks for \(d\) rounds | Certified memory distance in both bases |
|---|---:|---:|---:|---:|---:|
| [252, 6, 16](v2/codes/mask_252_6_16.json) | 6.0952 | +9.71% | 504 | 116 | 16 |
| [360, 8, 18](clp_360_8_18.json) | 7.2000 | +29.60% | 720 | 129 | 18 |
| [360, 6, 20](clp_360_6_20.json) | 6.6667 | +20.00% | 720 | 143 | 20 |
| [378, 6, 21](v2/codes/qc_378_6_21.json) | 7.0000 | +26.00% | 756 | 151 | 21 |
| [396, 6, 22](v2/codes/qc_396_6_22.json) | 7.3333 | +32.00% | 792 | 158 | 22 |

The 252-site masked construction gives up four units of distance for two more logical qubits and 36 fewer sites than [[288,4,20]]. At equal length and dimension, [[300,8,15]] improves on [[300,8,14]] by one distance unit. The [frontier](v2/frontier.csv) compares length, dimension and distance jointly. The [compact generators](v2/generators.json) reconstruct the checks of every selected point.

**How much of the frontier changed.** The project contributes 45 nondominated triples, including three from V1. All are connected, with weight five on every check and combined degree five at every data site. We checked both sector distances with unhinted QEDist and an independent branch search. Of 21 prior frontier triples in the window, 16 are displaced. The 5 remaining ones all encode four logical qubits. There are 22 project triples through 300 sites. Three beat the earlier score of 50/9 there.

| Required distance | Fewest archived sites for at least two logical qubits | Fewest combined sites | Project code |
|---:|---:|---:|---|
| 12 | 120 | 102 | [102, 2, 12](v2/codes/qc_102_2_12.json) |
| 20 | 288 | 252 | [252, 2, 20](v2/codes/qc_252_2_20.json) |
| 21 | 420 | 282 | [282, 2, 21](v2/codes/qc_282_2_21.json) |
| 22 | 420 | 312 | [312, 2, 22](v2/codes/qc_312_2_22.json) |
| 26 | None through 420 | 420 | [420, 2, 26](v2/codes/qc_420_2_26.json) |

The [length table](v2/minimum_length.csv) covers 180 combinations of required dimension and distance. Every integer distance from 12 to 26 has a certified two-logical-qubit construction. At distance 20 the 252-site example encodes half as many logical qubits as [[288,4,20]], which remains undominated. Requiring at least six logical qubits at that distance gives a minimum of 360 sites in the combined list.

**Limits on the score.** In the [paper](../paper/main.pdf) we prove that the maximum for the scalar cyclic products considered here is 6 up to 300 sites and 22/3 up to 420 sites. This includes rectangular arrays, irregular degrees and repeated shifts with equal vertical cycle lengths. A period-three change to the Fano incidences exceeds the first bound. The requested scores of 6.5 through 300 and 8 through 420 remain out of reach in these experiments. There is no general impossibility result for weight-five codes and no claim of worldwide priority.

**How the circuits save qubits.** An order that varies with position within the cyclic lift lets us retain all 22 units of distance at 396 sites. A 157-tick bare schedule reaches 21. Spending one more tick allows distance 22 with 155 CX layers. The dedicated-flag schedule uses 1,188 qubits and 202 ticks, the shared-flag schedule 990 and 311, and the selective schedule 792 and 226. These counts assume direct two-qubit gates and fast reset. The [schedule table](v2/circuit/schedule_summary.csv) gives one-round and full-duration results including schedules that lose distance.

### What the decoder measured

The [29-page curve supplement](../paper/curves.pdf) covers 127 code and schedule combinations. All were run for \(r=d\) rounds in both memory bases, under standard noise and a direct-CX adaptation of SI1000, at \(p=0.0008,0.001,0.0015,0.002,0.003,0.004,0.005\). We collected **276,692,992 production trials in 3,556 distinct settings**. At 880 settings no trial failed. Downward arrows show the pointwise 95% Clopper–Pearson upper limit, with horizontal offsets only for visibility. Every setting has a [rate and counts](v2/mc/rates.csv), [seeds and packed outcomes](v2/mc/seed_index.csv) and a [circuit certificate](v2/mc/coverage.csv). These are full-memory experiments with BP and OSD-0. We convert a block failure probability \(P\) to \(1-(1-P)^{c/d}\) for \(c\) independent copies storing \(K=ck\) logical qubits.

**At \(p=0.003\)** we select the shortest simulated schedule preserving the full distance of each code. The [comparison](v2/mc/fixed_comparison.csv) uses 120 simultaneous exact intervals and matches both logical capacity and circuit distance. The [differences](v2/mc/contrasts.csv) are signed from the product's perspective. Overlap means the comparison is unresolved.

| Reference | Lower product risk | Unresolved | Higher product risk |
|---|---:|---:|---:|
| Earlier weight-five blocks | 24 | 0 | 4 |
| Rotated patches | 17 | 11 | 16 |
| Weight-six Gross with our two-flag circuit | 4 | 0 | 0 |

All four weight-five losses occur at distance 14, where the earlier 300-site code used 101 ticks and the 280-site product used 129. When both run in 129 ticks, [all four intervals for the differences](v2/mc/distance14_timing.csv) include zero under the global correction. The comparison is sensitive to scheduling. For Gross, two blocks need 1,152 physical qubits compared with 1,440 for three product blocks. The product takes 111 ticks versus 174. We used the same gate and decoder assumptions for all codes, so the Gross rates apply only to this implementation.

**At distance 22**, the table gives per-round risk for \(K=12\) at \(p=0.003\). Qubit counts include all copies and ancillas. The 396-site standard-noise estimates each come from three failures in 32,768 single-block trials, with pointwise 95% limits \([1.72,24.3]\times10^{-6}\) after matching. Their simultaneous intervals overlap those of the patches. In the SI1000 adaptation, both product intervals are below those of the patches. The product is below the 420-site control in both bases and channels.

| Memory | Copies | Qubits | Ticks | Standard X | Standard Z | SI X | SI Z |
|---|---:|---:|---:|---:|---:|---:|---:|
| [[396,6,22]] unflagged | 2 | 1,584 | 158 | 0.00000832 | 0.00000832 | 0.00103 | 0.00118 |
| [[420,4,22]] prior with dedicated flags | 3 | 3,780 | 202 | 0.00199 | 0.00193 | 0.0417 | 0.0423 |
| Rotated patch | 12 | 11,604 | 133 | 0.0000416 | 0.0000562 | 0.00458 | 0.00471 |

**At distance 16**, four 252-site masked blocks use 2,016 physical qubits to encode 24 logical qubits. At \(p=0.003\) the [unflagged mask](v2/mc/marks_comparison.csv) has lower risk than the prior 192-site blocks and patches in all four settings. Three 320-site products need 1,920 qubits and have lower risk than the mask under the SI1000 adaptation. Under standard noise their intervals overlap.

Across all seven probabilities, [simultaneous limits over all 3,556 production cells](v2/mc/grid_contrasts.csv) put unflagged extraction below its same-code full-distance flagged alternative in 306 of 588 comparisons. None favour a flagged schedule and 282 remain unresolved. This restriction to codes with a known full-distance unflagged implementation matters. Other codes lose distance without flags. The comparisons reuse controls, and the decoder matters. In a separate [paired trial](v2/mc/osd_contrasts.csv), OSD-CS order 2 reduced block failures significantly in 78 of 128 settings after Holm correction across all three tested orders. None increased significantly. [Finite-window slopes](v2/mc/slopes.csv) omit point estimates at zero counts. These results do not determine a threshold or routed performance.

### Companion output

**Planar companion.** The [separate bilayer study](v2/companion/README.md) checks seven parents and removes all sites fixed by a single-qubit stabilizer. In particular [[485,18,19]] becomes [[482,18,19]] and [[333,18,14]] becomes [[330,18,14]]. Each surviving check has weight 2–8 and fits in an open 4 by 4 box. We certify both static distances afresh. The V1 circuit results below apply to the original parents.

See the [replay guide](v2/README.md) and [local challenge proposals](qldpc_challenge_pr/README.md) for the evidence and the scope of the claims.

---

## V1 historical report

The following report preserves the earlier experiments, including the original extraction orders and unshortened parents. Use the V2 tables above for the current comparisons.

### Weight-five coset lifted products and boundary reduction of open CSS tiles

**Computational results, 13 December 2026.** We found five open-boundary, weight-eight CSS codes encoding 18 qubits at distances 13, 14, 16, 18 and 19. All five improve the length of their square parent at fixed dimension and distance. The smallest distance-19 construction uses 485 data qubits, seven fewer than an independently checked public 492-qubit reduction. At weight five we obtained three parameter points, [[320,8,16]], [[360,8,18]] and [[360,6,20]]. Their scores are 6.4, 7.2 and 6.667. The best score is 29.6% above the highest listed score among weight-five-or-lighter codes of reported distance at least 12 in a pinned public archive. Exact static exclusions, logical witnesses, explicit syndrome extraction and detector-level distance certificates accompany each construction.

At fixed distance, these memories require fewer qubits than independent rotated patches on a machine that can perform the specified two-qubit gates directly. The result depends on connectivity, the memory basis, the number of cycles and the selected reliability target. Our nearest-neighbor layout incurs a large idle penalty and fails at the SI1000 reference point. There is no evidence here of a higher routed threshold or a universal resource advantage.

![Three weight-five parameter points, packet error rates, the 485-qubit edge layout and the routed SI1000 comparison](frontier.png)

**Figure 1.** Gray points in panel a use the stored distance field of public entries with check weight at most five and distance at least 12. Blue diamonds give the three certified parameter points. Panel b uses the wider-host lifts and 4,096 packets per point. Panel c marks every removed edge and the minimum X witness on the 16×16 parent grid. Panel d compares 128 routed and 512 direct shots per point and basis. Bars in b and d are pointwise Wilson 95% intervals. [Editable vector figure](frontier.svg).

## 1. Certified finite-size results

Here \(Q=kd^2/n\) counts data qubits only. The two distance columns refer to the Pauli supported by an undetectable operator. In an X-basis memory the dangerous sector is Z, and conversely. Circuit distance is the smaller of the two memory distances for one noisy extraction cycle with noisy preparation and final readout. Each linked file contains the defining action or tile, both sparse check matrices, two minimum logical supports, and fault indices in the corresponding Stim detector error models.

| Construction | Max check | Ranks X, Z | dX | dZ | Q | Circuit distance | Comparison at the same distance |
|---|---:|---:|---:|---:|---:|---:|---|
| [320, 8, 16](clp_320_8_16_small.json) | 5 | 156, 156 | 16 | 16 | 6.4000 | 16 | 64 fewer than two 192,4,16 blocks |
| [360, 8, 18](clp_360_8_18.json) | 5 | 176, 176 | 18 | 18 | 7.2000 | 18 | 120 fewer than two 240,4,18 blocks |
| [360, 6, 20](clp_360_6_20.json) | 5 | 177, 177 | 20 | 20 | 6.6667 | 20 | 60 data per logical vs 72 for the 288,4,20 reference |
| [278, 18, 13](tile_278_18_13.json) | 8 | 130, 130 | 13 | 13 | 10.9424 | 13 | 10 fewer than 288 |
| [333, 18, 14](tile_333_18_14.json) | 8 | 157, 158 | 14 | 14 | 10.5946 | 14 | 5 fewer than 338 |
| [388, 18, 16](tile_388_18_16.json) | 8 | 184, 186 | 16 | 16 | 11.8763 | 16 | 4 fewer than 392 |
| [446, 18, 18](tile_446_18_18.json) | 8 | 215, 213 | 18 | 18 | 13.0762 | 18 | 4 fewer than 450 and 28 fewer than 474 |
| [485, 18, 19](tile_485_18_19.json) | 8 | 233, 234 | 19 | 19 | 13.3979 | 19 | 27 fewer than 512 and 7 fewer than 492 |

The [second 320-qubit presentation](clp_320_8_16.json), used in the held-out comparison below, has the same ranks, parameters and circuit distance. We count this parameter point once and make no assertion of inequivalence. Two additional fully checked distance-19 experiments are [486,18,19](tile_486_18_19.json) and [496,18,19](tile_496_18_19.json). The first has a shorter extraction period than the 485-qubit design. The latter documents an intermediate search result and loses the comparison with 492. Neither adds a separate point to the length–distance curve. The [72-qubit](ibm_72_12_6.json) and [144-qubit](ibm_144_12_12.json) IBM constructions are controls.

**Scope of the comparison.** The reference tile and its open-edge convention come from [Steffan et al., Table 1](https://arxiv.org/abs/2504.09171). The uncut squares here provide fixed-family controls at each size. The 278-qubit code improves on \(Q=10.5625\) for the 288-qubit distance-13 tile. The 333-qubit code offers more logicals at distance 14 and exceeds the score of the 282,12,14 example, while using more data qubits. Scores need not increase between successive distances. The [public 492-qubit entry](https://qecchallenge.com/codes/492-18-19.html) by @dorakingx reports a distance ceiling. We used its actual matrix (`runs/reference-492-18-19.json`) and closed both lower bounds with QEDist (X (`runs/check492-X.json`), Z (`runs/check492-Z.json`)). Its reduction already uses stabilizer recombination. The new finding here is the shorter, box-constrained instance.

The [474-qubit tile](https://qecchallenge.com/codes/474-18-18.html) has independently recomputed dX=19 (`runs/check474-X.json`) and dZ=18 (`runs/check474-Z.json`). At n=446 we match its smaller distance, losing one in the X sector. For 485 versus 492 both sectors match.

**Public comparison.** We compared [Lin and Pryadko’s 192-qubit code](https://qecchallenge.com/codes/192-4-16.html), [Lee’s 240-qubit code](https://qecchallenge.com/codes/240-4-18.html) and the [288-qubit weight-five result](https://arxiv.org/html/2610.13880v1) at matched k and distance. These three reference matrices are 192 (`runs/reference-192-4-16.json`), 240 (`runs/reference-240-4-18.json`) and 288 (`runs/reference-288-4-20.json`). The new lengths exceed the n≤300 group-algebra census cutoff. The first two new weight-five parameter points meet the k≥8 target. The third increases Q by 20% over the 288-qubit reference while encoding six logical qubits per block.

[Our census](public_census.csv) covers all 4,996 code blobs from the [pinned challenge snapshot](https://github.com/unitaryfoundation/qldpc-challenge/tree/1bb55bfb58f953770019f626afde8ff22e33054a/codes), matched individually by Git blob hash. We recomputed maximum generator weight, counting a Y once. For the 4,236 CSS and 760 other stabilizer entries we used their reported distance field, including witness-only ceilings, without assuming that every value is exact. No entry of weight ≤5 and length ≤320 has k≥8 and d≥16. At length ≤360 no entry of weight ≤5 has k≥8 and d≥18 or k≥6 and d≥20. The best listed Q among the 88 weight-≤5 entries with d≥12 was 5.5556. This is a finite, database-relative frontier under the stated distance floor. Lower-distance entries can score higher.

For the five planar claims there are respectively 44, 61, 63, 55 and 44 entries with at least the same k and reported distance and at most the same n and check weight when geometry is ignored. Coordinates are absent for 28, 46, 58, 54 and 43 of them. Alternative embeddings could change the comparison. We therefore restrict the planar result to the explicitly constructed parents and public tiles above. Neither these comparisons nor a failure to find a matching tuple establishes worldwide priority or optimality.

## 2. Constructions

### The 360-qubit six-logical action

Let \(G=C_{15}\times D_{12}\), with the dihedral factor of order 12 acting on the six vertices of a hexagon. The stabilizer of \((0,0)\) is a non-normal reflection subgroup of order two. On \(G/H=\mathbb Z_{15}\times\mathbb Z_6\), use the permutations
\[
P(i,j)=(i+4,j+2),\quad Q_0(i,j)=(i+11,1-j),\quad U(i,j)=(i+6,j+3).
\]
All coordinates are reduced modulo their axis length. A permutation sends column \(v\) to row \(P(v)\). The right action \(U\) commutes with both left permutations and has order 10. For \(A=I+P+Q_0\), \(D=\mathrm{diag}(A,A)\), and \(B=\left(\begin{smallmatrix}I&I\\I&U\end{smallmatrix}\right)\), take
\[
 H_X=[D\mid B],\qquad H_Z=[B^T\mid D^T].
\]
The product \(DB+BD\) vanishes over the binary field. Every row and combined column has weight five. This specializes the [coset lifted product](https://arxiv.org/abs/2610.12782). Translations by \((1,0)\) and \((0,3)\) on all four blocks preserve the two check-row multisets. They give 12 data orbits, verified explicitly before the independent exclusion.

### The eight-logical lifts

On ten fibres indexed 0 through 9, each of size \(r\), let
\[
 P(i,j)=(p_i,j+a_i),\qquad Q_0(i,j)=(q_i,j+b_i),\qquad U(i,j)=(i,j+1)
\]
with second coordinates modulo \(r\). Use the same D, B and CSS block formula as above. Both left actions commute with U. The transitive group generated by P and \(Q_0\) acts faithfully. Its nontrivial point stabilizer is non-normal since the core of a point stabilizer in a faithful transitive action is trivial. A commuting permutation U is the right coset action of a normalizer element. The action on a stabilizer-fixed base point determines this right action.

The small host at r=8 has order 400, stabilizer order 5 and the following image and shift lists.

```text
p = 1 5 3 4 0 6 9 2 7 8       a = 0 1 1 0 1 0 1 0 1 0
q = 3 2 6 7 8 0 4 9 1 5       b = 2 2 2 2 2 2 2 2 2 2
```

The wider sweep treats the permutations directly, extending beyond the small host list. The explicit presentations used in the held-out test have group orders 188,743,680 for r=8 and 1,255,242,384,360 for r=9. These are presentation sizes. Recolouring the projected incidence gives other group sizes.

```text
p = 1 2 3 4 0 6 7 8 9 5       q = 3 5 6 8 9 0 4 2 1 7
r = 8    a = 2 6 2 3 7 0 0 7 6 3    b = 5 2 7 6 6 3 1 6 4 0
r = 9    a = 2 0 6 3 4 5 8 2 5 8    b = 4 1 8 1 7 2 6 6 1 6
```

**Screening shortcut.** Elimination of the identity pivot in B gives \(I+U\). The kernel and cokernel on each orbit are represented by the full orbit sum and by parity, respectively. The action induced by A on both is the projected binary matrix \(I+p+q\), of nullity four in these examples. Its weight-four null vectors in each orientation meet six incident rows twice each. The six pairs form a complete graph on four vertices. For a representative with one selected site on each of the four fibres, the cost of closing the residual syndrome along the vertical cycles is twice a sum of six circular separations. A change of origins fixes the three separations on a spanning tree as gauge parameters, leaving three independent cycle offsets. Enumerating the three relative fibre positions gives a small lookup table for the restricted cost. This filter pruned random lifts. All retained distances were then solved on the full matrices.

### Open tiles and boundary operations

Use two oriented edge sites \((o,i,j)\) per cell with \(0\le i,j<L\). The horizontal and vertical X supports relative to an anchor are
\[
 f=\{(0,0),(0,3),(2,2),(3,0)\},\qquad
 g=\{(0,1),(1,0),(1,1),(3,3)\}.
\]
For Z, exchange the sets and map each point to \((3-x,3-y)\). The X anchors range over \([0,L-4]\times[-3,L-1]\), the Z anchors over \([-3,L-1]\times[0,L-4]\), with inclusive integer endpoints. Clip to the lattice and drop empty checks. There is no wraparound. The normalized mixed area \(\mathrm{area}(\Delta_f+\Delta_g)-\mathrm{area}(\Delta_f)-\mathrm{area}(\Delta_g)\) is 18. We computed it with integer hulls and doubled shoelace areas. The 18 encoded qubits are established separately by binary ranks.

Each deletion specifies a check type and an original edge label \(oL^2+iL+j\). Choose a pivot among the one or two rows of that type incident to the edge. If a second row is present, XOR the pivot into it. Remove the pivot, puncture the edge from both matrices and drop empty rows. The surviving selected-type rows were zero on the removed coordinate, preserving CSS commutation. Reject changes that exceed the weight or locality cap. Every final row fits into a 4×4 box of anchor coordinates, including recombined rows, with combined column degree at most eight. Here planar means edge sites on an open two-dimensional grid with bounded check extent. It does not imply a planar Tanner graph or native execution of every check-data interaction.

| L | Parent n | Single cuts | Double cuts | Final n | Data saved |
|---:|---:|---:|---:|---:|---:|
| 12 | 288 | 5 | 5 | 278 | 3.47% |
| 13 | 338 | 5 | 0 | 333 | 1.48% |
| 14 | 392 | 3 | 1 | 388 | 1.02% |
| 15 | 450 | 2 | 2 | 446 | 0.89% |
| 16 | 512 | 25 | 2 | 485 | 5.27% |

The full ordered lists appear in each JSON under `spec.cuts`. In the final square, 30 of 127 proposed additional cuts on a 496-qubit intermediate passed individually. Some pairs destroyed distance. We undid a conflicting cut when extending a short logical by zero in reverse deletion order violated the restored pivot. The final matrix was then checked from scratch.

## 3. Exact certification

For X distance, minimize \(|v|\) over \(H_Zv=0\) with \(v\notin\mathrm{row}(H_X)\). Exchange X and Z for the other sector. Each witness passes both the syndrome and augmented-rank tests. Every claimed distance has two lower-bound computations.

1. [QEDist](https://github.com/yeon-lee/QEDist/tree/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0) runs the Rust exact protocol separately per sector, requiring full coverage and equal lower and witnessed upper bounds.
2. [Independent C branch and bound](../src/exclude.c) solves the unit-cost Boolean parity problem. [Separate integer elimination](../src/exact.py) generates logical parity tests spanning the orthogonal complement of the stabilizers modulo the checks. Branch on an unsatisfied check, persisting earlier sibling exclusions to partition completions. Pairwise disjoint odd checks lower-bound the remaining cost. A selection strictly exceeding half of a neutral row cannot be minimum, since adding that row reduces weight. In full-root searches a tie can also be discarded if adding the row removes its first bit, by choosing the lexicographically least minimum. A proper zero-syndrome subset of a minimum logical is impossible since either that subset or its complement is a shorter logical. These facts justify the pruning independently of the prescreener.

For high cutoffs the independent solver partitions early roots at tree depth four. The 485-qubit exclusions through weight 18 visited 3,580,298,480 and 5,950,380,764 independent nodes. The run transcript (`runs/verified_final.log`) gives every count. The C screening kernels use packed 64-bit words, randomized information sets and pair collisions on ten nonpivot bits. The same screening code uses Pauli union weight for mixed checks. A screening success provides a witness or a search ceiling, never an exclusion. Separate search traces (`uncertified_candidates.json`) include estimates that later failed.

## 4. Syndrome extraction and exact fault distance

The [circuit generator](../src/circuits.py) splits the data by block, or by edge orientation for the tiles. Following the [staggered left–right construction](https://arxiv.org/html/2603.05481v1), pad each bipartite incidence subgraph to regular degree, then peel perfect matchings. Start with the Z checks on the left, combine Z on the right with X on the left, then combine X on the right with the next left Z half. Flush the final X half. Each ancilla sees the left side before the right. This ordering and the even CSS overlaps cancel unwanted ancilla-to-ancilla propagation. No two simultaneous gates share a wire.

Ancillas for X checks are prepared and read in X and act as CNOT controls. Z ancillas use Z and act as targets. A flag has the complementary basis and interacts twice with its check ancilla. [An exhaustive search](../src/flagsearch.py) chooses the ordered positions for each row weight. A weight-five check uses one flag after data interactions 1 and 4. A weight-eight check uses four. Flags are local to individual checks and are counted individually. The two programs per design measure X and Z memories separately. They use matching-basis check differences, initial and final boundaries, flags on the checks that propagate the dangerous Pauli, and all k final observables. This evaluates sector memories. Joint decoding of arbitrary states is outside the test.

| Data, logicals, distance | Check ancillas | Flags | Total | CX layers per period | TICKs in one cycle | Matched surface total | Surface / total |
|---|---:|---:|---:|---:|---:|---:|---:|
| 320,8,16, either presentation | 320 | 320 | 960 | 8 | 16 | 4,088 | 4.26 |
| 360,8,18 | 360 | 360 | 1,080 | 8 | 16 | 5,176 | 4.79 |
| 360,6,20 | 360 | 360 | 1,080 | 8 | 16 | 4,794 | 4.44 |
| 278,18,13 | 260 | 702 | 1,240 | 26 | 47 | 6,066 | 4.89 |
| 333,18,14 | 315 | 856 | 1,504 | 20 | 35 | 7,038 | 4.68 |
| 388,18,16 | 370 | 1,047 | 1,805 | 22 | 38 | 9,198 | 5.10 |
| 446,18,18 | 428 | 1,241 | 2,115 | 27 | 48 | 11,646 | 5.51 |
| 485,18,19 | 467 | 1,382 | 2,334 | 26 | 43 | 12,978 | 5.56 |
| 486,18,19 | 468 | 1,388 | 2,342 | 24 | 41 | 12,978 | 5.54 |
| 496,18,19 | 478 | 1,402 | 2,376 | 26 | 43 | 12,978 | 5.46 |

CX depth is the steady-state scheduled layer budget. TICKs include reset, measurement, startup and flush. Final data readout follows the last TICK. The rotated patch uses the four hook-oriented CX matchings of Stim's rotated memory, with native X preparation and measurement. Its footprint is \(2d^2-1\) per logical qubit. We checked its graphlike distance in both bases. The larger tile schedules can lose a spacetime comparison even when they use fewer physical qubits.

### Projection lemma for the flagged detector error model

Count one whole independent Stim DEM error mechanism as one fault. Correlated detector and logical targets within it remain together. In one sector put \(C=H_Z, S=H_X\) for X faults, or interchange the roles for Z faults. Let T be the k logical parity rows. The signature of data qubit i is column i of \([C^T,T^T]^T\).

1. XOR the copies of each syndrome detector over time and retain the observable bits. Keep the separate flag tags. This linear map sends a silent observable flip to a zero-syndrome, nontrivial static signature.
2. Check every untagged DEM column. Its projection equals zero or one data signature. For tagged columns, all tags of a single mechanism belong to one check in one round. The program verifies that every projected signature in this group can be represented on that check's support.
3. For a silent fault set, the tags in each group cancel separately. Complementing a subset of a weight-w check preserves the signature, so any sum in this group costs at most \(\lfloor w/2\rfloor\) data sites. For smaller groups of faults, enumerate all pairs and, when necessary, triples of distinct tagged signatures with zero XOR of their tags. Require an equivalent subset of size at most the number of faults. Equal projected signature and tag pairs can be dropped in pairs. This covers all cases for w≤8.
4. Thus any silent observable flip costing t mechanisms induces a nontrivial static operator of weight at most t. The certified sector distance is a lower bound. For equality, the verifier selects actual DEM columns corresponding to final readout faults on a minimum logical support, checks distinctness and XORs the **original**, unprojected detector and observable masks. Every stored upper witness has zero detectors and nonzero logical mask.

This is an exact reduction of each supplied DEM to the static instance solved by QEDist and the independent solver. Raw full-DEM search was used as a control. It took under half a second per sector for the flagged IBM72 circuit. The two raw flagged IBM144 searches hit a 90-second limit. The projection proves distance 12 on that custom flagged schedule. Separately, the packaged IBM144 schedule (`runs/ibm144-circuit.log`) with one noisy cycle and clean boundaries has distance 10. Changing the extraction circuit changes the fault problem.

**Removing flags.** The unflagged 360,6,20 schedule (`runs/bare_groups5_0.json`) takes 720 qubits and five CX layers per period. [Hook extension](../src/bare.py) represents each dangerous suffix, reduced by a stabilizer complement, as one additional binary variable. For a matrix H of these supports the enlarged checks and neutral rows are
\[
 C'=[C\mid CH^T],\qquad S'=\begin{pmatrix} S&0\\H&I\end{pmatrix}.
\]
The verifier checks every projected DEM column, solves the extended instance with QEDist and lifts the extended logical into actual DEM faults. One-cycle X and Z memory distances are 20 and 18, respectively. This cost reduction sacrifices two units of minimum fault distance.

## 5. Noise, decoder and measured resource comparisons

All Monte Carlo experiments sample the actual Stim memory with a seeded detector sampler. The decoder is ldpc BP-OSD-0, parallel min-sum with scale 0.8 and at most 30 iterations. Each mechanism probability is the decoder prior. Every returned correction must reproduce the detector vector. Failure means any wrong observable in the given basis. A multi-block trial fails if any component fails. Seeds, OSD counts, denominators and failure masks for the fixed-size experiments are retained. No X/Z pooling is used.

* Standard noise applies preparation and measurement flips with probability p, two-qubit depolarization p after each CNOT, and one-qubit depolarization p on idle wires each tick.
* [Modified SI1000, Table 3](https://arxiv.org/html/2607.05897v1) uses reset error 2p, readout error 5p, CNOT depolarization p, idle depolarization p/10, and an additional independent 2p idle channel on inactive wires at measurement or reset. The routed test adds native SWAP depolarization 1.5p.

### A fixed one-percent block target

The target is an experiment choice. It is applied separately to each basis and horizon. At standard p=0.001 we tested 1,024 independent packets per cell with one extraction and again with d extractions. Each of the three designs in a row stores the same number of logicals at the same circuit distance. A packet contains all copies required for that row. Every cell recorded zero failures. The repeated circuits were also checked for distance. One-sided Clopper–Pearson upper limits with Bonferroni correction over the 28 eight-logical cells, including the extra 320 presentation, and separately over the 12 twelve-logical cells are 0.6161% and 0.5338%. These bounds establish the chosen target without distinguishing the true failure rates.

| Logicals | Distance | New blocks | Prior blocks | Rotated patches | Physical counts, new / prior / surface | Saved vs prior | Saved vs surface |
|---:|---:|---:|---:|---:|---|---:|---:|
| 8 | 16 | 1 × 320 | 2 × 192 | 8 | 960 / 1,152 / 4,088 | 16.67% | 76.52% |
| 8 | 18 | 1 × 360 | 2 × 240 | 8 | 1,080 / 1,440 / 5,176 | 25.00% | 79.13% |
| 12 | 20 | 2 × 360 | 3 × 288 | 12 | 2,160 / 2,592 / 9,588 | 16.67% | 77.47% |

Raw outcomes are in matched8 (`matched8.jsonl`), matched8small (`matched8small.jsonl`) and matched12 (`matched12.jsonl`). The 24 original eight-logical rows store their original 24-cell upper bound. The table discussion uses the more conservative 28-cell bound. Counts include all check and flag ancillas. Prior constructions use the same flag rule. The footprint comparisons assume direct CNOTs and equal availability of native basis operations, with no additional hardware for connectivity.

For an equal-duration tick proxy, count one more layer for final readout and multiply by total physical qubits. For the d-round trials the resulting new / prior / surface qubit-layer products at d=16,18,20 are respectively 189,120 / 229,248 / 400,624, 238,680 / 318,240 / 569,360 and 529,200 / 635,040 / 1,169,736. Measurement latency, wiring, routing, leakage and decoder wall time can change these comparisons. There is no claim that the chosen rotated distance is the cheapest one meeting the target.

For the one-cycle direct SI1000 comparison (`matched18.jsonl`) at p=0.001 we fixed 1,536 trials per cell and checked all 32 cells simultaneously. All met the 1% target. The largest upper bound was 0.8109% for three failures. Every paired 18-patch packet had zero observed failures. The 492 control used the stored data order split into halves. Its depth was 65 CX layers with this generic compiler. This does not optimize that comparator's scheduling.

| d | Grafted n | Failure counts X / Z | Uncut n | Uncut X / Z | Total qubits, graft / uncut |
|---:|---:|---:|---:|---:|---:|
| 13 | 278 | 3 / 2 | 288 | 1 / 2 | 1,240 / 1,278 |
| 14 | 333 | 0 / 2 | 338 | 0 / 1 | 1,504 / 1,538 |
| 16 | 388 | 0 / 0 | 392 | 1 / 0 | 1,805 / 1,822 |
| 18 | 446 | 0 / 1 | 450 | 0 / 0 | 2,115 / 2,130 |
| 19 | 485 | 0 / 0 | 512 | 0 / 0 | 2,334 / 2,462 |
| 19 | 485 | same trials | 492, public reduction | 2 / 1 | 2,334 / 2,480 |

### Held-out comparison under higher noise

A separate standard p=0.005 experiment tested the wider-presentation 320 and 360 eight-logical lifts in one cycle. We used 4,096 fresh packets per cell. The four prespecified, one-sided Fisher tests compare each lift with the corresponding two-block prior at the same distance and basis. Multiplying the four p-values by four controls the familywise error rate. The surface counts are descriptive.

| d | Basis | Lift failures | Prior failures | Surface failures | Lift / prior risk | Adjusted p |
|---:|---|---:|---:|---:|---:|---:|
| 16 | X | 58 | 247 | 1 | 0.235 | 1.33 × 10⁻²⁹ |
| 16 | Z | 67 | 226 | 1 | 0.296 | 1.04 × 10⁻²¹ |
| 18 | X | 56 | 78 | 0 | 0.718 | 0.134 |
| 18 | Z | 38 | 84 | 0 | 0.452 | 6.64 × 10⁻⁵ |

The distance-16 measurements and the Z result at distance 18 support lower failure rates than the corresponding weight-five prior for this compiler and decoder. The distance-18 X result is inconclusive. The rotated patches are more reliable at this noise level. See packet data (`stress8.jsonl`) and [test results](stress8.csv).

**Finite-size check.** We compared one-cycle block failure to p itself using the four higher-noise lift cells and four new cells at p=0.003. At 0.003 all four counts were zero of 4,096. The simultaneous two-sided exact binomial upper bound is 0.0014073. At 0.005 the lowest simultaneous lower bound is 0.0056956. The ordering therefore reverses between the two sampled probabilities, for this finite block criterion and this decoder. This is an exploratory two-point check with a reused endpoint. It neither estimates a thermodynamic threshold nor proves monotonicity. See [eight intervals](finite8.csv).

### Full direct-gate sweep

Each entry is X-memory / Z-memory block failures out of 512 in one noisy cycle. A single comparison patch has 2,048 shots per basis. The complete sweep (`noise_sweeps.csv`) records estimates, Wilson intervals, OSD fallback counts and seeds for 440 cells. Matched comparisons (`matched_surface.csv`) convert each single-patch failure probability u and both interval endpoints to \(1-(1-u)^k\) for independent patches. Those estimates have less precision than the separate packet experiments.

| Benchmark key | Code | p=.001 | p=.002 | p=.003 | p=.005 |
|---|---|---:|---:|---:|---:|
| lift400 | 320,8,16 small host | 0/0 | 0/0 | 0/0 | 7/6 |
| lift8_13 | 320,8,16 wider host | 0/0 | 0/0 | 0/1 | 8/6 |
| lift9_128 | 360,8,18 | 0/0 | 0/0 | 0/0 | 1/4 |
| groups5_0 | 360,6,20 | 0/0 | 0/0 | 0/0 | 2/3 |
| clean12 | 278,18,13 | 6/5 | 159/182 | 401/429 | 512/512 |
| clean13 | 333,18,14 | 1/2 | 55/48 | 247/249 | 497/502 |
| clean14 | 388,18,16 | 0/3 | 57/55 | 310/315 | 506/510 |
| clean15 | 446,18,18 | 1/3 | 138/159 | 446/425 | 512/512 |
| clean20 | 485,18,19 | 1/2 | 117/137 | 402/415 | 512/512 |
| clean17 | 486,18,19 | 2/1 | 78/90 | 379/381 | 511/512 |
| clean16 | 496,18,19 | 0/0 | 118/111 | 414/431 | 511/512 |

The long flag schedules make the planar memory sensitive to idle noise. For example, at standard p=.002 the 485-qubit design had 117/137 failures and its uncut 512-qubit control had 34/33. Reducing data count alone did not improve decoding. The direct SI1000 sweep covers p=.0006, .0008, .001, .002, .003 and .005. All the grafted tiles and matched surface controls had zero observed failures at .0008. At .002 the 485-qubit tile had 2/6 failures, increasing to 387/435 at .005.

The flagged 20-round experiment (`repeated_flagged.jsonl`) on 360,6,20 yielded 0/0, 1/2, 25/20 and 48/48 failures in 48 trials per basis at the four standard probabilities above. The unflagged 18-round experiment (`repeated_memory.jsonl`) yielded 0/0, 0/0, 1/3 and 71/71 in 96. Each corresponding rotated patch had 1/2 failures at .005 and zero at the other points in 144 and 288 shots, respectively. These small repeated grids illustrate sensitivity to schedule and duration. The two CLP schedules have different fault distances.

## 6. Nearest-neighbor SI1000 test

[Bae and Park](https://arxiv.org/html/2607.05897v1) compare routed and rotated resource requirements after fitting error suppression with distance. Their quoted crossover near p=.0008 is a footprint comparison at a target effective error rate of \(10^{-9}\) per logical qubit per round. It cannot be inferred from one-cycle zero counts or from comparing qubit counts at fixed distance.

We tested a concrete square-grid implementation of the weight-eight flagged circuits. Each original cell has a 5×6 array of sites, two data positions, two banks of up to five check and flag positions, and vacant corridors. Linear assignment places check banks near their supports. The [router](../src/route.py) sends a check ancilla to an adjacent site, performs its CNOT and reverses the path. It checks adjacency, occupancy, nonoverlap in every tick and return to the original layout. All sites, including empty lanes and unused banks, count toward cost. This maintains the direct protocol's fault-distance guarantee but is expensive in idle time.

Every SWAP has exactly one live leg. Of the 15 nonidentity two-qubit Paulis, 12 act nontrivially on that leg. Its marginal is therefore one-qubit depolarization at \(1.2p\), and the unused state has no interaction with live states except permutation. Products of single-qubit depolarizing channels multiply their factors \(1-4p/3\). This allows the compiler to combine idle and motion channels before and after a matching without changing the distribution of the measured bits. We explicitly expanded the X (`routing/tile_485_18_19_X_nearest.stim.gz`) and Z (`routing/tile_485_18_19_Z_nearest.stim.gz`) physical circuits. The detector masks, observable masks and probabilities agree with the compiled model for every mechanism, with largest absolute probability discrepancy below \(7.1\times10^{-14}\). The saved coordinates, paths, time offsets and equivalent active-wire circuits are in routing (`routing/`, archived in Release `v1.0.0`).

| Data | Sites | TICKs in one cycle | SWAPs in one cycle | p=.0006 X/Z | p=.0008 X/Z | p=.001 X/Z | TICKs in d cycles |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 278 | 4,320 | 1,040 | 41,750 | 99/92 | 127/120 | 127/128 | 10,268 |
| 333 | 5,070 | 880 | 51,354 | 76/90 | 118/115 | 127/128 | 9,863 |
| 388 | 5,880 | 922 | 62,462 | 96/101 | 125/125 | 126/128 | 11,587 |
| 446 | 6,750 | 1,047 | 73,638 | 115/104 | 125/126 | 128/128 | 15,089 |
| 485 | 7,680 | 1,000 | 79,862 | 103/101 | 125/128 | 128/128 | 15,490 |

The one-cycle counts (`routed.jsonl`) use 128 shots per basis and point. At p=.0008, every d-cycle tile cell (`routed_repeated.jsonl`) failed all eight of its trials. The rotated control (`routed_surface.jsonl`) had zero failures out of 1,152 single-patch shots per distance and basis. The small routed sample suffices to expose a serious failure, with no precision in the low-error regime. We found no evidence for \(p^*>0.08\%\) and cannot estimate \(p^*\) at the paper's target. The result concerns this explicit routing and decoder. It does not rule out more efficient routing, other schedules or other code families.

## 7. Other search outcomes

* The initial group sweep tested 573,440 weight-five and 60,160 weight-six draws on 224 actions, in both orientations. The weight-six screen did not beat the IBM controls.
* For a [mirror](https://arxiv.org/abs/2603.05496) construction on non-normal cosets, take the natural action of \(C_r\wr S_s\) on s fibres of size r. Let J invert the fibre coordinate. Build A by summing involutive base swaps with equal cyclic shifts on each swapped pair. Let B be a sum of uniform cyclic shifts. Then \(AJ=JA^T\), \(BJ=JB^T\) and \(AB=BA\). For \(H=[A\mid BJ]\), the binary symplectic product is \(A(BJ)^T+(BJ)A^T=ABJ+BAJ=0\). The [screen](../src/mirrors.py) sampled 110,400 instances. Single-engine mixed-Pauli checks included 90,3,9 at weight five and 124,10,10 at weight six. Neither meets the requested score. No non-CSS record is claimed.
* The weight-six planar search ranked 762 instances at 3×4, 14,568 at 4×4 and 3,150 checkerboards. QEDist on selected leads returned 15/20 at n=648,k=12, 16/14 at n=648,k=18 and 19/16 at n=512,k=8. The first two leading graft attempts reduced the minimums to 13 and 12. No weight-six result reached Q>6. At weight eight we also tested the smaller 3×3 support, including two-check deletions. It did not surpass the 18-logical track.
* Searches are sampled except where explicitly enumerated. A negative search is not a no-go theorem. The private study log records timing, sample counts, unsuccessful directions and exact checks. Screening-only cases (`uncertified_candidates.json`) are excluded from all certificate claims.

## 8. Reproduction and evidence files

Run from the project root in the supplied environment. The complete verification command is

```bash
.venv/bin/python verify_results.py
```

The successful run (`runs/verified_final.log`) exited 0 in 446.861 s on the Apple M4 Pro. It covers 11 generated matrices and two IBM controls. Both static solvers run anew, and the code reconstructs the circuits, checks DEM witnesses and exclusions, regenerates routed schedules and checks the two full physical expansions. It also rechecks the matched static comparators, trial masks, intervals, and statistical tables. Timing and concurrent progress line order may vary. The verification command does not resample the Monte Carlo trials. Full sweeps carry counts and seeds. The separate packet datasets also carry packed component-failure bits.

The tested environment used Python 3.12.8, NumPy 2.5.5, SciPy 1.18.1, Stim 1.16.0, ldpc 2.4.1, SymPy 1.14.0 and QEDist at commit dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0. For a clean copy, put that checkout in `tools/QEDist` and install those versions in `.venv`. The verifier compiles the two C libraries with clang and builds the Rust CLI with Cargo if needed. Matplotlib 3.11.2 is used only for the figure. Stim reproducibility depends on version, architecture and sample batching. The counts below describe the saved run.

| Files | Evidence |
|---|---|
| [Matrices and circuit generator](../src/artifacts.py), circuits (`circuits/`, archived in Release `v1.0.0`) | Sparse supports with zero-based indices. Each sector has a minimum logical and a checked set of DEM mechanism indices. |
| [Graft table](grafting.csv), [ordered example](tile_485_18_19.json) | Original labels identify deletions. Final matrix supports use compact indices into the surviving coordinate list. |
| Noise grid (`noise_sweeps.csv`), surface comparisons (`matched_surface.csv`) | 434,688 individual samples across nine grid files |
| Eight (`matched8.jsonl`), small host (`matched8small.jsonl`), twelve (`matched12.jsonl`), eighteen (`matched18.jsonl`) | 90,112 fixed-target packets, including 474,112 individual sampled components |
| Stress test (`stress8.jsonl`), finite-size supplement (`finite8.jsonl`) | 196,608 additional components. The high endpoint is reused in the finite-size analysis. |
| Routed (`routed.jsonl`), d rounds (`routed_repeated.jsonl`), patches (`routed_surface.jsonl`) | 15,440 additional samples |

The combined sampled-component count is 1,120,848. It is not a pooled statistical sample. Both C libraries, all raw trial files and both reference matrices for the published planar reductions remain in the workspace.

### Replaying the trials

The following sequence regenerates outputs with the stored job orders. Use a separate copy to preserve the original timing records. The JSON files in `results/runs` are the inputs. A single-sector run that times out is never used as a certificate.

```bash
P=.venv/bin/python
$P src/test_fast.py
$P src/kernel_timing.py
$P src/artifacts.py
$P src/parents.py
$P src/check_reference.py
$P src/check_reference.py 474
$P src/matched.py
$P src/planar_trial.py
$P src/lift_trials.py
$P src/compact_trial.py
$P src/stress.py
$P src/finite.py
$P src/bench.py 512 results/benchmarks.jsonl groups5_0 rot20 clean12 rot13 clean13 rot14 clean14 rot16 clean15 rot18 clean16 rot19 bb72 bb144
$P src/bench.py 512 results/extra_benchmarks.jsonl clean17
$P src/bench.py 512 results/shortest_benchmarks.jsonl clean20
$P src/bench.py 512 results/parent_benchmarks.jsonl prior288 parent12 parent16
$P src/bench.py 512 results/lift_benchmarks.jsonl lift8_13 lift9_128 prior192 prior240
$P src/bench.py 512 results/compact_benchmarks.jsonl lift400
$P src/run_memory.py 18 96 results/repeated_memory.jsonl bare360 rot18
$P src/run_memory.py 20 48 results/repeated_flagged.jsonl flag360 rot20
$P src/run_memory.py 1 1024 results/short_schedule.jsonl bare360 rot18
$P src/route.py
$P src/route.py repeated
$P src/route_surface.py
$P src/physical.py
$P src/tables.py
$P src/figures.py
$P verify_results.py
```

### Search provenance

Each result can be constructed directly from its specification without rerunning a search. The following commands reproduce the targeted ten-fibre screen from its fixed seed, and the small-host test. The first pruning step uses thresholds 7 at r=9,10 and 6 at r=8. A separate threshold-8 test at r=10 gave no d=20 result after 300 million draws. The score filter is specific to this projection.

```bash
P=.venv/bin/python
clang -O3 -march=native -pthread src/voltage.c -o src/voltage
src/voltage 9 25000000 7 > results/runs/voltage9.txt
src/voltage 10 25000000 7 > results/runs/voltage10.txt
src/voltage 8 10000000 6 > results/runs/max8.txt
$P src/voltage.py 9 10
$P src/voltage.py max 8
$P src/voltage_exact.py
$P src/small_actions.py
$P src/compact.py
```

The earlier sweeps use [transitive actions](../src/actions.py), [mirror actions](../src/mirrors.py) and [tile enumeration](../src/tile_search.py). For the distance-19 boundary search, [grow](../src/grow.py) and [counterexample repair](../src/squares.py) produced the initial 496-qubit child. Run `src/last_cuts.py --single-pass` into `results/runs/last_cuts.log`, then `src/merge_cuts.py clean20 127 2` with the same interpreter to reproduce the 485-qubit result. The 278-qubit child is the k=18 entry at seed 99175 in the polished search trace (`runs/polished.jsonl`).

The reproducibility package includes the unmodified Rust workspace sources of QEDist from the stated revision together with the [upstream license](../tools/QEDist/LICENSE) and [notices](../tools/QEDist/NOTICE.md). The original challenge records retain their contributor metadata and the [challenge license](runs/census/LICENSE). The solver binaries and Python environment are machine-specific and are excluded from the archive.

The optional public comparison can be reconstructed with `.venv/bin/python src/census.py`. It fetches the pinned upstream archive if absent and verifies code-file hashes against [the saved tree](runs/challenge-tree.json). All exact distance and circuit verification is local once the compiler tools and packages are installed.
