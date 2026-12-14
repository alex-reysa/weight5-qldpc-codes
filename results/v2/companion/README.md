# Planar bilayer companion

This is the open-boundary study at check weight at most eight. The weight-five comparison excludes these points. [locality.csv](locality.csv) gives counts, two-layer occupancy, the largest bounding box and exact sector distances. The [audit](audit.json) records the parent hashes and zero-based coordinates of the unit stabilizers in data-index order.

| Parent length | Removed X sites | Removed Z sites | Shortened or unchanged code | Q |
|---:|---:|---:|:---|---:|
| 278 | — | — | [278, 18, 13](tile_278_18_13.json) | 10.942 |
| 333 | 219 | 154, 158 | [330, 18, 14](tile_330_18_14.json) | 10.691 |
| 388 | — | — | [388, 18, 16](tile_388_18_16.json) | 11.876 |
| 446 | — | — | [446, 18, 18](tile_446_18_18.json) | 13.076 |
| 485 | 44 | 234, 484 | [482, 18, 19](tile_482_18_19.json) | 13.481 |
| 486 | — | 234, 485 | [484, 18, 19](tile_484_18_19.json) | 13.426 |
| 496 | — | 238, 494 | [494, 18, 19](tile_494_18_19.json) | 13.154 |

A unit vector in the X or Z row space fixes that qubit. Commutation forces the opposite type to vanish there. Clearing that coordinate with the unit vector, deleting it and dropping zero rows removes a product state. The retained columns keep their original order. Each specification records the parent construction and the deleted indices. Stored coordinates have the form `[layer, x, y]`.

For every shortened matrix the checker tests both row spaces for remaining units, the check and reduced-basis connectivity graphs, commutation, GF(2) ranks and the two independent distance certificates. Each check contains 2–8 sites and fits in an ordinary 4 by 4 box. The width is one plus the largest coordinate difference with no periodic wrapping. At most two sites share a projected location, on different layers.

These are static claims. V1 routing and noise data pertain to their original matrices. The proposed [278](../../qldpc_challenge_pr/packages/278-18-13.zip) and [482](../../qldpc_challenge_pr/packages/482-18-19.zip) submissions are independent of the weight-five manuscript. Regeneration uses [tiles_v2.py](../../../src/v2/tiles_v2.py) and [codes.py](../../../src/v2/codes.py). The root verifier replays the seven cases.
