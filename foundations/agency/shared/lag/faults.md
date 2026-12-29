# When one bad reading costs an extra round

[Observer](README.md) · [Registered fault test](protocol.md) · [Schedule search](lagfault.json) · [Replay](lagoverlap.json)

Keep the positive delay fixed at one. Use a fixed input schedule, a reliable clock and perfect controller memory. Only the returned bits **after** the common disturbance can be corrupted. A flip to a source bit before it splits reaches both members of the same comparison and cancels. Noise on one copy has no such protection.

## A five-vertex graph

Write the input alphabet as 0 for 00, 1 for 01, 2 for 10. Symbol 11 is equivalent to 00 with a known inversion of both readings, so it adds nothing to the search.

The unknowns are the four bits $a_1,a_2,c_1,c_2$ of the two mixed rows. Add a fifth vertex with known value $a_0=c_0=0$. Each consecutive symbol pair $i,j$ produces the comparison $a_i\oplus c_j$. Draw an edge for that question, keeping repetitions. Two different laws disagree exactly on the edges crossing the set of vertices whose values they change. Every nontrivial cut occurs since the known vertex can be put on the unchanged side. Graph recovery from pair measurements has an extensive literature, for example [Chen, Suh and Goldsmith](https://arxiv.org/abs/1504.01369). Here the physical delay forces the sequence of edges to come from a single walk of symbols.

For each fixed comparison string, every compatible history is physically attainable. Each interior comparison uses two bits found in adjacent frames. Distinct comparisons use disjoint bits. Thus the minimum number of individual bit differences between histories of the two laws equals the number of differing comparisons. Either end of each failed comparison can carry the difference. Correcting $e$ arbitrary wrong bits requires and suffices that every cut contain at least $2e+1$ edges. If two possible histories are closer, change parts of each toward the other to obtain the same damaged record.

## Exact fixed length

The degree of each of the five vertices must be at least $2e+1$ by singleton cuts. Each edge contributes at most two to the degree sum. At least $\lceil5(2e+1)/2\rceil=5e+3$ comparisons are necessary. When $e=0$ connectivity gives the stronger bound four.

For one error send the nine symbols **011220210**. The resulting eight comparisons form a four-cycle on the unknown vertices with the known vertex joined to all four. A singleton unknown has three edges leaving. Two or three unknowns have at least two cycle edges and their spokes. All four have the four spokes. The minimum cut is three.

For each further error append **22110**. Starting from the preceding zero these five new comparisons form a cycle through all five vertices, adding at least two edges to every cut. This proves the sharp length in rounds

$$
T_{\rm bit}(0)=5,\qquad T_{\rm bit}(e)=5e+4\quad(e\ge1).
$$

The [design check](faults.py) covers $e=0,\ldots,63$. The direct one-bit replay includes all sixteen gates, every physical source path, no error and each of the 18 individual bit errors, for 311,296 cases. The controller takes the nearest comparison string.

## If one frame can be wrong

A damaged frame can affect both adjacent comparisons. For two laws draw only the differing comparisons as edges of a path on the frame positions. A set of damaged frames must cover those edges. Conversely one can assign each difference to a chosen endpoint of its edge and realize both histories. Thus the distance between the two sets of histories in units of frames is the minimum vertex cover of this path. Covering the first outstanding edge at its right endpoint also covers the next edge when present. The edges that trigger this rule are disjoint, certifying minimality. Minimum distance three is necessary and sufficient for one arbitrary frame error.

| Length | Schedules correcting one bit | Schedules correcting one frame |
|---:|---:|---:|
| 5–8 | 0 | 0 |
| 9 | 264 | 0 |
| 10 | 4,788 | 24 |
| 11 | 33,898 | 2,520 |

Counts include every ordered ternary schedule at that length. The first ten-symbol frame design in lexical order is **0101202122**. A separate [forward replay](overlap_study.py) checked all 1,015,808 gate, source and fault cases, including all three possible nonzero changes in each frame. The bounds apply to predetermined diagnostic inputs. They do not cover errors in the control memory, timing slips, feedback policies or changing wiring.
