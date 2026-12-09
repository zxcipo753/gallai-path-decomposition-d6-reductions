# Path decompositions at maximum degree six

**Local reductions and their limits** · Release v1.0.0 · December 9, 2026

Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au) and Peiwei Wu. [Qian Peng’s ORCID](https://orcid.org/0009-0009-2486-2485) · [Peiwei Wu’s ORCID](https://orcid.org/0009-0008-3096-1669)

Gallai’s ceiling conjecture and its strong form both remain open for unrestricted connected graphs of maximum degree at most six. The ceiling bound asks for an edge partition into at most ⌈n/2⌉ simple paths. The strong bound asks for at most ⌊n/2⌋ paths outside the odd semi-cliques. This note establishes small-order bounds, reductions for a hypothetical minimum counterexample, and examples that limit those reductions. [Read the manuscript](gallai_d6_reductions.pdf) · [LaTeX source](gallai_d6_reductions.tex)

## Results

- **Order nine.** Every connected nine-vertex graph under the degree cap has a four-path partition or better. The theorem of Chu, Fan and Liu handles independent sixes. Exhaustive search covers the adjacent-sixes case. Of 241,164 rooted constructions, 145,683 are connected and meet the cap. These counts can include isomorphic graphs. A minimum strong failure has odd order at least 11. A minimum ceiling failure has even order at least 12.
- **Dense sides.** A minimum excludes a six-clique and a seven-set with at least 19 edges. After an adjacent pair is removed, inserting up to three edges cannot produce an odd semi-clique component on a proper side. The manuscript treats one-sided attachments and cut vertices in the density argument. A triangle-free graph attaining the globally least order of a ceiling failure would have at least 24 vertices.
- **Location of a triangle.** Every minimum-order strong failure contains a triangle. If its size is also least at that order, a triangle contains an even vertex with at least three even neighbors. Each even vertex with precisely three even neighbors lies on a triangle and has at least two even neighbors of even-subgraph degree at least four.
- **Parity and connectivity.** Every vertex of a minimum lies within distance four of an odd vertex. Every even vertex is a non-cut vertex. In a strong minimum any remaining cut isolates a leaf at an odd vertex. General 2-connectivity remains unproved. The edge-minimum argument excludes vertices with exactly one even neighbor. The case of zero even neighbors remains open.
- **Reductions.** The manuscript gives two-root star and common-triple substitutions, adjacent-cubic and adjacent-odd-pair exchanges, and lifts using a mixed triangle, four-clique, or even cycle. The matching-cut argument works at both minimum-counterexample parities and gives a length bound of eight for residual cycles in the specified path-and-cycle decompositions.
- **Constructions and limits.** Every graph of the stated bipartite (5,6)-profile on 4t vertices admits a partition into 2t paths. The cyclic subfamily has path number t for t ≥ 6. A 64-vertex construction has connectivity five and an explicit 28-path partition. An eleven-vertex blow-up of a five-cycle has connectivity four and a five-path partition, while two overlapping five-cliques in its even subgraph obstruct the local tests.

## Reproducing the verification

The verifier runs in one process and uses Python, NetworkX, and the two Python files in this directory. It generates all inputs locally. The recorded run used Python 3.13.5 and NetworkX 3.6.1. Run the following commands in the release directory. [Verifier](verify_gallai_d6.py) · [Path solver](solver_lib.py) · [Recorded JSON report](verification_summary.json)

```sh
python3 -m pip install 'networkx==3.6.1'
OMP_NUM_THREADS=1 python3 verify_gallai_d6.py
```

A successful run prints each group’s counts, ends with `PASS`, and writes `verification_summary.json`. Counts are reproducible. Elapsed times vary and form part of the recorded JSON. To check the distributed bytes, run the checksum command before rebuilding the PDF or regenerating the report.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic gallai_d6_reductions.tex
```

Tectonic needs its standard TeX bundle available locally or on first use. The source contains the bibliography and draws the figure directly with TikZ.

## Recorded verification

| Check | Counts from the release run | Seconds |
|---|---|---:|
| Small orders | 996 connected atlas graphs, 7 floor exceptions, 25 near-clique extensions, 5 rooted absorbers, 6 exceptional gluings | 0.265 |
| Single-even-triangle attachment pattern | 56 classes among 1,024 labelings in the enlarged pattern. The degree-six cap retains 38 classes among 730 labelings. | 0.016 |
| Cluster certificates | 4 regular order-nine cases, 4 near-clique order-nine cases, 19 boundary routings, 3 reserved-end cases | 0.004 |
| Constructive families | 28 paths and connectivity 5 in the block graph, 10 cyclic instances, 92 negative selections and 1 positive repair | 0.033 |
| Local examples | 4 bare deletions, 3 bipartite controls, 1 tripartite control, 4 degree-six fixtures, 4 seven-vertex patterns. The blow-up has connectivity 4 and 5 certified paths. | 0.011 |
| Atlas lifts | Stars 1,588/14/14, books 164/238/152, adjacent odd pair 173, three odd tips 7, cubic triangles 406, four roots 3 | 0.295 |
| Order nine | 241,164 rooted constructions, 149,455 within the degree cap, 145,683 connected and certified | 48.559 |
| Dense sides with 2-connected torso | 6,823 seven-vertex sides, 1,833 five-vertex sides, 22 certified and 2 analytic three-vertex sides | 2.112 |
| Exchanges | 39 crossing-edge and 170 six-contact certificates | 0.009 |
| Dense sides with general attachments | 8,570 certified seven-vertex sides, 2,479 certified and 2 analytic five-vertex sides, 53 certified and 3 analytic three-vertex sides | 2.441 |
| One outside terminal | 2, 10 and 66 cases at orders 5, 6 and 7 | 0.005 |
| Contact kernels | Four counts at each of 5, 6 and 7 contacts, reproduced below | 2.064 |
| **Total** | **PASS** | **55.813** |

The order-nine, contact and dense-side enumerations supply finite cases in the proofs. The atlas lift comparisons check the general reductions on small graphs. The manuscript gives their analytic proofs and identifies the residual types treated by hand.

### Exact console output

```text
small_orders 0.265s {"connected": 996, "exceptional_gluings": 6, "exceptions": 7, "near_seven_extensions": 25, "rooted_absorbers": 5}
set_counts 0.016s {"classes": 56, "degree_cap_classes": 38, "degree_cap_labelings": 730, "labelings": 1024}
cluster_certificates 0.004s {"boundary_routes": 19, "near_seven_nine": 4, "regular_nine": 4, "reserved_ends": 3}
families 0.033s {"block_graph_connectivity": 5, "block_graph_paths": 28, "cyclic_orders": 10, "repair_negative_selections": 92, "repair_positive": 1}
local_examples 0.011s {"bare_deletions": 4, "bipartite_controls": 3, "blowup_connectivity": 4, "blowup_paths": 5, "degree_six_fixtures": 4, "seven_vertex_patterns": 4, "tripartite_control": 1}
atlas_lifts 0.295s {"adjacent_pair": 173, "cubic_triangle": 406, "k4_four_root": 3, "one_common": 1588, "three_common_fan": 14, "three_odd": 7, "triangle_marker_3": 164, "triangle_marker_4": 238, "triangle_marker_5": 152, "two_common": 14}
order_nine 48.559s {"cap": 149455, "connected": 145683, "raw": 241164}
dense_sides 2.112s {"five": 1833, "seven": 6823, "three_analytic": 2, "three_certified": 22}
exchanges 0.009s {"crossing_edge": 39, "six_contacts": 170}
general_dense_sides 2.441s {"3_analytic": 3, "3_certified": 53, "5_analytic": 2, "5_certified": 2479, "7_certified": 8570}
single_outside_terminal 0.005s {"5": 2, "6": 10, "7": 66}
contact_kernels 2.064s {"5": [218, 194, 410, 582], "6": [1246, 1126, 2236, 3742], "7": [8362, 7642, 15554, 28198]}
PASS 55.813s
```

## Citation and permissions

The manuscript and figures are distributed under CC BY 4.0. The software, verification data, and repository metadata use the MIT license. [Citation metadata](CITATION.cff) · [License terms](LICENSE) · [Release checksums](SHA256SUMS.txt)
