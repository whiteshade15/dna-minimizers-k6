# Lower-density DNA minimizer orders for k = 6, w = 9 to 12

Four orders on the 4096 DNA 6-mers. In our comparison, each has a lower density than every published order we checked for the same window.

| w | charged contexts | density | best published order found | reduction |
|---|---|---|---|---|
| 9 | 174,982,388 / 4^15 | **0.1629650481** | 0.1634121202 | 0.274% |
| 10 | 640,245,110 / 4^16 | **0.1490686811** | 0.1494435449 | 0.251% |
| 11 | 2,360,048,028 / 4^17 | **0.1373728754** | 0.1377652537 | 0.285% |
| 12 | 8,760,596,807 / 4^18 | **0.1274834621** | 0.1278276784 | 0.269% |

Density is the probability that two consecutive windows of w k-mers select different positions, for uniform random DNA. Ties go to the leftmost k-mer. The counts are exact.

## Files

- `w9_k6.txt` to `w12_k6.txt`: 4096 ranks each, lowest rank wins. The index is the 6-mer read in base 4 with A=0, C=1, G=2, T=3, first letter most significant.
- `check.py`: exact checker (needs NumPy). It counts the contexts that are not charged and subtracts them from the total.

```
python3 check.py selftest          # exact count and brute force agree on six small cases
python3 check.py 6 12 w12_k6.txt   # k=6 w=12 charged=8760596807 density=0.1274834621
```

A second program, written separately and using a different formula, gives the same densities.

## Comparison

We recomputed the exact DNA density of the published k = 6 orders designed for w up to 24 in [OrensteinLab/Minimizers](https://github.com/OrensteinLab/Minimizers) (commit e3f763a) and [OrensteinLab/10-minimizers](https://github.com/OrensteinLab/10-minimizers) (commit 916daeb), at each w from 9 to 12. Binary orders were extended to DNA by ranking one bit of each letter first, then breaking ties with the other. The table shows the best value for each w. For w = 11 and 12 it comes from `w11_k6.gm`.

## Method

Each search starts from the order that OrensteinLab/Minimizers lists for that w, extended to DNA. Simulated annealing then moves one 6-mer at a time to a new rank, using exact densities. The work was done with the help of Claude (Anthropic).

## Limits

- Nothing shows that these orders are optimal.
- The comparison covers minimizer orders with k = 6, not other sampling schemes.
- Densities are for uniform random sequences, not real genomes.

## Related work

- S. Golan et al., *GreedyMini: Generating low-density DNA minimizers*, Bioinformatics 41 (2025). https://academic.oup.com/bioinformatics/article/41/Supplement_1/i275/8199415
- S. G. Creadore, P. Berntsen, *Breaking the Binary-Lifting Barrier for DNA Minimizer Density* (2026), which optimizes a native DNA order for k = 5, w = 12. https://arxiv.org/abs/2611.32159

## k = 5, w = 8 to 15 (folder `k5/`)

Eight orders on the 1024 DNA 5-mers, same definition and same checker (`python3 check.py 5 12 k5/w12_k5.txt`).
Densities are exact: charged contexts / 4^(w+5).

| w | charged contexts | density | best published value found | source of that value |
|---|---|---|---|---|
| 8 | 12334768 | 0.1838023663 | 0.1845902801 | OrensteinLab/Minimizers, DNA order for w=8 |
| 9 | 44605321 | 0.1661677696 | 0.1669300124 | same order |
| 10 | 163113505 | 0.1519112894 | 0.1525797155 | same order |
| 11 | 601465961 | 0.1400397068 | 0.1407361960 | same order |
| 12 | 2232941598 | 0.1299743074 | 0.1300527723 | Creadore and Berntsen, arXiv:2611.32159 |
| 13 | 8324119322 | 0.1211318787 | 0.1215027392 | OrensteinLab/Minimizers, binary order for w=13-17, lifted to DNA |
| 14 | 31137848534 | 0.1132788331 | 0.1135669598 | same order |
| 15 | 117047229419 | 0.1064538350 | 0.1066728652 | same order |

"Best published value found": the lowest density, recomputed here, among the 149 published k=5 orders of
OrensteinLab/Minimizers (binary orders lifted to DNA both ways, and DNA orders) and OrensteinLab/10-minimizers
(GreedyMini and related), plus the value reported in arXiv:2611.32159 for w=12.
No result is given for w <= 7: our search program is not reliable there.

Author: Cyrus White (whiteshade15)
