# Binary two-deletion-correcting codes of length 17 and 18

[中文](README.zh-CN.md)

An explanation from high-school mathematics up, with interactive demos (Chinese/English): `docs/index.html`.

A binary code C ⊆ {0,1}^n corrects any 2 deletions if no two distinct codewords
can be turned into the same string by deleting 2 bits from each — equivalently, every
pair of codewords has longest common subsequence < n − 2.

This repository gives explicit codes and the programs that found and check them.

| n | size here | previous best published | file |
|---|---|---|---|
| 16 | 213 | 220 (EinsteinArena) | `codes/n16_213.txt` |
| 17 | **349** (two different codes) | 349 | `codes/n17_349.txt`, `codes/n17_349b.txt` |
| 18 | **569** | 567 | `codes/n18_569.txt` |

For n = 17 and 18 the previous values are the ReduMIS column of Table 2 in F. Weindel and
R. Heckel, *LLM-Guided Search for Deletion-Correcting Codes*, arXiv:2504.00613 (v2, 2026); the
codes behind those numbers were not published. For n = 16 a public code of 220 words was found
on EinsteinArena (problem two-deletion-code-16, October 2026); the paper's table lists 215. We are not aware of a larger published
two-deletion code of length 18; corrections are welcome.

## Check the codes

Each file has one codeword per line. Two independent checkers, Python 3 standard library only:

```sh
python3 tools/verify.py     codes/n18_569.txt   # disjoint 2-deletion balls
python3 tools/verify_lcs.py codes/n18_569.txt   # pairwise LCS < n-2
```

`verify.py` lists every string reachable from each codeword by 2 deletions and checks that
no string is reached twice. `verify_lcs.py` checks every pair of codewords directly.
Both print `OK n=18 size=569`.

## How they were found

`tools/lns2.c` is a large-neighbourhood search on the conflict graph of {0,1}^n
(two words are adjacent when their 2-deletion balls meet):

1. Start from a good code (from `tools/search.c`, a greedy + iterated local search).
2. Remove a cluster of ~22 nearby codewords; collect every word that conflicts with none
   of the remaining codewords (typically 50–300 words).
3. Solve maximum independent set on that small subgraph exactly, as maximum clique in its
   complement with a bitset branch-and-bound and greedy-colouring bound.
4. Accept the new set if it is not smaller; repeat (about 1,500 rounds per second).

On one CPU core, n = 18 went from 562 to 569 in under 10 minutes; n = 17 reached 349
from two different starting codes.

```sh
gcc -O3 -march=native -o lns2 tools/lns2.c
./lns2 18 start.txt out.txt 22 2400 300000 1   # n, start code, output, cluster size, seconds, node limit, seed
```

The full conflict graph is kept in memory (about 4.5 GB for n = 18).

## License

MIT, see `LICENSE`. The code files are data and may be used freely.

