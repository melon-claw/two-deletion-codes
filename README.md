# Binary two-deletion-correcting codes of length 16, 17 and 18

[中文](README.zh-CN.md)

An explanation from high-school mathematics up, with interactive demos (Chinese/English):
[melon-claw.github.io/two-deletion-codes](https://melon-claw.github.io/two-deletion-codes/) (source `docs/index.html`).

A binary code C ⊆ {0,1}^n corrects any 2 deletions if no two distinct codewords
can be turned into the same string by deleting 2 bits from each. Equivalently, every
pair of codewords has longest common subsequence < n − 2.

This repository gives explicit codes and the programs that found and check them.

| n | size here | best known before this work | LP upper bound | file |
|---|---|---|---|---|
| 16 | 226 (a different code; ties) | 226, public (EinsteinArena) | 487 | `codes/n16_226.txt` |
| 17 | **360** | 352 announced by Shoal, code not public; 349 published | 862 | `codes/n17_360.txt` |
| 18 | **582** | 571, public (mathforge) | 1539 | `codes/n18_582.txt` |

**Correction.** An earlier version of this repository said that our n = 18 code of size 569 beat
the best published value (567). We had missed public codes of size 570 and 571, so that claim
was wrong. The earlier codes (213, 349, 349, 569) are kept in `codes/earlier/`.

## Prior results we build on

- F. Weindel and R. Heckel, *LLM-Guided Search for Deletion-Correcting Codes*, arXiv:2504.00613
  (v2, 2026), Table 2: ReduMIS sizes 215 / 349 / 567 for n = 16 / 17 / 18 and the LP upper bounds
  above. Their codes were not published.
- EinsteinArena, problem two-deletion-code-16: public n = 16 codes of size 226 (kgrey) and 225
  (two others). The discussion there also points out that two conflicting words differ in Hamming
  weight by at most 2, which we used.
- Shoal ([shoal.club/news/deletion-codes-17-18](https://shoal.club/news/deletion-codes-17-18/),
  November 2026): a code of size 352 at n = 17 was announced; the code was not published.
- mathforge ([github.com/mvbalaji/mathforge-two-deletion-codes](https://github.com/mvbalaji/mathforge-two-deletion-codes)):
  three public n = 18 codes of size 571.

How our codes relate to these:

- n = 17, 360: the search started from public EinsteinArena n = 16 codes of size 225–226, each
  lengthened by one bit (see "Cross-length seeds" below).
- n = 18, 582: the search started from a symmetric code we built from nothing, not from the public
  571 codes. Up to reversal and complement it shares at most 8 words with any of them.
  (Starting from mathforge's 571 the same tabu search also reached 579.)
- n = 16, 226: obtained by shortening one of our n = 17 codes. Up to reversal and complement it
  shares at most 127 words with each of the 8 public EinsteinArena codes. It ties the public 226;
  we did not find 227.

## Check the codes

Each file has one codeword per line. Two independent checkers, Python 3 standard library only:

```sh
python3 tools/verify.py     codes/n18_582.txt   # disjoint 2-deletion balls
python3 tools/verify_lcs.py codes/n18_582.txt   # pairwise LCS < n-2
```

`verify.py` lists every string reachable from each codeword by 2 deletions and checks that
no string is reached twice. `verify_lcs.py` checks every pair of codewords directly.
Both print `OK n=18 size=582`; likewise `OK n=17 size=360` and `OK n=16 size=226`.

## How they were found

All searches work on the conflict graph of {0,1}^n: two words are adjacent when their
2-deletion balls meet, and a code is an independent set. About 5 hours on a 4-core machine.

**k-fixed tabu search that allows conflicts** (`tools/tabu/tabu.c`). Fix the code size k and
allow conflicts for a while. Each step swaps a conflicting codeword out and a word with at most
4 conflicts in, choosing the swap that leaves the fewest conflicting pairs; a word just removed
is forbidden from returning for a while (tabu tenure), with a little random noise. When no
conflicts are left the code is saved and k goes up by one. This was much stronger than
the exact large-neighbourhood search we used before. Restarting from the best code with a
new random seed when stuck helped. `tabu2.c` adds an automatic restart.

**Cross-length seeds.** Take a strong n = 16 code, append both 0 and 1 to every codeword,
drop conflicts and fill up greedily (about 337 words at n = 17). From such seeds tabu search
reached 352 in one minute and 354 in 16 minutes; further runs from those codes reached 360.

**Symmetric seeds** (`tools/symmetry/`). Only look at codes invariant under
x ↦ reverse(complement(x)). Each orbit then has 2 words (for odd n), so the graph is halved.
Tabu search on this quotient graph, starting from nothing, gives 354 at n = 17 in two minutes
and 578 at n = 18 in 14 minutes. Used as a seed for the unsymmetric search, the 578 grew to 582.

**Exact checks with CP-SAT.** Conflicts only occur between words whose weights differ by at
most 2. We fixed every codeword outside a window of 1–2 weight layers and asked OR-Tools CP-SAT
for the best refill of the window exactly. At n = 17 every one-layer window and most two-layer
windows were proved already optimal; the rest could not be proved in 120 s and no better refill
was found. So improvements need large rearrangements, which is what tabu search does.
(These scripts are not included.)

**Earlier: large-neighbourhood search** (`tools/lns2.c`). Remove ~22 nearby codewords and
refill exactly with a bitset branch-and-bound. It gave 213 / 349 / 569 and then stalled.

```sh
gcc -O3 -march=native -o tabu tools/tabu/tabu.c
./tabu 18 start.txt out 3600 1 20 30 0.03   # n, start code, output prefix, seconds, seed, tenure, tenure range, noise
```

The conflict graph is built once and cached in `/tmp/mh/` (about 1.7 GB for n = 17,
4.5 GB for n = 18). Parameters that worked: n = 17 tenure 10–15, range 10–20, noise 0.01–0.02;
n = 18 tenure 20, range 30, noise 0.03. For the symmetric search:

```sh
gcc -O3 -o qlns tools/symmetry/qlns.c && gcc -O3 -o qtabu tools/symmetry/qtabu.c
./qlns 18 4 2 quot18.bin 0 0 0 1                    # mask 4 = rc symmetry, mode 2 = write the quotient graph
./qtabu quot18.bin /dev/null sym 900 1 15 20 0.02   # start empty, 15 minutes
```

## License

MIT, see `LICENSE`. The code files are data and may be used freely.
