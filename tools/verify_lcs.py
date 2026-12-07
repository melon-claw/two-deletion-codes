#!/usr/bin/env python3
"""Second, independent check: two words of length n can be confused after 2 deletions
iff their longest common subsequence has length >= n-2. Checks every pair.
Usage: verify_lcs.py codefile"""
import sys
from itertools import combinations

def lcs(a, b):
    prev = [0] * (len(b) + 1)
    for x in a:
        cur = [0] * (len(b) + 1)
        for j, y in enumerate(b):
            cur[j + 1] = prev[j] + 1 if x == y else max(prev[j + 1], cur[j])
        prev = cur
    return prev[-1]

words = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
n = len(words[0])
assert all(len(w) == n and set(w) <= {'0', '1'} for w in words) and len(set(words)) == len(words)
bad = [(a, b) for a, b in combinations(words, 2) if lcs(a, b) >= n - 2]
print(("OK" if not bad else f"FAIL ({len(bad)} pairs, e.g. {bad[0]})") + f" n={n} size={len(words)}")
sys.exit(1 if bad else 0)
