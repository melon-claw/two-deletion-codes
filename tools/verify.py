#!/usr/bin/env python3
"""Exact checker: a binary code of length n corrects 2 deletions iff no two distinct
codewords share a common subsequence of length n-2 (i.e. their 2-deletion balls are disjoint).
Independent of the search program: enumerates every word's 2-deletion ball explicitly.
Usage: verify.py codefile   (one codeword per line, as a 0/1 string)"""
import sys
from itertools import combinations

def ball(w):
    n = len(w)
    return {w[:i] + w[i+1:j] + w[j+1:] for i, j in combinations(range(n), 2)}

def main(path):
    words = [l.strip() for l in open(path) if l.strip() and not l.startswith('#')]
    assert words, "empty code"
    n = len(words[0])
    assert all(len(w) == n and set(w) <= {'0', '1'} for w in words), "bad word"
    assert len(set(words)) == len(words), "duplicate word"
    owner = {}
    for idx, w in enumerate(words):
        for s in ball(w):
            if s in owner:
                print(f"FAIL: {words[owner[s]]} and {w} both reach {s}")
                return 1
            owner[s] = idx
    print(f"OK n={n} size={len(words)}")
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
