"""check_code.py <file> n d w: checks a constant-weight code with minimum Hamming distance d.

Each line lists the w coordinates of one word, zero-based, 0 to n-1. The script checks that every line has exactly
w entries, all distinct and in range; that no two lines are the same word; and that every pair of words shares at
most w - d/2 coordinates (equivalent to Hamming distance at least d). Uses only the Python standard library.
Prints PASS <number of words> or FAIL <reason>."""
import sys
from itertools import combinations

f, n, d, w = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
if d % 2 or not 2 <= d <= 2 * w:
    sys.exit("FAIL d must be even with 2 <= d <= 2w")
limit = w - d // 2
words = []
for k, line in enumerate(open(f), 1):
    if not line.strip():
        continue
    r = [int(x) for x in line.split()]
    if len(r) != w or len(set(r)) != w or min(r) < 0 or max(r) >= n:
        sys.exit(f"FAIL line {k}: need exactly {w} distinct coordinates in 0..{n - 1}")
    words.append(frozenset(r))
if len(set(words)) != len(words):
    sys.exit("FAIL duplicate word")
# two words share more than `limit` coordinates iff they share a (limit+1)-subset
seen = {}
for i, s in enumerate(words):
    for sub in combinations(sorted(s), limit + 1):
        if sub in seen:
            sys.exit(f"FAIL words {seen[sub] + 1} and {i + 1} share {limit + 1} or more coordinates")
        seen[sub] = i
print(f"PASS {len(words)} words, A({n},{d},{w}) >= {len(words)}")
