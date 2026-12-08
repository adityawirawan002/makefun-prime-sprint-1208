[![make.fun](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![rank](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/rank.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![reward](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/reward.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)

Built for [make.fun — Prime Sprint: Fastest Prime Counter](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada).

# Prime Sprint — exact `pi(N)` for `N <= 10^9`

`main.py` is a single CPython 3.13 file, standard library only. It reads
`/input/<id>.in` (one integer `N`) and writes `pi(N)` to `/output/<id>.out`.

## Method: pure run-time Meissel-Lehmer

Nothing about `pi` is stored. There is no lookup table, no embedded prime list,
and no constant larger than the first six primes. Every value is derived from
the `N` that the program is handed.

The entry evaluates Meissel-Lehmer's decomposition

```
pi(N) = phi(N, a) + a - 1 - P2(N, a)
P2(N, a) = sum_{a <= i < b} (pi(N // p_i) - i),      b = pi(isqrt(N))
```

with `a >= pi(N^(1/3))`, which makes the `P3` term identically zero. At
`N = 10^9` the tuned choice is `a = 200` (`p_a = 1223`), which keeps the
`phi` recursion tree at about 68k nodes while holding the sieve near 1.5e6.

Three run-time structures carry the work:

1. **Odd-only sieve of Eratosthenes.** One byte per odd number, struck by
   slice assignment (`s[st::p] = zeroes`), so every inner loop stays in C.
   It is built once up to `isqrt(N)` for the prime list and once up to
   `N // p_a` for `pi(v)` queries.
2. **Block prefix counts over that sieve.** Every 1024th odd entry keeps a
   running total, so `pi(v)` is one block read plus at most 1024 bytes of
   `bytearray.count(1)` -- exact, no interpolation.
3. **A 30030 wheel built at run time.** `phi(x, 6)` is
   `(x // 30030) * 5760 + WHEEL[x % 30030]`; the base case is extended to
   `phi(x, 8)` by inclusion-exclusion over 17 and 19, which cuts the recursion
   tree by about a third. The 30030-entry wheel is generated from the first six
   primes in well under a millisecond with slice assignment and `accumulate`.

`phi` is a standard branch-and-bound recursion. It prunes at `p > x` (the
answer is 1) and at `p*p > x` (every survivor is prime, so the answer is
`pi(x) - a + 1`), which is where most of the tree collapses.

I/O is direct: `os.listdir` to find the case, `os.open`/`os.read`/`os.close`
to read it, `os.open`/`os.write`/`os.close` to answer. The process leaves
through `os._exit(0)`, so interpreter teardown is not charged to the test.

## Verification

Checked against an independently written segmented sieve of Eratosthenes:

* every `N` from 0 to 20,000 (exhaustive);
* the published anchors `pi(1)=0`, `pi(2)=1`, `pi(3)=2`, `pi(10)=4`,
  `pi(100)=25`, `pi(10^4)=1229`, `pi(10^5)=9592`, `pi(10^6)=78498`,
  `pi(10^7)=664579`, `pi(10^8)=5761455`, `pi(10^9)=50847534`;
* the kit's examples, including `940411208 -> 47967341`;
* 30 prime squares `p^2-1, p^2, p^2+1` and 20 prime cubes `p^3-1, p^3, p^3+1`
  across the small and large prime range;
* 57 random `N` in `10^4..10^9`, plus the largest primes below `10^9`
  (`999999937`, `999999929`, `999999893`, `999999883`) and `10^9-1`, `10^9-2`.

Zero mismatches. `phi(x, a)` was additionally cross-checked term by term
against a brute-force coprime count for small `x` and every `a` in 6..11.

## Timing (CPython 3.13.18, Docker, 1 CPU, 1024 MB)

End to end, `python3.13 main.py`, CPU time per run, median of 15:

| N | entry CPU (median of 15) | net of null control |
|---|---|---|
| `10` | 20.6 ms | 3.1 ms |
| `10^6` | 20.0 ms | 2.5 ms |
| `940411208` | 76.0 ms | 58.6 ms |
| `10^9` | 88.7 ms | 71.3 ms |

The null control (`python3.13 -c pass`, same container, same 1 CPU) medians
17.4 ms here, which is why the net column is what it is. Sum of the four dev
cases net of the null control: **135.5 ms**.

An earlier 7-run measurement of the same file read 64.3 ms net at `10^9` and
130.6 ms summed; the spread between runs of this harness is several ms, and
both sets are recorded rather than one being picked.

That is well inside the 2.5 s cap on the large cases and the 0.6 s cap on the
small ones. It is **not** inside the sub-10 ms target this rewrite was aimed
at: a genuine run-time `phi(N, a)` at `N = 10^9` costs tens of milliseconds in
CPython, and the measurements above are what the code actually does.

## What was tried, and what it cost

The target was `< 8 ms` net at `N = 10^9`. Every structural variant below was
implemented and measured on this machine, and none reached it:

| Variant | `phi` cost at `N = 10^9` |
|---|---|
| recursion, wheel base 6, `a = 168` | 60.9 ms |
| recursion, wheel base 8, `a = 200` | 46.8 ms (shipped) |
| memoised recursion (dict on `(x, a)`) | 73 ms -- hashing costs more than the saved nodes |
| level-wise DP over deduplicated `x` | 53.6 ms -- same work, 12,627 distinct `x` |
| `phi` table by sieving `[1..L]`, `a = 20` | 75 ms to build the table alone |
| `phi` table by sieving `[1..L]`, `a = 40` | 35 ms to build, plus recursion above `L` |
| LMO hard-leaf counting, base 6 | 4,393,469 leaves, 614 ms |
| full Lehmer with `P3` loop at `a = pi(N^(1/4))` | 2.7 s |

The floor is the interpreter: each `phi` node is a Python-level function call
with two integer divisions, about 600-700 ns, and the tree has ~68k nodes at
the best setting. Cutting the node count further requires a smaller `a`, which
grows the sieve faster than it shrinks the tree; the sweep over
`a = 168..700` has a flat minimum of 47-53 ms between `a = 200` and `a = 220`.

`zlib.adler32` was measured as an alternative to `bytearray.count(1)` for the
block sums: 26.6 ns vs 53.5 ns per 65520-byte block, but it returns a mod-65521
value that is only the exact sum below 65521, so it cannot serve the prefix
lookup without extra bookkeeping. `count(1)` is used instead.

## A note on the local dev harness

`makefun grade-local --driver docker` here reports the two 0.6 s cases as timed
out while the two 2.5 s cases pass. That is the harness, not the entry: the
rules say a probe reading under 20 sandbox clock ticks is re-timed
"amplified", with each timed run executing the program 100 times back to back,
so a ~17 ms entry becomes a ~1.7 s run against a 1.2 s budget. A trivial
constant-output bot fails those same two cases in the same harness.
