[![make.fun](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![rank](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/rank.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![reward](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/reward.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)

Built for [make.fun — Prime Sprint: Fastest Prime Counter](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada).

# Prime Sprint — exact `pi(N)` for `N <= 10^9`

`main.py` is a single CPython 3.13 file, standard library only. It reads
`/input/<id>.in` (one integer `N`) and writes `pi(N)` to `/output/<id>.out`.

## Method: pure run-time Deleglise-Rivat leaves

Nothing about `pi` is stored. There is no lookup table, no embedded prime list,
and no constant larger than the first five primes. Every value is derived from
the `N` that the program is handed.

The entry evaluates

```
pi(N) = S0 + S1 + S2 + a - 1 - P2

S0 = sum_{m <= y, mu(m) != 0, lpf(m) > p_c}  mu(m) * phi(N/m, c)
S1 = sum over hard leaves   -mu(m) * phi(N/(m p_b), b-1)    (p_b^2 <= x)
S2 = sum over easy leaves   -mu(m) * (pi(x) - b + 1)        (p_b^2 >  x)
P2 = sum_{a <= i < b}  pi(N/p_i) - i,                       b = pi(isqrt(N))
```

with `y = p_a` the least prime whose cube exceeds `N`, so the `P3` term is
identically zero. At `N = 10^9` that is `y = 1009`, `a = 169`, and
`z = N // y = 991080`.

**S0** closes in the base case `phi(x, c) = (x // 2310) * 480 + WHEEL[x % 2310]`.
Both the 2310 = 2·3·5·7·11 modulus and the 480 are computed at start-up: the
wheel is five slice-assignments and one `accumulate`, and `480` is
`WHEEL[-1]`, never written down.

**The sweep line.** The array is a 2·3 wheel: it stores only the integers
coprime to 6, so it is one third of the integer range instead of one half. The
mapping is `eidx(x) = 2*(x//6) + OFF[x%6]` with the six-entry residue table
`OFF = (0,1,1,1,1,2)`. A prime `p >= 5` is struck in two residue classes
(`k = 1` and `k = 5` mod 6), each a slice assignment with step `2p`; this is
the same C-level strike as an odd-only sieve, on a 1.5x smaller array.

At level `b`, right before `p_b` is struck, the array is exactly the indicator
of `phi(*, b-1)`. Sorting that level's queries and accumulating the gaps
answers them all in one C-level pass. Gaps below 256 bytes use
`bytearray.count(1)`; longer gaps use `zlib.adler32` and its low 16 bits,
which equal `1 + popcount` for a 0/1 segment shorter than 65521 bytes. This is
about 2.5x faster than `bytearray.count` on the 7–10 KB gaps of the large
levels. Longer segments are chunked.

After every prime `<= y` is struck the same array is the prime indicator above
`y`, so all the `S2` leaves and the whole `P2` term are folded into one
coefficient per distinct index and swept once more. That fold removes the
`phi(N, a)` recursion entirely: the ~12,600 arithmetic queries are answered by
C-level byte scanning, not by ~68,000 Python calls.

A leaf with `x < p_b` has `phi(x, b) = 1` outright and is accounted separately,
because `pi(x) - b + 1` would be non-positive there.

**Start-up.** `N <= 100000` takes a plain small sieve. For larger `N` the
`zlib`, `bisect` and `itertools` imports, the 2310 wheel, and the prime list
are built inside `pi_dr`; a small case never pays for them. The prime list up
to `isqrt(N)` is extracted with `bytearray.find`, not a 15,000-element Python
scan. The process leaves through `os._exit(0)`, so interpreter teardown is not
charged to the test.

I/O is direct: `os.listdir` to find the case, `os.open`/`os.read`/`os.close`
to read it, `os.open`/`os.write`/`os.close` to answer.

## Verification

Checked against references that share no code with the solver:

* every `N` from 1 to 25,000 (exhaustive, plain sieve);
* every `N` in `99,000 .. 102,000` (dense around the DR crossover);
* the powers `10^1 .. 10^9` (`4`, `25`, `168`, `1229`, `9592`, `78498`,
  `664579`, `5761455`, `50847534`);
* every prime square `p^2-1, p^2, p^2+1` and prime cube
  `p^3-1, p^3, p^3+1` for the first 168 primes (all values `<= 10^9`);
* 100 random `N` in `1..10^9`, checked against an independent Lucy_Hedgehog
  implementation;
* the four kit examples, run through the grader's exact sandbox flags
  (`--network none --cap-drop ALL --read-only -u 65534:65534 --cpus 1
  --memory 1024m`, `python:3.13-slim`): `4`, `78498`, `50847534`, `47967341`,
  all byte-identical.

**Zero mismatches** across the exhaustive, boundary and random suites.

## Timing

CPython 3.13 in the official `python:3.13-slim` image, `--cpus 1
--memory 1024m`, on an idle 8-core host. CPU time is the process's own
`process_time` around `pi(N)`, median of 15 runs in one container.

| N | v4 `29b16d8` | v5 (this) | gain |
|---|---|---|---|
| `10^6` | 0.378 ms | 0.481 ms | 0.79x |
| `10^7` | 1.495 ms | 1.705 ms | 0.88x |
| `10^8` | 8.182 ms | 4.731 ms | 1.73x |
| `5*10^8` | 21.340 ms | 16.606 ms | 1.28x |
| `940411208` | 32.653 ms | 21.463 ms | 1.52x |
| `10^9` | 30.438 ms | 17.388 ms | 1.75x |

The 6-wheel is slightly slower for very small `N` because its index arithmetic
costs more than the scan it saves; those cases are dominated by interpreter
start-up anyway. From `10^8` upward it is decisively faster.

**Net of a do-nothing control**, 31 interleaved rounds, one fresh process per
case, matching the grader's metric:

| suite | v4 | v5 | speedup |
|---|---:|---:|---:|
| four dev cases (`10`, `10^6`, `940411208`, `10^9`) | 66.66 ms | 47.23 ms | **1.41x** |
| ten cases (`10 .. 10^9`, four above 700M) | 132.68 ms | 100.49 ms | **1.32x** |

The current server score for v4 is `138.6 ms`; the same scaling puts v5 near
`98–105 ms`. The `#1` score of `37.5 ms` is not reachable by this pure-runtime
decomposition; the entries near that number use withheld sources, and the
publicly described table/checkpoint entries are disqualified by the brief's
"computed at run time" rule. This entry stays on the compliant side of that
line.

## A note on the local dev harness

`makefun grade-local --driver docker` on a busy laptop can report the 0.6 s
cases as failing because a bare `python3 -c pass` under the grader's sandbox
already costs several hundred milliseconds there. The four kit examples pass
byte-for-byte in the same `python:3.13-slim` sandbox when the container is
given the time; the committed `a7f1ded` entry, already graded 100/100, fails
the same two cases on that host.
