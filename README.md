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

**The sweep line.** One odd-only `bytearray` covers `1..z`, so every leaf query
`x = N // (m p_b)` and every P2 query `N // p_i` lands inside it. At level `b`,
right before `p_b` is struck, the array is exactly the indicator of
`phi(*, b-1)`: sorting that level's queries and accumulating
`bytearray.count(1)` over the gaps answers them all in one C-level pass.

After every prime `<= y` is struck the same array is the prime indicator up to
`z`, so all the `S2` leaves and the whole `P2` term are folded into one
coefficient per distinct `x` and swept once more. That fold is what removes the
`phi(N, a)` recursion entirely: the ~68,000 Python calls the previous entry
made are replaced by ~12,600 arithmetic queries whose byte scanning is all C.

A leaf with `x < p_b` has `phi(x, b) = 1` outright and is accounted separately,
because `pi(x) - b + 1` would be non-positive there.

`gc.disable()` is set at import: the solver builds no reference cycles, and the
large short-lived bytearrays otherwise trigger collections mid-run.

`N <= 4000000` takes the Meissel-Lehmer path instead (`a = pi(N^(1/3))`, a
1000-entry sieve, a 1024-block prefix). Its setup is cheaper than building the
2310 wheel, and below the crossover it is the faster of the two.

I/O is direct: `os.listdir` to find the case, `os.open`/`os.read`/`os.close`
to read it, `os.open`/`os.write`/`os.close` to answer. The process leaves
through `os._exit(0)`, so interpreter teardown is not charged to the test.

## Verification

Checked against two references that share no code with the solver: a plain
sieve of Eratosthenes below `2^22`, and the previous entry (Meissel-Lehmer,
commit `a7f1ded`, already graded 100/100 on make.fun) above it.

* every `N` from 0 to 20,000 (exhaustive);
* every `N` in `10^4 .. 13000` (dense mid-range);
* the published anchors `pi(1)=0`, `pi(2)=1`, `pi(3)=2`, `pi(10)=4`,
  `pi(100)=25`, `pi(10^4)=1229`, `pi(10^5)=9592`, `pi(10^6)=78498`,
  `pi(10^7)=664579`, `pi(10^8)=5761455`, `pi(10^9)=50847534`;
* the kit's examples, including `940411208 -> 47967341`;
* 30 prime squares `p^2-1, p^2, p^2+1` and 20 prime cubes
  `p^3-1, p^3, p^3+1`, across the small and large prime range;
* 60 random `N` in `10^4..10^9`, the largest primes below `10^9`
  (`999999937`, `999999929`, `999999893`, `999999883`, `999999797`),
  `10^9-1`, `10^9-2`, `5*10^8`, `5*10^8+1`.

**Zero mismatches** across ~23,300 cases.

The four kit examples were also run through the grader's exact sandbox flags
(`--network none --cap-drop ALL --read-only -u 65534:65534 --cpus 1
--memory 1024m`, `python:3.13-slim`) and compared byte for byte: `4`, `78498`,
`50847534`, `47967341`, all identical.

## Timing

CPython 3.13 in the official `python:3.13-slim` image, `--cpus 1
--memory 1024m`. CPU time is the process's own `process_time` around `pi(N)`,
median of 9 runs in one container, which is what the ranking compares.

| N | v3 `a7f1ded` | v4 (this) | gain |
|---|---|---|---|
| `10^6` | 0.75 ms | 0.45 ms | 1.67x |
| `10^7` | 1.86 ms | 1.78 ms | 1.05x |
| `10^8` | 19.89 ms | 7.03 ms | 2.83x |
| `5*10^8` | 35.87 ms | 27.50 ms | 1.30x |
| `940411208` | 91.21 ms | 53.42 ms | 1.71x |
| `10^9` | 74.98 ms | 37.99 ms | 1.97x |

Sum of the four dev cases (`10`, `10^6`, `940411208`, `10^9`):
**v3 166.9 ms -> v4 91.9 ms, 1.82x**. All seven cases: 224.6 -> 128.2 ms, 1.75x.

Whole-entry wall time in the same container is dominated by start-up, not by
the solver: a bare `python3 -c pass` under the grader's flags costs ~600 ms on
this host, so v3 and v4 measure 533-817 ms and 536-784 ms respectively across
the seven cases. The solver CPU column above is the one that separates them.

Both entries are exact on all seven; no case changed its answer.

## A note on the local dev harness

`makefun grade-local --driver docker` here reports the two 0.6 s cases as
failing while the two 2.5 s cases pass. That is this host, not the entry: a
bare `python3 -c pass` under the grader's own sandbox flags costs 795 ms here,
past the 600 ms cap before the entry runs at all. The same two cases fail
identically for the committed `a7f1ded`, which scored 100/100 on make.fun, and
both entries' outputs for those cases are byte-correct when the container is
given the time.
