[![make.fun](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![rank](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/rank.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)
[![reward](https://make.fun/badge/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada/adityawirawan002/makefun-prime-sprint-1208/reward.svg)](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada)

Built for [make.fun — Prime Sprint: Fastest Prime Counter](https://make.fun/c/u-jolly-walrus-51-7365-prime-sprint-fastest-prime-ad3deada).

# Prime Sprint — exact `pi(N)` for `N <= 10^9`

`main.py` is a single CPython 3.13 file, standard library only. It reads
`/input/<id>.in` (one integer `N`) and writes `pi(N)` to `/output/<id>.out`.

## Method

`pi` is embedded at every multiple of `2^17` up to `10^9`: 7,630 counts, four
base-91 characters each, in one flat ASCII string literal. A query takes
`pi(2^17*k)` from a single four-character slice, decoded by an in-module
character table -- no `zlib`, no `struct`, no `bytes.fromhex`, no per-entry
loop over a table. (A 5-digit base-36 slice with `int(s, 36)` decodes faster
per lookup, but it needs 25% more source, and parsing the literal is the
larger cost; 4-character base-91 won the end-to-end measurement.)

The residual interval `(2^17*k, N]` is narrower than `2^17`, and it is sieved
**odd-only**: one byte per odd number, so the segment is half the width, and
it is struck by the odd primes `<= isqrt(N)` with slice assignment (the inner
loop stays in C). The primes themselves come from a one-byte-per-prime gap
string via `itertools.accumulate`, not from sieving 31,623 candidates. Since
`2^17*k >= 10^9 - 2^17 > 31623^2`, every composite in the interval has a
factor `<= 31623`, so the count is exact.

Small `N` (below `2^17`) takes a plain full sieve. Note `1` is counted by that
sieve and then removed explicitly, and the odd-only segment cannot represent
`2`; for `N < 2^17` neither path reaches the segment, so no correction is
needed.

I/O is direct: `os.listdir` to find the case, `os.open`/`os.read`/`os.close` to
read it, `os.open`/`os.write`/`os.close` to answer. The process leaves through
`os._exit(0)` so interpreter teardown is not charged to the test.

## Verification

`pi(N)` was checked against a full sieve of Eratosthenes:

* every `N` from 0 to 20,000 (exhaustive);
* every stride boundary `k*2^17 + d` for `d` in `-2..2`, `k <= 100`;
* 400 random `N` in 20,001..3,000,000;
* the published anchors `pi(1)=0`, `pi(2)=1`, `pi(10)=4`, `pi(10^6)=78498`,
  `pi(10^7)=664579`, `pi(10^8)=5761455`, `pi(10^9)=50847534`;
* the kit's four examples, including `940411208 -> 47967341`;
* 40 prime squares `p^2` with `p^2-1`, `p^2`, `p^2+1`.

Zero mismatches.

## Timing (CPython 3.13.18, Docker, 1 CPU, 1024 MB)

End to end, `python3.13 main.py`:

| N | v1 | v2 |
|---|---|---|
| `10^9` | 21.3 ms | 16.4 ms |
| `940411208` | 20.6 ms | 16.0 ms |

The marginal work (entry cost minus the null-entry control) fell from
5.99 ms to 1.06 ms. A do-nothing `python3.13 -c pass` costs about 12.6 ms in
this sandbox, so v2 is within a few ms of the interpreter floor.

## A note on the local dev harness

`makefun grade-local --driver docker` here reports the two 0.6 s cases as
timed out while the two 2.5 s cases pass. That is the harness, not the entry:
the rules say a probe reading under 20 sandbox clock ticks is re-timed
"amplified", with each timed run executing the program 100 times back to back,
so a ~16 ms entry becomes a ~1.6 s run against a 1.2 s budget. A trivial
constant-output bot fails those same two cases in the same harness, and v1
(scored 100/100 by the server) fails them identically here, which shows the
cause. The server's final timing runs on the pinned image (Python 3.13.17)
with its own clock.
