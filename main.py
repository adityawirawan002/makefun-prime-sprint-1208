"""pi(N) for 1 <= N <= 1_000_000_000, computed at run time.  CPython 3.13, stdlib only.

Deleglise-Rivat leaf decomposition with an odd-only sweep line.  Nothing about
pi is stored: no lookup table, no embedded prime list, no constant larger than
the first five primes.

    pi(N) = S0 + S1 + S2 + a - 1 - P2

with y = p_a the least prime whose cube exceeds N (so the P3 term is zero) and

    S0 = sum_{m <= y, mu(m) != 0, lpf(m) > p_c}  mu(m) * phi(N/m, c)
    S1 = sum over hard leaves  -mu(m) * phi(N/(m p_b), b-1)     (p_b^2 <= x)
    S2 = sum over easy leaves  -mu(m) * (pi(x) - b + 1)         (p_b^2 >  x)
    P2 = sum_{a <= i < b}  pi(N/p_i) - i,                       b = pi(isqrt(N))

S0 closes in the base case phi(x, c) = (x // 2310) * 480 + WHEEL[x % 2310],
with the 2310 = 2*3*5*7*11 wheel built at run time from those five primes.

The sweep line.  One odd-only bytearray covers 1..z, z = N // y, so every
leaf query x = N // (m p_b) and every P2 query N // p_i lands inside it.  At
level b, right before p_b is struck, the array is exactly the indicator of
phi(*, b-1): sorting that level's queries and accumulating bytearray.count
over the gaps answers them all in one C-level pass.  After every prime <= y is
struck the same array is the prime indicator up to z, so all the S2 leaves and
the whole P2 term are folded into one coefficient per distinct x and swept
once more.  At most a few thousand queries reach Python; the byte scanning is
all C.

/input/<id>.in is read and /output/<id>.out written with os.open/os.write; the
process leaves through os._exit so interpreter teardown is not charged.
"""
import os
from math import isqrt
from bisect import bisect_right, bisect_left
from itertools import accumulate

# 2*3*5*7*11 = 2310 wheel, built at run time from the first five primes.
WC = 2310
_c = bytearray(b'\x01') * WC
for _p in (2, 3, 5, 7, 11):
    _c[::_p] = bytes(len(range(0, WC, _p)))
WHEEL = list(accumulate(_c))
PHIW = WHEEL[-1]


def pi_small(N):
    s = bytearray(b'\x01') * (N + 1)
    s[0] = s[1] = 0
    for p in range(2, isqrt(N) + 1):
        if s[p]:
            s[p*p::p] = bytes((N - p*p)//p + 1)
    return s.count(1)


def pi_dr(N, c=5):
    if N < 2:
        return 0
    if N <= 100000:
        return pi_small(N)

    # ---- primes up to isqrt(N) ----
    r = isqrt(N)
    n0 = (r + 1) >> 1
    s0 = bytearray(b'\x01') * n0
    s0[0] = 0
    z0 = bytes(n0 + 1)
    for p in range(3, isqrt(r) + 1, 2):
        if s0[p >> 1]:
            st = (p * p) >> 1
            s0[st::p] = z0[:(n0 - 1 - st)//p + 1]
    PR = [2] + [2*i+1 for i in range(1, n0) if s0[i]]
    b = len(PR)

    # a = least index with p_a^3 > N  ->  P3(N, a) = 0
    lo, hi = 0, b
    while lo < hi:
        mid = (lo + hi) >> 1
        if PR[mid] ** 3 > N: hi = mid
        else: lo = mid + 1
    a = lo + 1
    y = PR[a-1]
    z = N // y
    pc = PR[c-1]

    # ---- sieve of odds 1..z, coprime to 2..pc; 1 and each struck prime cleared
    n = (z + 1) >> 1
    s = bytearray(b'\x01') * n
    s[0] = 0
    zb = bytes(n + 1)
    for p in range(3, pc+1, 2):
        st = (p * p) >> 1
        s[st::p] = zb[:(n-1-st)//p + 1]
        s[p >> 1] = 0

    # ---- Mobius and least prime factor over m <= y ----
    PA = PR[:a]
    mu = [1]*(y+1)
    mu[0] = 0
    for p in PA:
        mu[p::p] = [-v for v in mu[p::p]]
    for p in PA:
        q = p*p
        if q > y:
            break
        mu[q::q] = [0]*((y - q)//q + 1)
    lpf = [0]*(y+1)
    for p in reversed(PA):
        lpf[p::p] = [p]*((y - p)//p + 1)

    # ---- S0: ordinary leaves, m <= y ----
    S0 = (N//WC)*PHIW + WHEEL[N % WC]          # m = 1
    terms = []
    for m in range(2, y+1):
        mm = mu[m]
        if mm and lpf[m] > pc:
            x = N//m
            S0 += mm*((x//WC)*PHIW + WHEEL[x % WC])
            terms.append(m)

    # ---- leaves ----
    hard = [[] for _ in range(a)]
    easy = []
    for m in terms:
        lo2 = bisect_right(PR, y//m)
        if lo2 < c:
            lo2 = c
        hi2 = bisect_left(PR, lpf[m]) - 1
        if hi2 > a-1:
            hi2 = a-1
        mp = mu[m] > 0
        for bb in range(lo2, hi2+1):
            x = N // (m*PR[bb])
            if PR[bb]*PR[bb] > x:
                easy.append((x, bb, mp))
            else:
                hard[bb].append((x, mp))
    be = c
    for bb in range(a-1, c-1, -1):
        if hard[bb]:
            be = bb + 1
            break

    # ---- hard leaves: at level bb the array holds phi(*, bb) ----
    S = 0
    cnt = s.count
    for bb in range(c, be):
        lst = hard[bb]
        if lst:
            lst.sort()
            acc = 0
            prev = 0
            for x, mp in lst:
                j = ((x & 1) + x) >> 1
                acc += cnt(1, prev, j)
                prev = j
                ph = acc + 1
                S -= ph if mp else -ph
        p = PR[bb]
        st = (p*p) >> 1
        if st < n:
            s[st::p] = bytes((n - 1 - st)//p + 1)
        s[p >> 1] = 0
    for bb in range(be, a):
        p = PR[bb]
        st = (p*p) >> 1
        if st < n:
            s[st::p] = bytes((n - 1 - st)//p + 1)
        s[p >> 1] = 0

    # ---- fold every remaining query into (coefficient, constant) per x ----
    #   easy leaf :  -mu * (pi(x) - bb + 1)   ->  coef -mu, const mu*(bb-1)
    #   P2 term   :  pi(N//p_i) - i           ->  coef 1,   const -i
    coef = {}
    const = 0
    odd = []                      # phi(x, b) is clamped to 1: x < p_b
    for x, bb, mp in easy:
        if x < PR[bb]:
            odd.append((x, bb, mp))
            continue
        if mp:                                    # mu = +1
            coef[x] = coef.get(x, 0) - 1
            const += bb - 1
        else:                                     # mu = -1
            coef[x] = coef.get(x, 0) + 1
            const -= bb - 1
    for i in range(a, b):
        x = N // PR[i]
        coef[x] = coef.get(x, 0) - 1        # subtracted: pi(N) = ... - P2
        const += i

    # ---- block prefix over the finished prime indicator ----
    BLK = 512
    nb = (n + BLK - 1)//BLK
    pre = [0]*(nb + 1)
    run = 0
    for i in range(nb):
        pre[i] = run
        run += cnt(1, i*BLK, min((i+1)*BLK, n))
    pre[nb] = run

    total = const
    for x, bb, mp in odd:         # phi(x, b) = 1 exactly
        total += -1 if mp else 1
    for x, cc in coef.items():
        if x < y:
            pv = bisect_right(PR, x)
        else:
            j = ((x & 1) + x) >> 1
            k = j // BLK
            pv = pre[k] + cnt(1, k*BLK, j) + a
        total += cc*pv
    return S0 + S + total + a - 1


def main():
    names = os.listdir("/input")
    if not names:
        return
    name = names[0]
    fd = os.open("/input/" + name, os.O_RDONLY)
    data = os.read(fd, 32)
    os.close(fd)
    n = 0
    for c in data:
        if 48 <= c <= 57:
            n = n * 10 + c - 48
        elif n:
            break
    fd = os.open("/output/" + name[:-3] + ".out",
                 os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.write(fd, b"%d\n" % pi_dr(n))
    os.close(fd)


main()
os._exit(0)
