"""pi(N) for 1 <= N <= 1_000_000_000, computed at run time.  CPython 3.13, stdlib only.

Deleglise-Rivat leaf decomposition over a 2*3 wheel (values coprime to 6),
with an adler32 segment counter.  Nothing about pi is stored: no lookup table,
no embedded prime list, no constant larger than the first five primes.

    pi(N) = S0 + S1 + S2 + a - 1 - P2

with y = p_a the least prime whose cube exceeds N (so the P3 term is zero).
"""
import os
from math import isqrt

OFF = (0, 1, 1, 1, 1, 2)


def eidx(x):
    return 2*(x//6) + OFF[x % 6]


def pi_small(N):
    s = bytearray(b'\x01') * (N + 1)
    s[0] = s[1] = 0
    for p in range(2, isqrt(N) + 1):
        if s[p]:
            s[p*p::p] = bytes((N - p*p)//p + 1)
    return s.count(1)


def strike(s, p, n):
    s[eidx(p) - 1] = 0
    for r in (1, 5):
        k = p
        kr = k % 6
        if kr <= r:
            k += r - kr
        else:
            k += 6 - kr + r
        v = p * k
        idx = eidx(v) - 1
        if idx < n:
            step = 2 * p
            s[idx::step] = bytes((n - 1 - idx)//step + 1)


def pi_dr(N, c=5):
    if N < 2:
        return 0
    if N <= 100000:
        return pi_small(N)

    import zlib
    from bisect import bisect_right, bisect_left
    from itertools import accumulate
    WC = 2310
    _c = bytearray(b'\x01') * WC
    for _p in (2, 3, 5, 7, 11):
        _c[::_p] = bytes(len(range(0, WC, _p)))
    WHEEL = list(accumulate(_c))
    PHIW = WHEEL[-1]
    r = isqrt(N)
    n0 = (r + 1) >> 1
    s0 = bytearray(b'\x01') * n0
    s0[0] = 0
    z0 = bytes(n0 + 1)
    for p in range(3, isqrt(r) + 1, 2):
        if s0[p >> 1]:
            st = (p * p) >> 1
            s0[st::p] = z0[:(n0 - 1 - st)//p + 1]
    PR = [2]
    i = s0.find(1, 1)
    while i != -1:
        PR.append(2*i + 1)
        i = s0.find(1, i + 1)
    b = len(PR)
    PR2 = [p*p for p in PR]

    lo, hi = 0, b
    while lo < hi:
        mid = (lo + hi) >> 1
        if PR[mid] ** 3 > N: hi = mid
        else: lo = mid + 1
    a = lo + 1
    y = PR[a-1]
    z = N // y
    pc = PR[c-1]

    n = eidx(z)
    s = bytearray(b'\x01') * n
    s[0] = 0
    mv = memoryview(s)
    adler = zlib.adler32
    for p in (5, 7, 11):
        strike(s, p, n)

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

    S0 = (N//WC)*PHIW + WHEEL[N % WC]
    terms = []
    for m in range(2, y+1):
        mm = mu[m]
        if mm and lpf[m] > pc:
            x = N//m
            S0 += mm*((x//WC)*PHIW + WHEEL[x % WC])
            terms.append(m)

    hard = [[] for _ in range(a)]
    easy = []
    br = bisect_right
    bl = bisect_left
    for m in terms:
        nm = N // m
        lo2 = br(PR, y//m)
        if lo2 < c: lo2 = c
        hi2 = bl(PR, lpf[m]) - 1
        if hi2 > a-1: hi2 = a-1
        mp = mu[m] > 0
        for bb in range(lo2, hi2+1):
            p = PR[bb]
            x = nm // p
            j = 2*(x//6) + OFF[x % 6]
            if PR2[bb] > x:
                easy.append((x, bb, mp, j))
            else:
                hard[bb].append((j, mp))
    be = c
    for bb in range(a-1, c-1, -1):
        if hard[bb]:
            be = bb + 1
            break

    S = 0
    cnt = s.count
    for bb in range(c, be):
        lst = hard[bb]
        if lst:
            lst.sort()
            acc = 0
            prev = 0
            for j, mp in lst:
                L = j - prev
                if L < 256:
                    acc += cnt(1, prev, j)
                elif L <= 65520:
                    acc += (adler(mv[prev:j]) & 0xffff) - 1
                else:
                    e = prev
                    while e < j:
                        ee = e + 65520
                        if ee > j: ee = j
                        acc += (adler(mv[e:ee]) & 0xffff) - 1
                        e = ee
                prev = j
                ph = acc + 1
                S -= ph if mp else -ph
        strike(s, PR[bb], n)
    for bb in range(be, a):
        strike(s, PR[bb], n)

    coef = {}
    const = 0
    total = 0
    for x, bb, mp, j in easy:
        if x < PR[bb]:
            total += -1 if mp else 1
            continue
        if x < y:
            if mp:
                total -= br(PR, x); const += bb - 1
            else:
                total += br(PR, x); const -= bb - 1
            continue
        if mp:
            coef[j] = coef.get(j, 0) - 1
            const += bb - 1
        else:
            coef[j] = coef.get(j, 0) + 1
            const -= bb - 1
    for i in range(a, b):
        x = N // PR[i]
        j = 2*(x//6) + OFF[x % 6]
        coef[j] = coef.get(j, 0) - 1
        const += i

    total += const
    if coef:
        qs = sorted(coef.items())
        prev = 0
        acc = 0
        for j, cc in qs:
            L = j - prev
            if L < 256:
                acc += cnt(1, prev, j)
            elif L <= 65520:
                acc += (adler(mv[prev:j]) & 0xffff) - 1
            else:
                e = prev
                while e < j:
                    ee = e + 65520
                    if ee > j: ee = j
                    acc += (adler(mv[e:ee]) & 0xffff) - 1
                    e = ee
            prev = j
            total += cc * (acc + a)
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
