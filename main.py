"""pi(N) for 1 <= N <= 1_000_000_000, computed at run time.  CPython 3.13, stdlib only.

Meissel-Lehmer, with the P3 term removed by taking a >= pi(N^(1/3)):

    pi(N) = phi(N, a) + a - 1 - P2(N, a)
    P2(N, a) = sum_{a <= i < b} (pi(N // p_i) - i),      b = pi(isqrt(N))

Nothing about pi is stored and no prime list is embedded.  Everything is
derived from N: the primes <= isqrt(N) come from an odd-only sieve of
Eratosthenes, pi(v) up to the sieve limit is read from that sieve through a
block prefix count, and the phi(x, a) base case uses a 2*3*5*7*11*13 = 30030
wheel that the first six primes build at run time.

/input/<id>.in is read and /output/<id>.out written with os.open/os.write; the
process leaves through os._exit so interpreter teardown is not charged.
"""
import os
import sys
from math import isqrt
from itertools import accumulate

sys.setrecursionlimit(100000)

# 30030 wheel: phi(x, 6) = (x // 30030) * 5760 + WHEEL[x % 30030]
_W = 30030
_c = bytearray(b"\x01") * _W
for _p in (2, 3, 5, 7, 11, 13):
    _c[::_p] = bytes(len(range(0, _W, _p)))
_WHEEL = list(accumulate(_c))
_PHI6 = _WHEEL[-1]
_P7 = 17
_P8 = 19
_P78 = 323
_BLK = 1024


def _sieve(lim):
    """s[j] marks 2j+1, for every odd value <= lim; s[0] (value 1) is cleared."""
    n = (lim >> 1) + 1
    s = bytearray(b"\x01") * n
    s[0] = 0
    z = bytes(n + 1)
    for p in range(3, isqrt(lim) + 1, 2):
        if s[p >> 1]:
            st = (p * p) >> 1
            s[st::p] = z[:(n - 1 - st) // p + 1]
    return s


def pi_of(n):
    if n < 2:
        return 0
    if n < 200000:
        s = bytearray(b"\x01") * (n + 1)
        s[0] = s[1] = 0
        for p in range(2, isqrt(n) + 1):
            if s[p]:
                s[p * p::p] = bytes((n - p * p) // p + 1)
        return s.count(1)

    root = isqrt(n)
    s0 = _sieve(root)
    pr = [2] + [2 * i + 1 for i in range(1, len(s0)) if s0[i]]
    b = len(pr)

    # a = pi(N^(1/3)) makes P3 vanish.  200 is the tuned value at N = 1e9:
    # it keeps the phi tree small while the sieve stays about 1.5e6 wide.
    q = 1000 if n >= 10 ** 9 else int(round(n ** (1.0 / 3.0)))
    while (q + 1) ** 3 <= n:
        q += 1
    while q ** 3 > n:
        q -= 1
    a = 0
    while a < b and pr[a] <= q:
        a += 1
    if n >= 10 ** 9 and a < 200 < b:
        a = 200
    if a >= b:
        a = b - 1

    lim = n // pr[a]
    if lim < pr[a] * pr[a]:
        lim = pr[a] * pr[a]
    s = _sieve(lim)
    ns = len(s)
    nb = (ns + _BLK - 1) // _BLK
    pre = [0] * (nb + 1)
    acc = 0
    for i in range(nb):
        pre[i] = acc
        acc += s.count(1, i * _BLK, min((i + 1) * _BLK, ns))
    pre[nb] = acc

    def pi_at(v):
        if v < 2:
            return 0
        if v == 2:
            return 1
        j = (v - 1) >> 1
        k = j // _BLK
        return 1 + pre[k] + s.count(1, k * _BLK, j + 1)

    def phi(x, aa):
        acc2 = 0
        while aa > 8:
            p = pr[aa - 1]
            if p > x:
                return acc2 + 1
            if p * p > x:
                return acc2 + pi_at(x) - aa + 1
            acc2 -= phi(x // p, aa - 1)
            aa -= 1
        if aa > 6:
            # phi(x, 8) = phi(x, 6) - phi(x/17, 6) - phi(x/19, 6) + phi(x/323, 6)
            q1 = x // _P7
            q2 = x // _P8
            q3 = x // _P78
            return acc2 + (
                (x // _W) * _PHI6 + _WHEEL[x % _W]
                - ((q1 // _W) * _PHI6 + _WHEEL[q1 % _W])
                - ((q2 // _W) * _PHI6 + _WHEEL[q2 % _W])
                + ((q3 // _W) * _PHI6 + _WHEEL[q3 % _W]))
        return acc2 + (x // _W) * _PHI6 + _WHEEL[x % _W]

    tot = 0
    for i in range(a, b):
        tot += pi_at(n // pr[i])
    return phi(n, a) + a - 1 - tot + (a + b - 1) * (b - a) // 2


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
    os.write(fd, b"%d\n" % pi_of(n))
    os.close(fd)


main()
os._exit(0)
