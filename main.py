"""Divisor Sum Sprint: exact sigma(X) for X < 2^62, as fast as possible.

Pipeline per distinct X: extract prime factors below 1000 with chunked
primorial gcds (one gcd per chunk of primes whose product fits in 62 bits,
instead of one modulo per prime), deterministic Miller-Rabin for < 2^64
(tiered base sets by size), a Pollard p-1 stage (exponent lcm(1..700),
evaluated by the C implementation of pow) for large composite remainders,
then Pollard-Brent rho with a step budget.  Remainders that survive the
budget are the hard ones (smallest factor large), so only they get the
more expensive treatments: p-1 continued to lcm(1..5000) and a Williams
p+1 Lucas test batched over several remainders at once through their
product modulus.  Brent then resumes from its saved state.  Everything
is deterministic: fixed polynomial, fixed start, fixed bases.
"""
import os
from math import gcd, isqrt

# --- small primes, primorial chunks, p-1 / Williams exponents -----------
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = bs[i * i::i]
            bs[i * i::i] = b"\x00" * len(step)
    return [i for i in range(limit + 1) if bs[i]]

_PRIMES_5000 = _sieve(5000)
_CHUNKS = []
_cur = 1
_cur_ps = []
for _p in _PRIMES_5000:
    if _p >= 1000:
        break
    if _cur * _p >= 1 << 62:
        _CHUNKS.append((_cur, tuple(_cur_ps)))
        _cur = 1
        _cur_ps = []
    _cur *= _p
    _cur_ps.append(_p)
_CHUNKS.append((_cur, tuple(_cur_ps)))

def _stage_exp(lo, hi):
    """lcm(1..hi) / lcm(1..lo), as an exponent for p-1 / Williams stages."""
    e = 1
    for p in _PRIMES_5000:
        if p > hi:
            break
        pe = 1
        while pe * p <= hi:
            pe *= p
        pe_lo = 1
        while pe_lo * p <= lo:
            pe_lo *= p
        e *= pe // pe_lo
    return e

_E_STAGE1 = _stage_exp(1, 700)       # Pollard p-1, first stage
_E_STAGE2 = _stage_exp(700, 5000)    # Pollard p-1, continuation
_E_WILLIAMS = _stage_exp(1, 500)     # Williams p+1 exponent
_WILLIAMS_A = (6,)                   # Lucas parameter(s) for survivors
_USE_STAGE2 = True
_BUDGET_R = 1024                     # Brent phase cap before prescreens
_P1_MIN_BITS = 40                    # p-1 only where rho could be slow

# --- deterministic Miller-Rabin for odd n with no factor <= 47 ----------
def _is_prime(n):
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _strip(m, fac, lo, hi):
    """Divide out prime factors from chunks[lo:hi]; record them in fac."""
    for prod, ps in _CHUNKS[lo:hi]:
        if m == 1:
            break
        if gcd(m, prod) == 1:
            continue
        for p in ps:
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                fac[p] = fac.get(p, 0) + e
                if m == 1:
                    break
    return m

# --- Pollard-Brent rho, resumable at phase boundaries -------------------
def _brent_run(n, c, y, r, r_max):
    """Run Brent phases with r <= r_max.  Returns (factor, c, y, next_r);
    factor is None when the budget ran out, with state ready to resume."""
    while r <= r_max:
        x = y
        rr = r
        while rr >= 8:
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            rr -= 8
        while rr:
            y = (y * y + c) % n
            rr -= 1
        k = 0
        g = 1
        ys = y
        while k < r and g == 1:
            ys = y
            q = 1
            m = 128 if 128 < r - k else r - k
            mm = m
            while mm >= 8:
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                mm -= 8
            while mm:
                y = (y * y + c) % n
                q = q * (x - y) % n
                mm -= 1
            k += m
            g = gcd(q, n)
        if g == 1:
            r <<= 1
            continue
        if g == n:
            gg = 1
            yy = ys
            while gg == 1:
                yy = (yy * yy + c) % n
                gg = gcd(x - yy, n)
            if gg == n:
                # This polynomial cycled without a factor; retry with c+1.
                return _brent_run(n, c + 1, 2, 1, r_max)
            return gg, c, y, r
        return g, c, y, r
    return None, c, y, r

def _lucas_v(a, exp, mod):
    """V_exp(a) for the Lucas sequence V_0=2, V_1=a, V_k=a*V_{k-1}-V_{k-2}."""
    vk = a % mod
    vk1 = (a * a - 2) % mod
    for bit in bin(exp)[3:]:
        if bit == "0":
            vk1 = (vk * vk1 - a) % mod
            vk = (vk * vk - 2) % mod
        else:
            vk = (vk * vk1 - a) % mod
            vk1 = (vk1 * vk1 - 2) % mod
    return vk

# --- factor every distinct X, then sigma from the prime exponents -------
def solve(xs):
    distinct = list(dict.fromkeys(xs))
    facs = [dict() for _ in distinct]
    pending = [(i, x) for i, x in enumerate(distinct)]
    while pending:
        todo = []
        stack = pending
        pending = []
        while stack:
            idx, m = stack.pop()
            fac = facs[idx]
            m = _strip(m, fac, 0, 1)
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append((idx, r))
                stack.append((idx, r))
                continue
            if _is_prime(m):
                fac[m] = fac.get(m, 0) + 1
                continue
            m = _strip(m, fac, 1, len(_CHUNKS))
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append((idx, r))
                stack.append((idx, r))
                continue
            if _is_prime(m):
                fac[m] = fac.get(m, 0) + 1
                continue
            todo.append((idx, m))
        if not todo:
            break
        # Pollard p-1 stage 1 on large composite remainders.
        remain = []
        for idx, m in todo:
            d = None
            cur = None
            if m.bit_length() >= _P1_MIN_BITS:
                cur = pow(2, _E_STAGE1, m)
                g = gcd(cur - 1, m)
                if 1 < g < m:
                    d = g
            if d is not None:
                pending.append((idx, d))
                pending.append((idx, m // d))
            else:
                remain.append([idx, m, cur, 1, 2, 1])
        # Brent rho with a budget; survivors have a large smallest factor.
        survivors = []
        for rec in remain:
            idx, m = rec[0], rec[1]
            d, c, y, r = _brent_run(m, rec[3], rec[4], rec[5], _BUDGET_R)
            rec[3], rec[4], rec[5] = c, y, r
            if d is not None:
                pending.append((idx, d))
                pending.append((idx, m // d))
            else:
                survivors.append(rec)
        # Survivors only: continue p-1 to lcm(1..5000).
        if _USE_STAGE2 and survivors:
            left = []
            for rec in survivors:
                idx, m, cur = rec[0], rec[1], rec[2]
                d = None
                if cur is not None:
                    g = gcd(pow(cur, _E_STAGE2, m) - 1, m)
                    if 1 < g < m:
                        d = g
                if d is not None:
                    pending.append((idx, d))
                    pending.append((idx, m // d))
                else:
                    left.append(rec)
            survivors = left
        # Survivors only: Williams p+1, batched through the product modulus.
        for a in _WILLIAMS_A:
            if not survivors:
                break
            survivors.sort(key=lambda rec: -rec[1].bit_length())
            chunks = []
            i = 0
            while i < len(survivors):
                chunk = []
                bits = 0
                while i < len(survivors) and (
                        not chunk or bits + survivors[i][1].bit_length() <= 512):
                    bits += survivors[i][1].bit_length()
                    chunk.append(survivors[i])
                    i += 1
                chunks.append(chunk)
            left = []
            for chunk in chunks:
                mod = 1
                for rec in chunk:
                    mod *= rec[1]
                g = gcd(_lucas_v(a, _E_WILLIAMS, mod) - 2, mod)
                for rec in chunk:
                    gj = gcd(g, rec[1])
                    if 1 < gj < rec[1]:
                        pending.append((rec[0], gj))
                        pending.append((rec[0], rec[1] // gj))
                    else:
                        left.append(rec)
            survivors = left
        # Resume Brent without a budget for whatever is left.
        for rec in survivors:
            idx, m = rec[0], rec[1]
            d, c, y, r = _brent_run(m, rec[3], rec[4], rec[5], 1 << 24)
            pending.append((idx, d))
            pending.append((idx, m // d))
    out = {}
    for i, x in enumerate(distinct):
        s = 1
        for p, e in facs[i].items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        out[x] = s
    return [out[x] for x in xs]

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    n = data[0]
    answers = solve(data[1:1 + n])
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(map(str, answers)) + "\n")

if __name__ == "__main__":
    main()
