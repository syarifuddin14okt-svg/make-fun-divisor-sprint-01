# Exact divisor-sum sigma: small-prime strip, Miller-Rabin, batch Pollard rho.
# Input is a count followed by that many integers; output is sigma for each,
# in the original order (duplicates reuse the cached factorization).
# Clarity pass: the pipeline is strip small primes, prove prime or square,
# then batch-factor the hard composites that remain.
import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def pollard(n):
    """Brent's Pollard rho; retry with a new constant if a run fails."""
    c = 1
    while True:
        y = n % 1000003 + 2
        r = q = g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def batch_factors(nums):
    """One Brent sequence modulo the product of all nums.

    Modulo each prime factor p of any num, the sequence is the usual
    Pollard-rho sequence, so a batched gcd of the differences reveals
    p as soon as that factor's cycle closes -- for every num at once,
    in roughly the steps the single hardest factor needs.  Extracted
    nums leave the product (the sequence continues modulo the smaller
    product, unchanged modulo the remaining primes).  If a gcd window
    catches every factor of some num at once, the window is replayed
    step by step to isolate one factor.  Returns {num: proper factor}
    for as many nums as it resolves; the caller finishes the rest with
    plain Pollard rho, so a stalled batch can only cost time, never
    correctness.
    """
    rem = list(dict.fromkeys(nums))
    out = {}
    n_prod = 1
    for n in rem:
        n_prod *= n
    c = 1
    y = n_prod % 1000003 + 2
    r = 1
    q = 1
    idle = 0  # steps since the last extraction
    while rem and idle <= 300000:
        x = y
        for _ in range(r):
            y = (y * y + c) % n_prod
        idle += r
        k = 0
        while k < r and rem:
            ys = y
            steps = min(64, r - k)
            for _ in range(steps):
                y = (y * y + c) % n_prod
                q = q * (x - y) % n_prod
            idle += steps
            k += 64
            g = gcd(q, n_prod)
            q = 1
            if g == 1:
                continue
            stuck = []
            for n in rem:
                d = gcd(g, n)
                if 1 < d < n:
                    out[n] = d
                elif d == n:
                    stuck.append(n)
            if stuck:
                # Replay this window one difference at a time.
                yy = ys
                for _ in range(steps):
                    yy = (yy * yy + c) % n_prod
                    gg = gcd(x - yy, n_prod)
                    if gg > 1:
                        for n in stuck:
                            if n not in out:
                                d = gcd(gg, n)
                                if 1 < d < n:
                                    out[n] = d
            new_rem = [n for n in rem if n not in out]
            if len(new_rem) < len(rem):
                rem = new_rem
                idle = 0
                if rem:
                    n_prod = 1
                    for n in rem:
                        n_prod *= n
                    y %= n_prod
                    x %= n_prod
        r <<= 1
    return out


def factor_all(xs):
    """{x: {prime: exponent}} for every x in xs.

    Exponents accumulate through the multiplier, so a perfect square
    contributes twice its root's exponents without re-factoring.
    """
    facs = {x: {} for x in xs}
    pending = [(x, x, 1) for x in xs]  # (owner, m, exponent multiplier)
    while pending:
        hard = []
        stack = pending
        pending = []
        while stack:
            owner, m, mult = stack.pop()
            fac = facs[owner]
            for p in SMALL:
                if p * p > m:
                    break
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    fac[p] = fac.get(p, 0) + e * mult
            if m == 1:
                continue
            if is_prime(m):
                fac[m] = fac.get(m, 0) + mult
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append((owner, r, mult * 2))
            elif m < 1 << 36:
                d = pollard(m)
                stack.append((owner, d, mult))
                stack.append((owner, m // d, mult))
            else:
                hard.append((owner, m, mult))
        if not hard:
            break
        # Batch in groups of at most 12 (hardest first): the shared
        # sequence saves steps, but each step costs more as the
        # product grows, and 12 is near the sweet spot.
        hard.sort(key=lambda item: item[1], reverse=True)
        for i in range(0, len(hard), 12):
            group = hard[i:i + 12]
            if len(group) == 1:
                found = {}
            else:
                found = batch_factors([m for _, m, _ in group])
            for owner, m, mult in group:
                d = found.get(m)
                if d is None:
                    d = pollard(m)
                pending.append((owner, d, mult))
                pending.append((owner, m // d, mult))
    return facs


in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = os.listdir(in_dir)[0]
with open(os.path.join(in_dir, name), "rb") as f:
    nums = list(map(int, f.read().split()))
xs = nums[1:1 + nums[0]]
facs = factor_all(list(dict.fromkeys(xs)))
sigma = {}
for x, fac in facs.items():
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    sigma[x] = total
# Sigma lines follow input order, duplicates included, trailing newline.
with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
    f.write("\n".join(str(sigma[x]) for x in xs) + "\n")
