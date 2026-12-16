"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Pipeline: strip prime factors up to 1009 with three primorial gcd
batches, take perfect-square / perfect-cube shortcuts, decide primality
with the seven Miller-Rabin bases that are deterministic below 2^64, and
split the composite remainders with Pollard's rho in Brent's form.
When at least eight remainders are waiting, they are factored together
in groups of six: one rho walk modulo the product of the group finds a
factor of whichever member collides first (a batch gcd against the
product reveals it), so the Python-level loop is shared instead of
repeated per number.  Fewer than eight are factored one by one, where
the small modulus wins.  The walk uses x^2 + 2 (not x^2 + 1, whose
cycle is known to close factor-free on some inputs).
"""
import os
from math import gcd, isqrt

# Primes up to 1009, grouped for the primorial gcd batches below.
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
MID = (53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
       127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191,
       193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251)
BIG = (257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331,
       337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
       419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487,
       491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577,
       587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653,
       659, 661, 673, 677, 683, 691, 701, 709, 711, 719, 727, 733, 739,
       743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827,
       829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919,
       929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997, 1009)

# Products of each group (primorial chunks).  One gcd against a chunk
# reveals every prime of that group dividing n, in C, instead of a
# Python-level trial division by each prime.
CHUNKS = (
    (614889782588491410, SMALL),
    (104516830068907191852391270889182644498088501954323194940255725529038296314906010603, MID),
    (307574019373429661552839267575396238997007704308265607425040129995371516516226618139274755260313949746274513536750256528807577477851767376636806673575742502897006213498632485426273917978249639461594487082904905082785294086207677190817686978486177522077933487655599652538252971813987001871167747178514126251152268207753, BIG),
)

# Deterministic for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 1009)."""
    if n < 4759123141:
        bases = (2, 7, 61)  # deterministic below this bound
    else:
        bases = BASES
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


def rho(n, c=2):
    """A nontrivial factor of composite n, Pollard-Brent, batch gcd 256."""
    while True:
        y = 2
        g = 1
        r = 1
        while g == 1:
            x = y
            done = 0
            while done + 8 <= r:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                done += 8
            while done < r:
                y = (y * y + c) % n
                done += 1
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = 256 if r - k > 256 else r - k
                done = 0
                while done + 8 <= m:
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    q = q * d % n
                    done += 8
                while done < m:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    done += 1
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Both factors landed in one batch: replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this constant's cycle closed with no factor; retry


def batch_rho(ns, c=2):
    """One nontrivial factor for each composite in ns, factored together.

    A single Brent walk runs modulo N, the product of the group.  The
    walk reduced modulo any member is that member's own rho walk, and
    gcd(batch product, N) > 1 exactly when some member's walk collided
    modulo one of its prime factors.  Resolved members leave the group
    (N shrinks); a member whose whole self divides the batch product is
    replayed step by step, and if its cycle closed with no factor it
    falls back to a private walk with the next constant.
    """
    res = [None] * len(ns)
    rem = dict(enumerate(ns))
    y = 2
    r = 1
    big_n = 1
    for n in rem.values():
        big_n *= n
    y %= big_n
    while rem:
        if len(rem) == 1:
            i, n = next(iter(rem.items()))
            res[i] = rho(n, c)
            break
        x = y
        done = 0
        while done + 8 <= r:
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            y = (y * y + c) % big_n
            done += 8
        while done < r:
            y = (y * y + c) % big_n
            done += 1
        k = 0
        while k < r and rem:
            ys = y
            q = 1
            m = 256 if r - k > 256 else r - k
            done = 0
            while done + 2 <= m:
                # Two differences at a time: at this modulus size a
                # longer unreduced product costs more than it saves.
                y = (y * y + c) % big_n
                d = x - y
                y = (y * y + c) % big_n
                d *= x - y
                q = q * d % big_n
                done += 2
            while done < m:
                y = (y * y + c) % big_n
                q = q * (x - y) % big_n
                done += 1
            g = gcd(q, big_n)
            if g > 1:
                resolved = []
                for i, n in rem.items():
                    gi = gcd(g, n)
                    if gi == 1:
                        continue
                    if gi < n:
                        res[i] = gi
                    else:
                        xn = x % n
                        yn = ys % n
                        f = n
                        for _ in range(m):
                            yn = (yn * yn + c) % n
                            f = gcd(xn - yn, n)
                            if f > 1:
                                break
                        res[i] = f if f < n else rho(n, c + 1)
                    resolved.append(i)
                for i in resolved:
                    del rem[i]
                if rem:
                    big_n = 1
                    for n in rem.values():
                        big_n *= n
                    y %= big_n
                    x %= big_n
            k += m
        r <<= 1
    return res


def solve(numbers):
    """sigma(x) for each x in numbers, sharing work across the test."""
    uniq = list(dict.fromkeys(numbers))
    facs = {x: {} for x in uniq}
    # Jobs are (owner, value, exponent multiplier) still to factor.
    jobs = [(x, x, 1) for x in uniq]
    while jobs:
        pending = {}  # composite remainder -> [(owner, mult), ...]
        next_jobs = []
        for owner, n, mult in jobs:
            fac = facs[owner]
            for chunk, primes in CHUNKS:
                g = gcd(n, chunk)
                if g == 1:
                    continue
                for p in primes:
                    if g % p == 0:
                        e = 0
                        while n % p == 0:
                            n //= p
                            e += 1
                        fac[p] = fac.get(p, 0) + e * mult
                        g //= p
                        if g == 1:
                            break
                if n == 1:
                    break
            if n == 1:
                continue
            if n <= 1018081:  # no factor <= 1009 left: prime
                fac[n] = fac.get(n, 0) + mult
                continue
            r = isqrt(n)
            if r * r == n:
                next_jobs.append((owner, r, mult * 2))
                continue
            if is_prime(n):
                fac[n] = fac.get(n, 0) + mult
                continue
            r = round(n ** (1.0 / 3.0))  # perfect cubes: rho is slow on p^3
            while (r + 1) ** 3 <= n:
                r += 1
            while r ** 3 > n:
                r -= 1
            if r ** 3 == n:
                next_jobs.append((owner, r, mult * 3))
                continue
            pending.setdefault(n, []).append((owner, mult))
        if pending:
            # Largest first, so groups hold numbers of similar difficulty.
            ns = sorted(pending, reverse=True)
            if len(ns) < 8:
                splits = [(n, rho(n)) for n in ns]
            else:
                splits = []
                for i in range(0, len(ns), 6):
                    group = ns[i:i + 6]
                    if len(group) == 1:
                        splits.append((group[0], rho(group[0])))
                    else:
                        splits.extend(zip(group, batch_rho(group)))
            for n, d in splits:
                for owner, mult in pending[n]:
                    next_jobs.append((owner, d, mult))
                    next_jobs.append((owner, n // d, mult))
        jobs = next_jobs
    out = {}
    for x in uniq:
        ans = 1
        for p, e in facs[x].items():
            ans *= (pow(p, e + 1) - 1) // (p - 1)
        out[x] = ans
    return [out[x] for x in numbers]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0]) if data else 0
    numbers = [int(t) for t in data[1:1 + count]]
    answers = solve(numbers)
    with open(os.path.join(out_dir, name[:-2] + "out"), "w") as fh:
        fh.write("\n".join(map(str, answers)) + "\n")


if __name__ == "__main__":
    main()
