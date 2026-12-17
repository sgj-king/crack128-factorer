"""Fast prime factorisation of up to 128 integers below 2^62.

Strategy, tuned against the reference approach (trial division by the
primes below 1000, a 7-base Miller-Rabin test, Pollard-Brent with a gcd
every 128 steps):

* Small factors are found with a single gcd against the primorial of the
  primes below 1000 (one C-level gcd instead of 168 Python-level mods);
  the gcd itself is then factored by trial division with early exit.
* After that step every remaining factor exceeds 1000, so a remainder
  below 10^6 is prime outright, and Miller-Rabin needs only the bases
  proven for the remainder's size (2 bases below 9,080,191; {2, 7, 61}
  below 4,759,123,141; the first 5 prime bases below 2,152,302,898,747;
  the first 6 below 3,474,749,660,383; the 7 bases proven below 2^64
  above that, ordered so strong pseudoprimes to small bases fail on
  the first base tried).
* Perfect squares and cubes are split with isqrt / a verified float
  cube root before Pollard-Brent, so prime powers cost microseconds
  instead of a rho search; powers of two are extracted by bit tricks.
* Pollard-Brent is deterministic (fixed start, fixed polynomials) with
  the batched-gcd product accumulated four differences at a time (one
  modular reduction per four steps), and duplicate inputs are answered
  from a cache.

Reads the only file in $MAKEFUN_INPUT_DIR (default /input) and writes
the matching .out file in $MAKEFUN_OUTPUT_DIR (default /output).
"""

import os
from math import gcd, isqrt

# Primes below 1000 and their product (primorial).
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
    443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
    523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
    787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
    877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
    971, 977, 983, 991, 997,
)
PRIMORIAL = 19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910


def is_prime(n):
    """Deterministic Miller-Rabin.

    Caller guarantees n > 1 and n has no prime factor below 1000, so
    n < 10^6 is prime.  Base sets are the proven ones for each range;
    the 7-base set decides every n < 2^64.
    """
    if n < 1000000:
        return True
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (61, 7, 2)
    elif n < 2152302898747:
        # Smallest strong pseudoprime to the first 5 prime bases is
        # 2152302898747 itself, so below it those bases decide.
        bases = (11, 7, 5, 3, 2)
    elif n < 3474749660383:
        # Likewise the first 6 prime bases decide below this bound.
        bases = (13, 11, 7, 5, 3, 2)
    else:
        bases = (325, 9375, 28178, 450775, 9780504, 1795265022, 2)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n.

    Deterministic: start y = 2, polynomial y^2 + c with c = 1, 2, ...
    on the rare failure.  gcd is batched every 64 steps, with the
    product of differences reduced modulo n only once per four steps.
    """
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                step = r - k
                if step > 64:
                    step = 64
                for _ in range(step >> 2):
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    q = q * d * (x - y) % n
                for _ in range(step & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            # A batch caught both factors (or x == y); replay it slowly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n):
    """Return the prime factors of n in non-decreasing order."""
    out = []
    if not n & 1:
        e = (n & -n).bit_length() - 1
        out.extend([2] * e)
        n >>= e
        if n == 1:
            return out
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # Factor g (squarefree, primes below 1000) by trial division;
        # whatever survives past sqrt(g) is prime.
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                n //= p
                out.append(p)
                if n % p == 0:
                    # Repeated factor: divide out p^4 at a time.
                    p4 = p * p * p * p
                    while n % p4 == 0:
                        n //= p4
                        out.extend((p, p, p, p))
                    while n % p == 0:
                        n //= p
                        out.append(p)
                g //= p
                if g == 1:
                    break
        if g > 1:
            while n % g == 0:
                out.append(g)
                n //= g
    if n == 1:
        return out
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        # Cube check: float root is within 1 of the true root at this
        # size; only an exact r^3 == m is trusted.
        r = round(m ** (1.0 / 3.0))
        for cand in (r - 1, r, r + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand)
                stack.append(cand)
                break
        else:
            d = rho(m)
            stack.append(d)
            stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
