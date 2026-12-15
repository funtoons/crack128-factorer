import os
import sys
from math import gcd, isqrt, prod

TD_BOUND = 5000


def _sieve(bound):
    flags = bytearray(b"\x01") * (bound + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, int(bound ** 0.5) + 1):
        if flags[i]:
            flags[i * i::i] = b"\x00" * len(flags[i * i::i])
    return [i for i in range(bound + 1) if flags[i]]


PRIMES = _sieve(TD_BOUND)
PRIMORIAL = prod(PRIMES)
# A remainder with no prime factor <= TD_BOUND and below this square is prime.
PRIME_BELOW = (TD_BOUND + 3) ** 2

# Groups of the small primes whose products stay under 2^256, so that the
# prime factors of a gcd hit can be located with a few extra gcds instead of
# trial-dividing by every small prime.
CHUNKS = []
_chunk = []
_chunk_prod = 1
for _p in PRIMES:
    if _chunk_prod * _p >= (1 << 256):
        CHUNKS.append((_chunk_prod, tuple(_chunk)))
        _chunk = []
        _chunk_prod = 1
    _chunk.append(_p)
    _chunk_prod *= _p
CHUNKS.append((_chunk_prod, tuple(_chunk)))
del _chunk, _chunk_prod, _p

# Strong Miller-Rabin base sets, each proven to decide primality below the
# bound beside it; the last set decides every n < 2^64.  Smaller remainders
# need fewer modular exponentiations.
BASE_SETS = (
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, no factor <= TD_BOUND."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for bound, bases in BASE_SETS:
        if n < bound:
            break
    for a in bases:
        if a >= n:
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


def rho_pack(values, c, y0):
    """Split every composite in values with one shared Pollard-Brent walk.

    The walk runs modulo M = product of the values still unsplit, so a single
    Python loop advances the rho sequence modulo every value at once (the
    sequence modulo M reduces to the sequence modulo each factor).  A gcd of
    the batched difference product against M reveals a factor of whichever
    value collided first; split values are divided out of M and the walk
    carries on for the rest.  Returns a list holding, per value, a proper
    factor, or 0 if this polynomial failed on that value.
    """
    out = [0] * len(values)
    alive = list(range(len(values)))
    M = prod(values)
    y = y0 % M
    r = 1
    while alive:
        x = y
        for _ in range(r):
            y = (y * y + c) % M
        k = 0
        q = 1
        while k < r and alive:
            ys = y
            m = r - k
            if m > BATCH:
                m = BATCH
            for _ in range(m):
                y = (y * y + c) % M
                q = q * (x - y) % M
            if gcd(q, M) > 1:
                # Replay this batch step by step to find each collision.
                for _ in range(m):
                    ys = (ys * ys + c) % M
                    d = gcd(x - ys, M)
                    if d > 1:
                        still = []
                        for i in alive:
                            dd = gcd(d, values[i])
                            if dd > 1:
                                if dd < values[i]:
                                    out[i] = dd
                                M //= values[i]
                            else:
                                still.append(i)
                        alive = still
                        if not alive:
                            break
                        x %= M
                        y %= M
                        ys %= M
                q = 1
            k += m
        r <<= 1
        if r > (1 << 21):
            break
    return out


GROUP = 3  # composites sharing one rho walk
BATCH = 32  # rho steps between gcds


def solve(numbers):
    """Return the factor line for each distinct input value."""
    facs = {}
    work = []  # (remainder, factor list) still to classify / split
    for n in numbers:
        fac = []
        facs[n] = fac
        g = gcd(n, PRIMORIAL)
        if g > 1:
            for chunk_prod, chunk in CHUNKS:
                if gcd(g, chunk_prod) > 1:
                    for p in chunk:
                        if g == 1:
                            break
                        if p * p > g:
                            # What is left of g is a single prime factor.
                            while n % g == 0:
                                n //= g
                                fac.append(g)
                            g = 1
                            break
                        if g % p == 0:
                            g //= p
                            if p == 2:
                                e = (n & -n).bit_length() - 1
                                fac.extend([2] * e)
                                n >>= e
                            else:
                                while n % p == 0:
                                    n //= p
                                    fac.append(p)
                    if g == 1:
                        break
        if n > 1:
            work.append((n, fac))

    c = 1
    while work:
        pack = []       # composite remainders for the shared rho walk
        pack_fac = []   # their factor lists
        nxt = []
        for n, fac in work:
            if n < PRIME_BELOW:
                fac.append(n)
                continue
            r = isqrt(n)
            if r * r == n:
                nxt.append((r, fac))
                nxt.append((r, fac))
                continue
            if is_prime(n):
                fac.append(n)
                continue
            r = round(n ** (1.0 / 3.0))
            if r * r * r == n:
                nxt.append((r, fac))
                nxt.append((r, fac))
                nxt.append((r, fac))
                continue
            pack.append(n)
            pack_fac.append(fac)
        if pack:
            # Walk small groups of similar size together: the shared walk
            # costs about the hardest member's steps, but every step's
            # arithmetic grows with the group's product, so packing all
            # composites into one product would swamp the saving.
            order = sorted(range(len(pack)), key=pack.__getitem__, reverse=True)
            splits = [0] * len(pack)
            i = 0
            while i < len(order):
                # The largest remainders are the likeliest hard semiprimes;
                # walk five of those together, three of the rest.
                size = 5 if pack[order[i]] > (1 << 56) else GROUP
                group = order[i:i + size]
                got = rho_pack([pack[j] for j in group], c, c + 1)
                for j, d in zip(group, got):
                    splits[j] = d
                i += size
            c += 1
            for n, fac, d in zip(pack, pack_fac, splits):
                if d:
                    nxt.append((d, fac))
                    nxt.append((n // d, fac))
                else:
                    nxt.append((n, fac))  # retry with the next polynomial
        work = nxt

    lines = {}
    for n, fac in facs.items():
        fac.sort()
        lines[n] = " ".join(map(str, fac))
    return lines


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out_path = "/output/" + (name[:-3] if name.endswith(".in") else name) + ".out"
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    values = nums[1:1 + nums[0]]
    lines = solve(list(dict.fromkeys(values)))
    text = "\n".join(lines[v] for v in values) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
