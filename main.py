import os
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    root_limit = isqrt(limit)
    for i in range(2, root_limit + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL_PRIMES = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)


def _is_prime(n):
    # Deterministic Miller-Rabin tiers for n < 2^62.  Callers guarantee n is
    # odd, > 1000, and coprime to every prime <= 1000.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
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


def _rho_single(n, c, y):
    """Brent rho on one composite; stride-2 gcd sampling, growth 2.5."""
    r = 256.0
    g = 1
    anchor = y
    ys = y
    while g == 1:
        anchor = y
        done = 0
        rr = int(r)
        while done < rr and g == 1:
            ys = y
            q = 1
            block = rr - done
            if block > 256:
                block = 256
            if block & 1:
                block += 1
            for _ in range(block // 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                q = q * (anchor - y) % n
            g = gcd(q, n)
            done += block
        r *= 2.5
        if r > 4194304.0:
            return None
    if g == n:
        g = 1
        yy = ys
        while g == 1:
            yy = (yy * yy + c) % n
            g = gcd(anchor - yy, n)
    if 1 < g < n:
        return g
    return None


def _rho_screen(n, cap=1024):
    """Individual Brent walk capped at cap steps: catches the many
    residuals whose smallest factor is medium-sized, so only genuinely
    hard composites pay for packed walks.  None means survivor."""
    y = 2
    r = 1.0
    g = 1
    steps = 0
    anchor = y
    ys = y
    while g == 1:
        anchor = y
        done = 0
        rr = int(r)
        while done < rr and g == 1:
            ys = y
            q = 1
            block = rr - done
            if block > 64:
                block = 64
            if block & 1:
                block += 1
            for _ in range(block // 2):
                y = (y * y + 1) % n
                y = (y * y + 1) % n
                q = q * (anchor - y) % n
            g = gcd(q, n)
            done += block
            steps += block
            if steps > cap:
                return None
        r *= 2.0
    if g == n:
        g = 1
        yy = ys
        while g == 1:
            yy = (yy * yy + 1) % n
            g = gcd(anchor - yy, n)
    if 1 < g < n:
        return g
    return None


def _rho_packed(values):
    """Factor several composites at once via CRT packing.

    Iterating x -> x^2 + 1 modulo M = prod(values) projects to the same
    iteration modulo each value, so one packed Brent walk (stride-2 gcd
    sampling) hunts a factor of every member simultaneously.  Members are
    removed as their factor surfaces and the modulus shrinks to the rest;
    the walk, anchor, and phase length carry over the removal (projected
    modulo the smaller modulus), so a hard member never loses progress
    when an easy groupmate finishes.  Returns a list parallel to values:
    a proper factor, or None to retry that member on its own.
    """
    result = [None] * len(values)
    members = list(range(len(values)))
    modulus = prod(values)
    y = 2
    c = 1
    r = 256.0
    total_steps = 0
    while members:
        anchor = y
        done = 0
        rr = int(r)
        while done < rr and members:
            ys = y
            q = 1
            block = rr - done
            if block > 256:
                block = 256
            if block & 1:
                block += 1
            m = modulus
            a = anchor
            for _ in range(block // 8):
                y = (y * y + c) % m
                y = (y * y + c) % m
                q = q * (a - y) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                q = q * (a - y) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                q = q * (a - y) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                q = q * (a - y) % m
            for _ in range((block % 8) // 2):
                y = (y * y + c) % m
                y = (y * y + c) % m
                q = q * (a - y) % m
            g = gcd(q, m)
            done += block
            total_steps += block
            if g > 1:
                found = []
                for idx in members:
                    gn = gcd(g, values[idx])
                    if gn > 1:
                        found.append((idx, gn))
                for idx, gn in found:
                    n = values[idx]
                    if gn < n:
                        result[idx] = gn
                    else:
                        # Both factors landed in one block: replay it,
                        # checking this member at every step.
                        yy = ys
                        gg = 1
                        for _ in range(512):
                            yy = (yy * yy + c) % modulus
                            gg = gcd(anchor - yy, n)
                            if gg > 1:
                                break
                        if 1 < gg < n:
                            result[idx] = gg
                    members.remove(idx)
                if members:
                    modulus = prod(values[i] for i in members)
                    y %= modulus
                    anchor %= modulus
        r *= 3.0
        if r > 524288.0:
            break
    return result


def _split_composite(n):
    c = 3
    y = 5
    while True:
        g = _rho_single(n, c, y)
        if g is not None:
            return g
        c += 2
        y += 2


def _sigma_all(numbers):
    factors = [dict() for _ in numbers]
    # Tasks are (value, exponent scale, index into numbers).  Composite
    # residuals collect in a pool so rho can pack several at a time.
    stack = [(n, 1, i) for i, n in enumerate(numbers)]
    pool = []
    while stack or pool:
        while stack:
            value, scale, idx = stack.pop()
            if value == 1:
                continue
            g = gcd(value, _PRIMORIAL)
            if g > 1:
                fac = factors[idx]
                for p in _SMALL_PRIMES:
                    if p * p > g:
                        p = g
                    if g % p == 0:
                        e = 0
                        while value % p == 0:
                            value //= p
                            e += 1
                        fac[p] = fac.get(p, 0) + e * scale
                        while g % p == 0:
                            g //= p
                        if value == 1 or g == 1:
                            break
                if value == 1:
                    continue
            root = isqrt(value)
            if root * root == value:
                stack.append((root, scale * 2, idx))
                continue
            if _is_prime(value):
                fac = factors[idx]
                fac[value] = fac.get(value, 0) + scale
            else:
                pool.append((value, scale, idx))
        if not pool:
            break
        hard = []
        for value, scale, idx in pool:
            g = _rho_screen(value)
            if g is None:
                hard.append((value, scale, idx))
            else:
                stack.append((g, scale, idx))
                stack.append((value // g, scale, idx))
        pool = hard
        if not pool:
            continue
        pool.sort(key=lambda t: -t[0])
        groups = [pool[i:i + 4] for i in range(0, len(pool), 4)]
        if len(groups) > 1 and len(groups[-1]) == 1:
            groups[-2] = groups[-2][:3]
            groups[-1] = pool[-2:]
        pool = []
        for group in groups:
            values = [t[0] for t in group]
            splits = _rho_packed(values)
            for (value, scale, idx), g in zip(group, splits):
                if g is None:
                    g = _split_composite(value)
                stack.append((g, scale, idx))
                stack.append((value // g, scale, idx))
    answers = []
    append_answer = answers.append
    for fac in factors:
        sigma = 1
        for p, e in fac.items():
            sigma *= (pow(p, e + 1) - 1) // (p - 1)
        append_answer(sigma)
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    numbers = [int(tok) for tok in data[1:1 + count]]
    unique = list(dict.fromkeys(numbers))
    sigmas = dict(zip(unique, _sigma_all(unique)))
    out = "\n".join(str(sigmas[n]) for n in numbers) + "\n"
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(out)


if __name__ == "__main__":
    main()
