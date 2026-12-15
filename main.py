import os
import sys
from math import gcd, isqrt, prod


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = b"\x00" * (((limit - start) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


PRIMES = small_primes()
PRIMORIAL = prod(PRIMES)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3

    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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


def solo_brent(n, c, y, gcd_fn=gcd):
    """Return a proper factor, using deterministic Brent restarts if needed."""
    attempt = 0
    while True:
        cc = c + 4 * attempt
        yy = y + 2 * attempt
        r = 1
        while r <= 1 << 21:
            x = yy
            for _ in range(r):
                yy = (yy * yy + cc) % n
            k = 0
            while k < r:
                saved = yy
                q = 1
                count = min(64, r - k)
                for _ in range(count):
                    yy = (yy * yy + cc) % n
                    q = q * (x - yy) % n
                g = gcd_fn(q, n)
                if g == 1:
                    k += count
                    continue
                if g == n:
                    while True:
                        saved = (saved * saved + cc) % n
                        g = gcd_fn(x - saved, n)
                        if g > 1:
                            break
                if 1 < g < n:
                    return g
                break
            r <<= 1
        attempt += 1
        if attempt == 32:
            # Exact, albeit slow, final fallback makes the factor search total.
            if n % 2 == 0:
                return 2
            candidate = 3
            bound = isqrt(n)
            while candidate <= bound:
                if n % candidate == 0:
                    return candidate
                candidate += 2
            return n


def packed_brent(items):
    """Split composite lanes sharing one polynomial modulo their product."""
    pending = list(items)
    splits = []
    while pending:
        lanes = pending
        pending = []
        modulus = prod(n for _, n in lanes)
        y = 2
        c = 1
        r = 1
        while lanes and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % modulus
            k = 0
            q = 1
            while k < r and lanes:
                count = min(64, r - k)
                for _ in range(count):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                g = gcd(q, modulus)
                k += count
                if g == 1:
                    continue

                remaining = []
                for idx, n in lanes:
                    d = gcd(g, n)
                    if d == 1:
                        remaining.append((idx, n))
                    elif d == n:
                        factor = solo_brent(n, 7, 3)
                        splits.append((idx, n, factor))
                    else:
                        splits.append((idx, n, d))
                lanes = remaining
                if lanes:
                    modulus = prod(n for _, n in lanes)
                    y %= modulus
                    x %= modulus
                    q = 1
            r <<= 1

        for idx, n in lanes:
            factor = solo_brent(n, 7, 3)
            splits.append((idx, n, factor))
    return splits


def factor_values(values):
    unique = []
    value_index = {}
    indices = []
    for value in values:
        idx = value_index.get(value)
        if idx is None:
            idx = len(unique)
            value_index[value] = idx
            unique.append(value)
        indices.append(idx)

    # One primorial remainder exposes small factors for every distinct input.
    remainder = PRIMORIAL % prod(unique)
    factors = [[] for _ in unique]
    classification = []
    for idx, value in enumerate(unique):
        g = gcd(value, remainder % value)
        remaining = value
        if g > 1:
            small_left = g
            for p in PRIMES:
                if p * p > small_left:
                    break
                if small_left % p == 0:
                    while small_left % p == 0:
                        small_left //= p
                    while remaining % p == 0:
                        remaining //= p
                        factors[idx].append(p)
            if small_left > 1:
                while remaining % small_left == 0:
                    remaining //= small_left
                    factors[idx].append(small_left)
        if remaining > 1:
            classification.append((idx, remaining))

    primes_found = [[] for _ in unique]
    hard = []
    while classification or hard:
        while classification:
            idx, n = classification.pop()
            if n == 1:
                continue
            root = isqrt(n)
            if root * root == n:
                classification.append((idx, root))
                classification.append((idx, root))
                continue
            if n > 1_000_000:
                cube = round(n ** (1 / 3))
                is_cube = False
                for candidate in range(max(2, cube - 2), cube + 3):
                    if candidate * candidate * candidate == n:
                        classification.extend(((idx, candidate),) * 3)
                        is_cube = True
                        break
                if is_cube:
                    continue
            if is_prime(n):
                primes_found[idx].append(n)
            else:
                hard.append((idx, n))

        if not hard:
            break
        hard.sort(key=lambda item: item[1].bit_length())
        next_classification = []
        for start in range(0, len(hard), 6):
            pack = hard[start:start + 6]
            for idx, n, factor in packed_brent(pack):
                next_classification.append((idx, factor))
                next_classification.append((idx, n // factor))
        classification = next_classification
        hard = []

    result = []
    for idx in range(len(unique)):
        factors[idx].extend(primes_found[idx])
        factors[idx].sort()
        result.append(" ".join(map(str, factors[idx])))
    return [result[idx] for idx in indices]


def main():
    input_path = None
    try:
        for name in os.listdir("/input"):
            candidate = os.path.join("/input", name)
            if os.path.isfile(candidate):
                input_path = candidate
                break
    except OSError:
        pass

    if input_path is not None:
        with open(input_path, "rb") as source:
            data = source.read()
        tokens = list(map(int, data.split()))
        answers = factor_values(tokens[1:tokens[0] + 1])
        os.makedirs("/output", exist_ok=True)
        output_path = os.path.join("/output", os.path.splitext(os.path.basename(input_path))[0] + ".out")
        with open(output_path, "w", encoding="ascii") as destination:
            destination.write("\n".join(answers) + "\n")
    else:
        tokens = list(map(int, sys.stdin.buffer.read().split()))
        if not tokens:
            return
        answers = factor_values(tokens[1:tokens[0] + 1])
        sys.stdout.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
