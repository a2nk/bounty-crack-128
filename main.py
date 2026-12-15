import os
import sys
from math import gcd, isqrt, prod


def make_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            start = p * p
            sieve[start : limit + 1 : p] = b"\x00" * (((limit - start) // p) + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


PRIMES = make_primes(1000)
PRIMORIAL = prod(PRIMES)
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n == 2 or n == 3:
        return True
    if n & 1 == 0:
        return False

    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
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


def brent_factor(n):
    attempt = 0
    while True:
        c = 7 + 4 * attempt
        y = 3 + 2 * attempt
        attempt += 1
        g = 1
        r = 1
        q = 1
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                span = min(64, r - k)
                for _ in range(span):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += span
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g


def packed_factors(items):
    """Split simultaneous CRT lanes while sharing each polynomial evaluation."""
    gcd_local = gcd
    pending = items[:]
    split_results = []
    while pending:
        pending.sort(key=lambda item: item[0].bit_length())
        lanes = pending[:6]
        pending = pending[6:]
        moduli = [n for n, _ in lanes]
        modulus = prod(moduli)
        y = 2
        c = 1
        q = 1
        r = 1
        while lanes:
            if r > 1 << 21:
                for n, index in lanes:
                    factor = brent_factor(n)
                    split_results.append((factor, index))
                    split_results.append((n // factor, index))
                break

            x = y
            for _ in range(r):
                y = (y * y + c) % modulus
            done = 0
            while done < r and lanes:
                span = min(64, r - done)
                for _ in range(span):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                done += span
                factor_product = gcd_local(q, modulus)
                if factor_product == 1:
                    continue

                remaining = []
                new_moduli = []
                for n, index in lanes:
                    d = gcd_local(factor_product, n)
                    if d == 1:
                        remaining.append((n, index))
                        new_moduli.append(n)
                    elif d == n:
                        factor = brent_factor(n)
                        split_results.append((factor, index))
                        split_results.append((n // factor, index))
                    else:
                        split_results.append((d, index))
                        split_results.append((n // d, index))

                lanes = remaining
                if lanes:
                    modulus = prod(new_moduli)
                    y %= modulus
                    x %= modulus
                    q %= modulus

            if lanes:
                r <<= 1
    return split_results


def factor_values(values):
    unique = list(dict.fromkeys(values))
    factors = [[] for _ in unique]
    if not unique:
        return []

    product_all = prod(unique)
    residue = PRIMORIAL % product_all
    pending = []
    for index, value in enumerate(unique):
        remainder = value
        common = gcd(value, residue % value)
        if common > 1:
            g = common
            small_factors = []
            for p in PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    small_factors.append(p)
                    while g % p == 0:
                        g //= p
            if g > 1:
                small_factors.append(g)
            for p in small_factors:
                while remainder % p == 0:
                    factors[index].append(p)
                    remainder //= p
        if remainder > 1:
            pending.append((remainder, index))

    while pending:
        work = pending
        pending = []
        composites = []
        while work:
            n, index = work.pop()
            if n == 1:
                continue
            root = isqrt(n)
            if root * root == n:
                work.append((root, index))
                work.append((root, index))
                continue
            if n > 10**6:
                cube_root = round(n ** (1 / 3))
                for candidate in range(max(2, cube_root - 2), cube_root + 3):
                    if candidate * candidate * candidate == n:
                        work.extend(((candidate, index),) * 3)
                        break
                else:
                    if is_prime(n):
                        factors[index].append(n)
                    else:
                        composites.append((n, index))
                    continue
                continue
            if is_prime(n):
                factors[index].append(n)
            else:
                composites.append((n, index))
        if composites:
            pending = packed_factors(composites)

    for factor_list in factors:
        factor_list.sort()
    return factors


def run(data):
    values = list(map(int, data.split()))
    count = values[0]
    numbers = values[1 : count + 1]
    factorizations = factor_values(numbers)
    return "\n".join(" ".join(map(str, row)) for row in factorizations) + "\n"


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

    if input_path is None:
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return

    with open(input_path, "rb") as source:
        output = run(source.read())
    os.makedirs("/output", exist_ok=True)
    output_path = os.path.join("/output", os.path.splitext(os.path.basename(input_path))[0] + ".out")
    with open(output_path, "wb") as target:
        target.write(output.encode())


if __name__ == "__main__":
    main()
