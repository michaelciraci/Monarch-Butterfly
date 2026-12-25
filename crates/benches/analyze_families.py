"""Infer planner families for the same-run regression report."""


def factors(n):
    result = []
    divisor = 2
    while divisor * divisor <= n:
        while n % divisor == 0:
            result.append(divisor)
            n //= divisor
        divisor += 1
    if n > 1:
        result.append(n)
    return result


# Both axes draw from the same butterfly catalogue. A four-column
# tile must fit in the second axis. Orientation only affects scheduling.
RADICES = (*range(2, 22), 23, 24, 25, 28, 29, 31)
INTERLEAVED_SIZES = {h * w for h in RADICES for w in RADICES if w >= 4 and h * w <= 256}


def compact_prime(n, precision, backend, rader):
    """Mirrors planner::prefer_cyclic for the SIMD backends."""
    if n < 37 or factors(n) != [n]:
        return False
    if not rader:
        return True
    if backend not in ('AVX', 'AVX+FMA'):
        return False
    if rader == 'packed-rader':
        return backend == 'AVX+FMA'
    lanes = 8 if precision == 'f32' else 4
    half = n // 2
    direct = half * -(-half // lanes) * lanes
    factor = 24 if backend == 'AVX+FMA' else 14
    if lanes == 8 and (n - 1) % 4:
        factor += factor // 2
    return 10 * direct < factor * (n - 1) * sum(factors(n - 1))


def planner(n, precision, interleaved, backend=None, direction=None):
    # Mirrors standalone production dispatch with no audit features.
    if backend in ('SSE2', 'AVX', 'AVX+FMA'):
        swap = n in (9, 11) or (n == 13 and precision == 'f32') or (n == 3 and precision == 'f64')
    else:
        swap = backend in ('NEON — Apple Silicon', 'NEON — Linux ARM') and (
            n == 9 or (precision == 'f32' and n in (3, 5, 7)))
    if swap and direction != 'forward':
        return 'odd-butterfly/swapped-pairs' if direction is None else 'swapped-pairs'
    if precision == 'f64' and n in (5, 7) and backend == 'NEON — Apple Silicon':
        return 'direct-row'
    if precision == 'f64' and n in (5, 7) and backend in ('SSE2', 'AVX', 'AVX+FMA', 'NEON — Linux ARM'):
        if direction == 'inverse' or (n == 7 and backend == 'NEON — Linux ARM'):
            return 'direct-row'
        if direction is None:
            return 'odd-butterfly/direct-row'
    if interleaved and backend == 'SSE2' and precision == 'f64' and n in (131, 151):
        return 'interleaved-rader-product'
    if n == 6 or (n == 5 and precision == 'f32' and backend in ('SSE2', 'AVX', 'AVX+FMA')):
        return 'direct-row'
    if interleaved and n in INTERLEAVED_SIZES:
        return 'interleaved' if n & (n - 1) == 0 else 'interleaved-mixed'
    fs = factors(n)
    if interleaved and backend in ('SSE2', 'AVX', 'AVX+FMA') and fs and fs[-1] > 31:
        h = n // fs[-1]
        if h == 2:
            return 'good-thomas-pair'
        if h == 4 or (h == 3 and backend == 'SSE2' and precision == 'f64'):
            return 'interleaved-composite'
    prime = len(fs) == 1
    rader = None
    if interleaved and prime and precision == 'f64' and (n - 1) % 4 == 0:
        width = (n - 1) // 4
        if width > 31 and factors(width) == [width]:
            rader = 'packed-rader'
    if interleaved and prime and n >= 17 and n - 1 in INTERLEAVED_SIZES:
        if (n - 1) // 2 > 2 * sum(factors(n - 1)) + 1:
            rader = 'interleaved-rader'
    if interleaved and not rader and n in (167, 173, 179) and (
            backend == 'AVX' or backend == 'SSE2' and precision == 'f32'):
        return 'padded-rader'
    if interleaved and compact_prime(n, precision, backend, rader):
        return 'compact-prime'
    if rader:
        return rader
    if n == 1:
        return 'identity'
    if n & (n - 1) == 0:
        return 'radix2'
    if precision == 'f64' and n >= 160 and prime and all(f <= 11 for f in factors(n - 1)):
        return 'rader'
    if n == 81:
        return 'radix9-square'
    if n >= 6 and n % 3 == 0 and (n // 3) & (n // 3 - 1) == 0 and n < 96:
        return 'radix3-power2'
    direct_odd = n * n <= n * sum(fs) + 32 * len(fs)
    if n % 2 and (prime or direct_odd):
        return 'odd-butterfly'
    return 'composite'
