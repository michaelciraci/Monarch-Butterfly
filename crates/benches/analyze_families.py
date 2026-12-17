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


# Mirror the combinations in interleaved::mixed. Orientation only affects
# scheduling, so the analysis needs the set of products, not the ranking.
LARGE_ODD_WIDTHS = (17, 19, 23, 29, 31)
INTERLEAVED_SIZES = {8, 16, 32, 64, 128} | {2 * width for width in (5, 7, 11, 13)} | {
    height * width for height in (2, 4) for width in LARGE_ODD_WIDTHS
} | {
    height * width
    for height in (3, 5, 6, 7, 9, 10, 11, 12, 13)
    for width in (4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 20, 21, 28, *LARGE_ODD_WIDTHS)
    if height * width <= 200
} | {height * 16 for height in (7, 10, 11, 12)} | {7 * 24}


# Backend-specific exceptions to the shared plan. Both AVX variants use
# the same kernels here, including when SSE2 is the host default.
PREFER_SPLIT = {
    ('SSE2', 'f32'): {116, 124, 155},
    ('SSE2', 'f64'): {145, 153, 161, 170, 171, 187, 190},
    ('AVX', 'f32'): {68},
    ('AVX', 'f64'): {68},
}


def planner(n, precision, interleaved, backend=None):
    # Mirrors FftPlan::algorithm with no audit features.
    if backend == 'AVX+FMA':
        backend = 'AVX'
    if interleaved and n in INTERLEAVED_SIZES and n not in PREFER_SPLIT.get((backend, precision), ()):
        return 'interleaved'
    fs = factors(n)
    prime = len(fs) == 1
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
    if n == 9 and not direct_odd:
        return 'radix3-square'
    if n % 2 and (prime or direct_odd):
        return 'odd-butterfly'
    return 'composite'
