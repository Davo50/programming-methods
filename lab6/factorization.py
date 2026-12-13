import random
from math import exp, gcd, isqrt, log


def primes_up_to(n):
    if n < 2:
        return []
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i, flag in enumerate(sieve) if flag]


def is_prime(n, rounds=20):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    t, u = 0, n - 1
    while u % 2 == 0:
        u //= 2
        t += 1
    for _ in range(rounds):
        x = pow(random.randrange(2, n - 1), u, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(t - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def iroot(n, k):
    if n < 2:
        return n
    x = 1 << (n.bit_length() // k + 1)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            return x
        x = y


def perfect_power(n):
    for k in range(2, n.bit_length() + 1):
        r = iroot(n, k)
        if r > 1 and r ** k == n:
            return r
    return None


def legendre(a, p):
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def sqrt_mod(a, p):
    a %= p
    if p == 2 or a == 0:
        return a
    s, q = 0, p - 1
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def trial_division(N):
    if N % 2 == 0:
        return 2 if N > 2 else None
    d = 3
    while d * d <= N:
        if N % d == 0:
            return d
        d += 2
    return None


def trial_division_wheel(N, r=3):
    small = primes_up_to(100)[:r]
    for p in small:
        if N % p == 0:
            return p if p < N else None
    d = 1
    for p in small:
        d *= p
    residues = [a for a in range(1, d + 1) if gcd(a, d) == 1]
    base = 0
    while True:
        for a in residues:
            k = base + a
            if k == 1:
                continue
            if k * k > N:
                return None
            if N % k == 0:
                return k
        base += d


def pollard_rho(N, x0=2, c=1, limit=10 ** 6, attempts=20):
    if N % 2 == 0:
        return 2
    for _ in range(attempts):
        x = y = x0
        for _ in range(limit):
            x = (x * x + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            d = gcd(x - y, N)
            if d == 1:
                continue
            if d == N:
                break
            return d
        x0 = random.randrange(N)
        c = random.randrange(1, N - 2)
    return None


def prime_powers(B, N):
    result = []
    for q in primes_up_to(B):
        power = q
        while power * q <= N:
            power *= q
        result.append(power)
    return result


def pollard_p_minus_1(N, B=10 ** 5, bases=(2, 3, 5, 7, 11)):
    powers = prime_powers(B, N)
    for a in bases:
        d = gcd(a, N)
        if 1 < d < N:
            return d
        for power in powers:
            a = pow(a, power, N)
            d = gcd(a - 1, N)
            if 1 < d < N:
                return d
            if d == N:
                break
    return None


def lucas_v(A, m, N):
    x, y = A, (A * A - 2) % N
    for bit in bin(m)[3:]:
        if bit == "1":
            x, y = (x * y - A) % N, (y * y - 2) % N
        else:
            x, y = (x * x - 2) % N, (x * y - A) % N
    return x


def williams_p_plus_1(N, B=10 ** 5, starts=(3, 4, 5, 6, 7, 8, 9, 10, 11, 12)):
    powers = prime_powers(B, N)
    for A in starts:
        d = gcd(A * A - 4, N)
        if 1 < d < N:
            return d
        v = A % N
        for power in powers:
            v = lucas_v(v, power, N)
            d = gcd(v - 2, N)
            if 1 < d < N:
                return d
            if d == N:
                break
    return None


def fermat(N, limit=None):
    if N % 2 == 0:
        return 2 if N > 2 else None
    x = isqrt(N)
    if x * x == N:
        return x
    x += 1
    t = x * x - N
    steps = 0
    while x <= (N + 1) // 2:
        y = isqrt(t)
        if y * y == t:
            return x - y if x - y > 1 else None
        t += 2 * x + 1
        x += 1
        steps += 1
        if limit is not None and steps >= limit:
            return None
    return None


def smooth_exponents(b, base):
    exponents = []
    if base[0] == -1:
        exponents.append(1 if b < 0 else 0)
        b = abs(b)
        base = base[1:]
    for q in base:
        e = 0
        while b % q == 0:
            b //= q
            e += 1
        exponents.append(e)
    return exponents if b == 1 else None


def parity_mask(exponents):
    mask = 0
    for i, e in enumerate(exponents):
        if e % 2:
            mask |= 1 << i
    return mask


def dependencies(vectors):
    pivots = {}
    result = []
    for i, v in enumerate(vectors):
        combo = 1 << i
        while v:
            bit = v & -v
            if bit not in pivots:
                pivots[bit] = (v, combo)
                break
            pivot, pivot_combo = pivots[bit]
            v ^= pivot
            combo ^= pivot_combo
        else:
            result.append(combo)
    return result


def combine(N, relations, combo, base):
    x = 1
    total = [0] * len(base)
    for i, (xi, exponents) in enumerate(relations):
        if combo >> i & 1:
            x = x * xi % N
            total = [a + b for a, b in zip(total, exponents)]
    y = 1
    for q, e in zip(base, total):
        y = y * pow(q, e // 2, N) % N
    return gcd(x - y, N)


def find_factor(N, relations, base):
    vectors = [parity_mask(exponents) for _, exponents in relations]
    for combo in dependencies(vectors):
        d = combine(N, relations, combo, base)
        if 1 < d < N:
            return d
    return None


def smoothness_bound(N, alpha):
    ln = log(N)
    return max(300, int(exp(alpha * (ln * log(ln)) ** 0.5)))


def dixon(N, B=None, delta=5, limit=10 ** 7, stats=None):
    if B is None:
        B = smoothness_bound(N, 0.7)
    base = primes_up_to(B)
    for q in base:
        if N % q == 0:
            return q if q < N else None
    relations = []
    need = len(base) + 1
    tries = 0
    while tries < limit:
        tries += 1
        x = random.randrange(2, N - 1)
        d = gcd(x, N)
        if d > 1:
            return d
        exponents = smooth_exponents(x * x % N, base)
        if exponents is None:
            continue
        relations.append((x, exponents))
        if len(relations) >= need:
            d = find_factor(N, relations, base)
            if stats is not None:
                stats.update(B=B, base=len(base), relations=len(relations), tries=tries)
            if d:
                return d
            need = len(relations) + delta
    return None


def sieve_smooth(F, A, C, base, roots):
    table = [F(x) for x in range(A, C + 1)]
    for q in base:
        if q == -1:
            continue
        for r in roots[q]:
            for i in range((r - A) % q, C - A + 1, q):
                value = table[i] // q
                while value % q == 0:
                    value //= q
                table[i] = value
    found = []
    for i, value in enumerate(table):
        if value == 1 or value == -1:
            x = A + i
            found.append((x, smooth_exponents(F(x), base)))
    return found


def quadratic_sieve(N, B=None, block=None, delta=5, max_blocks=10 ** 4, stats=None):
    r = isqrt(N)
    if r * r == N:
        return r
    if B is None:
        B = smoothness_bound(N, 0.55)
    if block is None:
        block = max(5000, 5 * B)
    base = [-1]
    for p in primes_up_to(B):
        if N % p == 0:
            return p if p < N else None
        if p == 2 or legendre(N, p) == 1:
            base.append(p)
    H = r + 1

    def F(c):
        return (c + H) ** 2 - N

    roots = {}
    for p in base[1:]:
        t = sqrt_mod(N, p)
        roots[p] = sorted({(t - H) % p, (-t - H) % p})
    relations = []
    need = len(base) + 1
    for k in range(max_blocks):
        for A, C in ((k * block, (k + 1) * block - 1), (-(k + 1) * block, -k * block - 1)):
            for c, exponents in sieve_smooth(F, A, C, base, roots):
                relations.append((c + H, exponents))
        if len(relations) >= need:
            d = find_factor(N, relations, base)
            if stats is not None:
                stats.update(B=B, base=len(base), relations=len(relations),
                             interval=2 * (k + 1) * block)
            if d:
                return d
            need = len(relations) + delta
    return None


METHODS = {
    "Пробные деления": trial_division,
    "rho-Полларда": pollard_rho,
    "(p-1)-Полларда": pollard_p_minus_1,
    "(p+1)-Вильямса": williams_p_plus_1,
    "Диксона": dixon,
    "Ферма": fermat,
    "Квадратичное решето": quadratic_sieve,
}


def factorize(N, method=pollard_rho):
    if N < 2:
        return {}
    factors = {}
    stack = [N]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if is_prime(n):
            factors[n] = factors.get(n, 0) + 1
            continue
        d = None
        for p in (2, 3, 5, 7):
            if n % p == 0:
                d = p
                break
        if d is None:
            d = perfect_power(n)
        if d is None:
            d = method(n)
        if d is None:
            d = trial_division(n)
        stack += [d, n // d]
    return dict(sorted(factors.items()))
