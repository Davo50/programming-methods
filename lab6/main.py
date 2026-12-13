import random
import sys
import time

from factorization import (
    METHODS,
    dixon,
    factorize,
    fermat,
    is_prime,
    pollard_p_minus_1,
    pollard_rho,
    primes_up_to,
    quadratic_sieve,
    trial_division,
    trial_division_wheel,
    williams_p_plus_1,
)


def random_prime(bits):
    while True:
        p = random.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(p):
            return p


def smooth_prime(bits, B, sign):
    primes = primes_up_to(B)
    while True:
        m = 2
        while m.bit_length() < bits:
            m *= random.choice(primes)
        p = m + sign
        if is_prime(p):
            return p


def close_primes(bits, gap):
    p = random_prime(bits)
    q = p + gap
    while not is_prime(q):
        q += 1
    return p, q


def product(factors):
    return " * ".join(f"{p}^{k}" if k > 1 else str(p) for p, k in factors.items())


def show(name, N, method, **kwargs):
    start = time.perf_counter()
    d = method(N, **kwargs)
    elapsed = (time.perf_counter() - start) * 1000
    if d:
        print(f"  {name:<22} {N} = {d} * {N // d}   ({elapsed:.1f} мс)")
    else:
        print(f"  {name:<22} делитель не найден   ({elapsed:.1f} мс)")


def demo():
    N = 8051
    print(f"Все методы на N = {N}")
    for name, method in METHODS.items():
        show(name, N, method)
    show("Пробные деления (колесо)", N, trial_division_wheel)
    print()

    N = 1000000016000000063
    print(f"N = {N}")
    for name in ["rho-Полларда", "(p-1)-Полларда", "(p+1)-Вильямса", "Ферма", "Квадратичное решето"]:
        show(name, N, METHODS[name])
    print()

    random.seed(1440)
    p, q = smooth_prime(48, 1000, 1), random_prime(48)
    print(f"p - 1 гладкое: p = {p}, p - 1 = {product(factorize(p - 1))}")
    show("(p-1)-Полларда", p * q, pollard_p_minus_1, B=1000)
    show("(p+1)-Вильямса", p * q, williams_p_plus_1, B=1000)
    print()

    p, q = smooth_prime(48, 1000, -1), random_prime(48)
    print(f"p + 1 гладкое: p = {p}, p + 1 = {product(factorize(p + 1))}")
    show("(p-1)-Полларда", p * q, pollard_p_minus_1, B=1000)
    show("(p+1)-Вильямса", p * q, williams_p_plus_1, B=1000)
    print()

    p, q = close_primes(64, 10 ** 6)
    print(f"Близкие множители: p = {p}, q = {q}, q - p = {q - p}")
    show("Ферма", p * q, fermat)
    show("rho-Полларда", p * q, pollard_rho, limit=10 ** 4, attempts=1)
    print()

    N = random_prime(24) * random_prime(24)
    stats = {}
    d = dixon(N, stats=stats)
    print(f"Диксон: N = {N} = {d} * {N // d}")
    print(f"  B = {stats['B']}, |S_B| = {stats['base']}, соотношений = {stats['relations']}, "
          f"случайных x = {stats['tries']}")

    N = random_prime(48) * random_prime(48)
    stats = {}
    d = quadratic_sieve(N, stats=stats)
    print(f"Квадратичное решето: N = {N} = {d} * {N // d}")
    print(f"  B = {stats['B']}, |S_B| = {stats['base']}, соотношений = {stats['relations']}, "
          f"длина интервала = {stats['interval']}")
    print()

    N = 2 ** 64 + 1
    print(f"Полное разложение 2^64 + 1 = {product(factorize(N))}")
    N = 2 ** 2 * 3 ** 5 * 7 * 101 ** 3 * 1000003 * 998244353
    print(f"Полное разложение {N} = {product(factorize(N))}")
    print()


def test():
    for N in range(4, 3000):
        if is_prime(N):
            continue
        d = trial_division(N)
        assert d and 1 < d < N and N % d == 0, N
        d = trial_division_wheel(N)
        assert d and 1 < d < N and N % d == 0, N
        if N % 2:
            d = fermat(N)
            assert d and 1 < d < N and N % d == 0, N

    for N in range(2, 3000):
        if is_prime(N):
            assert trial_division(N) is None and trial_division_wheel(N) is None, N

    for bits in [10, 16, 20]:
        for _ in range(20):
            p, q = random_prime(bits), random_prime(bits)
            if p == q:
                continue
            N = p * q
            for name, method in METHODS.items():
                d = method(N)
                if name in ("(p-1)-Полларда", "(p+1)-Вильямса") and d is None:
                    continue
                assert d in (p, q), (name, N, d)

    for _ in range(50):
        N = random.randrange(2, 10 ** 12)
        factors = factorize(N)
        check = 1
        for p, k in factors.items():
            assert is_prime(p), (N, p)
            check *= p ** k
        assert check == N, N

    for method in (pollard_rho, dixon, quadratic_sieve):
        for _ in range(5):
            N = random.randrange(2, 10 ** 10)
            factors = factorize(N, method)
            assert factors == factorize(N, trial_division), (method.__name__, N)

    print("Все тесты пройдены\n")


def bench_methods():
    limits = {
        "Пробные деления": 24,
        "rho-Полларда": 40,
        "(p-1)-Полларда": 40,
        "(p+1)-Вильямса": 40,
        "Диксона": 20,
        "Ферма": 24,
        "Квадратичное решето": 48,
    }
    sizes = [12, 16, 20, 24, 32, 40, 48]
    print("Время разложения N = pq, p и q случайные простые заданной длины, мс")
    print(f"{'метод':<22}" + "".join(f"{s:>10}" for s in sizes))
    random.seed(7)
    numbers = {s: [random_prime(s) * random_prime(s) for _ in range(3)] for s in sizes}
    for name, method in METHODS.items():
        row = f"{name:<22}"
        for s in sizes:
            if s > limits[name]:
                row += f"{'-':>10}"
                continue
            start = time.perf_counter()
            found = 0
            for N in numbers[s]:
                if method(N):
                    found += 1
            elapsed = (time.perf_counter() - start) / len(numbers[s]) * 1000
            mark = "" if found == len(numbers[s]) else "*"
            row += f"{elapsed:>9.1f}{mark or ' '}"
        print(row)
    print("* — делитель найден не для всех чисел (p-1 и p+1 не B-гладкие)\n")


def bench_special():
    print("Специальные виды N = pq (длина множителей 48 бит), мс")
    random.seed(41)
    p, q = close_primes(48, 1 << 19)
    cases = [
        ("p - 1 гладкое", smooth_prime(48, 2000, 1) * random_prime(48)),
        ("p + 1 гладкое", smooth_prime(48, 2000, -1) * random_prime(48)),
        ("|p - q| < 2^20", p * q),
        ("общий случай", random_prime(48) * random_prime(48)),
    ]
    methods = [
        ("(p-1)", lambda N: pollard_p_minus_1(N, B=2000)),
        ("(p+1)", lambda N: williams_p_plus_1(N, B=2000)),
        ("Ферма", lambda N: fermat(N, limit=10 ** 6)),
        ("rho", lambda N: pollard_rho(N, limit=10 ** 5, attempts=1)),
        ("решето", quadratic_sieve),
    ]
    print(f"{'вид':<18}" + "".join(f"{name:>12}" for name, _ in methods))
    for title, N in cases:
        row = f"{title:<18}"
        for _, method in methods:
            start = time.perf_counter()
            d = method(N)
            elapsed = (time.perf_counter() - start) * 1000
            row += f"{elapsed:>12.1f}" if d else f"{'нет':>12}"
        print(row)
    print()


if __name__ == "__main__":
    demo()
    test()
    if "--no-bench" not in sys.argv:
        bench_methods()
        bench_special()
