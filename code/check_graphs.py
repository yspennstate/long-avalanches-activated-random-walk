"""Exact finite checks for the paper on long avalanches. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm

if not __debug__:
    raise RuntimeError("Run without -O to enable all checks.")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def transpose(a):
    return list(zip(*a, strict=True))


def multiply(a, b):
    cols = transpose(b)
    return [[dot(x, y) for y in cols] for x in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def solve(a, y):
    """Fraction-free elimination with simultaneous right sides. No pivot needed
    for the nonsingular systems in these examples."""
    n = len(a)
    assert n == len(y)
    if n == 0:
        return []
    k = len(y[0])
    m = []
    for row, target in zip(a, y, strict=True):
        entries = row + target
        scale = lcm(*(z.denominator for z in entries))
        m.append([int(z * scale) for z in entries])
    prev = 1
    for j in range(n):
        p = m[j][j]
        assert p
        for i in range(j + 1, n):
            x = m[i][j]
            for h in range(j + 1, n + k):
                t, rem = divmod(p * m[i][h] - x * m[j][h], prev)
                assert not rem
                m[i][h] = t
            m[i][j] = 0
        prev = p
    z = [[Q(0)] * k for _ in range(n)]
    for i in reversed(range(n)):
        for j in range(k):
            z[i][j] = (m[i][n + j] - sum(
                m[i][h] * z[h][j] for h in range(i + 1, n)
                if m[i][h])) / Q(m[i][i])
    for i in range(n):
        for j in range(k):
            assert sum(t * z[h][j] for h, t in enumerate(a[i]) if t) == y[i][j]
    return z


def graph(n, edges):
    nb = [[] for _ in range(n)]
    for x, y in edges:
        nb[x].append(y)
        nb[y].append(x)
    return tuple(tuple(sorted(v)) for v in nb)


def classes(nb):
    rest = set(range(len(nb)))
    parts = []
    while rest:
        todo = [rest.pop()]
        for v in todo:
            for w in nb[v]:
                if w in rest:
                    todo.append(w)
                    rest.remove(w)
        parts.append(todo)
    return parts


def positive_form(a):
    """Check positive definiteness by exact elimination."""
    n = len(a)
    for k in range(n):
        d = a[k][k]
        assert d > 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] -= a[k][j] * a[i][k] / d


def check_noise(nb):
    n = len(nb)
    ident = eye(n)
    pi = [Q(len(x), sum(map(len, nb))) for x in nb]
    p = [[Q(int(j in row), len(row)) for j in range(n)] for row in nb]
    g = solve([[ident[i][j] - p[j][i] + pi[i] for j in range(n)]
               for i in range(n)], ident)
    g = [[x - pi[i] for x in row] for i, row in enumerate(g)]
    p2 = multiply(p, p)
    shape = [[n * pi[i] * (ident[i][j] - p2[i][j])
              for j in range(n)] for i in range(n)]
    for i, j in product(range(n), repeat=2):
        assert shape[i][j] == n * (pi[i] * ident[i][j] - sum(
            pi[k] * p[k][i] * p[k][j] for k in range(n)))
    sigma = multiply(multiply(g, shape), transpose(g))
    parts = classes([[j for j in range(n) if w[j]] for w in p2])
    assert len(parts) in (1, 2)
    # Basis of the complement of the null space.
    basis = []
    for part in parts:
        for row in sigma:
            assert sum(row[j] for j in part) == 0
        for j in part[1:]:
            basis.append([x - y for x, y in zip(ident[j], ident[part[0]], strict=True)])
    if basis:
        test = [[4 * n**5 * sigma[i][j] - ident[i][j] for j in range(n)]
                for i in range(n)]
        positive_form(multiply(multiply(basis, test), transpose(basis)))
    return len(parts)


def covariance_examples():
    counts = Counter()
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        for mask in range(1, 1 << len(edges)):
            nb = graph(n, [v for i, v in enumerate(edges) if mask >> i & 1])
            if len(classes(nb)) == 1:
                counts[n, check_noise(nb)] += 1
    assert sum(counts.values()) == 771
    print("Connected labeled graphs by (vertices, nullity)")
    print(dict(sorted(counts.items())))


# An occupied site is either sleeping (-1) or has a positive active count.
# At sleep rate 1/8 a lone active sleeps before the next jump with probability 1/9.
SLEEP = Q(1, 9)


def states(n, mass, sink):
    for x in product(range(-1, mass + 1), repeat=n):
        if sink is not None and x[sink]:
            continue
        total = sum(map(abs, x))
        if (sink is None and total == mass) or (sink is not None and total <= mass):
            yield x


def transitions(x, nb, sink, last):
    active = [i for i, a in enumerate(x) if a > 0]
    i = active[-1] if last else active[0]
    q = SLEEP if x[i] == 1 else Q(0)
    if q:
        z = list(x)
        z[i] = -1
        yield q, tuple(z), None
    for j in nb[i]:
        z = list(x)
        z[i] -= 1
        if j != sink:
            z[j] = abs(z[j]) + 1
        yield (1 - q) / len(nb[i]), tuple(z), i


def law(nb, mass, sink=None, last=False):
    """Solve for mean departures by vertex and all terminal probabilities."""
    n = len(nb)
    xs = list(states(n, mass, sink))
    hidden = {x: i for i, x in enumerate(x for x in xs if max(x) > 0)}
    stable = [x for x in xs if max(x) <= 0]
    rows = {x: [0] * n + row for x, row in zip(stable, eye(len(stable)), strict=True)}
    a = eye(len(hidden))
    y = [[0] * (n + len(stable)) for _ in hidden]
    for x, i in hidden.items():
        for prob, z, v in transitions(x, nb, sink, last):
            if v is not None:
                y[i][v] += prob
            if z in hidden:
                a[i][hidden[z]] -= prob
            else:
                y[i][n + stable.index(z)] += prob
    rows.update(zip(hidden, solve(a, y), strict=True))
    for x, row in rows.items():
        assert min(row) >= 0 and sum(row[n:]) == 1
        # Mean particle conservation with the exact absorbing law.
        for i in range(n):
            if i == sink:
                continue
            incoming = sum(row[j] / Q(len(nb[j])) for j in nb[i])
            final = dot([abs(s[i]) for s in stable], row[n:])
            assert final == abs(x[i]) + incoming - row[i]
    return rows, stable


def punctures(nb):
    n = len(nb)
    laws = []
    for v in range(n):
        rows, stable = law(nb, n - 1, v)
        full = tuple(int(i != v) for i in range(n))
        laws.append(list(zip(map(lambda z: -sum(z), stable), rows[full][n:], strict=True)))
    return laws


def work_checks(name, nb):
    n = len(nb)
    m = [None]
    s = [None]
    b = [Q(0)]
    ns = 0
    tails = punctures(nb)
    for j in range(1, n + 1):
        rows, stable = law(nb, j)
        assert (rows, stable) == law(nb, j, last=True)
        m.append(rows)
        s.append(stable)
        ns += len(rows)
        means = {x: sum(v[:n]) for x, v in rows.items()}
        awake = [val for x, val in means.items() if min(x) >= 0]
        b.append(max(awake))
        assert b[j] >= b[j - 1]
        assert max(awake) - min(awake) <= n**4
        assert all(val <= means[tuple(map(abs, x))] for x, val in means.items())
        a = min(sum(w for size, w in dist if size >= j - 1) for dist in tails)
        assert Q(1, 4) <= (1 + b[j]) * a <= 4 * max(map(len, nb)) * n**3 / SLEEP
    assert b[1] == 8
    # Every fixed list with identical occupation counts must agree, including
    # for the full endpoint law. Check one more drive after batching the prefix.
    checked = 0
    for j in range(1, n + 1):
        for drives in product(range(n), repeat=j):
            total = tuple(drives.count(i) for i in range(n))
            if j == 1:
                prior = [((0,) * n, 1)]
                mix = [0] * len(m[j][total])
            else:
                earlier = tuple(drives[:-1].count(i) for i in range(n))
                row = m[j - 1][earlier]
                prior = zip(s[j - 1], row[n:], strict=True)
                mix = row[:n] + [0] * len(s[j])
            for state, weight in prior:
                z = list(state)
                i = drives[-1]
                z[i] = abs(z[i]) + 1
                for h, v in enumerate(m[j][tuple(z)]):
                    mix[h] += weight * v
            assert mix == m[j][total]
            checked += 1
    if name == "K2,2":
        chi = (1, 1, -1, -1)
        assert n * b[n] > 64
        for vacancy in range(n):
            start = tuple(int(i != vacancy) + int(i == 0) for i in range(n))
            assert 2 * dot(chi, m[n][start][:n]) == 1 - chi[vacancy]
        # Verify the pathwise identity one transition at a time, including sleeps.
        signed = lambda x: dot(chi, list(map(abs, x)))
        jumps = 0
        for x in m[n]:
            if max(x) <= 0:
                assert signed(x) == 0
                continue
            for last in (True, False):
                for _, z, site in transitions(x, nb, None, last):
                    delta = 0 if site is None else 2 * chi[site]
                    assert signed(x) - signed(z) == delta
                    jumps += 1
        print("K2,2 signed transitions", jumps)
    print(name, "states", ns, "drive lists", checked, "B_N", b[n])


if __name__ == "__main__":
    covariance_examples()
    for n in [3, 4]:
        work_checks("path " + str(n), graph(n, [(i, i + 1) for i in range(n - 1)]))
        work_checks("complete " + str(n), graph(n, combinations(range(n), 2)))
    work_checks("K2,2", graph(4, product([0, 1], [2, 3])))
