"""Checks for the paper "Convexity in the initial density fails for majority dynamics".

Everything in this program is exact: whole numbers and fractions, no rounding. It needs Python 3.8 or later, no other
packages, and the file data.json in the same folder. It takes less than a minute.

    python3 verify.py          the last line has to be CONFIRMED

1. The relation between the median process and majority dynamics (Proposition 1.1) and the example of Section 1.1.
2. The star with a threshold (Lemma 2.1) and the comparison of stars (Lemma 2.2), from the definition of majority dynamics.
3. The graph G(w, L, H) for w = L = 2: the exact limit of F_t for large t, and the bounds of Lemma 3.1 for it.
4. The numbers in the proof of Theorem 1.3 (w = 20000, L = 2000000).
5. The computation at the end of the proof of Theorem 1.5.
6. For all connected graphs with at most 7 vertices: in the limit of large t the function F_t is convex on [0, 1/2].
"""
import json
import os
import random
import sys
from fractions import Fraction as Q
from math import comb, factorial
from itertools import permutations

sys.setrecursionlimit(10000)
HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "data.json")) as f:
    DATA = json.load(f)


def check(condition, what):
    if not condition:
        raise SystemExit("ERROR: " + what)


# ---------------------------------------------------------------------------------------------------------------------
# The rules. A graph is a list of neighbor lists. The pool of v is its set of neighbors, with v itself for even degree.

def pools(neighbors):
    return [list(nb) if len(nb) % 2 else list(nb) + [v] for v, nb in enumerate(neighbors)]


def median(values):
    values = sorted(values)
    return values[len(values) // 2]


def majority(values):
    return 1 if 2 * sum(values) > len(values) else 0


def from_edges(n, edges):
    neighbors = [[] for _ in range(n)]
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    return neighbors


def limit_probabilities(neighbors, held=()):
    """For every start configuration (a bit mask) the probabilities that the vertices end with opinion 1.

    Only rings that change an opinion matter, and the next such ring is equally likely to be the one of any vertex that would
    change. Vertices in `held` never ring. Every change lowers the number of edges between unequal opinions."""
    n = len(neighbors)
    pool = [sum(1 << u for u in p) for p in pools(neighbors)]
    size = [len(p) for p in pools(neighbors)]
    ringing = [v for v in range(n) if v not in held]
    result = [None] * (1 << n)

    def solve(s):
        if result[s] is not None:
            return result[s]
        change = [v for v in ringing if (2 * bin(s & pool[v]).count("1") > size[v]) != bool(s >> v & 1)]
        if not change:
            r = [Q(s >> v & 1) for v in range(n)]
        else:
            parts = [solve(s ^ (1 << v)) for v in change]
            r = [sum(column) / len(change) for column in zip(*parts)]
        result[s] = r
        return r

    return solve


# ---------------------------------------------------------------------------------------------------------------------
# 1. The relation between the two processes

def part1():
    star = pools(from_edges(4, [(0, 1), (0, 2), (0, 3)]))
    for first, end in ((0, Q(4, 10)), (1, Q(6, 10))):
        for order in permutations(range(4)):
            opinion = [Q(6, 10), Q(1, 10), Q(4, 10), Q(9, 10)]
            for v in (first,) + order * 3:
                opinion[v] = median([opinion[u] for u in star[v]])
            check(opinion == [end] * 4, "example in Section 1.1")
    rng = random.Random(1)
    for _ in range(400):
        n = rng.randrange(2, 9)
        edges = [(a, b) for a in range(n) for b in range(a) if rng.random() < 0.5]
        pool = pools(from_edges(n, edges))
        eta = [Q(rng.randrange(1, 1000), 1000) for _ in range(n)]
        densities = [Q(rng.randrange(0, 1001), 1000) for _ in range(12)]
        xi = [[1 if a <= p else 0 for a in eta] for p in densities]
        for _ in range(6 * n):
            v = rng.randrange(n)
            eta[v] = median([eta[u] for u in pool[v]])
            for p, state in zip(densities, xi):
                state[v] = majority([state[u] for u in pool[v]])
                check(state == [1 if a <= p else 0 for a in eta], "Proposition 1.1")
    print("1. median process and majority dynamics: the example and Proposition 1.1 on 400 random graphs")


# ---------------------------------------------------------------------------------------------------------------------
# 2. Stars

def star_probability(m, T, p):
    """u(m, T, p) by the formula of Lemma 2.1(b)"""
    total = Q(0)
    for k in range(m + 1):
        weight = comb(m, k) * p ** k * (1 - p) ** (m - k)
        total += weight * p * min(Q(1), Q(m + 1 - T, m + 1 - k))
        total += weight * (1 - p) * max(Q(0), Q(k + 1 - T, k + 1))
    return total


def main_term(m, T, p):
    return p / (1 - p) * Q(m + 1 - T, m + 1)


def part2():
    densities = [Q(1, 10), Q(1, 3), Q(9, 20), Q(1, 2), Q(4, 5)]
    cases = 0
    for m in range(1, 7):
        for b in range(0, m):
            if (m + b) % 2 == 0:
                continue
            T = (m + b + 1) // 2
            n = 1 + m + b
            neighbors = from_edges(n, [(0, v) for v in range(1, n)])
            others = list(range(m + 1, n))
            for opinion_of_others, threshold in ((0, T), (1, T - b)):       # lower star, upper star
                solve = limit_probabilities(neighbors, held=others)
                fixed = sum(1 << v for v in others) if opinion_of_others else 0
                ends = [solve(fixed | s)[0] for s in range(1 << (m + 1))]
                for p in densities:
                    u = sum(e * p ** bin(s).count("1") * (1 - p) ** (m + 1 - bin(s).count("1")) for s, e in enumerate(ends))
                    check(u == star_probability(m, threshold, p), "Lemma 2.1(b)")
                    cases += 1
    # (a): the states in which the center agrees with its threshold are never left
    for m in range(1, 13):
        for T in range(1, m + 1):
            for h in (0, 1):
                for k in range(m + 1):
                    if h == (k >= T):
                        after_leaf = k + 1 if h and k < m else (k - 1 if not h and k > 0 else k)
                        check(h == (after_leaf >= T), "Lemma 2.1(a)")
    # (c)
    for m in range(1, 41):
        for p in (Q(1, 5), Q(8, 25), Q(17, 50), Q(9, 20)):
            tail = Q(0)
            for T in range(m, 0, -1):
                tail += comb(m, T) * p ** T * (1 - p) ** (m - T)
                check(abs(star_probability(m, T, p) - main_term(m, T, p)) <= (m + 1) * tail, "Lemma 2.1(c)")
    # Lemma 2.2: the same clocks for a random graph around the star and for the two stars
    rng = random.Random(2)
    for _ in range(300):
        m, b = rng.choice([(2, 1), (3, 2), (4, 1), (4, 3), (5, 2), (6, 3)])
        n = 1 + m + b
        edges = [(0, v) for v in range(1, n)] + [(u, v) for v in range(m + 1, n) for u in range(m + 1, v) if rng.random() < 0.5]
        pool = pools(from_edges(n, edges))
        T = (m + b + 1) // 2
        graph = [rng.randrange(2) for _ in range(n)]
        low, high = graph[:m + 1], graph[:m + 1]
        for _ in range(60):
            v = rng.randrange(n)
            graph[v] = majority([graph[u] for u in pool[v]])
            if v <= m:
                low[v] = low[0] if v else int(sum(low[1:]) >= T)
                high[v] = high[0] if v else int(sum(high[1:]) >= T - b)
            check(all(low[i] <= graph[i] <= high[i] for i in range(m + 1)), "Lemma 2.2")
    print("2. stars: Lemma 2.1(b) from the definition in %d cases, (a) for m <= 12, (c) for m <= 40, Lemma 2.2 on 300 random runs" % cases)


# ---------------------------------------------------------------------------------------------------------------------
# 3. The whole graph G(w, L, H) with w = L = 2, H a single vertex. Vertices with the same role are counted, not named.

def tiny_graph(w, L):
    """Coefficients C_j with F(p) = sum_j C_j p^j (1-p)^(N-j) for the limit F of F_t."""
    N = 1 + 1 + 2 * w * (L + 1) + w + 2 * (L + 2)
    memo = {}

    def flips_of_star(center, k, leaves, ones_of_others, degree):
        """(number of vertices, new center, new k) for the vertices of a star that would change"""
        out = []
        new = 1 if 2 * (k + ones_of_others) > degree else 0
        if new != center:
            out.append((1, new, k))
        if center and k < leaves:
            out.append((leaves - k, center, k + 1))
        if not center and k > 0:
            out.append((k, center, k - 1))
        return out

    def solve(state):
        if state in memo:
            return memo[state]
        x, y0, crowd, c, leaders = state
        total, value = 0, Q(0)
        ones = y0 + sum(h for h, k in crowd) + c
        if (2 * ones > 3 * w + 1) != bool(x):
            total, value = total + 1, value + solve((1 - x, y0, crowd, c, leaders))
        if y0 != x:
            total, value = total + 1, value + solve((x, x, crowd, c, leaders))
        new = 1 if x + leaders[0][0] + leaders[1][0] >= 2 else 0
        number = w - c if new else c
        if number:
            total, value = total + number, value + number * solve((x, y0, crowd, c + 1 if new else c - 1, leaders))
        for stars, leaves, others, degree, is_crowd in ((crowd, L, x, L + 1, True), (leaders, L + 1, c, L + 1 + w, False)):
            for i in range(len(stars)):
                for number, h, k in flips_of_star(stars[i][0], stars[i][1], leaves, others, degree):
                    changed = tuple(sorted(stars[:i] + ((h, k),) + stars[i + 1:]))
                    after = (x, y0, changed, c, leaders) if is_crowd else (x, y0, crowd, c, changed)
                    total, value = total + number, value + number * solve(after)
        memo[state] = Q(x) if total == 0 else value / total
        return memo[state]

    def multisets(leaves, size):
        """(sorted tuple of star states, number of configurations, number of ones)"""
        single = [((h, k), comb(leaves, k), h + k) for h in (0, 1) for k in range(leaves + 1)]
        found = {(): (1, 0)}
        for _ in range(size):
            bigger = {}
            for stars, (count, ones) in found.items():
                for star, number, more in single:
                    key = tuple(sorted(stars + (star,)))
                    bigger[key] = (bigger.get(key, (0, 0))[0] + count * number, ones + more)
            found = bigger
        return [(s, count, ones) for s, (count, ones) in found.items()]

    coefficients = [Q(0)] * (N + 1)
    for crowd, count1, ones1 in multisets(L, 2 * w):
        for leaders, count2, ones2 in multisets(L + 1, 2):
            for c in range(w + 1):
                for x in (0, 1):
                    for y0 in (0, 1):
                        weight = count1 * count2 * comb(w, c)
                        coefficients[ones1 + ones2 + c + x + y0] += weight * solve((x, y0, crowd, c, leaders))
    return coefficients, len(memo)


def value(coefficients, p):
    N = len(coefficients) - 1
    return sum(c * p ** j * (1 - p) ** (N - j) for j, c in enumerate(coefficients))


def part3():
    w = L = 2
    coefficients, states = tiny_graph(w, L)
    check([str(c) for c in coefficients] == DATA["tiny_graph"]["coefficients"], "coefficients in data.json")
    for j in range(1, 50):
        p = Q(j, 100)
        F = value(coefficients, p)
        check(F + value(coefficients, 1 - p) == 1, "symmetry (1.2)")
        a, b, c = star_probability(L, L // 2, p), star_probability(L, L // 2 + 1, p), star_probability(L + 1, (L + w) // 2 + 1, p)
        upper = sum(comb(2 * w, i) * a ** i * (1 - a) ** (2 * w - i) for i in range(w // 2, 2 * w + 1))
        lower = c * c * sum(comb(2 * w, i) * b ** i * (1 - b) ** (2 * w - i) for i in range(w // 2 + 1, 2 * w + 1))
        check(lower <= F <= upper, "Lemma 3.1 in the limit of large t")
    print("3. G(2, 2, H) with %d vertices, solved exactly (%d states): symmetry and the bounds of Lemma 3.1 for 49 densities"
          % (len(coefficients) - 1, states))


# ---------------------------------------------------------------------------------------------------------------------
# 4. The numbers of Theorem 1.3

def part4():
    w, L = DATA["theorem"]["w"], DATA["theorem"]["L"]
    check((w, L) == (20000, 2000000), "parameters")
    low_p, high_p = Q(32, 100), Q(34, 100)
    e = Q(2718, 1000)                                     # a lower bound for the number e
    check(sum(Q(1, factorial(i)) for i in range(12)) > e, "bound for e")
    # Hoeffding: P[k >= T] <= exp(-2 (T - pm)^2 / m). It is enough that the exponent is at least 2400.
    for m in (L, L + 1):
        for p in (low_p, high_p):
            check(Q(L, 2) - p * m >= Q(159, 1000) * L, "distance to the mean")
            check(2 * (Q(159, 1000) * L) ** 2 / m >= 2400, "exponent")
    tiny = Q(1, 10 ** 1000)
    check((L + 2) / e ** 2400 < tiny, "error in Lemma 2.1(c)")
    a = main_term(L, L // 2, low_p) + tiny
    b = main_term(L, L // 2 + 1, high_p) - tiny
    c = main_term(L + 1, (L + w) // 2 + 1, high_p) - tiny
    check(main_term(L, L // 2, low_p) == low_p / (1 - low_p) * Q(L // 2 + 1, L + 1), "(3.2), first number")
    check(main_term(L, L // 2 + 1, high_p) == high_p / (1 - high_p) * Q(L // 2, L + 1), "(3.2), second number")
    check(main_term(L + 1, (L + w) // 2 + 1, high_p) == high_p / (1 - high_p) * Q((L - w) // 2 + 1, L + 2), "(3.2), third number")
    check(a < Q(2353, 10000) and b > Q(2575, 10000) and c > Q(255, 1000), "bounds for a, b, c")
    n = 2 * w
    check(n * Q(2353, 10000) == 9412 and n * Q(2575, 10000) == 10300, "means")
    # the two estimates of the text, with e replaced by the smaller number
    check(e ** 17 > 10 ** 7 and 2 * Q(588) ** 2 / n > 17, "exp(-2*588^2/40000) < 10^-7")
    check(2 * Q(300) ** 2 / n == Q(9, 2) and e ** 9 > (1 / Q(112, 10000)) ** 2, "exp(-4.5) < 0.0112")
    check((3 * w + 3) / e ** 20 < Q(13, 100000), "epsilon")

    # the same two tails without Hoeffding: the largest term times a geometric series
    def tail_above(p, K):
        ratio = Q(n - K, K + 1) * p / (1 - p)
        return comb(n, K) * p ** K * (1 - p) ** (n - K) / (1 - ratio)

    def tail_below(p, K):
        ratio = Q(K, n - K + 1) * (1 - p) / p
        return comb(n, K) * p ** K * (1 - p) ** (n - K) / (1 - ratio)

    above, below = tail_above(Q(2353, 10000), w // 2), tail_below(Q(2575, 10000), w // 2)
    check(above < Q(1, 10 ** 7) and below < Q(112, 10000), "binomial tails")
    epsilon = Q(13, 100000)
    F_low = Q(1, 10 ** 7) + epsilon
    F_high = Q(255, 1000) ** 2 * (1 - Q(112, 10000)) - epsilon
    check(F_low < Q(2, 10000) and F_high > Q(64, 1000), "(1.4)")
    check(Q(8, 9) * low_p + Q(1, 9) * Q(1, 2) == high_p, "0.34 as a mean of 0.32 and 0.5")
    chord = Q(8, 9) * Q(2, 10000) + Q(1, 9) * Q(1, 2)
    check(chord < Q(558, 10000) < Q(64, 1000), "chord")
    check((Q(64, 1000) - Q(2, 10000)) / Q(2, 100) > Q(31, 10) and (Q(1, 2) - Q(64, 1000)) / Q(16, 100) < Q(28, 10), "mean densities")
    vertices = 1 + 1 + 2 * w * (L + 1) + w + 2 * (L + 2)
    check(all(d % 2 for d in (3 * w + 1, 3, L + 1, L + w + 1, 1)), "odd degrees")
    print("4. Theorem 1.3: F_t(0.32) < %.5f, F_t(0.34) > %.5f, chord %.5f; %d vertices; tails %.1e and %.1e"
          % (float(F_low), float(F_high), float(chord), vertices, float(above), float(below)))


# ---------------------------------------------------------------------------------------------------------------------
# 5. The end of the proof of Theorem 1.5

def part5():
    def Phi(E, d):
        return E / 2 + (1 - E / (1 - 4 * d)) / 2 if 4 * d <= 1 - E else E / 2

    for j in range(1, 200):
        E = Q(j, 200)
        d2 = (1 - E) / 4
        gap = Phi(E, d2 / 2) - (Phi(E, 0) + Phi(E, d2)) / 2
        check(Phi(E, 0) == Q(1, 2) and Phi(E, d2) == E / 2 and gap == (1 - E) ** 2 / (4 * (1 + E)) > 0, "Theorem 1.5")
        delta = Q(j, 1600)
        p = Q(1, 2) - delta
        rho = p / (2 * (1 - p)) - Q(1, 2) + 2 * delta
        check(0 <= rho <= 4 * delta ** 2, "share of the crowd")
    print("5. Theorem 1.5: the function Phi, the gap and the bound for rho at 199 points")


# ---------------------------------------------------------------------------------------------------------------------
# 6. Small graphs

def read_graph6(text):
    n = ord(text[0]) - 63
    bits = [(ord(ch) - 63) >> (5 - i) & 1 for ch in text[1:] for i in range(6)]
    pairs = [(a, b) for b in range(1, n) for a in range(b)]
    return n, [pair for pair, bit in zip(pairs, bits) if bit]


def is_connected(neighbors):
    seen, stack = {0}, [0]
    while stack:
        for u in neighbors[stack.pop()]:
            if u not in seen:
                seen.add(u)
                stack.append(u)
    return len(seen) == len(neighbors)


def convex_on_half(coefficients):
    """True if sum_j C_j p^j (1-p)^(N-j) is convex on [0, 1/2]: the Bernstein coefficients of F'' on small intervals are >= 0"""
    N = len(coefficients) - 1
    b = [c / comb(N, j) for j, c in enumerate(coefficients)]
    second = [b[j + 2] - 2 * b[j + 1] + b[j] for j in range(N - 1)]

    def halves(c):
        left, right, row = [c[0]], [c[-1]], c
        while len(row) > 1:
            row = [(u + v) / 2 for u, v in zip(row, row[1:])]
            left.append(row[0])
            right.append(row[-1])
        return left, right[::-1]

    todo = [(halves(second)[0], 0)]
    while todo:
        c, depth = todo.pop()
        if min(c) >= 0:
            continue
        if c[0] < 0 or c[-1] < 0 or depth > 12:
            return False
        todo += [(part, depth + 1) for part in halves(c)]
    return True


def part6():
    connected_labeled = {2: 1, 3: 4, 4: 38, 5: 728, 6: 26704}
    checked = 0
    for size, graphs in sorted(DATA["connected_graphs"].items()):
        n = int(size)
        if n <= 6:                                       # the list is complete: count the labeled graphs
            labeled, seen = 0, set()
            for text in graphs:
                m, edges = read_graph6(text)
                images = {tuple(sorted(tuple(sorted((g[a], g[b]))) for a, b in edges)) for g in permutations(range(n))}
                check(m == n and not images & seen, "different graphs")
                seen |= images
            labeled = len(seen)
            check(labeled == connected_labeled[n], "complete list for %d vertices" % n)
        for text in graphs:
            m, edges = read_graph6(text)
            neighbors = from_edges(n, edges)
            check(is_connected(neighbors), "connected")
            solve = limit_probabilities(neighbors)
            coefficients = [[Q(0)] * (n + 1) for _ in range(n)]
            for s in range(1 << n):
                r, ones = solve(s), bin(s).count("1")
                for v in range(n):
                    coefficients[v][ones] += r[v]
            for v in range(n):
                check(convex_on_half(coefficients[v]), "F is not convex for the graph " + text)
            checked += 1
    print("6. all %d connected graphs with 2 to 7 vertices: for large t the limit of F_t is convex on [0, 1/2]" % checked)


part1()
part2()
part3()
part4()
part5()
part6()
print("CONFIRMED")
