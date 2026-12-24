"""A second check of the paper "Convexity in the initial density fails for majority dynamics".

This program shares no code with verify.py. It works with floating-point numbers and with simulations (fixed random seeds), so
it is a test and not a proof. It needs Python 3.8 or later, no other packages, and the file data.json in the same folder. It
takes less than a minute.

    python3 second_check.py            the last line has to be CONFIRMED
    python3 second_check.py simulate   only the simulation of the last section of the paper, about three minutes

1. The star of Lemma 2.1, solved step by step as a chain in time order, against the formula, the bound and the limit q(p).
2. The median process with real numbers on the graph G(2, 2, H) with 24 vertices, against the exact limit in data.json.
3. The proof of Lemma 3.1, run by run: whenever the events named there occur, the opinion of x is the one that is claimed.
4. The numbers in the proof of Theorem 1.3, with complete binomial sums instead of estimates.
5. The statements on crowd, followers and the last ring in the proof of Proposition 4.1.
"""
import heapq
import json
import math
import os
import random
import sys

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data.json')) as handle:
    data = json.load(handle)


def need(ok, message):
    if not ok:
        raise SystemExit('ERROR: ' + message)


def binomial_weights(n, p):
    """probabilities of 0, 1, ..., n successes"""
    lp, lq = math.log(p), math.log1p(-p)
    return [math.exp(math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * lp + (n - k) * lq)
            for k in range(n + 1)]


# 1. ------------------------------------------------------------------------------------------------------------------
def star_chain(m, T, p):
    """The probability that the center ends with 1. up[k], down[k]: center has opinion 1 or 0 and k leaves have opinion 1."""
    up = [0.0] * (m + 1)
    down = [0.0] * (m + 1)
    for k in range(m, -1, -1):
        # the center rings, or one of the m - k leaves with opinion 0 does
        up[k] = 1.0 if k >= T else (m - k) * up[k + 1] / (m - k + 1)
    for k in range(m + 1):
        down[k] = 0.0 if k < T else (1.0 + k * down[k - 1]) / (k + 1)
    return sum(f * (p * up[k] + (1 - p) * down[k]) for k, f in enumerate(binomial_weights(m, p)))


def star_formula(m, T, p):
    first = second = 0.0
    for k, f in enumerate(binomial_weights(m, p)):
        first += f * min(1.0, (m + 1 - T) / (m + 1 - k))
        second += f * max(0.0, (k + 1 - T) / (k + 1))
    return p * first + (1 - p) * second


def test_star():
    count = 0
    for m in (1, 2, 3, 7, 20, 61, 150, 400):
        for T in sorted({1, max(1, m // 3), max(1, m // 2), m // 2 + 1, m}):
            if T > m:
                continue
            for p in (0.1, 0.32, 1 / 3, 0.34, 0.49, 0.5, 0.75):
                u = star_chain(m, T, p)
                need(abs(u - star_formula(m, T, p)) < 1e-10, 'formula of Lemma 2.1(b)')
                if p < 0.5:
                    tail = sum(binomial_weights(m, p)[T:])
                    r = p / (1 - p) * (m + 1 - T) / (m + 1)
                    need(abs(u - r) <= (m + 1) * tail + 1e-10, 'bound of Lemma 2.1(c)')
                count += 1
    for p in (0.2, 0.32, 0.34, 0.45):
        q = p / (2 * (1 - p))
        errors = [abs(star_formula(m, m // 2 + 1, p) - q) for m in (40, 400, 4000)]
        need(errors[0] > errors[1] > errors[2] and errors[2] < 1e-3, 'limit q(p)')
    print('1. star: chain, formula and bound agree in %d cases up to 400 leaves; the limit is p/(2(1-p))' % count)


# 2. ------------------------------------------------------------------------------------------------------------------
class Graph:
    """G(w, L, H); H is a path with `extra` vertices that starts in y0"""

    def __init__(self, w, L, extra=1):
        self.w, self.L = w, L
        self.adj = []
        self.x = self.vertex()
        previous = self.x
        for i in range(extra):
            v = self.vertex()
            self.join(previous, v)
            previous = v
        self.crowd = [self.hub(L) for _ in range(2 * w)]
        self.leaders = [self.hub(L + 1) for _ in range(2)]
        self.followers = []
        for y in self.crowd:
            self.join(self.x, y)
        for _ in range(w):
            c = self.vertex()
            self.followers.append(c)
            for v in [self.x] + self.leaders:
                self.join(c, v)

    def vertex(self):
        self.adj.append([])
        return len(self.adj) - 1

    def join(self, a, b):
        self.adj[a].append(b)
        self.adj[b].append(a)

    def hub(self, leaves):
        h = self.vertex()
        for _ in range(leaves):
            self.join(h, self.vertex())
        return h


def middle(numbers):
    return sorted(numbers)[len(numbers) // 2]


def test_tiny_graph():
    rng = random.Random(20261224)
    graph = Graph(2, 2)
    size = len(graph.adj)
    coefficients = []
    for text in data['tiny_graph']['coefficients']:
        a, _, b = text.partition('/')
        coefficients.append(int(a) / int(b or 1))
    need(size == 24 and len(coefficients) == 25, 'size of the graph')
    look = [tuple(nb) if len(nb) % 2 else tuple(nb) + (v,) for v, nb in enumerate(graph.adj)]
    runs, results = 16000, []
    for _ in range(runs):
        opinion = [rng.random() for _ in range(size)]
        waiting = set(range(size))              # vertices that may change; the others would keep their opinion
        while waiting:
            # among the vertices in `waiting` the next one to ring is uniformly distributed, and the other rings change nothing
            v = rng.choice(tuple(waiting))
            new = opinion[look[v][0]] if len(look[v]) == 1 else middle([opinion[u] for u in look[v]])
            waiting.discard(v)
            if new != opinion[v]:
                opinion[v] = new
                waiting.update(graph.adj[v])
        results.append(opinion[graph.x])
    worst = 0.0
    for i in range(1, 20):
        p = i / 20
        exact = sum(c * p ** j * (1 - p) ** (24 - j) for j, c in enumerate(coefficients))
        seen = sum(1 for value in results if value <= p) / runs
        worst = max(worst, abs(seen - exact) / math.sqrt(exact * (1 - exact) / runs))
    need(worst < 4.5, 'distribution of the limit opinion on G(2,2,H): %.2f standard errors' % worst)
    print('2. median process on G(2,2,H): %d runs, at most %.1f standard errors from the exact limit at 19 densities' % (runs, worst))


# 3. ------------------------------------------------------------------------------------------------------------------
def test_proof_of_bounds():
    rng = random.Random(7)
    seen = {'zero': 0, 'one': 0, 'runs': 0}
    for w, L, extra, p, t, runs in ((2, 4, 1, 0.3, 12.0, 900), (2, 4, 4, 0.6, 12.0, 1800), (4, 6, 2, 0.35, 15.0, 500),
                                    (4, 6, 3, 0.65, 15.0, 700), (2, 8, 5, 0.45, 14.0, 900)):
        graph = Graph(w, L, extra)
        size = len(graph.adj)
        look = [tuple(nb) if len(nb) % 2 else tuple(nb) + (v,) for v, nb in enumerate(graph.adj)]
        home = {}                                             # the hub of a leaf
        for h in graph.crowd + graph.leaders:
            for v in graph.adj[h]:
                if len(graph.adj[v]) == 1:
                    home[v] = h
        others = {h: sum(1 for v in graph.adj[h] if v not in home) for h in graph.crowd + graph.leaders}
        for _ in range(runs):
            state = [1 if rng.random() < p else 0 for _ in range(size)]
            low, high = state[:], state[:]                    # opinions in the lower and in the upper stars
            first = {}
            rings = [set() for _ in range(3)]                 # who rings in which third of [0, t]
            clock = [(rng.expovariate(1.0), v) for v in range(size)]
            heapq.heapify(clock)
            while clock[0][0] <= t:
                time, v = clock[0]
                heapq.heapreplace(clock, (time + rng.expovariate(1.0), v))
                rings[min(2, int(3 * time / t))].add(v)
                pool = look[v]
                state[v] = 1 if 2 * sum([state[u] for u in pool]) > len(pool) else 0
                if v in home:
                    low[v], high[v] = low[home[v]], high[home[v]]
                elif v in others:
                    leaves = [u for u in graph.adj[v] if u in home]
                    limit = (len(graph.adj[v]) + 1) // 2
                    low[v] = 1 if sum([low[u] for u in leaves]) >= limit else 0
                    high[v] = 1 if sum([high[u] for u in leaves]) >= limit - others[v] else 0
                    if v in first:
                        need(first[v] == (low[v], high[v]), 'Lemma 2.1(a)')
                    first[v] = (low[v], high[v])
                if v in home or v in others:
                    need(low[v] <= state[v] <= high[v], 'Lemma 2.2')
            seen['runs'] += 1
            crowd_rang = all(y in rings[0] for y in graph.crowd)
            if crowd_rang and (graph.x in rings[1] or graph.x in rings[2]) and 2 * sum(first[y][1] for y in graph.crowd) < w:
                need(state[graph.x] == 0, 'first part of the proof of Lemma 3.1')
                seen['zero'] += 1
            if crowd_rang and all(z in rings[0] and first[z][0] == 1 for z in graph.leaders) and graph.x in rings[2] \
                    and all(c in rings[1] for c in graph.followers) and sum(first[y][0] for y in graph.crowd) >= w // 2 + 1:
                need(state[graph.x] == 1, 'second part of the proof of Lemma 3.1')
                seen['one'] += 1
    need(seen['zero'] > 150 and seen['one'] > 150, 'too few runs with the events of Lemma 3.1: %r' % seen)
    print('3. proof of Lemma 3.1: %(runs)d runs, the first event occurred %(zero)d times, the second %(one)d times, always with the '
          'claimed opinion of x' % seen)


# 4. ------------------------------------------------------------------------------------------------------------------
def test_numbers():
    numbers = data['theorem']
    w, L, t = numbers['w'], numbers['L'], numbers['t']

    def fraction(text):
        a, b = text.split('/')
        return int(a) / int(b)

    p1, p2 = fraction(numbers['low_density']), fraction(numbers['high_density'])
    # the corrections in Lemma 2.1(c) are smaller than exp(-100000) by Hoeffding's inequality
    need(2 * (L / 2 - p2 * (L + 1)) ** 2 / (L + 1) - math.log(L + 2) > 1e5, 'size of the corrections')
    a = p1 / (1 - p1) * (L / 2 + 1) / (L + 1)
    b = p2 / (1 - p2) * (L / 2) / (L + 1)
    c = p2 / (1 - p2) * ((L - w) / 2 + 1) / (L + 2)
    n = 2 * w
    too_many = math.fsum(binomial_weights(n, a)[w // 2:])
    enough = math.fsum(binomial_weights(n, b)[w // 2 + 1:])
    epsilon = (3 * w + 3) * math.exp(-t / 3)
    low, high = too_many + epsilon, c * c * enough - epsilon
    need(low < fraction(numbers['low_bound']) and high > fraction(numbers['high_bound']), 'bounds of Theorem 1.3')
    share = (p2 - p1) / (0.5 - p1)
    chord = (1 - share) * fraction(numbers['low_bound']) + share / 2
    need(abs(share - 1 / 9) < 1e-12 and chord < 0.0558 and high - chord > 0.008, 'chord')
    print('4. Theorem 1.3: a = %.6f, b = %.6f, c = %.6f, F_t(0.32) < %.6f, F_t(0.34) > %.6f, chord < %.6f'
          % (a, b, c, low, high, chord))


# 5. ------------------------------------------------------------------------------------------------------------------
def random_mask(rng, bits, q):
    """an integer with `bits` binary digits, each of them 1 with probability q (up to 2^-30), independently"""
    digits, mask = int(q * 2 ** 30), 0
    for i in range(30):
        mask = (mask | rng.getrandbits(bits)) if digits >> i & 1 else (mask & rng.getrandbits(bits))
    return mask


def test_limit():
    rng = random.Random(99)
    # a star with many leaves at time s: opinion 1 with probability max(p exp(-s), q(p))
    leaves, worst = 4000, 0.0
    for p in (0.3, 0.42, 0.47):
        for s in (0.05, 0.3, 1.0):
            runs, ones = 3500, 0
            for _ in range(runs):
                center, mask, time = int(rng.random() < p), random_mask(rng, leaves, p), 0.0
                while True:
                    wait = rng.expovariate(1.0)
                    if time + wait > s:
                        break
                    time += wait
                    rung = random_mask(rng, leaves, 1 - math.exp(-wait))
                    mask = (mask | rung) if center else (mask & ~rung)
                    center = int(2 * bin(mask).count('1') > leaves)
                ones += center
            expected = max(p * math.exp(-s), p / (2 * (1 - p)))
            error = abs(ones / runs - expected)
            worst = max(worst, error)
            need(error < 0.04, 'star at time %.2f for p = %.2f: %.4f instead of %.4f' % (s, p, ones / runs, expected))
    # x sees n q(p) + w (p exp(-s) + (1 - exp(-s)) M) ones on average; the threshold for M = 1 is 1 - exp(-s) = 4d
    for alpha in (1e-3, 1e-4):
        for d in (0.02, 0.1, 0.2):
            p = 0.5 - alpha * d
            turning = [s / 1000 for s in range(1, 6000)
                       if (p / (2 * (1 - p)) - 0.5) + alpha * (p * math.exp(-s / 1000) + 1 - math.exp(-s / 1000) - 0.5) > 0]
            need(abs(1 - math.exp(-turning[0]) - 4 * d) < 5 * alpha + 2e-3, 'threshold of x')
    # the last ring of x before t, and the function Phi as an integral
    for t in (0.1, 1.0, 5.0):
        E = math.exp(-t)
        for i in range(12):
            d = i / 11 * (1 - E) / 4
            steps = 20000
            integral = sum(math.exp(-(t - s)) for s in ((j + 0.5) * t / steps for j in range(steps)) if 1 - math.exp(-s) > 4 * d)
            Phi = E / 2 + (1 - E / (1 - 4 * d)) / 2
            need(abs(E / 2 + integral * t / steps / 2 - Phi) < 1e-3, 'Phi')
        middle_value = E / 2 + (1 - E / ((1 + E) / 2)) / 2
        need(abs(middle_value - (0.5 + E / 2) / 2 - (1 - E) ** 2 / (4 * (1 + E))) < 1e-12, 'gap')
    print('5. Proposition 4.1: star with %d leaves at finite times (error at most %.3f), threshold of x, integral for Phi' % (leaves, worst))


# Only with the word `simulate` on the command line ---------------------------------------------------------------------
def simulate(runs=2500):
    """The graph of the last section: 800 crowd vertices with 30 leaves each, 161 followers, two leaders with 1932 leaves each."""
    n, w, t = 800, 161, 6.0
    leaves = [30] * n + [1932] * 2
    total = 1 + n + 2 + w
    rng = random.Random(6)
    seen = {}
    for p in (0.44, 0.47):
        ones = 0
        for _ in range(runs):
            x = int(rng.random() < p)
            center = [int(rng.random() < p) for _ in leaves]
            mask = [random_mask(rng, m, p) for m in leaves]
            last = [0.0] * len(leaves)
            follower = [int(rng.random() < p) for _ in range(w)]
            time = 0.0
            while True:
                time += rng.expovariate(total)
                if time > t:
                    break
                v = rng.randrange(total)
                if v == 0:
                    x = int(2 * (sum(center[:n]) + sum(follower)) > n + w)
                elif v <= n + 2:
                    h = v - 1
                    rung = random_mask(rng, leaves[h], 1 - math.exp(last[h] - time))
                    last[h] = time
                    mask[h] = (mask[h] | rung) if center[h] else (mask[h] & ~rung)
                    others, degree = (x, leaves[h] + 1) if h < n else (sum(follower), leaves[h] + w)
                    center[h] = int(2 * (bin(mask[h]).count('1') + others) > degree)
                else:
                    follower[v - n - 3] = int(x + center[n] + center[n + 1] >= 2)
            ones += x
        seen[p] = ones / runs
        print('F_6(%.2f) = %.4f, standard error %.4f' % (p, seen[p], math.sqrt(seen[p] * (1 - seen[p]) / runs)))
    error = math.sqrt((seen[0.47] * (1 - seen[0.47]) + seen[0.44] * (1 - seen[0.44]) / 4) / runs)
    print('F_6(0.47) - (F_6(0.44) + F_6(0.5)) / 2 = %.4f, standard error %.4f' % (seen[0.47] - (seen[0.44] + 0.5) / 2, error))


if sys.argv[1:] == ['simulate']:
    simulate()
    sys.exit()
test_star()
test_tiny_graph()
test_proof_of_bounds()
test_numbers()
test_limit()
print('CONFIRMED')
