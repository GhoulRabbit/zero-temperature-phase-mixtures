"""Finite cross-checks for the preprint. Run with Python 3 and NumPy."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, expm1, log

import numpy as np


def occurrence_times(word, q, length):
    times = [[] for _ in range(q)]
    for t in range(1, (length + 1) * len(word) + 1):
        times[word[(t - 1) % len(word)]].append(t)
    assert all(len(row) >= length for row in times)
    return [row[:length] for row in times]


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(1, total - parts + 2):
        for tail in compositions(total - first, parts - 1):
            yield (first,) + tail


def add_bucket(table, energy, changes, counts):
    bucket = table.setdefault((energy, changes), [0] * (len(counts) + 1))
    bucket[0] += 1
    for i, count in enumerate(counts):
        bucket[i + 1] += count


def ring_check(word, q, length):
    """Compare exact energy multiplicities and total occupancies in each bucket."""
    times = occurrence_times(word, q, length)
    scale = max(row[-1] for row in times)
    unit = 1 << scale
    ticks = [[1 << (scale - t) for t in row] for row in times]
    direct, by_runs = {}, {}
    for spins in product(range(q), repeat=length):
        energy = changes = 0
        for site, i in enumerate(spins):
            if spins[site - 1] != i:
                n = 1
                while spins[(site + n) % length] == i:
                    n += 1
                energy += ticks[i][n - 1]
                changes += 1
            j = spins[(site + 1) % length]
            if j != i and j != (i + 1) % q:
                energy += unit
        add_bucket(direct, energy, changes, [spins.count(i) for i in range(q)])

    for i in range(q):
        add_bucket(by_runs, 0, 0, [length * (a == i) for a in range(q)])
    for r in range(2, length + 1):
        for types in product(range(q), repeat=r):
            if any(types[j - 1] == types[j] for j in range(r)):
                continue
            penalty = unit * sum(types[j] != (types[j - 1] + 1) % q for j in range(r))
            for lengths in compositions(length, r):
                counts = [0] * q
                energy = penalty
                for i, n in zip(types, lengths):
                    counts[i] += n
                    energy += ticks[i][n - 1]
                add_bucket(by_runs, energy, r, counts)
    # A ring with r changes has r possible origins at a start, and length sites.
    for (_, r), bucket in by_runs.items():
        if r:
            assert all((v * length) % r == 0 for v in bucket)
            bucket[:] = [v * length // r for v in bucket]
    assert direct == by_runs
    return q**length, len(direct)


def perron(matrix):
    """Positive Perron eigenvalue and compatible left/right vectors."""
    vals, vec = np.linalg.eig(matrix)
    j = int(np.argmax(vals.real))
    root = float(vals[j].real)
    right = vec[:, j].real
    vals, vec = np.linalg.eig(matrix.T)
    left = vec[:, int(np.argmax(vals.real))].real
    return root, left / left.sum(), right / right.sum()


def finite_range_transfer(cost, beta):
    """Block transfer matrix of the site energy, with zero cost above the cutoff."""
    q, cutoff = len(cost), len(cost[0])
    states = list(product(range(q), repeat=cutoff + 1))
    index = {state: j for j, state in enumerate(states)}
    matrix = np.zeros((len(states), len(states)))
    for left, state in enumerate(states):
        for letter in range(q):
            window = state + (letter,)
            i = window[1]
            energy = float(window[2] != i and window[2] != (i + 1) % q)
            if window[0] != i:
                for n in range(1, cutoff + 1):
                    if window[n + 1] != i:
                        energy += cost[i][n - 1]
                        break
            matrix[left, index[window[1:]]] = exp(-beta * energy)
    root, left, right = perron(matrix)
    mass = left * right
    mass /= mass.sum()
    weights = [sum(m for state, m in zip(states, mass) if state[1] == i) for i in range(q)]
    wall = sum(m for state, m in zip(states, mass) if state[0] != state[1])
    return np.array([log(root), wall, *weights])


def finite_range_renewal(cost, beta):
    q, cutoff = len(cost), len(cost[0])
    edges = np.full((q, q), exp(-beta))
    for i in range(q):
        edges[i, i] = 0
        edges[i, (i + 1) % q] = 1

    def sums(p):
        z = exp(-p)
        values = np.exp(-p * np.arange(1, cutoff + 1) - beta * np.array(cost))
        tail = z**(cutoff + 1) / (-expm1(-p))
        total = values.sum(axis=1) + tail
        first = values @ np.arange(1, cutoff + 1) + tail * (cutoff + 1 + z / (1 - z))
        return total, first / total

    low, high = 0.0, log(q)
    for _ in range(70):
        p = (low + high) / 2
        total, mean = sums(p)
        root = max(np.linalg.eigvals(total[:, None] * edges).real)
        if root > 1:
            low = p
        else:
            high = p
    p = (low + high) / 2
    total, mean = sums(p)
    root, left, right = perron(total[:, None] * edges)
    assert abs(root - 1) < 1e-11
    alpha = left * right
    alpha /= alpha.sum()
    average = float(alpha @ mean)
    return np.array([p, 1 / average, *(alpha * mean / average)])


def check_rounding(q, steps):
    counts = [0] * q
    requested = [Fraction(0)] * q
    for t in range(1, steps + 1):
        weights = [(i + 1) * (1 + (t // (i + 1)) % 7) for i in range(q)]
        if t % 5 == 0:
            weights = [int(i == (t // 5) % q) for i in range(q)]
        for i in range(q):
            requested[i] += Fraction(weights[i], sum(weights))
        choice = max(range(q), key=lambda i: requested[i] - counts[i])
        counts[choice] += 1
        assert sum(counts) == t
        assert all(-1 < requested[i] - counts[i] < q for i in range(q))


def check_cutoffs(word, q):
    tests = 0
    for k in range(1, 30):
        counts = Counter(word[t % len(word)] for t in range(k))
        times = occurrence_times(word, q, 1000)
        for i in range(q):
            for p in (0.12, 0.37, log(q)):
                for beta in (2**k, 1.9 * 2**k):
                    offsets = np.arange(1, 1001) - counts[i]
                    factors = np.exp(-p * offsets - beta * np.exp2(-np.array(times[i], dtype=float)))
                    base = 1 / expm1(p)
                    estimates = [factors.sum() - base, factors @ offsets - base / (-expm1(-p))]
                    bound = 6 + sum((1 + d) * q**d * exp(-(2**d)) for d in range(12))
                    assert max(abs(v) for v in estimates) <= bound + 1e-10
                    tests += 1
    return tests


def main():
    cases = [(2, (0, 1, 0), 9), (3, (2, 1, 0, 0, 1), 7), (4, (3, 0, 1, 0, 2), 6)]
    words = buckets = rings = comparisons = cutoffs = 0
    for q, schedule, limit in cases:
        for length in range(1, limit + 1):
            size, count = ring_check(schedule, q, length)
            words += size
            buckets += count
            rings += 1
        for cutoff in (1, 2):
            times = occurrence_times(schedule, q, cutoff)
            cost = [[2.0**(-t) for t in row] for row in times]
            for beta in (0.25, 1.8, 5.2):
                direct = finite_range_transfer(cost, beta)
                renewed = finite_range_renewal(cost, beta)
                difference = float(np.max(np.abs(direct - renewed)))
                assert difference < 1e-10
                comparisons += len(direct)
        cutoffs += check_cutoffs(schedule, q)
        check_rounding(q, 600)
    print(f"Periodic ring sizes and alphabets checked: {rings}")
    print(f"Labeled spin configurations enumerated exactly: {words}")
    print(f"Exact energy and wall-count buckets, including spin totals: {buckets}")
    print(f"Block-transfer and renewal observables matched within 1e-10: {comparisons}")
    print(f"Soft-cutoff parameter combinations checked: {cutoffs}")
    print(f"Exact rational rounding steps checked: {len(cases) * 600}")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
