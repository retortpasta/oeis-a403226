"""Two exact counts for A403226. Only the last line uses floating point."""
from collections import Counter
from math import exp, pi, sqrt


def partitions(n, smallest=1):
    if n == 0:
        yield ()
    for k in range(smallest, n + 1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def direct(n):
    return sum(sum(set(Counter(p).values())) == n for p in partitions(2*n))


def shifted_counts(limit):
    counts = [0] * (limit + 1)
    collisions = 0
    for size in range(limit + 1):
        for p in partitions(size):
            vals = set(Counter(p).values())
            score = sum(vals)
            n = size + len(p) - score
            if n > limit:
                continue
            ones = n - score
            assert ones >= 0
            if ones in vals:
                assert len(p) * 2 >= n
                collisions += 1
            else:
                counts[n] += 1
    return counts, collisions


def main():
    first = [1, 1, 1, 2, 3, 3, 7, 8, 15, 18, 28, 36, 54, 69, 94, 113,
             169, 204, 268, 336, 443, 532, 699, 856, 1092, 1325, 1662,
             2012, 2531, 3045, 3745, 4540, 5562, 6639, 8119, 9719,
             11729, 14015, 16842, 19998, 24035]
    counts, rejected = shifted_counts(40)
    assert first == counts
    assert [direct(n) for n in range(18)] == counts[:18]
    print("A403226 matched direct counts for 0..17 and published values for 0..40.")
    print(f"Excluded {rejected} collisions in the shifted count through n=40.")
    gamma = 0.5772156649015329
    print("Predicted constant:", sqrt(pi)*exp(1.5*(1-gamma))/(4*2**0.25*3**0.75))


if __name__ == "__main__":
    main()
