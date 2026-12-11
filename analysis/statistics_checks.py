"""Generic checks on how motility statistics behave. Runs in seconds; needs only numpy.

Every parameter here is a generic choice, not a value taken from any paper.

1. Smallest possible exact two-sided Mann-Whitney p-value for small group sizes: with few tracks or
   replicates, a 'significant' p can only mean the groups don't overlap.
2. MSD exponent of 1D back-and-forth (run-and-reverse) motion: long straight runs give alpha near 2;
   only frequent reversals give alpha below 1.
3. Angular deviation of a track's net displacement from a fibre's axis when the cell is merely confined
   to a thin water film along it, with no preference for direction. A 45 degree null (open water)
   cannot separate this from guidance.
4. Pooling: straight tracks (alpha = 2 each) with different speeds and lag ranges, fitted together in one
   log-log MSD fit, give an alpha well below 2.
"""
from math import comb

import numpy as np

rng = np.random.default_rng(1)

print("1. Minimum exact two-sided Mann-Whitney p (complete separation)")
sizes = (3, 4, 5, 6, 8, 10, 15)
print("   n1\\n2 " + "".join(f"{n:>10}" for n in sizes))
for n1 in sizes:
    print(f"   {n1:>6} " + "".join(f"{2 / comb(n1 + n2, n1):>10.1e}" for n2 in sizes))


def run_reverse(speed, T, dt, mean_run, loc_sd):
    n = int(T / dt) + 1
    x = np.zeros(n); d = rng.choice([-1, 1]); t_next = rng.exponential(mean_run)
    for i in range(1, n):
        if i * dt > t_next:
            d *= -1; t_next = i * dt + rng.exponential(mean_run)
        x[i] = x[i - 1] + d * speed * dt
    return x + rng.normal(0, loc_sd, n)


def alpha(x, dt, frac):
    lags = np.arange(1, max(3, int(len(x) * frac)) + 1)
    msd = np.array([np.mean((x[l:] - x[:-l]) ** 2) for l in lags])
    return np.polyfit(np.log(lags * dt), np.log(msd), 1)[0]


print("\n2. Median MSD alpha, 1D run-and-reverse, 5 um/s, 60 s tracks, 1 um localization noise")
print("   mean run (s)  frame (s)  alpha (lags <= 1/4)  alpha (lags <= 1/2)")
for mean_run in (30, 15, 5, 2, 1):
    for dt in (0.5, 2.0):
        a4 = np.median([alpha(run_reverse(5.0, 60, dt, mean_run, 1.0), dt, 0.25) for _ in range(500)])
        a2 = np.median([alpha(run_reverse(5.0, 60, dt, mean_run, 1.0), dt, 0.5) for _ in range(500)])
        print(f"   {mean_run:>12}  {dt:>9}  {a4:>19.2f}  {a2:>19.2f}")

print("\n3. Mean deviation of net displacement from the fibre axis, film confinement only")
for w in (2, 5, 10):
    for L in (50, 200, 500):
        along = rng.uniform(-L, L, 100000); lat = rng.uniform(-w / 2, w / 2, 100000)
        dev = np.degrees(np.arctan2(np.abs(lat), np.abs(along)))
        print(f"   film {w:>2} um, displacement scale {L:>3} um: {dev.mean():.1f} deg")

print("\n4. One pooled MSD fit over straight tracks with different speeds and lag ranges")
# one fast track sampled briefly and finely, six slower tracks sampled longer and sparsely
tracks = [(30, 9, 0.5)] + [(s, 12, 5.0) for s in (2, 3, 4, 5, 6, 7)]
T, M, per_track = [], [], []
for speed, n, dt in tracks:
    x = speed * dt * np.arange(n) + rng.normal(0, 1.0, n)
    lags = np.arange(1, n // 2 + 1)
    m = np.array([np.mean((x[l:] - x[:-l]) ** 2) for l in lags])
    T.append(lags * dt); M.append(m); per_track.append(np.polyfit(np.log(lags * dt), np.log(m), 1)[0])
T, M = np.concatenate(T), np.concatenate(M)
print("   per-track alpha:", np.round(per_track, 2))
print("   pooled log-log alpha:", round(np.polyfit(np.log(T), np.log(M), 1)[0], 2))
