"""Many pairs at once, and the question people ask: is the coarse operation good enough for my tolerance?

1,000 made-up segments in Great Britain (British National Grid), of 10 m to 5 km, fixed seed."""
import numpy as np

from gridbound import distance_bounds

rng = np.random.default_rng(2026)
a = np.column_stack([rng.uniform(200000, 600000, 1000), rng.uniform(100000, 800000, 1000)])
length = 10 ** rng.uniform(1, 3.7, 1000)
angle = rng.uniform(0, 2 * np.pi, 1000)
b = a + np.column_stack([length * np.cos(angle), length * np.sin(angle)])

res = distance_bounds(27700, 32630, "OSGB36 to WGS 84 (6)", a, b)
has = np.isfinite(res.bound_m)
print(f"segments with a bound: {has.sum()} of {len(a)}")
for reason in sorted({r for r in res.reason if r}):
    print(f"    no bound, {reason}: {(res.reason == reason).sum()}")
for lo, hi in ((10, 100), (100, 1000), (1000, 5000)):
    m = has & (length >= lo) & (length < hi)
    print(f"length {lo:>4} to {hi:>4} m: {m.sum():>3} segments, bound median {1000 * np.median(res.bound_m[m]):6.2f} mm, "
          f"largest {1000 * res.bound_m[m].max():7.2f} mm, shown within 1 cm: {100 * np.mean(res.within(0.01)[m]):5.1f}%")
