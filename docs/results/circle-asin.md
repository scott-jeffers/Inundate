# Our own asin for circle geometry (spec 3.3)

On main after PR 108, `asin` was 12.8 % of the Drexel run's instructions: 11.4 % in glibc's `__ieee754_asin_fma` and 1.4 % in its errno wrapper. A circle's flow area and width take one `asin` of `s = √(h/d)`, with `0 ≤ s < 1`.

`asin_unit` (in `inundate-geom`) is FreeBSD's `e_asin.c` as ported in the Rust `libm` crate (MIT), with Sun's notice kept. It drops the sign, NaN, `|s| ≥ 1` and errno handling. Its constants are written as the bit patterns the source gives. It is the same on every platform, where the platform's `asin` differs between glibc, macOS and Windows. The circle's area and width, its perimeter, and the half-full area constant all use it.

## Accuracy

Against mpmath at 200 bits, on 299,581 points in `[0, 1)` (uniform, plus points crowded towards both ends as `u⁸` and `1 − u⁸`):

| | largest error |
|---|---|
| `asin_unit` | 0.81 ulp |
| glibc 2.39 `asin` | 0.51 ulp |

`asin_unit` returns glibc's value at 95.0 % of the points, and otherwise differs by 1 ulp. The test `asin_unit_matches_the_platform` holds it within 2 ε of the platform's `asin` on 600,000 points, on every CI platform.

## Speed

Drexel, whole run: 46.67 G → 43.56 G instructions (−6.7 %).

## Results

| model | change against main |
|---|---|
| Drexel | depths at most 17 µm (MH006, 3,600 s, while dry pipes first fill), p99 0.7 µm; flows at most 0.6 L/s (C065, same time) |
| Exton_2D, 2 h, against OpenSWMM | every printed score unchanged: node depth mean \|diff\| 0.053 / 0.034 / 0.036 m, coupled 0.055 / 0.049 / 0.119 m, surface levels 0.180 / 0.135 / 0.184 m; mass error 5.40 × 10⁻⁵ m³ |
| Bellinge snapshots (dry, rising, peak, recession) | solver work identical, or within 12 of 118,000 linear solves |
| Bellinge E3, against its 13 DTU level and flow sensors | NSE changes by at most 0.0002 and RMSE by at most 0.0001 m, except at the G80F13P pump sump, which improves slightly (NSE −0.224 → −0.215, RMSE 0.663 → 0.660 m) |

**Bellinge E3's solver work.** E3 took 155,588 solves against main's 142,667 (+9 %), but only 1.6 % more linear solves (8.21 M against 8.08 M), with about the same number of steps (31,704 against 31,654). The largest level difference is 0.66 m in the G80F13P pump sump, at 83,940 s: the pump cycles at a different moment, and the sump level differs by more than 5 cm at 536 of 1,800 report times.

To test whether that is the `asin` or Bellinge's response to any round-off change, main was run with glibc's `asin` result moved up by 1 ulp everywhere. That run took 153,179 solves (+7.4 %) and 8.00 M linear solves (−1.0 %), and its largest level difference was 0.67 m in another pump sump (G70F11P). So E3's work moves by this much with any round-off change. The pump sumps decide when to switch on, and rounding decides which step crosses the switching level. The snapshots, where no pump crosses its level, show the same work.

E3 wall time, one run each: main 238 s, this change 262 s, the 1-ulp perturbation not timed. Wall time here varies by about 10 %.
