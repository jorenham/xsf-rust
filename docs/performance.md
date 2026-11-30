# Performance

Nanoseconds per call of xsf-rust and the C++ [xsf](https://github.com/scipy/xsf)
(commit [`6e8c1bb`](https://github.com/scipy/xsf/tree/6e8c1bbd40e574eac2c0679a66c55c8912ac0bbc)) over the
[accuracy domains](accuracy.md), with 128 scrambled Sobol points per domain.

- **inputs** counts distinct inputs from the Sobol points.
- **ratio** is xsf-rust time divided by xsf time. A ratio below 1 means xsf-rust is faster.
- **❗** marks a ratio of 2x or more before rounding.
- **—** indicates an unavailable timing or ratio.

821 domains compared, 117 at or above 2x and 44 at or below 0.5x.

## Airy functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `airy[0]` | x ∈ [−20, 20] | 128 | 188.3 | 804.7 | 0.23x |
| `airy[0]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 52.3 | 46.9 | 1.12x |
| `airy[0]#c` | Re z, Im z ∈ [−20, 20] | 128 | 5964.5 | 4304.7 | 1.39x |
| `airy[1]` | x ∈ [−20, 20] | 128 | 205.9 | 835.0 | 0.25x |
| `airy[1]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 67.5 | 54.2 | 1.25x |
| `airy[1]#c` | Re z, Im z ∈ [−20, 20] | 128 | 5887.8 | 4387.8 | 1.34x |
| `airy[2]` | x ∈ [−20, 20] | 128 | 192.9 | 822.4 | 0.23x |
| `airy[2]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 58.9 | 49.9 | 1.18x |
| `airy[2]#c` | Re z, Im z ∈ [−20, 20] | 128 | 5742.3 | 4417.2 | 1.30x |
| `airy[3]` | x ∈ [−20, 20] | 128 | 200.1 | 880.7 | 0.23x |
| `airy[3]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 53.6 | 57.2 | 0.94x |
| `airy[3]#c` | Re z, Im z ∈ [−20, 20] | 128 | 6327.9 | 4435.8 | 1.43x |
| `airy_scaled[0]` | x ∈ [0, 20] | 128 | 256.3 | 2972.1 | 0.09x |
| `airy_scaled[0]` | x ∈ [10⁻³⁰⁰, 10⁶] (log) | 128 | 120.9 | 78.4 | 1.54x |
| `airy_scaled[0]#c` | Re z, Im z ∈ [−20, 20] | 128 | 6850.7 | 4721.0 | 1.45x |
| `airy_scaled[1]` | x ∈ [0, 20] | 128 | 256.5 | 2900.0 | 0.09x |
| `airy_scaled[1]` | x ∈ [10⁻³⁰⁰, 10⁶] (log) | 128 | 103.5 | 87.7 | 1.18x |
| `airy_scaled[1]#c` | Re z, Im z ∈ [−20, 20] | 128 | 6796.8 | 4612.4 | 1.47x |
| `airy_scaled[2]` | x ∈ [−20, 20] | 128 | 186.2 | 3158.9 | 0.06x |
| `airy_scaled[2]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 62.3 | 63.1 | 0.99x |
| `airy_scaled[2]#c` | Re z, Im z ∈ [−20, 20] | 128 | 6358.2 | 4580.4 | 1.39x |
| `airy_scaled[3]` | x ∈ [−20, 20] | 128 | 177.7 | 3153.4 | 0.06x |
| `airy_scaled[3]` | x ∈ ±⁠[10⁻³⁰⁰, 10⁶] (log) | 128 | 66.1 | 96.0 | 0.69x |
| `airy_scaled[3]#c` | Re z, Im z ∈ [−20, 20] | 128 | 6453.1 | 4666.0 | 1.38x |
| `airy_integrals[0]` | x ∈ [0, 30] | 128 | 8364.1 | 543.6 | ❗15.39x |
| `airy_integrals[0]` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 2231.6 | 1160.3 | 1.92x |
| `airy_integrals[1]` | x ∈ [0, 30] | 128 | 8473.7 | 539.7 | ❗15.70x |
| `airy_integrals[1]` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 2219.3 | 1160.0 | 1.91x |
| `airy_integrals[2]` | x ∈ [0, 30] | 128 | 8291.1 | 517.7 | ❗16.02x |
| `airy_integrals[2]` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 2526.0 | 1317.7 | 1.92x |
| `airy_integrals[3]` | x ∈ [0, 30] | 128 | 8277.3 | 539.1 | ❗15.35x |
| `airy_integrals[3]` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 2039.5 | 1071.4 | 1.90x |
| `airy_ai_zeros.0` | k ∈ {1, …, 500} | 128 | 143681.0 | 238600.8 | 0.60x |
| `airy_ai_zeros.1` | k ∈ {1, …, 500} | 128 | 147739.3 | 237649.4 | 0.62x |
| `airy_ai_zeros.2` | k ∈ {1, …, 500} | 128 | 143662.5 | 237644.5 | 0.60x |
| `airy_ai_zeros.3` | k ∈ {1, …, 500} | 128 | 144151.7 | 237438.7 | 0.61x |
| `airy_bi_zeros.0` | k ∈ {1, …, 500} | 128 | 143482.8 | 236296.0 | 0.61x |
| `airy_bi_zeros.1` | k ∈ {1, …, 500} | 128 | 144094.7 | 236602.1 | 0.61x |
| `airy_bi_zeros.2` | k ∈ {1, …, 500} | 128 | 143580.6 | 237954.9 | 0.60x |
| `airy_bi_zeros.3` | k ∈ {1, …, 500} | 128 | 144251.8 | 237422.8 | 0.61x |

## Elliptic functions and integrals

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `ellipk` | m ∈ [0, 1] | 128 | 17.6 | 17.5 | 1.00x |
| `ellipk` | m ∈ 1 − [10⁻¹⁶, 1] (log) | 126 | 17.2 | 17.2 | 1.00x |
| `ellipk` | m ∈ −⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 17.9 | 14.2 | 1.26x |
| `ellipe` | m ∈ [0, 1] | 128 | 17.0 | 15.6 | 1.09x |
| `ellipe` | m ∈ 1 − [10⁻¹⁶, 1] (log) | 126 | 17.4 | 15.6 | 1.11x |
| `ellipe` | m ∈ −⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 14.2 | 8.1 | 1.75x |
| `ellipkinc` | φ ∈ [0, π/2]<br>m ∈ [0, 1] | 128 | 236.3 | 281.9 | 0.84x |
| `ellipkinc` | φ ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻³, 10⁵] (log) | 128 | 200.8 | 217.5 | 0.92x |
| `ellipkinc` | φ ∈ ±⁠[10⁻³, 10³⁰⁰] (log)<br>m ∈ 1 − [10⁻³, 10³⁰⁰] (log) | 128 | 25.5 | 21.7 | 1.17x |
| `ellipeinc` | φ ∈ [0, π/2]<br>m ∈ [0, 1] | 128 | 301.4 | 363.4 | 0.83x |
| `ellipeinc` | φ ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻³, 10⁵] (log) | 128 | 244.1 | 271.0 | 0.90x |
| `ellipeinc` | φ ∈ ±⁠[10⁻³, 10³⁰⁰] (log)<br>m ∈ 1 − [10⁻³, 10³⁰⁰] (log) | 128 | 21.2 | 16.2 | 1.31x |
| `ellipkm1` | p ∈ [0, 1] | 128 | 18.4 | 17.2 | 1.07x |
| `ellipkm1` | p ∈ [10⁻³⁰⁰, 1] (log) | 128 | 15.4 | 10.3 | 1.49x |
| `elliprc` | x, y ∈ [10⁻³, 1000] (log) | 128 | 134.7 | 108.6 | 1.24x |
| `elliprc` | x, y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 1536.8 | 158.6 | ❗9.69x |
| `elliprc#c` | Re x, Re y ∈ [0, 10]<br>Im x, Im y ∈ [−10, 10] | 128 | 855.7 | 874.0 | 0.98x |
| `elliprc#c` | Re x, Re y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im x, Im y ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 6607.9 | 1144.0 | ❗5.78x |
| `elliprd` | x, y, z ∈ [0, 10] | 128 | 314.2 | 256.0 | 1.23x |
| `elliprd` | x, y, z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 3647.9 | 544.4 | ❗6.70x |
| `elliprd#c` | Re x, Re y, Re z ∈ [0, 10]<br>Im x, Im y, Im z ∈ [−10, 10] | 128 | 1882.8 | 2010.1 | 0.94x |
| `elliprd#c` | Re x, Re y, Re z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im x, Im y, Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 11376.8 | 3622.3 | ❗3.14x |
| `elliprf` | x, y, z ∈ [0, 10] | 128 | 251.1 | 202.4 | 1.24x |
| `elliprf` | x, y, z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 3967.3 | 491.8 | ❗8.07x |
| `elliprf#c` | Re x, Re y, Re z ∈ [0, 10]<br>Im x, Im y, Im z ∈ [−10, 10] | 128 | 1267.0 | 1363.7 | 0.93x |
| `elliprf#c` | Re x, Re y, Re z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im x, Im y, Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 11316.4 | 2430.4 | ❗4.66x |
| `elliprg` | x, y, z ∈ [0, 10] | 128 | 1076.1 | 799.4 | 1.35x |
| `elliprg` | x, y, z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 4033.4 | 1931.1 | ❗2.09x |
| `elliprg#c` | Re x, Re y, Re z ∈ [0, 10]<br>Im x, Im y, Im z ∈ [−10, 10] | 128 | 6103.0 | 6666.3 | 0.92x |
| `elliprg#c` | Re x, Re y, Re z ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im x, Im y, Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 8459.3 | 11196.5 | 0.76x |
| `elliprj` | x, y, z, p ∈ [0, 10] | 128 | 514.9 | 360.6 | 1.43x |
| `elliprj` | x, y, z, p ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 3523.7 | 1446.1 | ❗2.44x |
| `elliprj#c` | Re x, Re y, Re z, Re p ∈ [0, 10]<br>Im x, Im y, Im z, Im p ∈ [−10, 10] | 128 | 2673.6 | 2443.6 | 1.09x |
| `elliprj#c` | Re x, Re y, Re z, Re p ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im x, Im y, Im z, Im p ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 24857.7 | 12733.7 | 1.95x |
| `ellipj.0` | u ∈ [−10, 10]<br>m ∈ [0, 1] | 128 | 357.6 | 372.4 | 0.96x |
| `ellipj.0` | u ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻¹⁶, 1] (log) | 128 | 356.7 | 316.5 | 1.13x |
| `ellipj.1` | u ∈ [−10, 10]<br>m ∈ [0, 1] | 128 | 364.3 | 352.3 | 1.03x |
| `ellipj.1` | u ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻¹⁶, 1] (log) | 128 | 340.7 | 302.5 | 1.13x |
| `ellipj.2` | u ∈ [−10, 10]<br>m ∈ [0, 1] | 128 | 361.0 | 350.5 | 1.03x |
| `ellipj.2` | u ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻¹⁶, 1] (log) | 128 | 340.7 | 311.1 | 1.10x |
| `ellipj.3` | u ∈ [−10, 10]<br>m ∈ [0, 1] | 128 | 357.8 | 369.1 | 0.97x |
| `ellipj.3` | u ∈ ±⁠[10⁻³, 1000] (log)<br>m ∈ 1 − [10⁻¹⁶, 1] (log) | 128 | 341.2 | 300.3 | 1.14x |

## Ellipsoidal harmonics

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `ellip_harm` | h² ∈ [0.01, 100] (log)<br>k² − h² ∈ [0.01, 100] (log)<br>n ∈ {0, …, 10}<br>p ∈ {1, …, 2n + 1}<br>s ∈ [0, 2k]<br>signm, signn ∈ {±1} | 128 | 2558.7 | — | — |
| `ellip_harm` | h² ∈ [0.01, 100] (log)<br>k² − h² ∈ [0.01, 100] (log)<br>n ∈ {0, …, 10}<br>p ∈ {1, …, 2n + 1}<br>s ∈ k (1 + [10⁻¹², 1000]) (log)<br>signm, signn ∈ {±1} | 128 | 2544.7 | — | — |
| `ellip_harm_2` | h² ∈ [0.01, 100] (log)<br>k² − h² ∈ [0.01, 100] (log)<br>n ∈ {0, …, 10}<br>p ∈ {1, …, 2n + 1}<br>s ∈ k (1 + [10⁻¹², 1000]) (log) | 128 | 7588.8 | — | — |
| `ellip_normal` | h² ∈ [0.01, 100] (log)<br>k² − h² ∈ [0.01, 100] (log)<br>n ∈ {0, …, 10}<br>p ∈ {1, …, 2n + 1} | 128 | 19381.2 | — | — |

## Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bessel_j` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 2033.7 | 1301.4 | 1.56x |
| `bessel_j` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 1157.2 | 478.8 | ❗2.42x |
| `bessel_j#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 2907.7 | 2745.3 | 1.06x |
| `bessel_y` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 1984.6 | 2073.5 | 0.96x |
| `bessel_y` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 3395.7 | 562.6 | ❗6.04x |
| `bessel_y#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 4140.8 | 3709.5 | 1.12x |
| `bessel_i` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 515.1 | 459.6 | 1.12x |
| `bessel_i` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 164.6 | 104.8 | 1.57x |
| `bessel_i#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 2182.7 | 1973.8 | 1.11x |
| `bessel_k` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 618.8 | 528.0 | 1.17x |
| `bessel_k` | v ∈ [0, 100]<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 889.0 | 607.8 | 1.46x |
| `bessel_k#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1451.6 | 1376.1 | 1.05x |
| `bessel_je` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 1762.8 | 1361.5 | 1.29x |
| `bessel_je` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 2743.1 | 445.4 | ❗6.16x |
| `bessel_je#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 3381.9 | 3225.3 | 1.05x |
| `bessel_ye` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 2361.7 | 2051.9 | 1.15x |
| `bessel_ye` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 3340.1 | 644.7 | ❗5.18x |
| `bessel_ye#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 4402.7 | 4145.1 | 1.06x |
| `bessel_ie` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 1023.1 | 792.6 | 1.29x |
| `bessel_ie` | v ∈ [−100, 100]<br>x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 1036.9 | 209.9 | ❗4.94x |
| `bessel_ie#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 2448.3 | 1932.0 | 1.27x |
| `bessel_ke` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 660.7 | 519.1 | 1.27x |
| `bessel_ke` | v ∈ [0, 100]<br>x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 976.5 | 609.8 | 1.60x |
| `bessel_ke#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1482.7 | 1358.0 | 1.09x |
| `hankel_1#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1558.3 | 1443.7 | 1.08x |
| `hankel_2#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1505.5 | 1428.2 | 1.05x |
| `hankel_1e` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1543.9 | 1462.8 | 1.06x |
| `hankel_2e` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50] | 128 | 1570.0 | 1494.7 | 1.05x |
| `wright_bessel` | a, b ∈ [0, 5]<br>x ∈ [0, 100] | 128 | 9881.9 | 11182.5 | 0.88x |
| `log_wright_bessel` | a, b ∈ [0, 5]<br>x ∈ [10⁻³, 1000] (log) | 128 | 5406.2 | 6089.6 | 0.89x |
| `iv_ratio` | v ∈ [0.5, 20]<br>x ∈ [0, 50] | 128 | 433.3 | 363.3 | 1.19x |
| `iv_ratio` | v ∈ [0.5, 10⁴] (log)<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 28.2 | 52.6 | 0.54x |
| `iv_ratio_c` | v ∈ [0.5, 20]<br>x ∈ [0, 50] | 128 | 494.3 | 533.7 | 0.93x |
| `iv_ratio_c` | v ∈ [0.5, 10⁴] (log)<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 48.8 | 98.9 | 0.49x |
| `iv_ratioinv` | v ∈ [0.5, 20]<br>r ∈ [0, 1] | 128 | 3019.4 | 3105.1 | 0.97x |
| `jahnke_emden_lambda.0` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 2430.8 | 730.5 | ❗3.33x |
| `jahnke_emden_lambda.0` | v ∈ [0, 100]<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 783.1 | 587.6 | 1.33x |
| `jahnke_emden_lambda.0` | v ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 672.2 | 495.5 | 1.36x |
| `jahnke_emden_lambda.1` | v ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 2389.0 | 788.0 | ❗3.03x |
| `jahnke_emden_lambda.1` | v ∈ [0, 100]<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 680.3 | 516.1 | 1.32x |
| `jahnke_emden_lambda.1` | v ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 460.2 | 351.7 | 1.31x |

### Zeros of Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bessel_zeros.0` | v ∈ {0, …, 100}<br>k ∈ {1, …, 500} | 128 | 5348213.6 | 8886284.1 | 0.60x |
| `bessel_zeros.1` | v ∈ {0, …, 100}<br>k ∈ {1, …, 500} | 128 | 5353458.1 | 8857190.1 | 0.60x |
| `bessel_zeros.2` | v ∈ {0, …, 100}<br>k ∈ {1, …, 500} | 128 | 5343061.0 | 8880642.5 | 0.60x |
| `bessel_zeros.3` | v ∈ {0, …, 100}<br>k ∈ {1, …, 500} | 128 | 5358910.3 | 8863955.4 | 0.60x |
| `bessel_j_jprime_zeros.0` | N ∈ {100, 200, …, 1200}<br>k ∈ {1, …, N} | 128 | 10919719.1 | 10989400.7 | 0.99x |
| `bessel_j_jprime_zeros.1` | N ∈ {100, 200, …, 1200}<br>k ∈ {1, …, N} | 128 | 10917260.8 | 10972360.6 | 0.99x |
| `bessel_j_jprime_zeros.2` | N ∈ {100, 200, …, 1200}<br>k ∈ {1, …, N} | 128 | 10946166.2 | 10972384.4 | 1.00x |
| `bessel_j_jprime_zeros.3` | N ∈ {100, 200, …, 1200}<br>k ∈ {1, …, N} | 128 | 10948731.1 | 11010001.5 | 0.99x |
| `bessel_y0_zeros.0` | real<br>k ∈ {1, …, 500} | 128 | 4430221.0 | 4924980.9 | 0.90x |
| `bessel_y0_zeros.0` | complex<br>k ∈ {1, …, 500} | 128 | 4725286.0 | 4205237.6 | 1.12x |
| `bessel_y0_zeros.1` | real<br>k ∈ {1, …, 500} | 128 | 4431735.3 | 4911736.5 | 0.90x |
| `bessel_y0_zeros.1` | complex<br>k ∈ {1, …, 500} | 128 | 4751369.1 | 4202627.6 | 1.13x |
| `bessel_y1_zeros.0` | real<br>k ∈ {1, …, 500} | 128 | 4488230.1 | 4971668.3 | 0.90x |
| `bessel_y1_zeros.0` | complex<br>k ∈ {1, …, 500} | 128 | 4785615.4 | 4217247.7 | 1.13x |
| `bessel_y1_zeros.1` | real<br>k ∈ {1, …, 500} | 128 | 4462443.9 | 4939923.8 | 0.90x |
| `bessel_y1_zeros.1` | complex<br>k ∈ {1, …, 500} | 128 | 4797145.7 | 4200476.7 | 1.14x |
| `bessel_y1_prime_zeros.0` | real<br>k ∈ {1, …, 500} | 128 | 4528996.0 | 4996164.7 | 0.91x |
| `bessel_y1_prime_zeros.0` | complex<br>k ∈ {1, …, 500} | 128 | 4852782.2 | 4241506.3 | 1.14x |
| `bessel_y1_prime_zeros.1` | real<br>k ∈ {1, …, 500} | 128 | 4527039.4 | 4966492.7 | 0.91x |
| `bessel_y1_prime_zeros.1` | complex<br>k ∈ {1, …, 500} | 128 | 4841186.2 | 4238288.2 | 1.14x |

### Faster versions of common Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bessel_j0` | x ∈ [0, 30] | 128 | 25.7 | 29.6 | 0.87x |
| `bessel_j0` | x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 14.9 | 3.7 | ❗4.06x |
| `bessel_j1` | x ∈ [0, 30] | 128 | 25.7 | 29.4 | 0.88x |
| `bessel_j1` | x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 11.4 | 3.2 | ❗3.58x |
| `bessel_y0` | x ∈ [0, 30] | 128 | 28.5 | 32.5 | 0.88x |
| `bessel_y0` | x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 48.9 | 10.9 | ❗4.51x |
| `bessel_y1` | x ∈ [0, 30] | 128 | 27.8 | 30.8 | 0.90x |
| `bessel_y1` | x ∈ [10⁻³⁰⁰, 10⁸] (log) | 128 | 34.2 | 29.6 | 1.16x |
| `bessel_i0` | x ∈ [−30, 30] | 128 | 48.8 | 51.1 | 0.95x |
| `bessel_i0` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 52.0 | 52.8 | 0.99x |
| `bessel_i1` | x ∈ [−30, 30] | 128 | 49.9 | 51.6 | 0.97x |
| `bessel_i1` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 53.0 | 53.5 | 0.99x |
| `bessel_k0` | x ∈ [0, 30] | 128 | 46.5 | 50.0 | 0.93x |
| `bessel_k0` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 76.1 | 82.9 | 0.92x |
| `bessel_k1` | x ∈ [0, 30] | 128 | 47.4 | 52.6 | 0.90x |
| `bessel_k1` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 77.4 | 80.3 | 0.96x |
| `bessel_i0e` | x ∈ [−30, 30] | 128 | 39.8 | 42.9 | 0.93x |
| `bessel_i0e` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 41.3 | 45.3 | 0.91x |
| `bessel_i1e` | x ∈ [−30, 30] | 128 | 41.8 | 42.0 | 1.00x |
| `bessel_i1e` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 46.3 | 43.5 | 1.06x |
| `bessel_k0e` | x ∈ [0, 30] | 128 | 42.9 | 44.9 | 0.96x |
| `bessel_k0e` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 57.0 | 61.4 | 0.93x |
| `bessel_k1e` | x ∈ [0, 30] | 128 | 40.7 | 43.0 | 0.95x |
| `bessel_k1e` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 59.0 | 63.9 | 0.92x |

### Integrals of Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `it1j0y0.0` | x ∈ [0, 30] | 128 | 363.2 | 452.3 | 0.80x |
| `it1j0y0.0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 32.7 | 32.4 | 1.01x |
| `it1j0y0.1` | x ∈ [0, 30] | 128 | 362.8 | 445.3 | 0.81x |
| `it1j0y0.1` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 33.8 | 29.3 | 1.15x |
| `it2j0y0.0` | x ∈ [0, 30] | 128 | 375.0 | 519.3 | 0.72x |
| `it2j0y0.0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 37.7 | 51.6 | 0.73x |
| `it2j0y0.1` | x ∈ [0, 30] | 128 | 381.2 | 522.4 | 0.73x |
| `it2j0y0.1` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 36.3 | 49.6 | 0.73x |
| `it1i0k0.0` | x ∈ [0, 30] | 128 | 946.2 | 280.2 | ❗3.38x |
| `it1i0k0.0` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 51.6 | 46.6 | 1.11x |
| `it1i0k0.1` | x ∈ [0, 30] | 128 | 950.2 | 277.9 | ❗3.42x |
| `it1i0k0.1` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 52.5 | 45.8 | 1.15x |
| `it2i0k0.0` | x ∈ [0, 30] | 128 | 3769.6 | 371.4 | ❗10.15x |
| `it2i0k0.0` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 80.6 | 52.3 | 1.54x |
| `it2i0k0.1` | x ∈ [0, 30] | 128 | 3754.8 | 377.3 | ❗9.95x |
| `it2i0k0.1` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 40.2 | 48.4 | 0.83x |
| `besselpoly` | a, λ, v ∈ [0, 10] | 128 | 1312.5 | 1188.4 | 1.10x |

### Derivatives of Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bessel_j_prime` | v ∈ [0, 20]<br>x ∈ [0, 50]<br>n ∈ {1, …, 3} | 128 | 5458.7 | — | — |
| `bessel_j_prime#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 9523.1 | — | — |
| `bessel_y_prime` | v ∈ [0, 20]<br>x ∈ [0, 50]<br>n ∈ {1, …, 3} | 128 | 6268.9 | — | — |
| `bessel_y_prime#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 12288.0 | — | — |
| `bessel_i_prime` | v ∈ [0, 20]<br>x ∈ [0, 50]<br>n ∈ {1, …, 3} | 128 | 1772.8 | — | — |
| `bessel_i_prime#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 6890.3 | — | — |
| `bessel_k_prime` | v ∈ [0, 20]<br>x ∈ [0, 50]<br>n ∈ {1, …, 3} | 128 | 1877.8 | — | — |
| `bessel_k_prime#c` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 4609.5 | — | — |
| `hankel_1_prime` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 4798.2 | — | — |
| `hankel_2_prime` | v ∈ [−20, 20]<br>Re z, Im z ∈ [−50, 50]<br>n ∈ {1, …, 3} | 128 | 4744.0 | — | — |

### Spherical Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `sph_bessel_j` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 1289.2 | 568.7 | ❗2.27x |
| `sph_bessel_j` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 95.5 | 34.5 | ❗2.77x |
| `sph_bessel_j#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 1502.6 | 1408.5 | 1.07x |
| `sph_bessel_j#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 172.2 | 165.8 | 1.04x |
| `sph_bessel_j_prime` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 2300.0 | 1162.1 | 1.98x |
| `sph_bessel_j_prime` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 207.0 | 39.1 | ❗5.29x |
| `sph_bessel_j_prime#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 3312.7 | 3019.4 | 1.10x |
| `sph_bessel_j_prime#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 229.0 | 164.0 | 1.40x |
| `sph_bessel_y` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 188.1 | 184.9 | 1.02x |
| `sph_bessel_y` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 41.8 | 36.8 | 1.13x |
| `sph_bessel_y#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 2852.5 | 2879.4 | 0.99x |
| `sph_bessel_y#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 3781.6 | 703.0 | ❗5.38x |
| `sph_bessel_y_prime` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 381.9 | 382.4 | 1.00x |
| `sph_bessel_y_prime` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 62.8 | 57.1 | 1.10x |
| `sph_bessel_y_prime#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 5929.6 | 6057.2 | 0.98x |
| `sph_bessel_y_prime#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 11152.6 | 1341.6 | ❗8.31x |
| `sph_bessel_i` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 411.6 | 376.8 | 1.09x |
| `sph_bessel_i` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 58.7 | 42.5 | 1.38x |
| `sph_bessel_i#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 1489.4 | 1400.7 | 1.06x |
| `sph_bessel_i#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log) | 128 | 207.9 | 207.8 | 1.00x |
| `sph_bessel_i_prime` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 831.5 | 776.6 | 1.07x |
| `sph_bessel_i_prime` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 83.3 | 47.2 | 1.76x |
| `sph_bessel_i_prime#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 2978.0 | 2876.2 | 1.04x |
| `sph_bessel_i_prime#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log) | 128 | 239.9 | 198.0 | 1.21x |
| `sph_bessel_k` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 422.3 | 378.9 | 1.11x |
| `sph_bessel_k` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 828.3 | 602.2 | 1.38x |
| `sph_bessel_k#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 1314.7 | 1305.3 | 1.01x |
| `sph_bessel_k#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log) | 128 | 3733.0 | 558.5 | ❗6.68x |
| `sph_bessel_k_prime` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 832.6 | 744.3 | 1.12x |
| `sph_bessel_k_prime` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 1717.8 | 1169.0 | 1.47x |
| `sph_bessel_k_prime#c` | n ∈ {0, …, 50}<br>Re z, Im z ∈ [−50, 50] | 128 | 2842.8 | 2751.5 | 1.03x |
| `sph_bessel_k_prime#c` | n ∈ {0, …, 100}<br>Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10⁴] (log) | 128 | 10127.8 | 1190.2 | ❗8.51x |

### Riccati-Bessel functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `riccati_j.0` | n ∈ {0, …, 100}<br>x ∈ [0, 50] | 128 | 1708.4 | 1646.2 | 1.04x |
| `riccati_j.0` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 2619.0 | 959.7 | ❗2.73x |
| `riccati_j.1` | n ∈ {0, …, 100}<br>x ∈ [0, 50] | 128 | 1684.0 | 1640.4 | 1.03x |
| `riccati_j.1` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 2748.9 | 1085.0 | ❗2.53x |
| `riccati_y.0` | n ∈ {0, …, 100}<br>x ∈ [0, 50] | 128 | 1286.5 | 599.4 | ❗2.15x |
| `riccati_y.0` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 1283.8 | 353.5 | ❗3.63x |
| `riccati_y.1` | n ∈ {0, …, 100}<br>x ∈ [0, 50] | 128 | 1323.2 | 569.7 | ❗2.32x |
| `riccati_y.1` | n ∈ {0, …, 100}<br>x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 1283.9 | 369.9 | ❗3.47x |

## Struve functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `struve_h` | v ∈ [0, 10]<br>x ∈ [0, 50] | 128 | 4522.6 | 5731.6 | 0.79x |
| `struve_h` | v ∈ [−50, 50]<br>x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 979.4 | 457.4 | ❗2.14x |
| `struve_l` | v ∈ −k − ½ ± [10⁻¹², 10⁻³] (log)<br>k ∈ {0, …, 20}<br>x ∈ [0, 100] | 128 | 1527.5 | 1701.0 | 0.90x |
| `itstruve0` | x ∈ [0, 30] | 128 | 202.4 | 317.4 | 0.64x |
| `itstruve0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 19.7 | 18.8 | 1.05x |
| `it2struve0` | x ∈ [0, 30] | 128 | 266.6 | 536.3 | 0.50x |
| `it2struve0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 54.2 | 36.5 | 1.48x |
| `itmodstruve0` | x ∈ [0, 30] | 128 | 266.2 | 213.1 | 1.25x |
| `itmodstruve0` | x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 27.3 | 19.3 | 1.41x |

## Raw statistical functions

### Binomial distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bdtr` | n ∈ {1, …, 1000} (log)<br>k ∈ {0, …, n}<br>p ∈ [0, 1] | 128 | 179.0 | 121.7 | 1.47x |
| `bdtr` | n ∈ [1000, 2e9]<br>p ∈ [10⁻⁶, 1] (log)<br>k ∈ np ± 6σ | 128 | 401.1 | 1287.1 | 0.31x |
| `bdtrc` | n ∈ {1, …, 1000} (log)<br>k ∈ {0, …, n}<br>p ∈ [0, 1] | 128 | 182.5 | 125.4 | 1.46x |
| `bdtrc` | n ∈ [1000, 2e9]<br>p ∈ [10⁻⁶, 1] (log)<br>k ∈ np ± 6σ | 128 | 405.8 | 1346.7 | 0.30x |
| `bdtri` | n ∈ {1, …, 1000} (log)<br>k ∈ {0, …, n − 1}<br>y ∈ [0, 1] | 128 | 1373.8 | 1047.0 | 1.31x |
| `bdtrik` | y ∈ [0, 1]<br>n ∈ [1, 1000] (log)<br>p ∈ [0, 1] | 128 | 11261.1 | — | — |
| `bdtrin` | k ∈ [0.01, 1000] (log)<br>y, p ∈ [0, 1] | 128 | 5968.1 | — | — |

### Beta distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `btdtria` | p ∈ [0, 1]<br>b ∈ [0.01, 100] (log)<br>x ∈ [0, 1] | 128 | 5256.9 | — | — |
| `btdtrib` | a ∈ [0.01, 100] (log)<br>p, x ∈ [0, 1] | 128 | 5332.7 | — | — |

### F distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `fdtr` | a, b ∈ [10⁻³, 10⁶] (log)<br>x ∈ [10⁻³⁰, 10³⁰] (log) | 128 | 816.4 | 122.1 | ❗6.69x |
| `fdtrc` | a, b ∈ [10⁻³, 10⁶] (log)<br>x ∈ [10⁻³⁰, 10³⁰] (log) | 128 | 887.4 | 124.3 | ❗7.14x |
| `fdtri` | a, b ∈ [10⁻³, 1000] (log)<br>y ∈ [0, 1] | 128 | 8045.6 | 4120.9 | 1.95x |
| `fdtridfd` | a, b ∈ [0.01, 1000] (log)<br>x ∈ [1, 1000] (log)<br>p = fdtr(a, b, x) | 128 | 18694.1 | — | — |

### Noncentral F distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `ncfdtr` | a, b ∈ [0.01, 1000] (log)<br>nc, x ∈ [10⁻³, 1000] (log) | 128 | 2001.2 | — | — |
| `ncfdtri` | a, b ∈ [0.01, 1000] (log)<br>nc ∈ [10⁻³, 1000] (log)<br>p ∈ [0, 1] | 128 | 83937.6 | — | — |
| `ncfdtridfd` | a, b ∈ [0.01, 1000] (log)<br>nc ∈ [10⁻³, 100] (log)<br>x ∈ [1, 1000] (log)<br>x ≥ 1 + nc/a<br>p = ncfdtr(a, b, nc, x) | 128 | 27937.9 | — | — |
| `ncfdtridfn` | a, b ∈ [0.01, 1000] (log)<br>nc ∈ [10⁻³, 100] (log)<br>x ∈ [0.01, 100] (log)<br>p = ncfdtr(a, b, nc, x) | 128 | 38959.3 | — | — |
| `ncfdtrinc` | a, b ∈ [0.01, 1000] (log)<br>nc ∈ [10⁻³, 100] (log)<br>x ∈ [0.01, 100] (log)<br>p = ncfdtr(a, b, nc, x) | 128 | 19622.5 | — | — |

### Gamma distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `gdtr` | a, b, x ∈ [10⁻³, 1000] (log) | 128 | 123.2 | 62.3 | 1.98x |
| `gdtr` | a ∈ [10⁻⁵, 10⁵] (log)<br>b ∈ [10, 10⁸] (log)<br>ax ∈ b ± 6√b | 128 | 408.0 | 366.2 | 1.11x |
| `gdtrc` | a, b, x ∈ [10⁻³, 1000] (log) | 128 | 135.3 | 503.1 | 0.27x |
| `gdtrc` | a ∈ [10⁻⁵, 10⁵] (log)<br>b ∈ [10, 10⁸] (log)<br>ax ∈ b ± 6√b | 128 | 419.1 | 378.2 | 1.11x |
| `gdtria` | p ∈ [0, 1]<br>b, x ∈ [0.01, 100] (log) | 128 | 935.7 | 882.8 | 1.06x |
| `gdtrib` | a ∈ [0.01, 100] (log)<br>p ∈ [0, 1]<br>x ∈ [0.01, 100] (log) | 128 | 2336.6 | 5853.5 | 0.40x |
| `gdtrix` | a, b ∈ [0.01, 100] (log)<br>p ∈ [0, 1] | 128 | 933.6 | 1018.2 | 0.92x |

### Generalized hyperbolic distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `genhyperbolic_pdf` | x ∈ [−10, 10]<br>p ∈ [−5, 5]<br>a ∈ [0.01, 100] (log)<br>b ∈ a [−0.99, 0.99] | 128 | 1152.6 | 995.4 | 1.16x |
| `genhyperbolic_logpdf` | x ∈ [−10, 10]<br>p ∈ [−5, 5]<br>a ∈ [0.01, 100] (log)<br>b ∈ a [−0.99, 0.99] | 128 | 1129.6 | 973.8 | 1.16x |

### Generalized inverse Gaussian distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `geninvgauss_pdf` | x ∈ [10⁻³, 1000] (log)<br>p ∈ [−10, 10]<br>b ∈ [10⁻³, 1000] (log) | 128 | 572.6 | 550.4 | 1.04x |
| `geninvgauss_logpdf` | x ∈ [10⁻³, 1000] (log)<br>p ∈ [−10, 10]<br>b ∈ [10⁻³, 1000] (log) | 128 | 584.2 | 502.6 | 1.16x |

### Negative binomial distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `nbdtr` | k ∈ {0, …, 1000}<br>n ∈ {1, …, 1000}<br>p ∈ [0, 1] | 128 | 345.8 | 157.4 | ❗2.20x |
| `nbdtr` | k, n ∈ {1, …, 2e9} (log)<br>p ∈ [10⁻³⁰⁰, 1] (log) | 128 | 227.8 | 60.4 | ❗3.77x |
| `nbdtrc` | k ∈ {0, …, 1000}<br>n ∈ {1, …, 1000}<br>p ∈ [0, 1] | 128 | 357.0 | 170.0 | ❗2.10x |
| `nbdtrc` | k, n ∈ {1, …, 2e9} (log)<br>p ∈ [10⁻³⁰⁰, 1] (log) | 128 | 256.3 | 8.9 | ❗28.92x |
| `nbdtri` | k ∈ {0, …, 1000}<br>n ∈ {1, …, 1000}<br>y ∈ [0, 1] | 128 | 2415.7 | 1548.0 | 1.56x |
| `nbdtrik` | y ∈ [0, 1]<br>n ∈ [0.01, 1000] (log)<br>p ∈ [0, 1] | 128 | 39165.2 | — | — |
| `nbdtrin` | k ∈ [0.01, 1000] (log)<br>y, p ∈ [0, 1] | 128 | 5564.8 | — | — |

### Normal distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `ndtr` | x ∈ [−10, 10] | 128 | 23.2 | 17.8 | 1.30x |
| `ndtr` | x ∈ ±⁠[10⁻³⁰⁰, 38] (log) | 128 | 46.5 | 20.0 | ❗2.32x |
| `ndtr#c` | Re z, Im z ∈ [−20, 20] | 128 | 146.0 | 180.4 | 0.81x |
| `ndtri` | p ∈ [0, 1] | 128 | 22.6 | 15.9 | 1.42x |
| `ndtri` | p ∈ [10⁻³⁰⁰, 0.5] (log) | 128 | 43.1 | 36.2 | 1.19x |
| `log_ndtr` | x ∈ [−20, 6] | 128 | 27.7 | 21.0 | 1.32x |
| `log_ndtr` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁰] (log) | 128 | 61.3 | 31.7 | 1.93x |
| `log_ndtr#c` | Re z, Im z ∈ [−20, 20] | 128 | 244.6 | 296.6 | 0.82x |
| `ndtri_exp` | y ∈ [−20, 0] | 128 | 27.6 | 20.6 | 1.34x |
| `ndtri_exp` | y ∈ −⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 39.8 | 31.9 | 1.25x |
| `nrdtrimn` | p ∈ [0, 1]<br>std ∈ [10⁻³, 1000] (log)<br>x ∈ [−10, 10] | 128 | 22.8 | 19.5 | 1.17x |
| `nrdtrisd` | mean ∈ [−10, 10]<br>p ∈ [0, 1]<br>x ∈ [−10, 10] | 128 | 23.5 | 18.9 | 1.25x |

### Poisson distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `pdtr` | k ∈ {0, …, 100}<br>m ∈ [0, 100] | 128 | 165.1 | 127.8 | 1.29x |
| `pdtr` | m ∈ [10, 10⁹] (log)<br>k ∈ m ± 6√m | 128 | 452.5 | 410.2 | 1.10x |
| `pdtrc` | k ∈ {0, …, 100}<br>m ∈ [0, 100] | 128 | 176.4 | 130.1 | 1.36x |
| `pdtrc` | m ∈ [10, 10⁹] (log)<br>k ∈ m ± 6√m | 128 | 446.8 | 403.4 | 1.11x |
| `pdtri` | k ∈ {0, …, 100}<br>y ∈ [0, 1] | 128 | 1234.6 | 872.4 | 1.42x |
| `pdtrik` | p ∈ [0, 1]<br>m ∈ [0.01, 10⁴] (log) | 128 | 10019.6 | — | — |

### Student's t distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `stdtr` | ν ∈ [10⁻³, 1000] (log)<br>t ∈ [−10, 10] | 128 | 407.7 | — | — |
| `stdtr` | ν ∈ [10⁻³, 10¹²] (log)<br>t ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 112.2 | — | — |
| `stdtri` | ν ∈ [10⁻³, 1000] (log)<br>p ∈ [0, 1] | 128 | 10056.3 | — | — |
| `stdtri` | ν ∈ [1000, 10²⁰] (log)<br>p ∈ [0, 1] | 128 | 3762.5 | — | — |
| `stdtri` | ν ∈ [1, 10²⁰] (log)<br>p ∈ [10⁻³²³, 10⁻¹⁰] (log) | 128 | 19997.2 | — | — |
| `stdtridf` | ν ∈ [0.01, 1000] (log)<br>t ∈ ±⁠[0.01, 10] (log)<br>p = stdtr(ν, t) | 128 | 4903.6 | — | — |

### Noncentral t distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `nctdtr` | ν ∈ [0.01, 1000] (log)<br>nc ∈ [−10, 10]<br>t ∈ [−20, 20] | 128 | 126493.3 | — | — |
| `nctdtr` | ν ∈ [0.01, 1000] (log)<br>nc ∈ [0, 10]<br>t ∈ [−20, 0] | 128 | 31038.6 | — | — |
| `nctdtrit` | ν ∈ [0.01, 1000] (log)<br>nc ∈ [−10, 10]<br>p ∈ [0, 1] | 128 | 1357501.1 | — | — |
| `nctdtridf` | ν ∈ [0.01, 1000] (log)<br>nc ∈ [−10, 10]<br>t ∈ [−20, 20]<br>p = nctdtr(ν, nc, t) | 128 | 58994.3 | — | — |
| `nctdtrinc` | ν ∈ [0.01, 1000] (log)<br>p ∈ [0, 1]<br>t ∈ [−20, 20] | 128 | 20199.4 | — | — |

### Chi square distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `chdtr` | v, x ∈ [10⁻³, 1000] (log) | 128 | 139.3 | 80.4 | 1.73x |
| `chdtr` | v ∈ [10, 10⁸] (log)<br>x ∈ v ± 6√(2v) | 128 | 398.6 | 347.3 | 1.15x |
| `chdtrc` | v, x ∈ [10⁻³, 1000] (log) | 128 | 130.2 | 660.3 | 0.20x |
| `chdtrc` | v ∈ [10, 10⁸] (log)<br>x ∈ v ± 6√(2v) | 128 | 385.1 | 345.1 | 1.12x |
| `chdtri` | v ∈ [10⁻³, 1000] (log)<br>y ∈ [0, 1] | 128 | 914.9 | 1932.1 | 0.47x |
| `chdtriv` | p ∈ [0, 1]<br>x ∈ [10⁻³, 1000] (log) | 128 | 2245.4 | — | — |

### Noncentral chi square distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `chndtr` | x, v, nc ∈ [10⁻³, 1000] (log) | 128 | 865.5 | — | — |
| `chndtr` | v ∈ [10⁻³, 10⁴]<br>nc ∈ [1, 10⁴] (log)<br>x ∈ μ ± 10σ (x > 0) | 128 | 2288.5 | — | — |
| `chndtri` | p ∈ [0, 1]<br>v, nc ∈ [10⁻³, 1000] (log) | 128 | 24221.6 | — | — |
| `chndtridf` | x ∈ [10⁻³, 1000]<br>nc ∈ [10⁻³, 30] (log)<br>p ∈ [0, e^(−nc/2)] | 128 | 9171.1 | — | — |
| `chndtrinc` | x, v ∈ [10⁻³, 1000] (log)<br>p ∈ (0, chdtr(v, x)] | 128 | 13199.8 | — | — |

### Kolmogorov distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `kolmogorov` | x ∈ [0, 3] | 128 | 49.1 | 49.0 | 1.00x |
| `kolmogorov` | x ∈ [10⁻³, 30] (log) | 128 | 36.1 | 28.3 | 1.28x |
| `kolmogc` | x ∈ [0, 3] | 128 | 48.4 | 41.4 | 1.17x |
| `kolmogc` | x ∈ [10⁻³, 30] (log) | 128 | 37.4 | 29.9 | 1.25x |
| `kolmogp` | x ∈ [0, 3] | 128 | 47.5 | 49.7 | 0.96x |
| `kolmogp` | x ∈ [10⁻³, 30] (log) | 128 | 41.0 | 37.7 | 1.09x |
| `kolmogi` | q ∈ [0, 1] | 128 | 363.6 | 353.2 | 1.03x |
| `kolmogi` | q ∈ [10⁻³⁰⁰, 1] (log) | 128 | 142.8 | 157.2 | 0.91x |
| `kolmogci` | p ∈ [0, 1] | 128 | 342.4 | 354.8 | 0.97x |
| `kolmogci` | p ∈ [10⁻³⁰⁰, 1] (log) | 128 | 394.2 | 388.6 | 1.01x |

### Kolmogorov-Smirnov distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `smirnov` | n ∈ {1, …, 1000} (log)<br>x ∈ [0, 1] | 128 | 20853.5 | 41242.7 | 0.51x |
| `smirnov` | n ∈ {1, …, 1000} (log)<br>x ∈ [10⁻³⁰⁰, 1] (log) | 128 | 54.6 | 67.6 | 0.81x |
| `smirnovc` | n ∈ {1, …, 1000} (log)<br>x ∈ [0, 1] | 128 | 22109.5 | 44540.7 | 0.50x |
| `smirnovc` | n ∈ {1, …, 1000} (log)<br>x ∈ [10⁻³⁰⁰, 1] (log) | 128 | 287.5 | 521.1 | 0.55x |
| `smirnovp` | n ∈ {1, …, 1000} (log)<br>x ∈ [0, 1] | 128 | 20405.9 | 40290.3 | 0.51x |
| `smirnovp` | n ∈ {1, …, 1000} (log)<br>x ∈ [10⁻³⁰⁰, 1] (log) | 128 | 90.9 | 139.9 | 0.65x |
| `smirnovi` | n ∈ {1, …, 1000} (log)<br>q ∈ [0, 1] | 128 | 161594.8 | 324813.6 | 0.50x |
| `smirnovci` | n ∈ {1, …, 1000} (log)<br>p ∈ [0, 1] | 128 | 174480.7 | 316260.4 | 0.55x |

### Box-Cox transformation

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `boxcox` | x ∈ [10⁻³, 1000] (log)<br>λ ∈ [−5, 5] | 128 | 26.8 | 34.4 | 0.78x |
| `boxcox` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>λ ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 14.3 | 10.0 | 1.44x |
| `boxcox1p` | x ∈ [−1, 10]<br>λ ∈ [−5, 5] | 128 | 34.2 | 35.3 | 0.97x |
| `boxcox1p` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>λ ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 14.4 | 11.6 | 1.24x |
| `inv_boxcox` | y, λ ∈ [−1, 1] | 128 | 20.5 | 21.3 | 0.96x |
| `inv_boxcox` | y ∈ ±⁠[10⁻³⁰⁰, 10] (log)<br>λ ∈ ±⁠[10⁻³⁰⁰, 0.1] (log) | 128 | 28.7 | 24.9 | 1.15x |
| `inv_boxcox1p` | y, λ ∈ [−1, 1] | 128 | 22.7 | 22.0 | 1.03x |
| `inv_boxcox1p` | y ∈ ±⁠[10⁻³⁰⁰, 10] (log)<br>λ ∈ ±⁠[10⁻³⁰⁰, 0.1] (log) | 128 | 18.2 | 15.2 | 1.19x |

### Sigmoidal functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `logit` | p ∈ [0, 1] | 128 | 15.7 | 12.6 | 1.25x |
| `logit` | p ∈ [10⁻³⁰⁰, 0.5] (log) | 128 | 13.7 | 9.2 | 1.49x |
| `expit` | x ∈ [−10, 10] | 128 | 14.3 | 8.8 | 1.62x |
| `expit` | x ∈ ±⁠[10⁻³⁰⁰, 750] (log) | 128 | 13.3 | 9.7 | 1.37x |
| `log_expit` | x ∈ [−20, 20] | 128 | 18.9 | 17.2 | 1.10x |
| `log_expit` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 19.4 | 20.1 | 0.96x |

### Cramér-von Mises

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `cdf_cvm_inf` | x ∈ [0, 2] | 128 | 2948.2 | 1773.6 | 1.66x |
| `cdf_cvm_inf` | x ∈ [10⁻³, 100] (log) | 128 | 1538.1 | 1033.6 | 1.49x |
| `cdf_cvm` | x ∈ [0, 2]<br>n ∈ {1, …, 1000} | 128 | 32802.3 | 21593.0 | 1.52x |
| `cdf_cvm` | x ∈ [10⁻³, 100] (log)<br>n ∈ {1, …, 1000} | 128 | 18691.7 | 29364.1 | 0.64x |

### Multivariate normal distribution

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `bivariate_normal_cdf` | h, k ∈ [−10, 10]<br>r ∈ [−1, 1] | 128 | 362.6 | 294.6 | 1.23x |
| `trivariate_normal_cdf` | h₁, h₂, h₃ ∈ [−3, 3]<br>r₁₂, r₁₃ ∈ [−0.9, 0.9]<br>r₂₃ ∈ r₁₂r₁₃<br>± 0.9√((1 − r₁₂²)(1 − r₁₃²)) | 128 | 5981.1 | 5141.9 | 1.16x |

### Miscellaneous

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `tukeylambdacdf` | x ∈ [−5, 5]<br>λ ∈ [−2, 2] | 128 | 2269.3 | 1942.8 | 1.17x |
| `von_mises_cdf` | k ∈ [0, 10]<br>x ∈ [−π, π] | 128 | 473.6 | 183.6 | ❗2.58x |
| `von_mises_cdf` | k ∈ [10⁻³, 10⁵] (log)<br>x ∈ [−π, π] | 128 | 331.5 | 120.0 | ❗2.76x |
| `cosine_cdf` | x ∈ [−π, π] | 128 | 17.4 | 9.8 | 1.78x |
| `cosine_invcdf` | p ∈ [0, 1] | 128 | 39.2 | 35.6 | 1.10x |
| `cosine_invcdf` | p ∈ [10⁻³⁰⁰, 0.5] (log) | 128 | 13.2 | 7.6 | 1.74x |
| `owens_t` | h, a ∈ [−5, 5] | 128 | 185.4 | 166.9 | 1.11x |
| `owens_t` | h ∈ ±⁠[10⁻⁵, 40] (log)<br>a ∈ ±⁠[10⁻⁵, 1000] (log) | 128 | 67.4 | 63.5 | 1.06x |

## Information Theory functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `entr` | x ∈ [0, 2] | 128 | 13.9 | 10.1 | 1.38x |
| `entr` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 14.4 | 9.8 | 1.47x |
| `rel_entr` | x, y ∈ [10⁻³, 1000] (log) | 128 | 14.9 | 10.9 | 1.38x |
| `rel_entr` | x, y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 17.0 | 13.2 | 1.29x |
| `kl_div` | x, y ∈ [10⁻³, 1000] (log) | 128 | 22.7 | 18.7 | 1.21x |
| `kl_div` | x, y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 19.1 | 15.9 | 1.20x |
| `huber` | δ ∈ [0, 5]<br>r ∈ [−10, 10] | 128 | 10.1 | 2.7 | ❗3.68x |
| `pseudo_huber` | δ ∈ [0, 5]<br>r ∈ [−10, 10] | 128 | 11.1 | 6.6 | 1.70x |
| `pseudo_huber` | δ ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>r ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 18.5 | 12.5 | 1.48x |

## Gamma and related functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `gamma` | x ∈ [−30, 30] | 128 | 41.4 | 37.6 | 1.10x |
| `gamma` | x ∈ [−170, 171.6] | 128 | 48.9 | 51.2 | 0.95x |
| `gamma` | x ∈ [10⁻³⁰⁰, 171] (log) | 128 | 12.7 | 7.9 | 1.61x |
| `gamma#c` | Re z, Im z ∈ [−20, 20] | 128 | 173.1 | 161.0 | 1.08x |
| `gammaln` | x ∈ [−30, 30] | 128 | 52.5 | 48.6 | 1.08x |
| `gammaln` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 18.3 | 16.9 | 1.09x |
| `rgamma` | x ∈ [−30, 30] | 128 | 53.2 | 43.3 | 1.23x |
| `rgamma` | x ∈ [−200, 200] | 128 | 53.2 | 49.0 | 1.08x |
| `rgamma#c` | Re z, Im z ∈ [−20, 20] | 128 | 185.8 | 164.4 | 1.13x |
| `digamma` | x ∈ [−30, 30] | 128 | 166.1 | 59.5 | ❗2.79x |
| `digamma` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 18.9 | 11.9 | 1.58x |
| `digamma#c` | Re z, Im z ∈ [−20, 20] | 128 | 309.4 | 308.8 | 1.00x |
| `digammainv` | y ∈ [−10, 10] | 128 | 1396.2 | 1407.8 | 0.99x |
| `digammainv` | y ∈ [−1000, 700] | 128 | 599.2 | 563.7 | 1.06x |
| `trigamma` | x ∈ [−30, 30] | 128 | 24.8 | 19.9 | 1.25x |
| `trigamma` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 26.9 | 25.1 | 1.07x |
| `trigamma#c` | Re z, Im z ∈ [−20, 20] | 128 | 148.9 | 112.5 | 1.32x |
| `beta` | a, b ∈ [0, 20] | 128 | 92.0 | 53.5 | 1.72x |
| `beta` | a, b ∈ [10⁻³⁰⁰, 170] (log) | 128 | 22.3 | 43.4 | 0.51x |
| `beta` | a ∈ ±⁠[10⁻³, 10⁶] (log)<br>b ∈ [10⁻³, 10⁶] (log) | 128 | 197.4 | 77.7 | ❗2.54x |
| `betaln` | a, b ∈ [0, 20] | 128 | 109.3 | 62.6 | 1.75x |
| `betaln` | a, b ∈ [10⁻³⁰⁰, 170] (log) | 128 | 30.2 | 54.4 | 0.55x |
| `betaln` | a ∈ ±⁠[10⁻³, 10⁶] (log)<br>b ∈ [10⁻³, 10⁶] (log) | 128 | 239.8 | 80.3 | ❗2.99x |
| `pow_rising` | a ∈ [0, 10]<br>m ∈ [−10, 10] | 128 | 248.5 | 57.5 | ❗4.32x |
| `pow_rising` | a ∈ [10⁻³, 100] (log)<br>m ∈ ±⁠[10⁻³, 100] (log) | 128 | 226.4 | 81.1 | ❗2.79x |
| `pow_rising` | a ∈ ±⁠[10⁻³, 10⁶] (log)<br>m ∈ ±⁠[10⁻³, 100] (log) | 128 | 258.4 | 114.9 | ❗2.25x |
| `loggamma` | x ∈ [0, 30] | 128 | 20.8 | 18.6 | 1.12x |
| `loggamma` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 19.0 | 17.5 | 1.08x |
| `loggamma#c` | Re z, Im z ∈ [−20, 20] | 128 | 154.3 | 135.3 | 1.14x |
| `gammasgn` | x ∈ [−200, 200] | 128 | 11.5 | 3.6 | ❗3.24x |
| `lgam1p` | x ∈ [−0.9, 3] | 128 | 46.4 | 2357.5 | 0.02x |
| `lgam1p` | x ∈ ±⁠[10⁻³⁰⁰, 0.5] (log) | 128 | 22.1 | 332.6 | 0.07x |
| `polygamma` | n ∈ {1, …, 10}<br>x ∈ [−10, 10] | 128 | 645.9 | — | — |
| `polygamma` | n ∈ {1, …, 50}<br>x ∈ [10⁻³, 10⁵] (log) | 128 | 270.1 | — | — |
| `multigammaln` | d ∈ {1, …, 20}<br>a ∈ (d − 1)/2 + [10⁻³, 1000] (log) | 128 | 192.5 | — | — |
| `pow_falling` | x ∈ [0, 10]<br>m ∈ [−10, 10] | 128 | 285.8 | — | — |
| `pow_falling` | x ∈ [10⁻³, 100] (log)<br>m ∈ ±⁠[10⁻³, 100] (log) | 128 | 265.5 | — | — |
| `gammainc` | a ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 134.8 | 87.4 | 1.54x |
| `gammainc` | a, x ∈ [10⁻³⁰⁰, 10⁵] (log) | 128 | 127.5 | 354.3 | 0.36x |
| `gammainc` | a ∈ [10, 10⁸] (log)<br>x ∈ a ± 6√a | 128 | 412.6 | 370.0 | 1.12x |
| `gammaincc` | a ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 128.0 | 85.3 | 1.50x |
| `gammaincc` | a, x ∈ [10⁻³⁰⁰, 10⁵] (log) | 128 | 98.2 | 384.8 | 0.26x |
| `gammaincc` | a ∈ [10, 10⁸] (log)<br>x ∈ a ± 6√a | 128 | 408.1 | 363.2 | 1.12x |
| `log_gammainc` | a ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 262.1 | — | — |
| `log_gammainc` | a, x ∈ [10⁻³⁰⁰, 10⁵] (log) | 128 | 239.8 | — | — |
| `log_gammainc` | a ∈ [10, 10⁸] (log)<br>x ∈ a ± 6√a | 128 | 512.9 | — | — |
| `log_gammaincc` | a ∈ [0, 20]<br>x ∈ [0, 50] | 128 | 175.8 | — | — |
| `log_gammaincc` | a, x ∈ [10⁻³⁰⁰, 10⁵] (log) | 128 | 128.2 | — | — |
| `log_gammaincc` | a ∈ [10, 10⁸] (log)<br>x ∈ a ± 6√a | 128 | 869.2 | — | — |
| `betainc` | a, b ∈ [0, 10]<br>x ∈ [0, 1] | 128 | 250.6 | 169.4 | 1.48x |
| `betainc` | a, b ∈ [10⁻⁵, 1000] (log)<br>x ∈ [0, 1] | 128 | 554.6 | 337.9 | 1.64x |
| `betainc` | a, b ∈ [100, 10⁸] (log)<br>x ∈ μ ± 6σ | 128 | 557.6 | 1381.1 | 0.40x |
| `betaincc` | a, b ∈ [0, 10]<br>x ∈ [0, 1] | 128 | 265.2 | — | — |
| `betaincc` | a, b ∈ [10⁻⁵, 1000] (log)<br>x ∈ [0, 1] | 128 | 518.3 | — | — |
| `betaincc` | a, b ∈ [100, 10⁸] (log)<br>x ∈ μ ± 6σ | 128 | 520.4 | — | — |
| `gammaincinv` | a ∈ [0, 20]<br>p ∈ [0, 1] | 128 | 1085.7 | 596.1 | 1.82x |
| `gammaincinv` | a ∈ [10⁻³, 10⁵] (log)<br>p ∈ [10⁻³⁰⁰, 1] (log) | 128 | 1004.5 | 783.6 | 1.28x |
| `gammainccinv` | a ∈ [0, 20]<br>q ∈ [0, 1] | 128 | 1070.9 | 705.0 | 1.52x |
| `gammainccinv` | a ∈ [10⁻³, 10⁵] (log)<br>q ∈ [10⁻³⁰⁰, 1] (log) | 128 | 849.3 | 486.1 | 1.75x |
| `betaincinv` | a, b ∈ [0, 10]<br>y ∈ [0, 1] | 128 | 2527.3 | 1708.9 | 1.48x |
| `betaincinv` | a, b ∈ [10⁻³, 1000] (log)<br>y ∈ [10⁻³⁰⁰, 1] (log) | 128 | 13668.0 | 9080.8 | 1.51x |
| `betainccinv` | a, b ∈ [0, 10]<br>y ∈ [0, 1] | 128 | 3172.5 | — | — |
| `betainccinv` | a, b ∈ [10⁻³, 1000] (log)<br>y ∈ [10⁻³⁰⁰, 1] (log) | 128 | 14166.5 | — | — |

## Error function and Fresnel integrals

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `erf` | x ∈ [−6, 6] | 128 | 19.8 | 16.1 | 1.23x |
| `erf` | x ∈ ±⁠[10⁻³⁰⁰, 10] (log) | 128 | 24.9 | 18.0 | 1.38x |
| `erf#c` | Re z, Im z ∈ [−10, 10] | 128 | 158.6 | 199.4 | 0.80x |
| `erfc` | x ∈ [−6, 27] | 128 | 22.3 | 13.3 | 1.68x |
| `erfc` | x ∈ ±⁠[10⁻³⁰⁰, 27] (log) | 128 | 26.4 | 19.6 | 1.35x |
| `erfc#c` | Re z, Im z ∈ [−10, 10] | 128 | 170.8 | 195.8 | 0.87x |
| `erfcx` | x ∈ [−26, 26] | 128 | 14.1 | 10.6 | 1.32x |
| `erfcx` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 10.8 | 4.0 | ❗2.74x |
| `erfcx#c` | Re z, Im z ∈ [−10, 10] | 128 | 125.3 | 172.5 | 0.73x |
| `erfinv` | y ∈ [−1, 1] | 128 | 22.2 | 17.9 | 1.24x |
| `erfinv` | y ∈ 1 − [10⁻¹⁶, 1] (log) | 126 | 50.0 | 37.7 | 1.33x |
| `erfcinv` | y ∈ [0, 2] | 128 | 22.4 | 18.6 | 1.20x |
| `erfcinv` | y ∈ [10⁻³⁰⁰, 1] (log) | 128 | 48.6 | 38.7 | 1.25x |
| `erfi` | x ∈ [−6, 6] | 128 | 20.8 | 15.2 | 1.37x |
| `erfi` | x ∈ ±⁠[10⁻³⁰⁰, 26.6] (log) | 128 | 27.1 | 24.9 | 1.09x |
| `erfi#c` | Re z, Im z ∈ [−10, 10] | 128 | 155.7 | 191.2 | 0.81x |
| `dawsn` | x ∈ [−10, 10] | 128 | 14.8 | 7.7 | 1.92x |
| `dawsn` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 14.4 | 7.9 | 1.82x |
| `dawsn#c` | Re z, Im z ∈ [−10, 10] | 128 | 151.4 | 191.0 | 0.79x |
| `voigt_profile` | x ∈ [−10, 10]<br>σ, γ ∈ [0, 5] | 128 | 126.1 | 137.2 | 0.92x |
| `voigt_profile` | x ∈ ±⁠[10⁻³, 1000] (log)<br>σ, γ ∈ [10⁻³, 1000] (log) | 128 | 93.1 | 121.6 | 0.77x |
| `wofz#c` | Re z, Im z ∈ [−10, 10] | 128 | 128.4 | 172.1 | 0.75x |
| `fresnel.0` | x ∈ [−10, 10] | 128 | 53.8 | 53.2 | 1.01x |
| `fresnel.0` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 27.1 | 71.7 | 0.38x |
| `fresnel.0#c` | Re z, Im z ∈ [−10, 10] | 128 | 1588.8 | 646.0 | ❗2.46x |
| `fresnel.1` | x ∈ [−10, 10] | 128 | 54.9 | 55.7 | 0.99x |
| `fresnel.1` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 33.0 | 69.0 | 0.48x |
| `fresnel.1#c` | Re z, Im z ∈ [−10, 10] | 128 | 1678.9 | 1353.8 | 1.24x |
| `modified_fresnel_plus.0` | x ∈ [0, 10] | 128 | 331.5 | 376.0 | 0.88x |
| `modified_fresnel_plus.0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 754.7 | 822.7 | 0.92x |
| `modified_fresnel_plus.1` | x ∈ [0, 10] | 128 | 319.2 | 379.1 | 0.84x |
| `modified_fresnel_plus.1` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 723.3 | 798.3 | 0.91x |
| `modified_fresnel_minus.0` | x ∈ [0, 10] | 128 | 309.3 | 402.0 | 0.77x |
| `modified_fresnel_minus.0` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 727.3 | 851.9 | 0.85x |
| `modified_fresnel_minus.1` | x ∈ [0, 10] | 128 | 332.0 | 418.4 | 0.79x |
| `modified_fresnel_minus.1` | x ∈ [10⁻³⁰⁰, 10⁴] (log) | 128 | 726.5 | 854.6 | 0.85x |
| `erf_zeros` | k ∈ {1, …, 500} | 128 | 6688822.6 | 7355213.2 | 0.91x |
| `fresnel_zeros.0` | k ∈ {1, …, 500} | 128 | 551693.7 | 227283.0 | ❗2.43x |
| `fresnel_zeros.1` | k ∈ {1, …, 500} | 128 | 552731.0 | 243716.1 | ❗2.27x |

## Legendre functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `legendre_p` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 337.3 | 182.4 | 1.85x |
| `legendre_p` | n ∈ {0, …, 30}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 91.9 | 54.7 | 1.68x |
| `legendre_p#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 1189.9 | 1109.1 | 1.07x |
| `legendre_p#c` | n ∈ {0, …, 30}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 348.0 | 313.0 | 1.11x |
| `legendre_p_all` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 361.6 | 186.5 | 1.94x |
| `legendre_p_all` | n ∈ {0, …, 30}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 106.6 | 57.4 | 1.86x |
| `legendre_p_all#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 1264.7 | 1128.7 | 1.12x |
| `legendre_p_all#c` | n ∈ {0, …, 30}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 393.9 | 348.9 | 1.13x |
| `assoc_legendre_p` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>x ∈ [−1, 1] | 128 | 121.8 | 68.2 | 1.78x |
| `assoc_legendre_p#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 587.6 | 428.6 | 1.37x |
| `assoc_legendre_p_all` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>x ∈ [−1, 1] | 128 | 4745.3 | 2509.8 | 1.89x |
| `assoc_legendre_p_all#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 18833.1 | 14498.3 | 1.30x |
| `assoc_legendre_p_norm` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>x ∈ [−1, 1] | 128 | 156.3 | 170.7 | 0.92x |
| `assoc_legendre_p_norm#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 1212.7 | 763.0 | 1.59x |
| `assoc_legendre_p_norm_all` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>x ∈ [−1, 1] | 128 | 6301.7 | 5982.1 | 1.05x |
| `assoc_legendre_p_norm_all#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 36661.1 | 23780.9 | 1.54x |
| `sph_legendre_p` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>θ ∈ [0, π] | 128 | 157.3 | 170.3 | 0.92x |
| `sph_legendre_p#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re θ ∈ [0, π]<br>Im θ ∈ [−2, 2] | 128 | 1252.7 | 866.0 | 1.45x |
| `sph_legendre_p_all` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>θ ∈ [0, π] | 128 | 7066.0 | 6141.9 | 1.15x |
| `sph_legendre_p_all#c` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>Re θ ∈ [0, π]<br>Im θ ∈ [−2, 2] | 128 | 39763.5 | 24513.6 | 1.62x |
| `sph_harm_y` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>θ ∈ [0, π]<br>φ ∈ [0, 2π] | 128 | 180.8 | 206.6 | 0.88x |
| `sph_harm_y_all` | n ∈ {0, …, 50}<br>m ∈ {−n, …, n}<br>θ ∈ [0, π]<br>φ ∈ [0, 2π] | 128 | 29456.9 | 8987.2 | ❗3.28x |
| `pmv` | m ∈ {0, …, 10}<br>v ∈ [−50, 50]<br>x ∈ [−1, 1] | 128 | 1299.6 | 1330.8 | 0.98x |
| `legendre_q_all.0` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 577.3 | 534.1 | 1.08x |
| `legendre_q_all.0` | n ∈ {0, …, 30}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 488.9 | 459.2 | 1.06x |
| `legendre_q_all.0#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 1698.6 | 1297.2 | 1.31x |
| `legendre_q_all.0#c` | n ∈ {0, …, 30}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 1081.7 | 811.2 | 1.33x |
| `legendre_q_all.0#c` | n ∈ {0, …, 30}<br>\|z\| ∈ 1 ± [10⁻¹², 0.01] (log)<br>arg z ∈ [−π, π] | 128 | 913.2 | 550.7 | 1.66x |
| `legendre_q_all.1` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 583.9 | 544.0 | 1.07x |
| `legendre_q_all.1` | n ∈ {0, …, 30}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 558.1 | 529.0 | 1.05x |
| `legendre_q_all.1#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 1630.9 | 1318.2 | 1.24x |
| `legendre_q_all.1#c` | n ∈ {0, …, 30}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 1071.6 | 820.5 | 1.31x |
| `legendre_q_all.1#c` | n ∈ {0, …, 30}<br>\|z\| ∈ 1 ± [10⁻¹², 0.01] (log)<br>arg z ∈ [−π, π] | 128 | 900.8 | 486.4 | 1.85x |
| `assoc_legendre_q_all.0` | n ∈ {0, …, 50}<br>m ∈ {0, …, n}<br>x ∈ [−1, 1] | 128 | 5711.0 | 1560.8 | ❗3.66x |
| `assoc_legendre_q_all.0` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 5257.3 | 1830.1 | ❗2.87x |
| `assoc_legendre_q_all.0#c` | n ∈ {0, …, 50}<br>m ∈ {0, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 29067.0 | 9520.2 | ❗3.05x |
| `assoc_legendre_q_all.0#c` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 9654.3 | 4824.3 | ❗2.00x |
| `assoc_legendre_q_all.0#c` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>\|z\| ∈ 1 ± [10⁻¹², 0.01] (log)<br>arg z ∈ [−π, π] | 128 | 11581.5 | 4892.9 | ❗2.37x |
| `assoc_legendre_q_all.1` | n ∈ {0, …, 50}<br>m ∈ {0, …, n}<br>x ∈ [−1, 1] | 128 | 6236.6 | 1705.0 | ❗3.66x |
| `assoc_legendre_q_all.1` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>x ∈ ±⁠[1, 1000] (log) | 128 | 5188.3 | 1835.3 | ❗2.83x |
| `assoc_legendre_q_all.1#c` | n ∈ {0, …, 50}<br>m ∈ {0, …, n}<br>Re z, Im z ∈ [−1, 1] | 128 | 29497.7 | 9229.0 | ❗3.20x |
| `assoc_legendre_q_all.1#c` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>Re z, Im z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 10212.7 | 5010.3 | ❗2.04x |
| `assoc_legendre_q_all.1#c` | n ∈ {0, …, 30}<br>m ∈ {0, …, n}<br>\|z\| ∈ 1 ± [10⁻¹², 0.01] (log)<br>arg z ∈ [−π, π] | 128 | 12129.8 | 4977.7 | ❗2.44x |

## Orthogonal polynomials

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `eval_jacobi` | n ∈ {0, …, 50}<br>α, β ∈ [−1, 10]<br>x ∈ [−1, 1] | 128 | 298.5 | 291.3 | 1.02x |
| `eval_jacobi` | n ∈ [0, 50]<br>α, β ∈ [−1, 10]<br>x ∈ [−1, 1] | 128 | 16685.9 | 3260.8 | ❗5.12x |
| `eval_jacobi#c` | n ∈ {0, …, 50}<br>α, β ∈ [−1, 10]<br>Re z, Im z ∈ [−1, 1] | 128 | 330.6 | 574.9 | 0.58x |
| `eval_jacobi#c` | n ∈ [0, 50]<br>α, β ∈ [−1, 10]<br>Re z, Im z ∈ [−1, 1] | 128 | 71604.0 | 1817.4 | ❗39.40x |
| `eval_sh_jacobi` | n ∈ {0, …, 50}<br>α, β ∈ [−1, 10]<br>x ∈ [0, 1] | 128 | 324.3 | — | — |
| `eval_sh_jacobi` | n ∈ [0, 50]<br>α, β ∈ [−1, 10]<br>x ∈ [0, 1] | 128 | 11377.2 | — | — |
| `eval_sh_jacobi#c` | n ∈ {0, …, 50}<br>α, β ∈ [−1, 10]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 332.4 | — | — |
| `eval_sh_jacobi#c` | n ∈ [0, 50]<br>α, β ∈ [−1, 10]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 73870.9 | — | — |
| `eval_gengegenbauer` | n ∈ {0, …, 50}<br>p ∈ [1, 10]<br>q ∈ [0.5, 1]<br>x ∈ [0, 1] | 128 | 424.7 | 366.8 | 1.16x |
| `eval_gengegenbauer` | n ∈ [0, 50]<br>p ∈ [1, 10]<br>q ∈ [0.5, 1]<br>x ∈ [0, 1] | 128 | 8331.7 | 3322.9 | ❗2.51x |
| `eval_gengegenbauer#c` | n ∈ {0, …, 50}<br>p ∈ [1, 10]<br>q ∈ [0.5, 1]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 484.0 | 655.4 | 0.74x |
| `eval_gengegenbauer#c` | n ∈ [0, 50]<br>p ∈ [1, 10]<br>q ∈ [0.5, 1]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 55527.2 | 1731.9 | ❗32.06x |
| `eval_gegenbauer` | n ∈ {0, …, 50}<br>α ∈ [−0.5, 10]<br>x ∈ [−1, 1] | 128 | 194.8 | 146.0 | 1.33x |
| `eval_gegenbauer` | n ∈ [0, 50]<br>α ∈ [−0.5, 10]<br>x ∈ [−1, 1] | 128 | 9733.3 | 3756.4 | ❗2.59x |
| `eval_gegenbauer#c` | n ∈ {0, …, 50}<br>α ∈ [−0.5, 10]<br>Re z, Im z ∈ [−1, 1] | 128 | 347.9 | 684.0 | 0.51x |
| `eval_gegenbauer#c` | n ∈ [0, 50]<br>α ∈ [−0.5, 10]<br>Re z, Im z ∈ [−1, 1] | 128 | 73220.0 | 1808.7 | ❗40.48x |
| `eval_chebyshev_t` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 82.7 | 88.0 | 0.94x |
| `eval_chebyshev_t` | n ∈ [0, 100]<br>x ∈ [−1, 1] | 128 | 10159.8 | 4269.1 | ❗2.38x |
| `eval_chebyshev_t#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 380.3 | 1007.2 | 0.38x |
| `eval_chebyshev_t#c` | n ∈ [0, 100]<br>Re z, Im z ∈ [−1, 1] | 128 | 78265.0 | 1959.7 | ❗39.94x |
| `eval_chebyshev_u` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 78.1 | 86.8 | 0.90x |
| `eval_chebyshev_u` | n ∈ [0, 100]<br>x ∈ [−1, 1] | 128 | 11176.1 | 3958.5 | ❗2.82x |
| `eval_chebyshev_u#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 379.7 | 1008.2 | 0.38x |
| `eval_chebyshev_u#c` | n ∈ [0, 100]<br>Re z, Im z ∈ [−1, 1] | 128 | 79423.0 | 1967.4 | ❗40.37x |
| `eval_chebyshev_c` | n ∈ {0, …, 100}<br>x ∈ [−2, 2] | 128 | 80.8 | 88.6 | 0.91x |
| `eval_chebyshev_c` | n ∈ [0, 100]<br>x ∈ [−2, 2] | 128 | 8846.3 | 3882.1 | ❗2.28x |
| `eval_chebyshev_c#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−2, 2] | 128 | 371.6 | 995.2 | 0.37x |
| `eval_chebyshev_c#c` | n ∈ [0, 100]<br>Re z, Im z ∈ [−2, 2] | 128 | 77761.3 | 1898.9 | ❗40.95x |
| `eval_chebyshev_s` | n ∈ {0, …, 100}<br>x ∈ [−2, 2] | 128 | 79.1 | 89.5 | 0.88x |
| `eval_chebyshev_s` | n ∈ [0, 100]<br>x ∈ [−2, 2] | 128 | 14588.8 | 3646.6 | ❗4.00x |
| `eval_chebyshev_s#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−2, 2] | 128 | 383.5 | 1015.6 | 0.38x |
| `eval_chebyshev_s#c` | n ∈ [0, 100]<br>Re z, Im z ∈ [−2, 2] | 128 | 78148.5 | 1926.3 | ❗40.57x |
| `eval_sh_chebyshev_t` | n ∈ {0, …, 100}<br>x ∈ [0, 1] | 128 | 85.5 | 88.6 | 0.97x |
| `eval_sh_chebyshev_t` | n ∈ [0, 100]<br>x ∈ [0, 1] | 128 | 9754.0 | 4413.4 | ❗2.21x |
| `eval_sh_chebyshev_t#c` | n ∈ {0, …, 100}<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 372.3 | 994.3 | 0.37x |
| `eval_sh_chebyshev_t#c` | n ∈ [0, 100]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 80893.7 | 1945.6 | ❗41.58x |
| `eval_sh_chebyshev_u` | n ∈ {0, …, 100}<br>x ∈ [0, 1] | 128 | 79.8 | 90.4 | 0.88x |
| `eval_sh_chebyshev_u` | n ∈ [0, 100]<br>x ∈ [0, 1] | 128 | 16350.8 | 3372.1 | ❗4.85x |
| `eval_sh_chebyshev_u#c` | n ∈ {0, …, 100}<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 383.6 | 1041.1 | 0.37x |
| `eval_sh_chebyshev_u#c` | n ∈ [0, 100]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 77132.7 | 1877.2 | ❗41.09x |
| `eval_legendre` | n ∈ {0, …, 100}<br>x ∈ [−1, 1] | 128 | 180.7 | 186.5 | 0.97x |
| `eval_legendre` | n ∈ [0, 100]<br>x ∈ [−1, 1] | 128 | 13972.2 | 2108.5 | ❗6.63x |
| `eval_legendre#c` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−1, 1] | 128 | 720.5 | 991.4 | 0.73x |
| `eval_legendre#c` | n ∈ [0, 100]<br>Re z, Im z ∈ [−1, 1] | 128 | 78875.6 | 1856.5 | ❗42.49x |
| `eval_sh_legendre` | n ∈ {0, …, 100}<br>x ∈ [0, 1] | 128 | 177.7 | 187.0 | 0.95x |
| `eval_sh_legendre` | n ∈ [0, 100]<br>x ∈ [0, 1] | 128 | 12251.5 | 2094.4 | ❗5.85x |
| `eval_sh_legendre#c` | n ∈ {0, …, 100}<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 701.2 | 994.0 | 0.71x |
| `eval_sh_legendre#c` | n ∈ [0, 100]<br>Re z ∈ [0, 1]<br>Im z ∈ [−0.5, 0.5] | 128 | 77727.4 | 1872.3 | ❗41.52x |
| `eval_genlaguerre` | n ∈ {0, …, 50}<br>α ∈ [−1, 10]<br>x ∈ [0, 50] | 128 | 189.3 | 138.2 | 1.37x |
| `eval_genlaguerre` | n ∈ [0, 50]<br>α ∈ [−1, 10]<br>x ∈ [0, 50] | 128 | 11818.4 | 685.2 | ❗17.25x |
| `eval_genlaguerre#c` | n ∈ {0, …, 50}<br>α ∈ [−1, 10]<br>Re z ∈ [0, 50]<br>Im z ∈ [−25, 25] | 128 | 273.4 | 533.3 | 0.51x |
| `eval_genlaguerre#c` | n ∈ [0, 50]<br>α ∈ [−1, 10]<br>Re z ∈ [0, 50]<br>Im z ∈ [−25, 25] | 128 | 2053.9 | 1713.8 | 1.20x |
| `eval_laguerre` | n ∈ {0, …, 50}<br>x ∈ [0, 50] | 128 | 95.4 | 90.8 | 1.05x |
| `eval_laguerre` | n, x ∈ [0, 50] | 128 | 15017.5 | 702.1 | ❗21.39x |
| `eval_laguerre#c` | n ∈ {0, …, 50}<br>Re z ∈ [0, 50]<br>Im z ∈ [−25, 25] | 128 | 176.7 | 440.6 | 0.40x |
| `eval_laguerre#c` | n ∈ [0, 50]<br>Re z ∈ [0, 50]<br>Im z ∈ [−25, 25] | 128 | 2061.5 | 1809.6 | 1.14x |
| `eval_hermite_h` | n ∈ {0, …, 50}<br>x ∈ [−10, 10] | 128 | 51.2 | 61.8 | 0.83x |
| `eval_hermite_h` | n ∈ [0, 50]<br>x ∈ [−10, 10] | 128 | 15949.1 | — | — |
| `eval_hermite_he` | n ∈ {0, …, 50}<br>x ∈ [−10, 10] | 128 | 42.0 | 41.0 | 1.02x |
| `eval_hermite_he` | n ∈ [0, 50]<br>x ∈ [−10, 10] | 128 | 19200.2 | — | — |
| `eval_hahn` | N ∈ {1, …, 1000}<br>n ∈ {0, …, N}<br>α, β ∈ [−1, 100]<br>x ∈ {0, …, N} | 128 | 1252.7 | — | — |
| `eval_hahn` | N ∈ {1, …, 1000}<br>n ∈ {0, …, N}<br>α, β ∈ [−1, 100]<br>x ∈ [0, N] | 128 | 2636.2 | — | — |
| `eval_hahn` | N ∈ {1, …, 1000}<br>n ∈ {0, …, N}<br>α, β ∈ [−1, 100]<br>x ∈ [−N, 0] ∪ [N, 2N] | 128 | 1278.6 | — | — |
| `roots_jacobi.0` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10]<br>β ∈ [−1, 10] | 128 | 323210.2 | — | — |
| `roots_jacobi.1` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10]<br>β ∈ [−1, 10] | 128 | 320666.3 | — | — |
| `roots_sh_jacobi.0` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10]<br>β ∈ [−1, 10] | 128 | 321504.5 | — | — |
| `roots_sh_jacobi.1` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10]<br>β ∈ [−1, 10] | 128 | 320021.8 | — | — |
| `roots_gengegenbauer.0` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>p − q ∈ [−1, 10]<br>q ∈ [0.5, 10] | 128 | 327022.8 | — | — |
| `roots_gengegenbauer.1` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>p − q ∈ [−1, 10]<br>q ∈ [0.5, 10] | 128 | 320969.5 | — | — |
| `roots_legendre.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 5755723.6 | — | — |
| `roots_legendre.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 104 | 5918919.3 | — | — |
| `roots_sh_legendre.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 7548751.9 | — | — |
| `roots_sh_legendre.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 7533648.9 | — | — |
| `roots_chebyshev_t.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 106 | 2648.8 | — | — |
| `roots_chebyshev_t.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 106 | 2719.4 | — | — |
| `roots_chebyshev_u.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 5026.0 | — | — |
| `roots_chebyshev_u.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 105 | 5192.4 | — | — |
| `roots_chebyshev_c.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 105 | 2957.2 | — | — |
| `roots_chebyshev_c.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 106 | 2779.4 | — | — |
| `roots_chebyshev_s.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 5117.3 | — | — |
| `roots_chebyshev_s.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 106 | 5263.8 | — | — |
| `roots_sh_chebyshev_t.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 5025.4 | — | — |
| `roots_sh_chebyshev_t.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 5140.5 | — | — |
| `roots_sh_chebyshev_u.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 7424.1 | — | — |
| `roots_sh_chebyshev_u.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 106 | 7552.3 | — | — |
| `roots_gegenbauer.0` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−0.5, 10] | 128 | 295842.3 | — | — |
| `roots_gegenbauer.1` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−0.5, 10] | 128 | 291989.0 | — | — |
| `roots_genlaguerre.0` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10] | 128 | 231294.1 | — | — |
| `roots_genlaguerre.1` | n ∈ {1, …, 100}<br>k ∈ {1, …, n}<br>α ∈ [−1, 10] | 128 | 244383.1 | — | — |
| `roots_laguerre.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 4700597.9 | — | — |
| `roots_laguerre.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 4698470.5 | — | — |
| `roots_hermite_h.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 175310.7 | — | — |
| `roots_hermite_h.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 108 | 174543.3 | — | — |
| `roots_hermite_he.0` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 105 | 177435.2 | — | — |
| `roots_hermite_he.1` | n ∈ {1, …, 1000} (log)<br>k ∈ {1, …, n} | 107 | 172771.8 | — | — |

## Hypergeometric functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `hyp0f0` | z ∈ [−700, 700] | 128 | 13.6 | — | — |
| `hyp0f0#c` | Re z, Im z ∈ [−700, 700] | 128 | 27.0 | — | — |
| `hyp1f0` | a ∈ [−10, 10]<br>z ∈ [−10, 1] | 128 | 20.8 | — | — |
| `hyp1f0#c` | a ∈ [−10, 10]<br>Re z, Im z ∈ [−10, 10] | 128 | 101.0 | — | — |
| `hyp0f1` | b, z ∈ ±⁠[10⁻³, 10⁶] (log) | 128 | 1129.7 | 1011.3 | 1.12x |
| `hyp0f1#c` | b ∈ ±⁠[10⁻³, 100] (log)<br>Re z, Im z ∈ [−50, 50] | 128 | 6068.4 | 2793.7 | ❗2.17x |
| `hyp0f1#c` | b ∈ ±⁠[100, 10⁴] (log)<br>Re z, Im z ∈ [−50, 50] | 128 | 1138.9 | 1064.6 | 1.07x |
| `hyp1f1` | a, b ∈ [−20, 20]<br>x ∈ [−50, 50] | 128 | 2115.1 | 1129.4 | 1.87x |
| `hyp1f1` | a, b, x ∈ ±⁠[10⁻³, 1000] (log) | 128 | 6244.8 | 1294.4 | ❗4.82x |
| `hyp1f1#c` | a, b ∈ [−10, 10]<br>Re z, Im z ∈ [−20, 20] | 128 | 3730.9 | 2556.1 | 1.46x |
| `hypu` | a, b ∈ [−10, 10]<br>x ∈ [0, 50] | 128 | 51059.0 | 77518.0 | 0.66x |
| `hypu` | a, b ∈ ±⁠[10⁻³, 100] (log)<br>x ∈ [10⁻³, 1000] (log) | 128 | 27788.4 | 38120.8 | 0.73x |
| `hyp2f1` | a, b, c ∈ [−10, 10]<br>x ∈ [−1, 1] | 128 | 1392.8 | 495.7 | ❗2.81x |
| `hyp2f1` | a, b, c ∈ ±⁠[10⁻³, 100] (log)<br>x ∈ [−10, 1] | 128 | 4950.1 | 636.0 | ❗7.78x |
| `hyp2f1` | a, b, c ∈ ±⁠[10⁻³, 1000] (log)<br>x ∈ [−10, 1] | 128 | 11672.0 | 1510.9 | ❗7.73x |
| `hyp2f1#c` | a, b, c ∈ [−5, 5]<br>Re z, Im z ∈ [−2, 2] | 128 | 5878.1 | 2423.3 | ❗2.43x |
| `hyp3f2` | a₁, a₂, a₃, b₁, b₂ ∈ [−10, 10]<br>z ∈ [−1, 1] | 128 | 21103.4 | — | — |
| `hyp3f2` | a₁, a₂, a₃, b₁, b₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ [−10, 1] | 128 | 75459.5 | — | — |
| `hyp3f2` | a₁ ∈ {−30, …, −1}<br>a₂, a₃, b₁, b₂, z ∈ [−10, 10] | 128 | 756.7 | — | — |
| `hyp2f2` | a₁, a₂, b₁, b₂ ∈ [−10, 10]<br>z ∈ [−30, 30] | 128 | 4576.8 | — | — |
| `hyp2f2` | a₁, a₂, b₁, b₂ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 6132.1 | — | — |
| `hyp2f2` | a₁, a₂, b₁, b₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 9290.4 | — | — |
| `hyp2f2` | a₁ ∈ {−30, …, −1}<br>a₂, b₁, b₂ ∈ [−10, 10]<br>z ∈ [−30, 30] | 128 | 885.0 | — | — |
| `hyp1f2` | a, b₁, b₂ ∈ [−10, 10]<br>z ∈ [−225, 225] | 128 | 2133.2 | — | — |
| `hyp1f2` | a, b₁, b₂ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 10⁶] (log) | 128 | 5751.1 | — | — |
| `hyp1f2` | a, b₁, b₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 10⁶] (log) | 128 | 7195.5 | — | — |
| `hyp1f2` | a ∈ {−30, …, −1}<br>b₁, b₂ ∈ [−10, 10]<br>z ∈ [−225, 225] | 128 | 876.0 | — | — |
| `hyp0f2` | b₁, b₂ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 4552.7 | — | — |
| `hyp0f2` | b₁, b₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 6590.5 | — | — |
| `hyp2f0` | a₁, a₂ ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 16614.6 | — | — |
| `hyp2f0` | a₁, a₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 46029.3 | — | — |
| `hyp2f0` | a₁, a₂ ∈ [−100, 0]<br>z ∈ −⁠[10⁻³, 10] (log) | 128 | 324667.9 | — | — |
| `hyppfq#4f3` | a₁, a₂, a₃, a₄, b₁, b₂, b₃ ∈ [−10, 10]<br>z ∈ [−1, 1] | 128 | 25061.6 | — | — |
| `hyppfq#4f3` | a₁, a₂, a₃, a₄, b₁, b₂, b₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ [−10, 1] | 128 | 95328.4 | — | — |
| `hyppfq#5f4` | a₁, a₂, a₃, a₄, a₅, b₁, b₂, b₃, b₄ ∈ [−10, 10]<br>z ∈ [−1, 1] | 128 | 38394.0 | — | — |
| `hyppfq#5f4` | a₁, a₂, a₃, a₄, a₅, b₁, b₂, b₃, b₄ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ [−10, 1] | 128 | 213409.1 | — | — |
| `hyppfq#2f0` | a₁, a₂ ∈ [−100, 0]<br>z ∈ −⁠[10⁻³, 10] (log) | 128 | 365440.7 | — | — |
| `hyppfq#3f0` | a₁, a₂, a₃ ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 15630.6 | — | — |
| `hyppfq#3f0` | a₁, a₂, a₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 13981.3 | — | — |
| `hyppfq#3f1` | a₁, a₂, a₃, b ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 18292.3 | — | — |
| `hyppfq#3f1` | a₁, a₂, a₃, b ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 18130.4 | — | — |
| `hyppfq#4f0` | a₁, a₂, a₃, a₄ ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 29220.5 | — | — |
| `hyppfq#4f0` | a₁, a₂, a₃, a₄ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 26631.8 | — | — |
| `hyppfq#4f1` | a₁, a₂, a₃, a₄, b ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 33867.0 | — | — |
| `hyppfq#4f1` | a₁, a₂, a₃, a₄, b ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 34450.2 | — | — |
| `hyppfq#4f2` | a₁, a₂, a₃, a₄, b₁, b₂ ∈ [−10, 10]<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 34375.3 | — | — |
| `hyppfq#4f2` | a₁, a₂, a₃, a₄, b₁, b₂ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ −⁠[10⁻³, 10⁶] (log) | 128 | 44938.2 | — | — |
| `hyppfq#3f3` | a₁, a₂, a₃, b₁, b₂, b₃ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 10287.7 | — | — |
| `hyppfq#3f3` | a₁, a₂, a₃, b₁, b₂, b₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 1000] (log) | 128 | 12439.6 | — | — |
| `hyppfq#2f3` | a₁, a₂, b₁, b₂, b₃ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 10⁶] (log) | 128 | 11445.8 | — | — |
| `hyppfq#2f3` | a₁, a₂, b₁, b₂, b₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 10⁶] (log) | 128 | 22376.7 | — | — |
| `hyppfq#1f3` | a, b₁, b₂, b₃ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 8350.0 | — | — |
| `hyppfq#1f3` | a, b₁, b₂, b₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 13170.2 | — | — |
| `hyppfq#0f3` | b₁, b₂, b₃ ∈ [−10, 10]<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 3100.9 | — | — |
| `hyppfq#0f3` | b₁, b₂, b₃ ∈ ±⁠[10⁻³, 100] (log)<br>z ∈ ±⁠[10⁻³, 10⁸] (log) | 128 | 6353.2 | — | — |

## Parabolic cylinder functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `pbdv.0` | v, x ∈ [−10, 10] | 128 | 9599.4 | 3857.2 | ❗2.49x |
| `pbdv.0` | v ∈ ±⁠[20, 300] (log)<br>x ∈ [−60, 60] | 128 | 1098.5 | 2960.7 | 0.37x |
| `pbdv.1` | v, x ∈ [−10, 10] | 128 | 9255.6 | 3864.4 | ❗2.40x |
| `pbdv.1` | v ∈ ±⁠[20, 300] (log)<br>x ∈ [−60, 60] | 128 | 1180.3 | 1468.2 | 0.80x |
| `pbdv_seq.0` | v ∈ [0, 10]<br>x ∈ [−10, 10] | 128 | 6404.4 | 4036.5 | 1.59x |
| `pbdv_seq.0` | v ∈ [20, 300] (log)<br>x ∈ [−60, 60] | 128 | 11824.3 | 1511.2 | ❗7.82x |
| `pbdv_seq.1` | v ∈ [0, 10]<br>x ∈ [−10, 10] | 128 | 6640.9 | 4038.1 | 1.64x |
| `pbdv_seq.1` | v ∈ [20, 300] (log)<br>x ∈ [−60, 60] | 128 | 10831.2 | 1334.1 | ❗8.12x |
| `pbvv.0` | v, x ∈ [−10, 10] | 128 | 16509.2 | 7249.5 | ❗2.28x |
| `pbvv.0` | v ∈ ±⁠[20, 300] (log)<br>x ∈ [−60, 60] | 128 | 515.2 | 2509.9 | 0.21x |
| `pbvv.1` | v, x ∈ [−10, 10] | 128 | 16457.0 | 7090.2 | ❗2.32x |
| `pbvv.1` | v ∈ ±⁠[20, 300] (log)<br>x ∈ [−60, 60] | 128 | 519.3 | 2289.0 | 0.23x |
| `pbvv_seq.0` | v ∈ [0, 10]<br>x ∈ [−10, 10] | 128 | 47661.6 | 6781.4 | ❗7.03x |
| `pbvv_seq.0` | v ∈ [20, 300] (log)<br>x ∈ [−60, 60] | 128 | 16470.4 | 2875.0 | ❗5.73x |
| `pbvv_seq.1` | v ∈ [0, 10]<br>x ∈ [−10, 10] | 128 | 46197.9 | 6897.5 | ❗6.70x |
| `pbvv_seq.1` | v ∈ [20, 300] (log)<br>x ∈ [−60, 60] | 128 | 16523.8 | 2963.8 | ❗5.58x |
| `pbwa.0` | a, x ∈ [−5, 5] | 128 | 5145.1 | 5342.4 | 0.96x |
| `pbwa.0` | a, x ∈ [−20, 20] | 128 | 11001.9 | 330.8 | ❗33.26x |
| `pbwa.1` | a, x ∈ [−5, 5] | 128 | 5402.1 | 5500.9 | 0.98x |
| `pbwa.1` | a, x ∈ [−20, 20] | 128 | 11265.8 | 343.0 | ❗32.84x |
| `pbdn_seq.0` | n ∈ {0, …, 20}<br>Re z, Im z ∈ [−10, 10] | 128 | 218.1 | 126.1 | 1.73x |
| `pbdn_seq.0` | n ∈ {−20, …, −1}<br>Re z, Im z ∈ [−10, 10] | 128 | 4666.9 | 3500.2 | 1.33x |
| `pbdn_seq.0` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−30, 30] | 128 | 717.1 | 469.2 | 1.53x |
| `pbdn_seq.1` | n ∈ {0, …, 20}<br>Re z, Im z ∈ [−10, 10] | 128 | 224.7 | 131.5 | 1.71x |
| `pbdn_seq.1` | n ∈ {−20, …, −1}<br>Re z, Im z ∈ [−10, 10] | 128 | 4642.2 | 3413.6 | 1.36x |
| `pbdn_seq.1` | n ∈ {0, …, 100}<br>Re z, Im z ∈ [−30, 30] | 128 | 699.4 | 464.2 | 1.51x |

## Mathieu functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `mathieu_a` | m ∈ {0, …, 30}<br>q ∈ [0, 10] | 128 | 700.7 | 515.1 | 1.36x |
| `mathieu_a` | m ∈ {0, …, 30}<br>q ∈ [0, 100] | 128 | 1374.4 | 1041.2 | 1.32x |
| `mathieu_a` | m ∈ {0, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 771.3 | 524.4 | 1.47x |
| `mathieu_a` | m ∈ {0, …, 30}<br>q ∈ ±⁠[100, 10⁴] (log) | 128 | 3811.1 | 4285.1 | 0.89x |
| `mathieu_b` | m ∈ {1, …, 30}<br>q ∈ [0, 10] | 128 | 657.5 | 500.8 | 1.31x |
| `mathieu_b` | m ∈ {1, …, 30}<br>q ∈ [0, 100] | 128 | 1290.7 | 997.7 | 1.29x |
| `mathieu_b` | m ∈ {1, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 691.6 | 555.7 | 1.24x |
| `mathieu_b` | m ∈ {1, …, 30}<br>q ∈ ±⁠[100, 10⁴] (log) | 128 | 3353.0 | 4764.4 | 0.70x |
| `mathieu_cem.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−360, 360] | 128 | 1819.7 | 1561.5 | 1.17x |
| `mathieu_cem.0` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−360, 360] | 128 | 2955.7 | 2617.5 | 1.13x |
| `mathieu_cem.0` | m ∈ {0, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log)<br>x ∈ [−360, 360] | 128 | 1059.8 | 918.8 | 1.15x |
| `mathieu_cem.0` | m ∈ {0, …, 30}<br>q ∈ ±⁠[100, 2000] (log)<br>x ∈ [−360, 360] | 128 | 7418.4 | 6160.5 | 1.20x |
| `mathieu_cem.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−360, 360] | 128 | 2009.9 | 1579.5 | 1.27x |
| `mathieu_cem.1` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−360, 360] | 128 | 3260.8 | 2659.1 | 1.23x |
| `mathieu_cem.1` | m ∈ {0, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log)<br>x ∈ [−360, 360] | 128 | 987.2 | 888.0 | 1.11x |
| `mathieu_cem.1` | m ∈ {0, …, 30}<br>q ∈ ±⁠[100, 2000] (log)<br>x ∈ [−360, 360] | 128 | 7161.1 | 6049.4 | 1.18x |
| `mathieu_sem.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−360, 360] | 128 | 1855.9 | 1555.8 | 1.19x |
| `mathieu_sem.0` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−360, 360] | 128 | 3100.2 | 2584.1 | 1.20x |
| `mathieu_sem.0` | m ∈ {1, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log)<br>x ∈ [−360, 360] | 128 | 1034.4 | 932.7 | 1.11x |
| `mathieu_sem.0` | m ∈ {1, …, 30}<br>q ∈ ±⁠[100, 2000] (log)<br>x ∈ [−360, 360] | 128 | 7277.1 | 6207.5 | 1.17x |
| `mathieu_sem.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−360, 360] | 128 | 1873.2 | 1543.3 | 1.21x |
| `mathieu_sem.1` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−360, 360] | 128 | 3168.9 | 2553.4 | 1.24x |
| `mathieu_sem.1` | m ∈ {1, …, 30}<br>q ∈ ±⁠[10⁻³⁰⁰, 1] (log)<br>x ∈ [−360, 360] | 128 | 1000.9 | 916.7 | 1.09x |
| `mathieu_sem.1` | m ∈ {1, …, 30}<br>q ∈ ±⁠[100, 2000] (log)<br>x ∈ [−360, 360] | 128 | 7500.6 | 6215.0 | 1.21x |
| `mathieu_ce.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−2π, 2π] | 128 | 1867.2 | — | — |
| `mathieu_ce.0` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−2π, 2π] | 128 | 3324.2 | — | — |
| `mathieu_ce.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−2π, 2π] | 128 | 1847.0 | — | — |
| `mathieu_ce.1` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−2π, 2π] | 128 | 3021.7 | — | — |
| `mathieu_se.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−2π, 2π] | 128 | 1945.4 | — | — |
| `mathieu_se.0` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−2π, 2π] | 128 | 3197.0 | — | — |
| `mathieu_se.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [−2π, 2π] | 128 | 1856.9 | — | — |
| `mathieu_se.1` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [−2π, 2π] | 128 | 3196.7 | — | — |
| `mathieu_modcem1.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4230.5 | 6033.7 | 0.70x |
| `mathieu_modcem1.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4201.7 | 5721.1 | 0.73x |
| `mathieu_modcem1.0` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6194.9 | 8033.4 | 0.77x |
| `mathieu_modcem1.0` | m ∈ {0, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 3838.1 | 5007.8 | 0.77x |
| `mathieu_modcem1.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4345.9 | 5792.5 | 0.75x |
| `mathieu_modcem1.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4250.9 | 5704.5 | 0.75x |
| `mathieu_modcem1.1` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 5857.6 | 7924.2 | 0.74x |
| `mathieu_modcem1.1` | m ∈ {0, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 4057.9 | 5126.1 | 0.79x |
| `mathieu_modcem2.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4489.3 | 5999.9 | 0.75x |
| `mathieu_modcem2.0` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4329.3 | 5804.9 | 0.75x |
| `mathieu_modcem2.0` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6243.0 | 8011.0 | 0.78x |
| `mathieu_modcem2.0` | m ∈ {0, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 4048.7 | 5224.1 | 0.77x |
| `mathieu_modcem2.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4364.0 | 5862.4 | 0.74x |
| `mathieu_modcem2.1` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4328.1 | 5805.7 | 0.75x |
| `mathieu_modcem2.1` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6034.1 | 8130.0 | 0.74x |
| `mathieu_modcem2.1` | m ∈ {0, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 3795.4 | 5076.0 | 0.75x |
| `mathieu_modsem1.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4566.5 | 6245.6 | 0.73x |
| `mathieu_modsem1.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4269.9 | 5809.1 | 0.74x |
| `mathieu_modsem1.0` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6118.3 | 9562.9 | 0.64x |
| `mathieu_modsem1.0` | m ∈ {1, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 3772.1 | 5305.2 | 0.71x |
| `mathieu_modsem1.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4272.0 | 5809.6 | 0.74x |
| `mathieu_modsem1.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4258.1 | 5658.3 | 0.75x |
| `mathieu_modsem1.1` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6098.7 | 8024.5 | 0.76x |
| `mathieu_modsem1.1` | m ∈ {1, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 3719.7 | 5311.7 | 0.70x |
| `mathieu_modsem2.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4352.4 | 5792.8 | 0.75x |
| `mathieu_modsem2.0` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4370.2 | 5772.4 | 0.76x |
| `mathieu_modsem2.0` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 6034.9 | 7916.9 | 0.76x |
| `mathieu_modsem2.0` | m ∈ {1, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 3885.3 | 5364.1 | 0.72x |
| `mathieu_modsem2.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 4421.0 | 5878.8 | 0.75x |
| `mathieu_modsem2.1` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>x ∈ [0, 3]<br>2q cosh 2x < m² | 128 | 4296.5 | 5691.3 | 0.75x |
| `mathieu_modsem2.1` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>x ∈ [0, 3]<br>2q cosh 2x > m² | 128 | 5771.1 | 7806.2 | 0.74x |
| `mathieu_modsem2.1` | m ∈ {1, …, 30}<br>q ∈ [10⁻¹⁰, 1000] (log)<br>x ∈ [0, 3] | 128 | 4050.7 | 5319.4 | 0.76x |
| `mathieu_even_coef` | m ∈ {0, …, 30}<br>q ∈ [0, 10]<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 1209.3 | 774.6 | 1.56x |
| `mathieu_even_coef` | m ∈ {0, …, 30}<br>q ∈ [0, 100]<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 1991.6 | 1415.9 | 1.41x |
| `mathieu_even_coef` | m ∈ {0, …, 30}<br>q ∈ [10⁻⁷, 1000] (log)<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 1724.5 | 1019.2 | 1.69x |
| `mathieu_even_coef` | m ∈ {0, …, 30}<br>q ∈ [10⁻²⁰, 10⁻⁷] (log)<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 653.2 | 440.7 | 1.48x |
| `mathieu_odd_coef` | m ∈ {1, …, 30}<br>q ∈ [0, 10]<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 1193.3 | 757.0 | 1.58x |
| `mathieu_odd_coef` | m ∈ {1, …, 30}<br>q ∈ [0, 100]<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 2039.1 | 1422.9 | 1.43x |
| `mathieu_odd_coef` | m ∈ {1, …, 30}<br>q ∈ [10⁻⁷, 1000] (log)<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 1376.4 | 956.9 | 1.44x |
| `mathieu_odd_coef` | m ∈ {1, …, 30}<br>q ∈ [10⁻²⁰, 10⁻⁷] (log)<br>k ∈ {0, …, ⌊m/2⌋ + 6} | 128 | 616.0 | 429.5 | 1.43x |

## Spheroidal wave functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `prolate_segv` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10] | 128 | 62475.0 | 34032.9 | 1.84x |
| `prolate_segv` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50] | 128 | 161811.4 | 107967.3 | 1.50x |
| `oblate_segv` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10] | 128 | 62420.6 | 34245.2 | 1.82x |
| `oblate_segv` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50] | 128 | 157001.1 | 104874.3 | 1.50x |
| `prolate_segv_seq` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10] | 128 | 189685.8 | 105730.7 | 1.79x |
| `prolate_segv_seq` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50] | 128 | 425582.6 | 288569.7 | 1.47x |
| `oblate_segv_seq` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10] | 128 | 190910.7 | 107498.4 | 1.78x |
| `oblate_segv_seq` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50] | 128 | 433096.9 | 291169.9 | 1.49x |
| `prolate_aswfa_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 71779.5 | 43333.4 | 1.66x |
| `prolate_aswfa_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 191517.4 | 136575.4 | 1.40x |
| `prolate_aswfa_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 71484.0 | 42363.8 | 1.69x |
| `prolate_aswfa_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 196009.5 | 137612.5 | 1.42x |
| `prolate_aswfa.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 8916.2 | 8394.4 | 1.06x |
| `prolate_aswfa.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 30803.3 | 30060.8 | 1.02x |
| `prolate_aswfa.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 9036.8 | 8543.9 | 1.06x |
| `prolate_aswfa.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 30824.1 | 30267.1 | 1.02x |
| `prolate_radial1_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 66641.6 | 37492.8 | 1.78x |
| `prolate_radial1_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 163594.9 | 110046.2 | 1.49x |
| `prolate_radial1_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 65855.8 | 36809.6 | 1.79x |
| `prolate_radial1_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 165548.0 | 110689.8 | 1.50x |
| `prolate_radial1.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 3142.7 | 2999.4 | 1.05x |
| `prolate_radial1.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 5813.8 | 5692.4 | 1.02x |
| `prolate_radial1.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 3112.0 | 2956.4 | 1.05x |
| `prolate_radial1.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 5699.7 | 5565.9 | 1.02x |
| `prolate_radial2_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 74271.0 | 43138.6 | 1.72x |
| `prolate_radial2_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 181419.1 | 120769.7 | 1.50x |
| `prolate_radial2_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 73652.7 | 43007.1 | 1.71x |
| `prolate_radial2_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 180736.1 | 120902.9 | 1.49x |
| `prolate_radial2.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 11800.9 | 9059.2 | 1.30x |
| `prolate_radial2.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 18845.0 | 13398.1 | 1.41x |
| `prolate_radial2.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 11432.2 | 8700.7 | 1.31x |
| `prolate_radial2.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ 1 + [10⁻³, 10] (log) | 128 | 18950.0 | 13485.4 | 1.41x |
| `oblate_aswfa_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 72306.3 | 42822.8 | 1.69x |
| `oblate_aswfa_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 186790.4 | 132394.4 | 1.41x |
| `oblate_aswfa_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 71892.6 | 42600.2 | 1.69x |
| `oblate_aswfa_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 187231.8 | 133174.0 | 1.41x |
| `oblate_aswfa.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 8778.5 | 8207.3 | 1.07x |
| `oblate_aswfa.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 28437.1 | 27525.5 | 1.03x |
| `oblate_aswfa.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [−1, 1] | 128 | 8807.6 | 8327.9 | 1.06x |
| `oblate_aswfa.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [−1, 1] | 128 | 28595.5 | 27625.3 | 1.04x |
| `oblate_radial1_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 66131.1 | 37216.4 | 1.78x |
| `oblate_radial1_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 165180.7 | 112837.8 | 1.46x |
| `oblate_radial1_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 66365.6 | 37529.0 | 1.77x |
| `oblate_radial1_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 163464.0 | 109787.6 | 1.49x |
| `oblate_radial1.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 2887.4 | 2855.8 | 1.01x |
| `oblate_radial1.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 4766.3 | 4590.8 | 1.04x |
| `oblate_radial1.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 2893.7 | 2679.2 | 1.08x |
| `oblate_radial1.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 4773.3 | 4442.9 | 1.07x |
| `oblate_radial2_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 108880.3 | 61790.8 | 1.76x |
| `oblate_radial2_nocv.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 368364.0 | 256920.6 | 1.43x |
| `oblate_radial2_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 107437.9 | 60940.8 | 1.76x |
| `oblate_radial2_nocv.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 365138.5 | 256823.4 | 1.42x |
| `oblate_radial2.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 43581.7 | 27589.9 | 1.58x |
| `oblate_radial2.0` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 210760.1 | 151559.0 | 1.39x |
| `oblate_radial2.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [0, 10]<br>x ∈ [10⁻³, 10] (log) | 128 | 43788.2 | 27728.8 | 1.58x |
| `oblate_radial2.1` | n ∈ {0, …, 20}<br>m ∈ {0, …, n}<br>c ∈ [10, 50]<br>x ∈ [10⁻³, 10] (log) | 128 | 204979.9 | 157434.2 | 1.30x |

## Kelvin functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `ber` | x ∈ [−20, 20] | 128 | 925.3 | 803.7 | 1.15x |
| `ber` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 1193.4 | 1473.3 | 0.81x |
| `bei` | x ∈ [−20, 20] | 128 | 919.1 | 831.5 | 1.11x |
| `bei` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 1369.7 | 1638.6 | 0.84x |
| `ker` | x ∈ [0, 20] | 128 | 921.2 | 783.6 | 1.18x |
| `ker` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 1208.9 | 1478.2 | 0.82x |
| `kei` | x ∈ [0, 20] | 128 | 921.6 | 775.1 | 1.19x |
| `kei` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 1238.6 | 1504.4 | 0.82x |
| `berp` | x ∈ [−20, 20] | 128 | 969.1 | 779.3 | 1.24x |
| `berp` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 1257.8 | 1521.5 | 0.83x |
| `beip` | x ∈ [−20, 20] | 128 | 915.3 | 776.1 | 1.18x |
| `beip` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 1235.0 | 1492.7 | 0.83x |
| `kerp` | x ∈ [0, 20] | 128 | 927.6 | 792.3 | 1.17x |
| `kerp` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 1281.6 | 1566.1 | 0.82x |
| `keip` | x ∈ [0, 20] | 128 | 934.7 | 811.2 | 1.15x |
| `keip` | x ∈ [10⁻³⁰⁰, 1000] (log) | 128 | 1318.2 | 1534.4 | 0.86x |
| `ber_zeros` | k ∈ {1, …, 200} | 128 | 106086.9 | 102373.6 | 1.04x |
| `bei_zeros` | k ∈ {1, …, 200} | 128 | 103621.5 | 104226.1 | 0.99x |
| `ker_zeros` | k ∈ {1, …, 200} | 128 | 102139.0 | 101186.7 | 1.01x |
| `kei_zeros` | k ∈ {1, …, 200} | 128 | 112965.4 | 106066.2 | 1.07x |
| `berp_zeros` | k ∈ {1, …, 200} | 128 | 106444.9 | 105894.0 | 1.01x |
| `beip_zeros` | k ∈ {1, …, 200} | 128 | 107964.1 | 109328.0 | 0.99x |
| `kerp_zeros` | k ∈ {1, …, 200} | 128 | 107041.2 | 106992.8 | 1.00x |
| `keip_zeros` | k ∈ {1, …, 200} | 128 | 105249.8 | 106062.2 | 0.99x |

## Combinatorics

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `perm` | n ∈ [0, 100]<br>k ∈ {0, …, 30} | 128 | 19.0 | — | — |
| `stirling2` | n ∈ {0, …, 150}<br>k ∈ {0, …, n} | 128 | 2994.8 | 1825.0 | 1.64x |

## Exponential integrals

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `expi` | x ∈ [−20, 20] | 128 | 323.8 | 311.2 | 1.04x |
| `expi` | x ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 20.5 | 16.1 | 1.27x |
| `expi#c` | Re z, Im z ∈ [−20, 20] | 128 | 1689.9 | 1709.3 | 0.99x |
| `expn` | n ∈ {0, …, 10}<br>x ∈ [0, 50] | 128 | 147.2 | 108.0 | 1.36x |
| `expn` | n ∈ {0, …, 1000}<br>x ∈ [10⁻³⁰⁰, 700] (log) | 128 | 39.8 | 46.8 | 0.85x |
| `exp1` | x ∈ [0, 20] | 128 | 271.0 | 263.3 | 1.03x |
| `exp1` | x ∈ [10⁻³⁰⁰, 750] (log) | 128 | 21.1 | 16.3 | 1.29x |
| `exp1#c` | Re z, Im z ∈ [−20, 20] | 128 | 1682.4 | 1718.1 | 0.98x |
| `scaled_exp1` | x ∈ [0, 20] | 128 | 263.1 | 255.2 | 1.03x |
| `scaled_exp1` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 23.6 | 19.1 | 1.24x |

## Zeta functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `zeta` | x ∈ [1, 20]<br>q ∈ [0, 10] | 128 | 302.8 | 294.5 | 1.03x |
| `zeta` | x ∈ 1 + [10⁻¹⁵, 1000] (log)<br>q ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 39.3 | 37.1 | 1.06x |
| `riemann_zeta` | x ∈ [−20, 20] | 128 | 208.0 | 152.5 | 1.36x |
| `riemann_zeta` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 14.8 | 8.1 | 1.83x |
| `riemann_zeta#c` | Re z, Im z ∈ [−20, 20] | 128 | 3713.8 | 4315.7 | 0.86x |
| `riemann_zeta#c` | Re z ∈ [−20, 20]<br>Im z ∈ ±⁠[20, 1000] (log) | 128 | 4448.6 | 5656.7 | 0.79x |
| `zetac` | x ∈ [−20, 20] | 128 | 215.5 | 152.0 | 1.42x |
| `zetac` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 16.5 | 9.3 | 1.77x |

### Harmonic numbers

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `gen_harmonic` | n ∈ {1, …, 1000}<br>a ∈ [−5, 5] | 128 | 975.7 | 5953.8 | 0.16x |
| `gen_harmonic` | n ∈ {1, …, 10¹⁵} (log)<br>a ∈ 1 + [0.01, 20] (log) | 128 | 486.6 | 751.0 | 0.65x |
| `gen_harmonic#large` | n ∈ {1, …, 10¹⁵} (log)<br>a ∈ [−5, 1] | 128 | 1137.3 | — | — |
| `normalized_gen_harmonic` | n ∈ {1, …, 1000}<br>1 ≤ j ≤ k ≤ n<br>a ∈ [−5, 5] | 128 | 1394.2 | 6022.2 | 0.23x |
| `normalized_gen_harmonic#large` | n ∈ {1, …, 10¹⁵} (log)<br>1 ≤ j ≤ k ≤ n<br>a ∈ [−5, 5] | 128 | 1058.8 | — | — |

## Lambert W and related functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `lambertw` | x ∈ [−1/e, 10] | 128 | 43.7 | 23.1 | 1.89x |
| `lambertw` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 36.1 | 24.3 | 1.49x |
| `lambertw#c` | Re z, Im z ∈ [−20, 20] | 128 | 495.2 | 436.4 | 1.13x |
| `wrightomega` | x ∈ [−20, 20] | 128 | 85.6 | 85.2 | 1.01x |
| `wrightomega` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 50.7 | 48.9 | 1.04x |
| `wrightomega#c` | Re z, Im z ∈ [−20, 20] | 128 | 300.1 | 285.2 | 1.05x |
| `wrightomega#c` | Re z, Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 104.4 | 134.3 | 0.78x |
| `wrightomega#c` | Re z ∈ [−20, −1]<br>Im z ∈ ±(π + ±⁠[10⁻¹⁶, 10⁻³]) (log) | 128 | 284.4 | 268.3 | 1.06x |

## Other special functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `agm` | a, b ∈ [0, 10] | 128 | 32.1 | 25.9 | 1.24x |
| `agm` | a, b ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 69.1 | 80.5 | 0.86x |
| `binom` | n ∈ [0, 100]<br>k ∈ [0, n] | 128 | 111.2 | 81.4 | 1.37x |
| `binom` | n ∈ {0, …, 1000}<br>k ∈ {0, …, n} | 128 | 101.1 | 63.3 | 1.60x |
| `diric` | n ∈ {1, …, 20}<br>x ∈ [−10, 10] | 128 | 40.9 | — | — |
| `sici.0` | x ∈ [−30, 30] | 128 | 36.0 | 32.0 | 1.12x |
| `sici.0` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 80.1 | 72.9 | 1.10x |
| `sici.0#c` | Re z, Im z ∈ [−30, 30] | 128 | 3851.9 | 3781.9 | 1.02x |
| `sici.0#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 2321.3 | 2313.6 | 1.00x |
| `sici.1` | x ∈ [−30, 30] | 128 | 34.4 | 31.1 | 1.11x |
| `sici.1` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 75.7 | 72.5 | 1.04x |
| `sici.1#c` | Re z, Im z ∈ [−30, 30] | 128 | 3636.3 | 3610.8 | 1.01x |
| `sici.1#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 700] (log) | 128 | 2406.2 | 2236.2 | 1.08x |
| `shichi.0` | x ∈ [−30, 30] | 128 | 91.9 | 64.3 | 1.43x |
| `shichi.0` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 31.0 | 21.1 | 1.47x |
| `shichi.0#c` | Re z, Im z ∈ [−30, 30] | 128 | 3664.0 | 3469.3 | 1.06x |
| `shichi.0#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 2141.5 | 2005.9 | 1.07x |
| `shichi.1` | x ∈ [−30, 30] | 128 | 98.2 | 81.2 | 1.21x |
| `shichi.1` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 32.8 | 28.1 | 1.17x |
| `shichi.1#c` | Re z, Im z ∈ [−30, 30] | 128 | 3577.3 | 3683.9 | 0.97x |
| `shichi.1#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 700] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 2330.6 | 2198.1 | 1.06x |
| `spence` | x ∈ [0, 2] | 128 | 17.5 | 13.4 | 1.30x |
| `spence` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 26.2 | 25.7 | 1.02x |
| `spence#c` | Re z, Im z ∈ [−10, 10] | 128 | 672.4 | 766.6 | 0.88x |
| `spence#c` | Re z, Im z ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 230.5 | 222.9 | 1.03x |
| `softplus` | x ∈ [−20, 20] | 128 | 18.0 | — | — |
| `softplus` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 21.9 | — | — |
| `log1mexp` | x ∈ [−20, 0] | 128 | 18.6 | 16.6 | 1.12x |
| `log1mexp` | x ∈ −⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 19.1 | 18.5 | 1.03x |
| `bernoulli` | n ∈ {0, …, 499} | 128 | 595.9 | 271.6 | ❗2.19x |
| `euler` | n ∈ {0, …, 499} | 128 | 20871.1 | 20801.6 | 1.00x |

## Convenience functions

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `cbrt` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 20.4 | 19.4 | 1.05x |
| `exp10` | x ∈ [−1, 1] | 128 | 17.9 | 26.7 | 0.67x |
| `exp10` | x ∈ [−307, 308] | 128 | 19.1 | 26.6 | 0.72x |
| `exp2` | x ∈ [−1, 1] | 128 | 12.4 | 22.7 | 0.55x |
| `exp2` | x ∈ [−1022, 1023] | 128 | 12.6 | 22.4 | 0.56x |
| `radian` | d ∈ [0, 360]<br>m, s ∈ [0, 60] | 128 | 9.5 | 2.5 | ❗3.86x |
| `sindg` | x ∈ [−360, 360] | 128 | 16.1 | 22.3 | 0.72x |
| `sindg` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁴] (log) | 128 | 34.1 | 34.2 | 1.00x |
| `cosdg` | x ∈ [−360, 360] | 128 | 16.6 | 24.1 | 0.69x |
| `cosdg` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁴] (log) | 128 | 31.7 | 36.6 | 0.87x |
| `tandg` | x ∈ [−360, 360] | 128 | 23.8 | 19.3 | 1.23x |
| `tandg` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁴] (log) | 128 | 19.8 | 13.6 | 1.45x |
| `cotdg` | x ∈ [−360, 360] | 128 | 23.1 | 20.1 | 1.15x |
| `cotdg` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁴] (log) | 128 | 19.2 | 10.5 | 1.84x |
| `cospi` | x ∈ [−10, 10] | 128 | 22.7 | 22.4 | 1.02x |
| `cospi` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁵] (log) | 128 | 21.3 | 23.4 | 0.91x |
| `cospi#c` | Re z, Im z ∈ [−20, 20] | 128 | 64.4 | 61.9 | 1.04x |
| `cospi#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 10¹⁵] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 100] (log) | 128 | 52.1 | 57.3 | 0.91x |
| `sinpi` | x ∈ [−10, 10] | 128 | 22.6 | 23.1 | 0.97x |
| `sinpi` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁵] (log) | 128 | 17.9 | 21.0 | 0.85x |
| `sinpi#c` | Re z, Im z ∈ [−20, 20] | 128 | 63.7 | 62.3 | 1.02x |
| `sinpi#c` | Re z ∈ ±⁠[10⁻³⁰⁰, 10¹⁵] (log)<br>Im z ∈ ±⁠[10⁻³⁰⁰, 100] (log) | 128 | 46.3 | 54.2 | 0.85x |
| `log1p` | x ∈ [−1, 1] | 128 | 14.7 | 7.9 | 1.86x |
| `log1p` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 12.5 | 12.2 | 1.02x |
| `log1p` | x ∈ −⁠[10⁻³⁰⁰, 1] (log) | 128 | 11.7 | 15.0 | 0.78x |
| `log1p#c` | Re z, Im z ∈ [−20, 20] | 128 | 49.3 | 43.6 | 1.13x |
| `log1p#c` | Re z, Im z ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 33.0 | 43.0 | 0.77x |
| `log1pmx` | x ∈ [−1, 2] | 128 | 27.6 | 25.7 | 1.08x |
| `log1pmx` | x ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 1305.9 | 1335.6 | 0.98x |
| `log1pmx` | x ∈ [1, 10³⁰⁰] (log) | 128 | 14.0 | 9.1 | 1.53x |
| `expm1` | x ∈ [−2, 2] | 128 | 13.3 | 9.1 | 1.46x |
| `expm1` | x ∈ ±⁠[10⁻³⁰⁰, 709] (log) | 128 | 11.2 | 15.0 | 0.75x |
| `expm1#c` | Re z, Im z ∈ [−20, 20] | 128 | 41.4 | 37.5 | 1.10x |
| `expm1#c` | Re z, Im z ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 44.8 | 47.4 | 0.94x |
| `cosm1` | x ∈ [−π, π] | 128 | 16.4 | 9.9 | 1.67x |
| `cosm1` | x ∈ ±⁠[10⁻³⁰⁰, 1000] (log) | 128 | 33.4 | 23.4 | 1.43x |
| `powm1` | x ∈ [10⁻³, 1000] (log)<br>y ∈ [−5, 5] | 128 | 22.6 | — | — |
| `powm1` | x ∈ 1 + ±⁠[10⁻¹⁵, 0.1] (log)<br>y ∈ ±⁠[10⁻³, 1000] (log) | 128 | 19.5 | — | — |
| `powm1` | x ∈ [10⁻³⁰⁰, 10³⁰⁰] (log)<br>y ∈ ±⁠[10⁻³⁰⁰, 10⁻³] (log) | 128 | 21.2 | — | — |
| `powm1` | x ∈ [−10, 0]<br>y ∈ {−50, …, 50} | 128 | 34.4 | — | — |
| `xlogy` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log)<br>y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 13.8 | 9.7 | 1.42x |
| `xlogy` | x ∈ [−10, 10]<br>y ∈ 1 + ±⁠[10⁻¹⁶, 10⁻³] (log) | 128 | 13.3 | 10.0 | 1.33x |
| `xlogy#c` | Re x, Im x ∈ [−10, 10]<br>Re y, Im y ∈ [−10, 10] | 128 | 45.1 | 38.2 | 1.18x |
| `xlogy#c` | Re x, Im x ∈ [−10, 10]<br>Re y ∈ 1 + ±⁠[10⁻¹⁶, 10⁻³] (log)<br>Im y ∈ ±⁠[10⁻¹⁶, 10⁻³] (log) | 128 | 52.3 | 128.7 | 0.41x |
| `xlog1py` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log)<br>y ∈ [10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 13.7 | 11.1 | 1.23x |
| `xlog1py` | x ∈ [−10, 10]<br>y ∈ [−1, 1] | 128 | 14.2 | 8.3 | 1.71x |
| `xlog1py#c` | Re x, Im x ∈ [−10, 10]<br>Re y, Im y ∈ [−10, 10] | 128 | 51.7 | 48.2 | 1.07x |
| `xlog1py#c` | Re x, Im x ∈ [−10, 10]<br>Re y, Im y ∈ ±⁠[10⁻³⁰⁰, 1] (log) | 128 | 34.6 | 41.1 | 0.84x |
| `logaddexp` | x, y ∈ [−100, 100] | 128 | 16.8 | — | — |
| `logaddexp` | x, y ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 22.7 | — | — |
| `logaddexp2` | x, y ∈ [−100, 100] | 128 | 15.5 | — | — |
| `logaddexp2` | x, y ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰] (log) | 128 | 15.5 | — | — |
| `exprel` | x ∈ [−2, 2] | 128 | 15.4 | 11.7 | 1.31x |
| `exprel` | x ∈ ±⁠[10⁻³⁰⁰, 709] (log) | 128 | 12.1 | 3.2 | ❗3.76x |
| `sinc` | x ∈ [−10, 10] | 128 | 24.0 | — | — |
| `sinc` | x ∈ ±⁠[10⁻³⁰⁰, 10¹⁵] (log) | 128 | 18.4 | — | — |

## Functions of arrays

| function | domain | inputs | xsf-rust ns | xsf ns | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| `logsumexp` | x ∈ [−50, 50]ⁿ<br>n ∈ {1, …, 20} | 128 | 148.0 | — | — |
| `logsumexp` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰]ⁿ (log)<br>n ∈ {1, …, 20} | 128 | 176.7 | — | — |
| `logsumexp` | x ∈ ([−50, 50] ∪ {±∞})ⁿ<br>n ∈ {1, …, 20} | 128 | 47.5 | — | — |
| `softmax` | x ∈ [−50, 50]ⁿ<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 155.2 | — | — |
| `softmax` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰]ⁿ (log)<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 177.4 | — | — |
| `softmax` | x ∈ ([−50, 50] ∪ {−∞})ⁿ<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 156.5 | — | — |
| `log_softmax` | x ∈ [−50, 50]ⁿ<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 231.7 | — | — |
| `log_softmax` | x ∈ ±⁠[10⁻³⁰⁰, 10³⁰⁰]ⁿ (log)<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 258.0 | — | — |
| `log_softmax` | x ∈ ([−50, 50] ∪ {−∞})ⁿ<br>n ∈ {1, …, 20}<br>j ∈ {0, …, n − 1} | 128 | 230.3 | — | — |
| `cevalpoly` | Re z, Im z ∈ [−2, 2]<br>c ∈ [−1, 1]ⁿ⁺¹<br>n ∈ {0, …, 20} | 128 | 84.1 | 62.3 | 1.35x |
| `cevalpoly` | Re z, Im z ∈ ±⁠[10⁻³, 1000] (log)<br>c ∈ ±⁠[10⁻³, 1000]ⁿ⁺¹ (log)<br>n ∈ {0, …, 20} | 128 | 85.4 | 62.5 | 1.37x |
| `poisson_binom_cdf` | k ∈ {0, …, n}<br>p ∈ [0, 1]ⁿ<br>n ∈ {1, …, 50} | 128 | 500.8 | — | — |
| `poisson_binom_cdf` | k ∈ {0, …, n}<br>p ∈ [10⁻¹⁰, 0.1]ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 512.7 | — | — |
| `poisson_binom_cdf` | k ∈ {0, …, n}<br>p ∈ (1 − [10⁻¹⁰, 0.1])ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 559.4 | — | — |
| `poisson_binom_pmf_all` | k ∈ {0, …, n}<br>p ∈ [0, 1]ⁿ<br>n ∈ {1, …, 50} | 128 | 369.9 | 2510.5 | 0.15x |
| `poisson_binom_pmf_all` | k ∈ {0, …, n}<br>p ∈ [10⁻¹⁰, 0.1]ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 376.6 | 2482.1 | 0.15x |
| `poisson_binom_pmf_all` | k ∈ {0, …, n}<br>p ∈ (1 − [10⁻¹⁰, 0.1])ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 356.0 | 2512.7 | 0.14x |
| `poisson_binom_cdf_all` | k ∈ {0, …, n}<br>p ∈ [0, 1]ⁿ<br>n ∈ {1, …, 50} | 128 | 496.8 | 2596.7 | 0.19x |
| `poisson_binom_cdf_all` | k ∈ {0, …, n}<br>p ∈ [10⁻¹⁰, 0.1]ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 499.0 | 2598.6 | 0.19x |
| `poisson_binom_cdf_all` | k ∈ {0, …, n}<br>p ∈ (1 − [10⁻¹⁰, 0.1])ⁿ (log)<br>n ∈ {1, …, 50} | 128 | 470.8 | 2583.9 | 0.18x |
| `wilcoxon_pmf_all` | n ∈ {0, …, 50}<br>k ∈ {0, …, n(n + 1)/2} | 126 | 4288.7 | 5239.6 | 0.82x |
| `wilcoxon_pmf_all` | n ∈ {51, …, 300}<br>k ∈ {0, …, n(n + 1)/2} | 128 | 959663.6 | 1154941.6 | 0.83x |
| `wilcoxon_cdf_all` | n ∈ {0, …, 50}<br>k ∈ {0, …, n(n + 1)/2} | 125 | 7159.6 | 7432.5 | 0.96x |
| `wilcoxon_cdf_all` | n ∈ {51, …, 300}<br>k ∈ {0, …, n(n + 1)/2} | 128 | 1084172.9 | 1334239.1 | 0.81x |
| `wilcoxon_pmf` | n ∈ {0, …, 50}<br>k ∈ {0, …, n(n + 1)/2} | 126 | 4228.9 | 5131.8 | 0.82x |
| `wilcoxon_pmf` | n ∈ {51, …, 300}<br>k ∈ {0, …, n(n + 1)/2} | 128 | 958806.3 | 1155484.2 | 0.83x |
| `wilcoxon_cdf` | n ∈ {0, …, 50}<br>k ∈ {0, …, n(n + 1)/2} | 125 | 6659.2 | 7447.4 | 0.89x |
| `wilcoxon_cdf` | n ∈ {51, …, 300}<br>k ∈ {0, …, n(n + 1)/2} | 128 | 1061784.4 | 1333918.1 | 0.80x |
| `wilcoxon_sf` | n ∈ {0, …, 50}<br>k ∈ {0, …, n(n + 1)/2} | 125 | 6857.5 | 6760.7 | 1.01x |
| `wilcoxon_sf` | n ∈ {51, …, 300}<br>k ∈ {0, …, n(n + 1)/2} | 128 | 1060549.4 | 1219492.3 | 0.87x |

## Method

- CPU `13th Gen Intel(R) Core(TM) i9-13900HX`
- Rust compiler `rustc 1.100.1 (20ddd0171 2026-11-25)` (release profile)
- C++ compiler `g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0` (`-O3 -DNDEBUG -std=c++17`, as in SciPy's wheels)
- Each program repeats calls on the same inputs to target 0.03 s per run. The table
  uses the least of 3 interleaved runs for each program, divided by its number of calls.
- Run `just bench` to regenerate this report. It needs `cargo`, `g++`, `uv`, and internet
  access for the first download of xsf.
