# Nonbinary joint BP density evolution on independent (2,6) check graphs

This benchmark compares extension degrees 1–9 for joint sum-product decoding under independent qubit depolarizing errors and perfect syndromes. The X and Z checks use the same symbol variables and independently sampled regular graphs. Each matrix has column weight 2 and row weight 6. Edge labels are independent and uniform, either over all nonzero field elements in polynomial coordinates or over the elements of a type-II optimal normal basis.

At degree 9, the observed transition was **9.325–9.350%** for type-II basis labels and **9.5750–9.5875%** for all nonzero labels. These intervals describe finite-population calculations on a computation tree. A fixed pair-partition CSS code has additional overlap and coefficient constraints and requires its own performance evaluation.

[Theory and proofs](THEORY.md) · [Benchmark overview (PDF)](figure/de-overview.pdf) · [Enlarged plots (PDF)](figure/de-detail.pdf) · [Numerical endpoints](figure/type_ii_onb_de_20261204/summary.json) · [Run index](raw/index.json)

## Interpreting the plot

| Degrees | Meaning of the endpoints |
| --- | --- |
| 1 | The two ensembles coincide. The exact BP threshold is $(9-6\sqrt{2})/20$, about 2.573593%. |
| 2, 3 | The upper endpoint is a stability bound. At the lower test point the estimated message statistic entered a certified local convergence region. Entry from the channel initialization was evaluated numerically. |
| 4–9 | The endpoints are the highest tested rate where every selected run passed and the lowest where none passed, at the stated populations and iteration limits. A type-II basis exists in this range for degrees 5, 6 and 9. |

The two ordinary stopping conditions must both hold on three successive evaluations. For example, the type-II degree-5 test at 8.900% passed on two of three seeds within 800 iterations and on all three within 1,200. The width of an observed transition has no assigned confidence level. The [theory note](THEORY.md) gives the update equations, the error statistic and the assumptions behind the analytic results.

## Reproduce the results

Run these commands at the repository root. The first check uses only the Python standard library (Python 3.10 or later).

```sh
python3 verify.py
```

This verifies the file manifest, the 250 archived histories, the binary certificate and the two plotted label families over all nine degrees. Of the 250 histories, 164 use type-II labels and 86 use all nonzero labels. The [index](raw/index.json) identifies the stage, physical error rate, seed and iteration limit of each run. Each linked history records the population or proposal count.

To recompute the directional spectral bounds and contraction certificates and render the two PDF plots, install NumPy, SciPy and Matplotlib.

```sh
python3 verify.py --certificates
python3 plot_benchmark.py
```

The PDF reference plots were rendered with Matplotlib 3.11.2 and its bundled DejaVu Sans font. The optional `python3 verify.py --figure` compares the historical combined PNG pixel for pixel. That check uses Matplotlib 3.10.1 and Pillow. The data and certificate checks are independent of the plotting backend.

The C++17 population engines are in [src/all_nonzero](src/all_nonzero/) and [src/type_ii](src/type_ii/). To print the compile and run commands for an archived trajectory, pass its index path and an unused output filename outside this checkout.

```sh
python3 replay.py raw/type_ii/gf32_iterations/ordinary_m5_p0.089000000000_s2026120481.json ../replay-m5.json
```

Execute the two printed commands. They use the original C++17 optimization flags, population, seed, iteration cap, evaluation cadence and stopping target. Runtime fields depend on the machine. The original simulations ran on arm64 Macs with Apple Clang. To test the field arithmetic and SPA updates against independent dense and polynomial-coordinate oracles in a disposable checkout, run:

```sh
clang++ -std=c++17 -O3 src/type_ii/de_engine.cpp -o src/type_ii/de_engine
python3 src/type_ii/verify_updates.py
```

## Citation

*Nonbinary joint BP density evolution on independent (2,6) check graphs*, version 1.0.0, 2026. [Versioned source and data](https://github.com/kasaikenta/nonbinary-joint-bp-de/tree/v1.0.0) · [Citation metadata](CITATION.cff).

## 日本語

各型の列重み2・行重み6を保ち、直交条件を課さずに独立に選んだ二つの検査グラフ上で、多元同時BPの密度発展を比較する。次数9のタイプII基底要素で観測した遷移区間は9.325–9.350%である。符号設計に使うベンチマークの前提・証明と、数値結果を再検証する手順を上に示す。
