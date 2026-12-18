# How a Shuffle Turns into Heat

![img](https://github.com/sethuiyer/shuffle-to-heat/blob/main/dirichlet.jpg)

**[Read the Paper (PDF)](arithmetic-peaks.pdf)** | **[Interactive Guide](index.html)** | **[Reproduce Figures](reproduce.py)** | **[Audio Overview (m4a)](https://huggingface.co/buckets/sethuiyer/cdn-shunyabar/tree/Card%20Shuffling%20Follows%20the%20Heat%20Equation.m4a)**

This repository contains the data, code, and interactive demonstrations for the paper *Arithmetic Peaks and Heat-Flow Transitions in Dirichlet Logarithmic Derivatives of Permutation Statistics* by Sethu Iyer (ShunyaBar Labs).

## Overview

When you shuffle a deck of $m$ cards and calculate the running totals, which integers are most likely to divide the result?

While the initial distribution of divisors appears to be an arithmetic problem, the large-scale behavior of these statistics is governed by the heat equation on a circle. By correcting for overlaps between divisors using a recursive weighting system, we find that the "excess weight" in a given window evolves over time (as a function of deck size and observation scale) exactly like heat diffusing through a medium.

## The Main Result

For a uniform random permutation $\pi$ of $1, \dots, m$, let the sum of running totals be:
$$T = \sum_{i=1}^{m}(m-i)\pi(i)$$
The manuscript proves that under the critical scaling $j/\sqrt{m} \to \lambda > 0$, the sum of the arithmetic weights $W(n)$ in a window around the reciprocal centre $N/j$ converges to a Fourier series:

$$\frac{j^2}{N\log(N/j)}\sum_{n\in I}W(n) \longrightarrow \frac{2}{\pi}\sum_{k\ge1}\frac{\varphi(k)}{k^2} e^{-2\pi^2\lambda^2 k^2/9}\sin(2\pi k s)$$

Key properties:
*   **Amplitude:** Controlled by Euler’s totient function $\varphi(k)$.
*   **Diffusion:** The variance of the shuffle acts as the "heat time" $t = \lambda^2/18$.
*   **Transition:** As $t$ increases, fine arithmetic structures (high-frequency components) vanish, leaving a smooth heat-flow curve.

## Certified Sign Reversal

A specific prediction of the theory is that the sign of the total weight in a centered interval can flip as the deck size increases. We have certified a reversal between $m=22$ and $m=23$ cards.

| Deck size $m$ | Window of integers $n$ | Certified interval for $F$ | Sign |
| :--- | :--- | :--- | :--- |
| 22 | 479–584 | $[0.0000834302783033, 0.0000834302783035]$ | Positive |
| 23 | 547–667 | $[-0.0010542090054555, -0.0010542090054553]$ | Negative |

These bounds are calculated using exact rational interval arithmetic to account for logarithm rounding. To verify these results:
```bash
python3 sign-audit/verify.py
```

## Open Problem: Permanent Negativity

In the limit, the exponentially tilted half-period sum is strictly negative. However, for small decks (e.g., $m=16$), the sum can be positive.

**The Challenge:** Find an explicit threshold $m_0$ such that for all $m > m_0$, the sum remains negative for a given parameter sequence. A proof requires an error bound smaller than the magnitude of the limiting value. Details are available in the [research note](shuffle-averaging.pdf).

## Getting Started

### Interactive Guide
The file `index.html` is a standalone, offline dashboard containing nine experiments. It visualizes:
*   How swapping cards changes the total score.
*   The evolution of the heat curve.
*   The gap between finite deck data and limiting predictions.

### Reproduction
The provided Python script calculates exact permutation histograms for decks of size 8, 12, and 16. It requires no third-party libraries.

```bash
# Requires Python 3.10+
python3 reproduce.py
```

The script generates the following LaTeX data files:
*   `sample.tex`, `errors.tex`: Statistical error bounds.
*   `heat.tex`, `boundary.tex`: Heat equation transition data.
*   `finite.tex`: Comparisons of finite deck sizes against theory.

## Repository Structure

*   `arithmetic-peaks.pdf`: The full research paper.
*   `shuffle-averaging.pdf`: Technical note on the open problem.
*   `sign-audit/`: Scripts and histograms for certified sign verification.
*   `reproduce.py`: Main computation engine for figures and histograms.
*   `index.html`: Interactive browser-based laboratory.

---
**Author:** Sethu Iyer, ShunyaBar Labs.
**License:** Refer to the repository's license file for usage terms.
