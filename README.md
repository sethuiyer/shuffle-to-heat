# How a Shuffle Turns into Heat

![How a Shuffle Turns into Heat](dirichlet.jpg)

**[Read the Paper (PDF)](arithmetic-peaks.pdf)** | **[Live Guide](https://sethuiyer.github.io/shuffle-to-heat/)** | **[Offline Guide (`index.html`)](index.html)** | **[Reproduce Figures](reproduce.py)** | **[Audio Overview (m4a)](https://huggingface.co/buckets/sethuiyer/cdn-shunyabar/tree/Card%20Shuffling%20Follows%20the%20Heat%20Equation.m4a)**

Shuffle a deck numbered $1$ through $m$. Add up the running totals, stopping just before the last card. Which integers are unusually likely to divide the result?

The answer changes with the size of the divisor. After correcting for overlap between divisors, even the sign of the total weight in an interval can change as the interval widens. At the right scale, the graph of that total against the window width evolves according to the heat equation on a circle.

This repository accompanies *Arithmetic Peaks and Heat-Flow Transitions in Dirichlet Logarithmic Derivatives of Permutation Statistics* by Sethu Iyer, ShunyaBar Labs.

## The Main Result

For a uniform random permutation $\pi$ of $1, \dots, m$, the sum of the running totals and its mean are:

$$T = \sum_{i=1}^{m}(m-i)\pi(i), \qquad N = \mathbb{E}[T] = \frac{m(m^2 - 1)}{4}.$$

Measure divisibility against the uniform-residue benchmark by setting $a(n) = n\Pr(n \mid T)$. Define the arithmetic weights $W$ recursively by:

$$\sum_{d \mid n} W(d)\,a(n/d) = a(n)\log n.$$

If every ratio $a(n)$ were $1$, this rule would yield the von Mangoldt function $\Lambda(n)$, which assigns $\log p$ to each positive power of a prime $p$ and zero elsewhere. For a finite shuffle, the same rule can produce negative weights.

Take a window $I = \bigl((1 - \eta)N/j,\, (1 + \eta)N/j\bigr]$ around the reciprocal centre $N/j$. The manuscript proves that when $j/\sqrt{m} \to \lambda > 0$ and $j\eta \to s \ge 0$,

$$\frac{j^2}{N\log(N/j)}\sum_{n \in I} W(n) \longrightarrow \frac{2}{\pi}\sum_{k \ge 1}\frac{\varphi(k)}{k^2} e^{-2\pi^2\lambda^2 k^2/9}\sin(2\pi k s).$$

Key properties:

- **Amplitude:** Euler’s totient function $\varphi(k)$ sets the amplitude of each wave.
- **Diffusion:** The variance of the shuffle sets the heat time $t = \lambda^2/18$. The clock measures a change in observation scale, not the number of times the deck has been shuffled.
- **Transition:** As $t$ increases, high-frequency arithmetic structure vanishes, leaving a smooth heat-flow curve.

The paper also studies inversion counts, resolves the two window edges near rational jumps, and relates the initial loss of heat energy to the squared jump sizes.

## Certified Sign Reversal

For $j = 5$ and $t = 10$, the centred tilted half-period excess $F$ flips from positive at $22$ cards to negative at $23$ cards. Both sizes satisfy $j = \mathrm{round}(\sqrt{m - 1})$.

With $x = \mathbb{E}[T]/j$ and $Y = x/j$, the research note defines:

$$F = \frac{1}{Y\log x}\sum_{x - Y/2 \le n < x + Y/2}\left(\frac{x}{n}\right)^t \bigl(Wa - \Lambda(n)\bigr).$$

| Deck size $m$ | Integers $n$ in window | Certified interval for $F$ | Sign |
| :--- | :--- | :--- | :--- |
| 22 | 479–584 | $[0.0000834302783033,\, 0.0000834302783035]$ | Positive |
| 23 | 547–667 | $[-0.0010542090054555,\, -0.0010542090054553]$ | Negative |

Neither window has an integer endpoint. The verification code and exact histograms use integer permutation counts and rational interval arithmetic to bound the effect of logarithm rounding. Run from the repository root with the Python standard library:

```bash
python3 sign-audit/verify.py
```

These two signs establish a finite reversal. Whether every later deck size remains negative under this rounding rule remains open.

## Open Problem: Permanent Negativity

*Gcd averaging of shuffle logarithmic derivatives* · [One-page research note (`shuffle-averaging.pdf`)](shuffle-averaging.pdf) · 18 December 2026

Under the paper’s critical scaling assumptions, the exponentially tilted half-period sum has a strictly negative limit for every $\nu, \beta > 0$. The note reports $+0.00659$ for $m = 16, j = 4$, whereas the limiting value for $\nu = 1/3$ and $\beta = 2$ is approximately $-0.02412$.

**The challenge:** For a specified sequence of deck sizes and parameters satisfying the scaling assumptions, find an explicit threshold $m_0$ beyond which every sum along that sequence is negative ($m \ge m_0$). An error bound smaller than the magnitude of the limiting value for all $m \ge m_0$ would suffice.

## Interactive Guide

Open the [live guide](https://sethuiyer.github.io/shuffle-to-heat/), or download raw `index.html` and open it locally. The guide works offline—including equations, diagrams, and all nine experiments; only external reading links require internet access.

Three experiments worth trying:

- **Chapter 1 — Four cards:** Swap the first and last cards. Can you predict how much the score changes?
- **Chapter 6 — Heat and sign:** Increase the heat time and watch the fine structure disappear. Why does the curve still cross zero at exactly half a turn?
- **Chapter 8 — The finite experiment:** Choose $16$ cards and set the width to $0.75$. The raw sum is positive, while the sum after subtracting the prime-power contribution is negative—showing why a limiting prediction need not hold for a small deck.

## Reproduce the Computations

Requires Python 3.10 or newer with no third-party packages:

```bash
python3 reproduce.py
```

The script computes exact integer permutation histograms for $8$, $12$, and $16$ cards, and checks the $8$-card histogram against all $40{,}320$ permutations. Unlike `sign-audit/verify.py`, it uses **floating-point arithmetic** for logarithms, extracted weights, and plotted curves. It rewrites `sample.tex`, `errors.tex`, `heat.tex`, `boundary.tex`, and `finite.tex` beside the script.

## Repository Structure

- `arithmetic-peaks.pdf` / `arithmetic-peaks.tex`: Full manuscript PDF and LaTeX source.
- `shuffle-averaging.pdf`: One-page research note stating the finite-size sign problem.
- `sign-audit/`: Exact integer histograms and rational-interval verifier (`verify.py`).
- `reproduce.py`: Figure and table regeneration script (8, 12, and 16 cards).
- `index.html`: Standalone interactive guide (10 chapters, 9 experiments).
- `dirichlet.jpg`: Header illustration.
- `sample.tex`, `errors.tex`, `heat.tex`, `boundary.tex`, `finite.tex`: Generated LaTeX tables and plot data.
- `.github/workflows/`: GitHub Pages deployment workflow.

---

**Author:** Sethu Iyer, ShunyaBar Labs.
