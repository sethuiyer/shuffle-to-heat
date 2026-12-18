# How a Shuffle Turns into Heat

**[Read the paper (PDF)](arithmetic-peaks.pdf) · [Download the interactive guide](index.html) · [Reproduce the figures](reproduce.py)** 

Podcast: https://huggingface.co/buckets/sethuiyer/cdn-shunyabar/tree/Card%20Shuffling%20Follows%20the%20Heat%20Equation.m4a


Shuffle a deck numbered 1 through *m*. Add up the running totals, stopping just before the last card. Which integers are unusually likely to divide the result?

The answer changes with the size of the divisor. After correcting for overlap between divisors, even the **sign** of the total weight in an interval can change as the interval widens. At the right scale, the graph of that total against the window width evolves according to the heat equation on a circle.

This repository accompanies *Arithmetic Peaks and Heat-Flow Transitions in Dirichlet Logarithmic Derivatives of Permutation Statistics* by **[Sethu Iyer](https://orcid.org/0009-0008-5446-2856), ShunyaBar Labs**.

## Certified sign reversal at 22 and 23 cards

For $j=5$ and $t=10$, the centred tilted half-period excess changes from **positive at 22 cards** to **negative at 23 cards**. Both sizes satisfy $j=\operatorname{round}(\sqrt{m-1})$.

| Deck size $m$ | Integers $n$ in the window | Certified interval for $F$ |
|---|---|---|
| 22 | 479–584 | $[0.0000834302783033,\,0.0000834302783035]$ |
| 23 | 547–667 | $[-0.0010542090054555,\,-0.0010542090054553]$ |

With $x=\mathbb{E}[T]/j$ and $Y=x/j$, the [research note](shuffle-averaging.pdf) gives the definitions behind the sum

$
F=\frac{1}{Y\log x}\sum_{x-Y/2\le n < x+Y/2}
\left(\frac{x}{n}\right)^t\bigl(W[a](n)-\Lambda(n)\bigr).
$

Neither window has an integer endpoint. The [verification code and exact histograms](sign-audit/) use integer permutation counts and rational interval arithmetic to bound the effect of logarithm rounding. Run `python3 sign-audit/verify.py` from the repository root to check both intervals with the Python standard library.

These two signs establish a finite reversal. Whether every later deck size has negative excess under this rounding rule remains open.

## Open problem — when does the sign become permanently negative?

[**Gcd averaging of shuffle logarithmic derivatives**](shuffle-averaging.pdf) · One-page research note · 18 December 2026

Under the paper’s critical scaling assumptions, the exponentially tilted half-period sum has a strictly negative limit for every $\nu,\beta>0$. How large must the deck be before the sum stays negative?

The note reports **+0.00659** for $m=16$, $j=4$. The limiting value for $\nu=1/3$ and $\beta=2$ is approximately **−0.02412**.

For a specified sequence of deck sizes and parameters satisfying the scaling assumptions, find an explicit threshold $m_0$ beyond which every sum along that sequence is negative. An error bound smaller than the magnitude of the limiting value for all $m \ge m_0$ would suffice.

## Start with the interactive guide

Download [`shuffle-to-heat.html`](index.html) and open it in a browser. On GitHub, choose **Download raw file**. The guide works offline, including the equations, diagrams and all nine experiments. Only the external reading links need internet access.

Three experiments worth trying:

- **Chapter 1 — Four cards.** Swap the first and last cards. Can you predict how much the score changes?
- **Chapter 6 — Heat and sign.** Increase the heat time and watch the fine structure disappear. Why does the curve still cross zero at exactly half a turn?
- **Chapter 8 — The finite experiment.** Choose 16 cards and set the width to 0.75. The raw sum is positive, but the sum after subtracting the prime-power contribution is negative. The gap shows why a limiting prediction need not hold for a small deck.

## The main result

For a uniform random permutation $\pi$ of $1,\ldots,m$, the sum of the running totals is

$$
T=\sum_{i=1}^{m}(m-i)\pi(i),\qquad N=\mathbb E T=\frac{m(m^2-1)}4.
$$

Measure divisibility against the uniform-residue benchmark by setting $a(n)=n\Pr(n\mid T)$. Define the weights $W$ recursively by

$$
\sum_{d\mid n} W(d)\,a(n/d)=a(n)\log n.
$$

If every ratio $a(n)$ were one, this rule would give the von Mangoldt function, which assigns $\log p$ to each positive power of a prime $p$ and zero elsewhere. For a finite shuffle, the same rule can produce negative weights.

Take a window $I=((1-\eta)N/j,(1+\eta)N/j]$ around the reciprocal centre $N/j$. The manuscript shows that when $j/\sqrt m\to\lambda>0$ and $j\eta\to s\ge0$,

$$
\frac{j^2}{N\log(N/j)}\sum_{n\in I}W(n)
\longrightarrow
\frac{2}{\pi}\sum_{k\ge1}\frac{\varphi(k)}{k^2}
 e^{-2\pi^2\lambda^2 k^2/9}\sin(2\pi k s).
$$

Euler’s totient function $\varphi$ sets the amplitude of each wave. The variance of the shuffle sets the heat time $t=\lambda^2/18$. The clock measures a change in observation scale, not the number of times the deck has been shuffled.

The paper also studies inversion counts, resolves the two window edges near rational jumps, and relates the initial loss of heat energy to the squared jump sizes.

## Reproduce the computations

Run from the directory containing `reproduce.py` with Python 3.10 or newer. No third-party Python packages are required.

```sh
python3 reproduce.py
```

The script computes exact permutation histograms for 8, 12 and 16 cards and checks the eight-card histogram against all 40,320 permutations. It uses floating-point arithmetic for logarithms, extracted weights and plotted curves. It rewrites `sample.tex`, `errors.tex`, `heat.tex`, `boundary.tex` and `finite.tex` beside the script.

