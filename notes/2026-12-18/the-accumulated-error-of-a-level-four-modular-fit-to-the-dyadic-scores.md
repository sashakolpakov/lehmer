# The accumulated error of a level-four modular fit to the dyadic scores

At every dyadic width the actual log scores determine a series whose unique closest weight-two form on $\Gamma_0(4)$ is the same Eisenstein series. Its relative error $e_j$ has a positive formula. The errors at almost all widths can be small on either side of the positive-gap question. Their accumulated size recovers the infimum exactly. A separate one-width inequality distinguishes the degree-ten benchmark from a drop.

Let $P$ range over the monic minimal polynomials of nontorsion algebraic units. Let $P^{[m]}$ be the monic polynomial on the $`m`$th powers of its roots, with multiplicity, and let the coefficient norm sum absolute values. Set

```math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad m_j=64\cdot 2^j,\qquad
 g_j=\ln G_{m_j},\quad a_j=g_j/m_j,\quad h=\inf_P\ln M(P).
```

The sequence $a_j$ decreases to $h$. Indeed the log score of a degree-$`d`$ polynomial lies between $m\ln M(P)+d\ln2$ and $m\ln M(P)+2d\ln2$. Root squaring gives $g_{j+1}\le 2g_j-d\ln2$ for every winner of degree $d$ at $m_j$. Testing each fixed polynomial proves the limit. Applying the two score bounds to a winner at $2m_j$ also gives $g_j\le 2g_{j+1}$, so $a_{j+1}\ge a_j/4$. [Score inequalities and persistence after a drop](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A classical form and its exact error

Put $q=e^{2\pi iz}$, $\sigma_1(u)=\sum_{d\mid u}d$, and define

```math
 E(z)=\sum_{u\ge1,\ u\ {\rm odd}}\sigma_1(u)q^u,\qquad
 F_j(z)=\sum_{k\ge0}2^k\frac{a_{j+k}}{a_j}E(2^k z),\qquad
 A_j(z)=F_j(z)-2F_j(2z).
```

The coefficient of $q^{2^k}$ in $F_j$ is the ratio $g_{j+k}/g_j$. The odd divisor sum specifies how we extend these dyadic data to the other Fourier indices. Write $`\|f\|_*=\sup_{x\in\mathbb R,\ y>0}y^2|f(x+iy)|`$ and take the infimum below over holomorphic forms of weight two and trivial character. Then

```math
 e_j:=\frac{\inf_{f\in M_2(\Gamma_0(4))}\|A_j-f\|_*}{\|E\|_*}
 =1-\frac{t_j}{a_j},\qquad t_j=\sum_{k\ge0}2^{-k-1}a_{j+k}.
```

The unique minimizing form is $E$ for every $j$. The level stays four as the width tends to infinity.

For the proof, $E=(-E_2(z)+3E_2(2z)-2E_2(4z))/24$ is modular of weight two. The level-four weight-two space has dimension two, and the constant term at infinity is a nonzero functional on it. Its kernel is therefore spanned by $E$. Any form at finite distance from $A_j$ must lie in this kernel. The odd Fourier support gives $E(z+1/2)=-E(z)$. Jacobi's formula and theta inversion give $y^2E(iy)=\vartheta_4(0\mid i/(2y))^4/64$, with supremum and limit at zero both equal to $1/64$. Positivity of the Fourier coefficients then gives $`\|E\|_*=1/64`$. [Level-four weight-two space](https://www.imo.universite-paris-saclay.fr/~samuel.lelievre/papers/LeRo1/2005/LeRo1_2up.pdf#page=5) · [Odd-divisor identity and cusp normalization](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md) · [Jacobi transformations](https://dlmf.nist.gov/20.7#viii)

Write $w_k=2^k(a_{j+k-1}-a_{j+k})/a_j$ for $k\ge1$. The dilation difference gives $E-A_j=\sum_{k\ge1}w_kE(2^kz)$ with nonnegative weights. The norm of $E(2^kz)$ is $`4^{-k}\|E\|_*`$. The sum converges in this norm, and each term attains its limiting norm at cusp zero. Every term has the same radial value at cusp $1/2$ because its dilation is even. Thus the two scaled cusp limits of $`(A_j-\lambda E)/\|E\|_*`$ are $1-\lambda-s$ and $-(1-\lambda)-s$, with

```math
 s=\sum_{k\ge1}4^{-k}w_k
   =\frac1{a_j}\sum_{k\ge1}2^{-k}(a_{j+k-1}-a_{j+k})
   =1-\frac{t_j}{a_j}.
```

Their maximum absolute value is at least $\sqrt{s^2+|1-\lambda|^2}$. At $\lambda=1$ the triangle inequality gives the matching upper bound $s$ on the whole upper half-plane. This proves the assertion. It also gives finite enclosures for $e_j$. Keeping the terms through $k=K$ in the positive difference sum costs at most $2^{-K-1}a_{j+K}/a_j$, by telescoping the remaining differences.

## The total error and the gap

Since $a_{j+k}\ge4^{-k}a_j$, we have $0\le e_j\le3/7$. The identity $t_{j+1}=2t_j-a_j$ gives

```math
 \frac{t_{j+1}}{t_j}=\frac{1-2e_j}{1-e_j},\qquad
 \frac h{a_0}=(1-e_0)\prod_{j\ge0}\frac{1-2e_j}{1-e_j}.
```

The product is the limit of its partial products, including when it is zero. On $[0,3/7]$ the function $\ln((1-e)/(1-2e))$ is bounded above and below by positive constant multiples of $e$ and is at least $e$. Consequently $h>0$ exactly when $\sum_j e_j<\infty$. More precisely, if $H_0$ is the logarithmic measure of the degree-ten benchmark, a smaller unit exists exactly when some finite partial sum

```math
 -\ln(1-e_0)+\sum_{j=0}^{J}\ln\frac{1-e_j}{1-2e_j}
```

exceeds $\ln(a_0/H_0)$. The partial sum equals $\ln(a_0/t_{J+1})$. Its terms are nonnegative. Each strict crossing can thus be certified with sufficiently long finite enclosures for the finitely many errors involved.

Unconditionally the classical degree-height bound gives $a_j\gg(\ln j/j)^3$ for large $j$. Indeed $d=O(m_j)$ at a winner by the degree cost and a fixed benchmark, and the height bound applies uniformly over these degrees. Bounded degrees have a positive minimum by finiteness at bounded measure. Since $t_j\ge a_j/2$, the telescope gives

```math
 \sum_{j=0}^{J} e_j
 \le 3\ln(J+2)-3\ln\ln(J+2)+O(1).
```

In particular at most $O(\eta^{-1}\ln(J+2))$ of the first $J+1$ scales have relative error greater than $\eta$, and $\liminf_{j\to\infty} j e_j\le3$. This proximity to a single classical modular form is unconditional. A uniform bound on the accumulated error would prove the positive gap. [Voutier on the degree-height bound](https://arxiv.org/pdf/1211.3110#page=2)

## Which arithmetic quantities control the modular error

At each width choose any winning degree $d_j$, allowing different choices in case of a tie. Then

~~~math
 \frac{\ln 2}{4}\sum_{j\ge0}\frac{d_j}{g_j}
 \ \le\ \sum_{j\ge0}e_j
 \ \le\ 3\ln 2\sum_{j\ge1}\frac{d_j}{g_j}.
~~~

Indeed $d_j\ln2\le 2g_j-g_{j+1}\le3d_{j+1}\ln2$. The upper bound follows by testing a winner at $2m_j$ back at $m_j$ and applying the two score bounds to that polynomial. The positive formula for the modular error reads $g_j e_j=\sum_{k\ge1}4^{-k}(2g_{j+k-1}-g_{j+k})$. Keeping $k=1$ gives $e_j\ge d_j\ln2/(4g_j)>0$ at every scale, and gives the lower bound after summation. For the upper bound use $g_{j+k}\le2^k g_j$, interchange the nonnegative sums, and sum $2^{-k}$ over $k\ge1$. Thus the summability required for a gap can be tested on the original scores and their winning degrees.

## The first drop on the original widths

A first drop means the first $m_j$ with $G_{m_j}$ strictly below the score of the degree-ten Lehmer polynomial. The scaled error obeys separated bounds,

| Outcome | Scaled distance $g_j e_j$ |
| --- | --- |
| The benchmark always wins | At most $(25/3)\ln 2$ at every width |
| A drop occurs | At least $(56/3)\ln 2$ at the drop width and every later width |

To prove the first line write $g_j=m_j H_0+c_j$ with $10\ln2\le c_j\le20\ln2$. The formula for $t_j$ gives

```math
 g_j e_j=\tfrac12c_j-\sum_{k\ge1}2^{-2k-1}c_{j+k}
 \le \big(10-10/6\big)\ln2.
```

For the second line use the established comparison that every winner at and after the first drop has degree at least 56. Root squaring then gives $2g_{r}-g_{r+1}\ge56\ln2$ throughout that tail. The positive difference formula at $j$ reads

```math
 g_j e_j=\sum_{k\ge1}4^{-k}(2g_{j+k-1}-g_{j+k}).
```

The weights sum to $1/3$. Thus an upper estimate strictly below $(56/3)\ln2$ at arbitrarily large widths would prove that the benchmark persists. The logarithmic bound on the sum of relative errors does not supply this estimate on the scaled errors. [Degree threshold at the first strict drop](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
