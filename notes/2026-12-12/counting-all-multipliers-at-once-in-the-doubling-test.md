# Counting all multipliers at once in the doubling test

Let $p$ be an odd prime, let $n=\lceil\log_2p\rceil$, and write $U_x(h)=\prod_{j=0}^{n-1}|\cos(\pi hx^j/p)|$ for the Fourier amplitude of the ordinary binary sum at multiplier $x\ne0$. In the main criterion put $k=\lfloor n^{1/4}\rfloor$ and
```math
 A_x=\{h:p^{-1/2}e^{-n^{-1/4}}\le U_x(2^i h)\le p^{-1/2}
                    \text{ for every }0\le i\lt k\},\qquad R_x=|A_x|.
```
Write $E_p$ for the multipliers of order greater than $(\log_2 p)^2$. For a nonzero residue $y$ count ordered pairs of returning frequencies with product $y$, summed over all eligible multipliers:
```math
        J_p(y)=\sum_{x\in E_p}\#\{h\ne0:h\in A_x,\ y/h\in A_x\}.
```

**Lehmer's conjecture is equivalent to the existence of a fixed $c>0$ such that on a relative-density-one set of primes there is at least one $y\ne0$ with $J_p(y)\le p^{1-c}$.** The choice of $y$ can depend on the prime. Another equivalent criterion on a relative-density-one set of primes is $\sum_{x\in E_p} R_x^2\le p^{2-c}$ with some fixed $c>0$. In these tests all the eligible multipliers are summed before applying the bound. [Pointwise doubling criterion](when-a-doubling-orbit-stays-in-one-fourier-interval.md) · [Ordinary subset-sum formulation](https://arxiv.org/abs/1810.13363)

The first ingredient is an unconditional bound along **every** sequence of primes:
```math
             \sum_{x\ne0}R_x \le p\,\exp(O(n/k+\log n)).                \tag{1}
```
Thus for any $t>0$, the number of multipliers with $R_x>\exp(O(n/k+\log n)+t)$ is at most $p e^{-t}$, with the constant from (1). In particular for $k=\lfloor n^{1/4}\rfloor$ all but $o(p)$ multipliers have at most $\exp(O(n^{3/4}))$ returning frequencies. The same estimate (1) holds for the upper tail $U_x(2^i h)\ge p^{-a}e^{-w}$ with any fixed $0<a<1$, any $0<w\le1$, and $k\to\infty$, $k\le n$. Constants then depend on $a$. A single visit at $a=1/2$ has typical count $p^{0.842577439630\ldots+o(1)}$. [Single-visit count](the-typical-number-of-frequencies-in-the-prescribed-annulus-at-every-prime.md)

## Counting hits in a short interval over all multipliers

The identity $\prod_{i=0}^{k-1}|\cos(\pi2^it)|=|\sin(\pi2^kt)|/(2^k|\sin(\pi t)|)$ provides a bounded contribution at each power position. Namely $Y(t)=\log|\sin(\pi2^kt)/\sin(\pi t)|\le k\log2$, with its limiting value at zero. If every visit satisfies the upper-tail condition, the sum of the $Y(hx^j/p)$ over the $n$ sites is at least $k(n\log2-a\log p-w)$. Consequently at least $\eta n$ sites have $Y\ge \sigma k$, where $\eta,\sigma>0$ depend only on $a$ for sufficiently large $p$. At each such site $`\|hx^j/p\|_{\mathbb R/\mathbb Z}\le e^{-\sigma k}/2`$, using $`|\sin\pi t|\ge2\|t\|`$. [Pointwise small-interval consequence](which-multipliers-can-have-many-long-doubling-runs-in-one-fourier-interval.md#a-positive-fraction-of-the-phases-is-exponentially-small)

Consider more generally any frequency having at least $\eta n$ sites within $e^{-\sigma k}$ of an integer. Take $H=\lfloor \exp(\sigma' k)\rfloor$ with $0<\sigma'<\min(\sigma/3,(\log2)/3)$ and $m=\lceil\log p/\log H\rceil$. Then $H<p$ and $m\le\eta n/2$ eventually. Set
```math
       f(t)=\left|H^{-1}\sum_{u=0}^{H-1}e^{2\pi iut}\right|^2 .
```
This function has nonnegative Fourier coefficients of sum one and grid mean $1/H$. It exceeds $1/2$ on the required short interval for large $k$. Choose a uniform $m$-element subset $T$ of the $n$ sites. At a counted pair $(x,h)$,
```math
   \mathbb E_T\prod_{j\in T} f(hx^j/p)\ \ge
        \ 2^{-m}\frac{\binom{\lfloor\eta n\rfloor}{m}}{\binom nm}
                   \ \ge\ (\eta/5)^m
```
for all sufficiently large $n$. On the other hand, on averaging in $h$ for any fixed mask, a Fourier tuple survives exactly when its coefficient polynomial vanishes at $x$. The zero polynomial contributes $H^{-m}$. Every other coefficient polynomial is nonzero modulo $p$ and has degree at most $n-1$, hence at most $n-1$ roots there. Positivity and total coefficient mass one give
```math
 \sum_{x\ne0}\sum_h\prod_{j\in T}f(hx^j/p)
        \le p(p-1)H^{-m}+p(n-1).
```
Since $H^m\ge p$ and $m=O_a(1+n/k)$, this proves (1) and the same bound for the larger short-interval event.

There is also a range where a typical multiplier admits no nonzero returning frequency. If $h\ne0$ has the stipulated hits, the distinct frequencies $u h$ for $1\le u\le \lfloor e^{\sigma k/2}\rfloor$ have at least the same number of hits within $e^{-\sigma k/2}$. Decrease $\sigma$ initially if necessary so that these integers are below $p$. Applying the preceding bound at this wider interval shows that the number of multipliers with even one nonzero return is at most
```math
                p\exp(-\sigma k/2+O_a(n/k+\log n)).                    \tag{2}
```
For $k\ge C_a\sqrt n$ with $C_a$ sufficiently large, this is $p\exp(-c_a k)$. The upper-tail condition automatically includes zero. Equation (2) counts only nonzero frequencies.

## A single residue with few factorizations

The pointwise Lehmer criterion gives $R_x\le p^{1-c_0}$ on a relative-density-one set of primes for all eligible $x$ under Lehmer. Combining with (1) bounds $\sum_{x\in E_p}R_x^2$ by $p^{2-c_0+o(1)}$. Conversely each $R_x^2$ is a nonnegative summand, so any fixed power saving on the squared count implies one on the pointwise counts. Also
```math
                     \sum_{y\ne0}J_p(y)=\sum_{x\in E_p}R_x^2
```
since the prescribed interval excludes zero frequency. Averaging in $y$ proves the necessary bound for the minimum. Under Lehmer, a fixed power saving in fact holds at all but $O(p^{1-c_0/2+o(1)})$ of the nonzero products after decreasing the saving to $c_0/2$.

To prove the converse for the minimum, suppose there are fixed nontorsion units $\beta$ with $M=M(\beta)>1$ arbitrarily close to one. The construction of simultaneous returns gives an eligible $x$ on a positive proportion of primes in each sufficiently large dyad and a ball of radius $r$ in the scaled trace lattice's ambient space. Every lattice point in that ball reduces to a returning frequency. The lattice covering radius is $o(r)$, the dimension is $D=O_\beta(k)$, and the proof counts at least $p^{1-\log_2M-o(1)}$ different characters in any concentric ball of radius $r/4$. The same count holds for a ball of radius $r/4$ centered at zero, by the identical volume and period calculation. [Counting characters in the scaled ball](when-a-doubling-orbit-stays-in-one-fourier-interval.md#counting-prime-field-characters-near-this-trajectory)

Choose a lattice point within $r/4$ of the trajectory center and let $z$ be its frequency. Let $D_0\subset\mathbb F_p$ be the frequencies of the lattice points in the centered radius-$`r/4`$ ball at zero. The triangle inequality gives $z+D_0-D_0\subset A_x$. Define
```math
       W(h)=\frac{\#\{(u,v)\in D_0^2:h=z+u-v\}}{|D_0|}.
```
It takes values in $[0,1]$, vanishes off $A_x$, has mean $\mu=|D_0|/p$, and its normalized Fourier coefficients have absolute values summing to one. The latter follows from Parseval for the autocorrelation, since its unshifted value at zero is one. For any $y\ne0$, expand $\sum_{h\ne0}W(h)W(y/h)$ into additive characters. The zero pair contributes $(p-1)\mu^2$. With exactly one nonzero index the inner character sum is $-1$. With both indices nonzero the complete Kloosterman sum has modulus at most $2\sqrt p$. Thus simultaneously at every nonzero $y$,
```math
       J_p(y)\ge (p-1)\mu^2-2\sqrt p .
```
This comparison uses the classical Weil bound; the residue $y$ can be chosen after all returning sets have been counted. [Weil's bound and the Fourier expansion](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#individual-frequencies-and-every-prescribed-nonzero-product)

Given any proposed $c>0$, choose a fixed unit with $\log_2M<\min(c/3,1/5)$. Then the last bound exceeds $p^{1-c}$ at every $y$ on a positive relative proportion of primes. This contradicts the asserted density-one bound for the smallest $J_p(y)$ and proves the equivalence. Obtaining this power saving for one residue remains open.
