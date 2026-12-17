# A summable cubic bound on the partition coefficients

For each monic minimal polynomial $P$ of a nontorsion algebraic unit, write $H_P=\ln M(P)$. At width $n$ raise its roots to their $n$th powers, keeping multiplicities, and call the resulting polynomial $P^{[n]}$. Let $G_n$ be the minimum of $2^{\deg P}\|P^{[n]}\|_1$, where the norm sums the absolute coefficients. Let $d_n$ be the least degree achieving this minimum. Define

~~~math
 \Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n}=\sum_{N\ge0}b_Nq^N,\qquad
 T(X)=\sum_{N\ge X}\left(\frac{\ln b_N}{N}\right)^3\quad (X\ge1).
~~~

The coefficient $b_N$ counts partitions of $N$ with $d_n$ colors for each part of size $n$. Its logarithm satisfies the unconditional cubic bound

~~~math
 T(1)\le 24\zeta(3)\sum_{n\ge1}\frac{d_n}{n^2}<\infty.                 \tag{1}
~~~

If $h=\inf_P H_P=0$, the rate at which this convergent tail tends to zero satisfies

~~~math
 T(X)\gg\left(\frac{\ln\ln X}{\ln X}\right)^3
 \qquad\text{for every sufficiently large }X.                          \tag{2}
~~~

Consequently an upper bound $T(X_j)=o((\ln\ln X_j/\ln X_j)^3)$ along any sequence $X_j\to\infty$ would prove $h>0$. This is an estimate on a tail, so it controls contributions from every degree of the partition series beyond each chosen cutoff. Its validity for the actual coefficients is open. [Pointwise growth order and a local Mellin test for the same product](the-growth-order-of-the-winning-degree-partition-coefficients.md)

## A finite integral bounds the sum of cubes

Put $c=\ln2$ and $f(s)=\inf_P(H_P+sc\deg P)$ for $s>0$. The elementary score bounds $nH_P+c\deg P\le\ln(2^{\deg P}\|P^{[n]}\|_1)\le nH_P+2c\deg P$ give

~~~math
 \frac{c d_n}{2n}\le f(2/n)-f(1/(2n)).
~~~

Indeed, the width-$n$ winner has $H_P+cd_n/n\le f(2/n)$ and $H_P+cd_n/(2n)\ge f(1/(2n))$. On $2^j\le n<2^{j+1}$ the right side is at most $f(2^{1-j})-f(2^{-j-2})$. These differences telescope with multiplicity at most three because $f$ is increasing and $f(0+)=h$. Summing first over each block and then over $j$ gives $\sum_n d_n/n^2<\infty$.

Set $L(t)=\ln\Pi(e^{-t})$ and $K(u)=-\ln(1-e^{-u})$. Expanding the logarithm and integrating nonnegative terms gives

~~~math
 \int_0^\infty tL(t)\,dt=\zeta(3)\sum_n d_n/n^2.
~~~

If $(\ln b_N)/N\ge u>0$, positivity of the coefficients gives $L(u/2)\ge uN/2$. There are therefore at most $2L(u/2)/u$ such positive integers $N$. Integrating this count against $3u^2\,du$ proves (1).

## A tail required by vanishing height

Write $a_n=(\ln G_n)/n$. Testing each fixed candidate gives $a_n\to h$ and $d_n=O(n)$. Testing a width-$m$ winner at $n$ gives $a_n\le a_m+2cd_m/n$. For each $i$ choose $w_i\in[2^i,2^{i+1})$ minimizing $d_n$ there. Telescoping the last comparison over $w_j,w_{j+1},\ldots$ gives

~~~math
 a_{w_j}-h\le4c\sum_{i>j}\frac{d_{w_i}}{2^i}
          \le16c\sum_{n\ge2^{j+1}}\frac{d_n}{n^2}.
~~~

If $h=0$, the winning degrees escape every bounded set since $a_n\to0$ and nontorsion units of bounded degree have a positive height minimum. The degree bound of Dobrowolski gives $a_{w_j}\ge H_{P_{w_j}}\gg(\ln j/j)^3$, using $d_{w_j}=O(2^j)$ for a least-degree winner $P_{w_j}$. Taking $j=\lceil\log_2 X\rceil$ gives the lower bound in (2) for $\sum_{n\ge X}d_n/n^2$. [Height estimate in the dyadic degree argument](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

To pass to coefficients, first observe that

~~~math
 \int_0^{1/X} tL(t)\,dt
   =\sum_{n\ge1}\frac{d_n}{n^2}\int_0^{n/X} u K(u)\,du
   \ge\left(\int_0^1uK(u)\,du\right)\sum_{n\ge X}\frac{d_n}{n^2}.
~~~

For the other direction, $b_N$ is nondecreasing by padding with ones in a fixed color. Extract the factor $e^{-tN/2}$ from every term of the partition series. Bound the remaining factor by its supremum and group the possible indices in $(k/2,k]$ for $k=1,2,4,\ldots$. This gives

~~~math
 L(t)\le K(t/2)+\sum_{k=1,2,4,\ldots}(\ln b_k-tk/4)_+.
~~~

Here $y_+=\max(y,0)$. We have $\ln b_k=O(k^{2/3})$ since $d_n=O(n)$ gives $L(t)=O(t^{-2})$ and $\ln b_k\le kt+L(t)$ at $t=k^{-1/3}$. In the integral up to $1/X$ the terms with $k<X$ thus contribute $O(X^{-4/3})$ after multiplying by $t$. The $K(t/2)$ term contributes $O(X^{-2}\ln(2X))$. For each $k\ge X$ integration over all $t>0$ costs $(8/3)(\ln b_k)^3/k^2$. By monotonicity, the terms of $T(X)$ for $k\le N<2k$ contribute at least $(\ln b_k)^3/(8k^2)$. These intervals are disjoint. Altogether

~~~math
 \sum_{n\ge X}\frac{d_n}{n^2}\ll X^{-4/3}+T(X).
~~~

Under $h=0$ the height lower bound dominates the power error, proving (2).
