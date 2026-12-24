# The integral of the missing parity bits at one multiplier

## Recovering the ordinary count

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$ modulo $p$. For a uniform binary vector $\epsilon$ of length $n$ put

~~~math
 D(\epsilon)=\min\left\{\|a\|_2:a\in\mathbb Z^n,\quad
         a_i\equiv\epsilon_i\bmod 2,\quad \sum_{i\lt n}a_i x^i=0\bmod p\right\}.
~~~

Fix a sufficiently large absolute constant $C$. Use natural logs except when counting bits. Define

~~~math
 F(t)=-\log_2\Pr\{D(\epsilon)\le C\sqrt n\, e^t\},\qquad
           I(q)=\ln p-\int_{\ln q}^{\infty}F(t)\,dt\quad(q\ge1).
~~~

The integral is a finite sum of areas. The function is nonincreasing and zero once the radius reaches $p\sqrt n$, by using $p\epsilon$.

Write $`A_m=\sum_{i=0}^{m-1}\{0,x^i\}`$, $`S_q=\ln|q A_n|`$ for integer $q\ge1$, $`S=S_1`$ and

~~~math
                 s=S/n,\qquad L=\ln(1/s),\qquad
                       Z=2S-\ln|A_{2n}|.
~~~

Here $`qA_n`$ is addition of $q$ copies, with digits from zero to $q$.

**Theorem.** Uniformly over all the inputs,

~~~math
          \boxed{\displaystyle I(1)\asymp S,\qquad I(q)\asymp S_q
                                    \quad(q=1,2,\ldots).}            \tag{1}
~~~

For sufficiently small $s$ we have the more precise comparison

~~~math
   \boxed{\displaystyle
     S_q-O(Z/L)\le I(q)
                \le S_q+O\left(Z+\frac{Z}{L}\ln(S/Z)\right).}       \tag{2}
~~~

In particular $`I(q)=(1+o(1))S_q`$ uniformly in $q$ if $s\to0$ and $Z=o(S)$. This includes the [retained near-minima](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double) of vanishing rate.

Thus a uniform positive binary growth rate is equivalent to an absolute $\eta>0$ such that

~~~math
                \int_0^\infty F(t)\,dt\le (1-\eta)\ln p
~~~

at every sufficiently large eligible input. The [single-budget parity test](the-cost-of-random-coefficient-parities-at-one-prime.md#a-question-about-finite-cyclic-groups) asks for a positive probability at a fixed multiple of the width and a larger order threshold. This version uses the original width and order threshold and allows the probability to vary with the budget. The required saving in the integral remains open.

## An integrated estimate for a lattice

Let $\Gamma\subseteq\mathbb Z^n$ have odd finite index $N$. Reduction modulo two identifies $\Gamma/2\Gamma$ with all binary patterns. Use the same $D,F$ with membership in $\Gamma$ replacing the modular equality, and define $I(q)$ using $\ln N$ in place of $\ln p$. Let $`\lambda_i`$ be the repeated log slopes of the [orthogonal lattice filtration](the-cost-of-random-coefficient-parities-at-one-prime.md#parity-classes-of-a-general-lattice). They are nonnegative, have sum $\ln N$, and

~~~math
       B(a)=\min_{M\subseteq\Gamma}
           \big(\ln\det M+(n-\mathop{\mathrm{rank}}M)a\big)
                   =\sum_i\min(\lambda_i,a).
~~~

Here the determinant is Euclidean covolume. The codimension of a greatest-rank minimizer is the number of slopes strictly above $a$, by the filtration cuts.

Fix $q\ge1$, even real, and put $a=\ln(\sqrt2 q)$ and $`k=\#\{i:\lambda_i>a\}`$. For $j=0,1,\ldots$ let $`r_j`$ count slopes in $(a+j,a+j+1]$. Omit empty bands and put

~~~math
         b_j=j-\tfrac12\ln(n/r_j),\qquad
                   W(y)=\sum_{j:\ b_j>y}r_j .
~~~

We claim

~~~math
          \boxed{\displaystyle
       \int_0^\infty|F(\ln q+y)-W(y)|\,dy\ll k .}                    \tag{3}
~~~

In particular

~~~math
             I(q)=\ln N-\sum_j r_j(b_j)_++O(k),\qquad
   B(a)\le I(q)\le B(a)+O(k\ln(\mathrm e n/k))                        \tag{4}
~~~

when $\ln N\le n$, interpreting the error as zero for $k=0$. The first formula and the lower bound in (4) have no restriction on $\ln N$.

### Upper bound for the missing bits

A cut keeping the first $l$ slopes through a whole filtration block gives a primitive sublattice of $\Gamma$. Its classes cover a fraction $2^{l-n}$ of the patterns and all have representatives of squared norm at most

~~~math
                             C_0\sum_{i\le l} e^{2\lambda_i}
~~~

with absolute $`C_0`$, by the [covering bound (5)](the-cost-of-random-coefficient-parities-at-one-prime.md#parity-classes-of-a-general-lattice) on these successive blocks. Fix $C$ large enough in terms of $`C_0`$. Keeping all slopes through $a+y$ proves

~~~math
 F(\ln q+y)\le\#\{i:\lambda_i>a+y\},
~~~

which integrates to $I(q)\ge B(a)$.

Alternatively keep all slopes through band $j$ when $`\sum_{l\le j}r_l e^{2l}\le n e^{2y}`$. The slopes at most $a$ cost at most $n e^{2a}$ before the factor $`C_0`$, and the others cost at most $e^{2a+2}n e^{2y}$. Thus

~~~math
     F(\ln q+y)\le \sum_{j:\ b'_j>y} r_j,\qquad
                b'_j=\tfrac12\ln\left(\frac1n
                              \sum_{l\le j}r_l e^{2l}\right).
~~~

Here $`b'_j\ge b_j`$. The integral of the positive part of $F(\ln q+y)-W(y)$ is at most

~~~math
  \sum_j r_j(b'_j-b_j)
     \le \tfrac12\sum_j\sum_{l\lt j}r_l e^{-2(j-l)}\ll k .
~~~

### Lower bound for the missing bits

Whenever $W(y)>0$, let $j$ be the first nonempty band with $`b_j>y`$. Project off the span of the filtration through slope $a+j$. The suffix has rank $`r=\sum_{l\ge j}r_l\ge W(y)`$. Its parity classes have equal numbers of preimages, so if $`M_y`$ is the number of suffix lattice points of length at most $C\sqrt n q e^y$, then

~~~math
                    W(y)-F(\ln q+y)\le\log_2 M_y .
~~~

The first band is chosen separately at every $y$. No monotonicity of the numbers $`b_j`$ is assumed.

Put $`h=b_j-y>0`$ and use Gaussian weights $`\exp(-\pi\|z\|^2/\sigma^2)`$ with $\sigma=e^{a+j-h/2}$. The log cost of removing the weights inside the ball is at most

~~~math
                 \pi C^2 n q^2 e^{2y}/\sigma^2
                            =(\pi C^2/2) r_j e^{-h}.
~~~

The log Gaussian sum on the suffix is at most

~~~math
                       O\left(\sum_{l\ge j}r_l e^{-2(l-j)-h}\right).
~~~

Indeed each orthogonal block scaled by its slope is weakly stable. Summing out the earliest block at each step costs at most its centered Gaussian sum by Poisson summation. For a block in band $l$ the normalized Gaussian width $t$ is at most $e^{-(l-j)-h/2}\le1$. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives log cost per dimension at most $-\ln(1-e^{-c/t^2})\ll t^2$.

For each possible first band $j$, integrate these bounds using $`\int_0^\infty e^{-h}\,dh=1`$. Summing in $j$ gives $O(k)$ by the geometric series. This bounds the other positive part and proves (3).

For (4) the difference from $B(a)$ is at most

~~~math
                       O(k)+\tfrac12\sum_j r_j\ln(n/r_j).
~~~

For $k>0$ the distribution $`r_j/k`$ has mean at most $(\ln N)/k\le n/k$. Its entropy is at most $1+\ln(1+n/k)$ by comparison with the geometric distribution of mean $n/k$. This proves the upper bound.

## Comparing the area with the support

For an arbitrary lattice as above, write $`S_q`$ for the log number of classes of $`\{0,\ldots,q\}^n`$ modulo $\Gamma$. We have the sharper one-sided estimate

~~~math
                            S_q\le I(q)+O(k) .                        \tag{5}
~~~

If $k=0$, then $B(a)=\ln N$ and the result follows. Otherwise take $w=\tfrac12\ln(n/k)$. Keeping slopes through $a+w+y$ costs at most $n e^{2a}+k e^{2(a+w+y)}$ before the covering constant. Hence $I(q)\ge B(a+w)$.

Let $M$ minimize at $a+w$, of codimension $r\le k$. The [projected cube argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives

~~~math
           S_q\le\ln\det M+r\ln(q+1)+\tfrac12\ln\binom nr .
~~~

Indeed the projected coordinate matrix in orthonormal coordinates has orthonormal rows, so its absolute maximal minor sum is at most $\binom nr^{1/2}$. Adjoining a projected fundamental cell to the digit images enlarges the cube to side $q+1$. An index from saturation of $M$ is included in $\det M$. Thus the excess over $B(a+w)$ is at most $O(r)+\tfrac12 r\ln(k/r)=O(k)$, with the last term zero at rank deficiency zero. This proves (5).

Return to the prime and the first $n$ powers. When $s$ is sufficiently small use the [ordinary codimension bound](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#two-quantities-from-the-same-finite-list). It gives

~~~math
            k\le\#\{i:\lambda_i>\ln\sqrt2\}\ll Z/L.
~~~

The [weighted count (4)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) gives $`S_q\ge B(a)-O(Z/L)`$ since the weighted log determinant dominates Euclidean log covolume. Use (4) and (5) with $\ln N=\ln p\le n$. Finally

~~~math
              k\ln(\mathrm e n/k)\ll
                       Z+\frac ZL\ln(S/Z)
~~~

by monotonicity and $n=S e^L$. This proves (2).

For (1), the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $I(q)\ge B(a)\ge S/2$. If $s$ is bounded below then $`S_q\le\ln p\le n`$ and $I(q)\le\ln p$ suffice for both comparisons. For small $s$ use (2), $`0<Z\le S`$ and $`S\le S_q`$. This proves (1).
