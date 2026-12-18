# Counting slow ordinary multipliers with a power saving at every prime

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $B_0,\ldots,B_{n-1}$ be independent fair bits. Define
~~~math
       a(x)=-\frac1n\ln\max_y\Pr\left(\sum_{i=0}^{n-1} B_i x^i=y\right),
       \qquad
       \mathcal E_p(s)=\{x\in\mathbb F_p^\times:
                         \mathop{\mathrm{ord}}_p(x)\ge n,\ a(x)\le s\}.
~~~
If the number of ordinary subset sums is at most $e^{ns}$, then $a(x)\le s$.

**Theorem.** For all sufficiently large primes and all $0<s<s_0$, with absolute $s_0,C>0$,
~~~math
         |\mathcal E_p(s)|
              \le \exp\left(Cn s^{9/4}(\ln(1/s))^{1/4}\right).            \tag{1}
~~~
There is no lower restriction on $s$. The same estimate holds for the number of distinct minimal polynomials needed to cover these multipliers by reduction, even taking all primes of bit length $n$ together. In particular, the exponent saves a positive power of $s$ over the [earlier count for small support](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#counting-the-candidate-polynomials).

For every sufficiently small fixed $\kappa>0$ and every sufficiently large prime in terms of $\kappa$, take **any** set of at least $p^\kappa$ multipliers. All but a fraction at most $p^{-\kappa/2}$ satisfy
~~~math
                a(x)\ge c\,\kappa^{4/9}(\ln(1/\kappa))^{-1/9}.           \tag{2}
~~~
The bound applies even to the largest probability of an individual residue. Consequently the number of distinct sums is at least $p^{c'\kappa^{4/9}(\ln(1/\kappa))^{-1/9}}$ for each of these multipliers.

A second conclusion concerns an individual multiplier. For a sufficiently small absolute $c_0>0$, if $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and
~~~math
                a(x)\le \frac{c_0}{(\ln n)^{4/5}(\ln\ln n)^{1/5}},        \tag{3}
~~~
then **every** binary equality at the prime lifts to one nontorsion algebraic unit. The same unit preserves all equalities of sums with integer digits from $0$ to $n$ at width $n$.

## Transferring the largest probability

Write $s$ for an upper bound on $a(x)$ with $x$ eligible. There is a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$, with minimal polynomial zero at $x$ modulo $p$, such that
~~~math
             d\ll ns,\qquad H\ll s,\qquad
             A_n(\alpha):=-\ln\max_y\Pr\left(\sum_{i\lt n}B_i\alpha^i=y\right)
                       \le 2ns .                                        \tag{4}
~~~
Here and below $s_0$ may be taken sufficiently small.

Indeed let $b$ be the maximum number of positions at which all binary sums are distinct. Conditioning on the remaining bits shows $b\ln2\le ns$. Put $U=n/b$. The [measured rank lift](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) applies, since [its order condition](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) only requires order larger than $Kb$ for an absolute $K$. It gives $d\ll b$, $H\ll b/n$ and at most $\exp(Cn(1+w)e^{-2w})$ algebraic values in one modular binary fiber, where $w=(\ln p-\ln Y)/b-\ln\ln(2U)-O(1)$ and $Y$ is the number of modular sums.

To check the size of $w$, choose the lexicographically first representative of each sum. A set of positions on which the representatives realize every pattern must have all sums distinct. Otherwise a later pattern could always be replaced by an earlier one of the same sum. The Sauer bound gives $Y\le\sum_{j=0}^b\binom nj\le(en/b)^b$. Thus $w\gg U\gg1/s$. Some algebraic sum inside the largest fiber has probability at least $\exp(-ns-Cn e^{-c/s})$, proving (4).

## A degree bound after a root of unity and a power

Put $L_s=\ln(1/s)$. We claim one can write
~~~math
     \alpha^r=\zeta\beta,\quad 1\le r\le n,\quad
     \mathop{\mathrm{ord}}(\zeta)\le 2n^2,\qquad
     \deg\beta\ll ns^{5/4}L_s^{1/4},\qquad \ln M(\beta)\ll s              \tag{5}
~~~
for a root of unity $\zeta$ and a nontorsion unit $\beta$. In contrast to the estimate for $d$ itself, this statement with exponent $5/4$ holds without a relation between $s$ and $n$.

Write the minimal polynomial as $P_0(T^r)$ with $r$ maximal, and put $\gamma=\alpha^r$. Its degree is $D=d/r$ and its log measure is $H$. For $q$ prime let $e_q=[\mathbb Q(\gamma):\mathbb Q(\gamma^q)]$. Take the set $S$ of primes with $e_q>1$. It is finite by [simultaneous removal (4)](simultaneous-removal-of-roots-of-unity-at-prime-strides.md#counting-all-prime-degree-losses-at-once).

If $\prod_{q\in S} e_q\ge s^{-1/4}$, [equation (3) there](simultaneous-removal-of-roots-of-unity-at-prime-strides.md#counting-all-prime-degree-losses-at-once) gives $\gamma=\zeta\beta$ with $\deg\beta\le D s^{1/4}$ and $\ln M(\beta)\le H$. Here $\zeta\in\mathbb Q(\gamma)$, so its order $l$ has $\varphi(l)\le D$ and $l\le2D^2$. This proves (5) by (4).

In the other case there are at most $L_s/(4\ln2)$ primes in $S$. Put $N=\lfloor n/r\rfloor$ and $R=N/D$. By (4), $R\ge n/d-1\gg1/s$. In the [prime-stride determinant argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) at $\gamma$ the number $m^2$ of primes required is comparable to $(R/\ln R)^{2/5}$. This dominates $L_s$ uniformly as $s\downarrow0$, so there are enough primes of full degree. This is the only use of the degree hypothesis in that argument. The $r$ independent residue classes of positions at $\alpha$ therefore give
~~~math
             2ns\ge A_n(\alpha)\ge r A_N(\gamma)
                               \gg d(R/\ln R)^{1/5}.                    \tag{6}
~~~
Since $R\asymp n/d$, this implies $R^4\ln R\gg s^{-5}$ and $d\ll ns^{5/4} L_s^{1/4}$. For the latter one may assume $R\le s^{-2}$, so $\ln R\le 2L_s$. This proves (5) with $\zeta=1$ and $\beta=\gamma$.

## Counting and returning to the original prime

Take degree cutoff $D_0=C_1ns^{5/4}L_s^{1/4}$ and log measure cutoff $H_0=C_2s$ from (5). The number of possible minimal polynomials of $\beta$ is at most
~~~math
      (1+D_0)\exp\big(O(D_0H_0+\sqrt{D_0})\big)
~~~
by [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) at each degree. Small degrees are covered by adjusting the constant. When the list of minimal polynomials of nontorsion units $\beta$ is nonempty, [Dobrowolski's bound](https://arxiv.org/pdf/1211.3110#page=2) gives $s\gg1/(\ln(3n))^3$ since $\deg\beta\le n$. Hence $\sqrt{D_0}+\ln n=o(D_0H_0)$ uniformly.

The number of choices of a root $\beta$, a root of unity of order at most $2n^2$, the integer $r$, and a complex root of $T^r-\zeta\beta$ is polynomial in $n$ for each polynomial on the list. Every possible $\alpha$ is recovered this way. Retain those of degree at most $n$ and take their minimal polynomials. Each has at most $n$ roots at a fixed prime. The polynomial factors are absorbed in the exponential bound, proving (1) and the simultaneous list assertion.

For (2) take $s=c\kappa^{4/9}(\ln(1/\kappa))^{-1/9}$. Then $s^{9/4}L_s^{1/4}\ll c^{9/4}\kappa$ as $\kappa\downarrow0$ at fixed $c$. Choose $c$ small so (1) costs at most $p^{\kappa/3}$. The number of elements of order below $n$ is at most $\sum_{j<n}j<n^2$. The combined exceptions number at most $p^{\kappa/2}$ for sufficiently large $p$, proving (2).

## Lifting every word in a larger range

Take $s$ equal to the right side of (3). In this range the [stronger estimate at the original unit](simultaneous-removal-of-roots-of-unity-at-prime-strides.md) applies directly to (4), since $n/d\gg1/s$ and $(1/(sL_s))^{2/5}$ dominates $\ln\ln(3n)$. Thus (6) holds with $R=n/d$ and $d\ll ns^{5/4} L_s^{1/4}$ without changing the unit.

If $F$ is a difference of two digit polynomials from (3), then
~~~math
          \ln|\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha)|
                   \le d\ln(n^2)+(n-1)H
                   \le (O(c_0^{5/4})+o(1))n
~~~
whenever $F(\alpha)\ne0$. Indeed the sum of the absolute coefficients is at most $n^2$ and (4) gives $H=o(1)$. For sufficiently small $c_0$ the bound is below $\ln p$. If $F(x)=0$ then the integer norm is divisible by $p$, by reduction of the resultant. Consequently $F(\alpha)=0$. The reverse implication holds by reduction. For any fixed $A>0$ the same argument permits digits through $\lfloor n^A\rfloor$ after choosing $c_0$ in terms of $A$.

## What a short random subset of the original powers does

Let $x$ have order at least $n$ and let $a=a(x)\to0$ along any sequence of primes. Take $m=\lceil na\rceil$. For every fixed $u\ne0$ and $v$ in the prime field, sample
~~~math
                    y=v+u\sum_{i\lt m}B_i x^i.
~~~
With probability at least $1-\exp(-na^2/2)$, for all sufficiently late terms, one has
~~~math
         y\ne0,\qquad \mathop{\rm ord}_p(y)\ge n,\qquad
         a(y)\ge c\,a^{8/9}(\ln(1/a))^{-1/9}.                            \tag{7}
~~~
The new rate divided by $a$ tends to infinity. The choice of $u,v$ allows any consecutive window of $m$ positions with all other bits fixed.

Indeed let $A_m(x)$ be the negative log of the largest atom for $m$ bits. Splitting the original word into blocks of at most $m$ positions and requiring a most probable value on each block shows
~~~math
             na\le \lceil n/m\rceil A_m(x),\qquad
             A_m(x)\ge \frac{na^2}{1+a}.
~~~
Here multiplying a block by a nonzero power of $x$ preserves its largest probability, and shortening a block can only increase it. Thus every individual value of $y$ has probability at most $\exp(-na^2/(1+a))$. By (1) the threshold on the right in (7) costs at most $\exp(na^2/4)$ exceptional multipliers for sufficiently small $c$. There are at most $1+n^2$ additional forbidden values of zero or small order. As in (4), $a\gg1/(\ln(3n))^3$ by Dobrowolski, so $\ln n=o(na^2)$. The union bound proves (7).

The count (1) still permits isolated multipliers with arbitrarily small rates. The existence of an absolute positive lower bound for every eligible multiplier remains open.
