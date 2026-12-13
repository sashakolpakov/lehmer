# All bounded returns at the scale of a proper digit prefix

Let $n=\lceil\log_2p\rceil$, $b\to\infty$ with $\ln b=o(n)$, and $m\sim\ln p/\ln(b+1)$. Suppose the digits $0,\ldots,b$ are proper on $1,x,\ldots,x^{m-1}$ modulo $p$. Put
```math
 D_* = \frac{\ln p}{\ln(b+1)+\tfrac12\ln m},\qquad S=\ln|S_n(x)|.
```
Fix positive $C,K$. If a nonzero integral return $F(x)=0$ modulo $p$ has coefficient one-norm at most $K$, and after trimming powers of $T$ has degree $`1\le E\le C D_*`$, then
```math
           \mathop{\mathrm{ord}}_p x>2E^2 \quad\Longrightarrow\quad S\ge c_{C,K}n            \tag{1}
```
for all sufficiently large primes. For any fixed $A>0$ and $b=\lceil n^A\rceil$, this covers every return of bounded coefficient norm within any fixed number of adjacent length-$`m`$ blocks, since $`D_*/m\to A/(A+1/2)`$. In particular $R(x,x^m)=0$ with bounded degree in the block variable, horizontal degree $O(m)$ and bounded coefficient norm suffices whenever $R(T,T^m)$ is a nonzero polynomial and the stated order threshold holds at its degree. Factorizations and the number of participating algebraic branches are unrestricted.

## Native and accidental relations at the same prime

It suffices to work at $S/n$ below a sufficiently small absolute constant. At every order the measured-rank construction supplies an irreducible monic unit polynomial $P$ vanishing at $x$, with $d=\deg P\ll S$ and $H=\ln M(P)\ll S/n$. This stage allows a cyclotomic source. The digit-$`b`$ prefix at a root $\alpha$ of $P$ remains proper since every native equality reduces. The second-moment packing estimate for independent uniform prefix digits gives
```math
 m\ln(b+1)\le (m-1)H+d\big(\ln(b+1)+\tfrac12\ln m+O(1)\big)+O(1).
```
In particular $`d\ge(1-o(1))D_*`$ uniformly under these assumptions, because $m=o(n)$ and $H$ is bounded. [Measured rank and the order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Packing the proper prefix in the embedding space](binary-growth-from-translates-of-a-proper-digit-prefix.md#a-further-lower-bound-from-the-order-of-the-multiplier)

There are two alternatives. If $F(\alpha)\ne0$, the nonzero integral norm is divisible by $p$ and
```math
                  \ln p\le d\ln\|F\|_1+EH.                                   \tag{2}
```
Indeed each conjugate satisfies the coefficient one-norm bound after scaling by $\max(1,|\alpha_i|)^E$. If $F(\alpha)=0$, then $d\le E$ and a cyclotomic $P$ would give $`\mathop{\mathrm{ord}}_p x\le2d^2\le2E^2`$. Thus $P$ has no cyclotomic factor. Writing $v$ for the number of nonzero coefficients of $F$, Dobrowolski's Lemma 1 gives
```math
                 M(P)\ge 1+\frac{0.31 d}{v! E}.                             \tag{3}
```
The published statement assumes that the divisor is integral, monic, has nonzero constant coefficient, and has no cyclotomic factors. This applies to the present irreducible unit divisor, including a reciprocal one. In (2), bounded $K$ and $E=O(n)$ force $S\gg_K n$; in (3), $d/E\ge(1-o(1))/C$ and $v\le K$ give a positive lower bound for $H$. This proves (1). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## A quantitative test using many dense relations

At the same prime let $F_\nu$ be any finite nonempty family of nonzero integral modular returns, each of degree at most $E$, where $1\le E\le C n$ and $`\mathop{\mathrm{ord}}_p x>2E^2`$. Normalize each by any integer content coprime to $p$ if desired. Put $`K=\max_\nu\|F_\nu\|_1\ge1`$. Choose arbitrary positive weights $u_\nu$ and write
```math
 g_j=\sum_{\nu,i}u_\nu [T^{i+j}]F_\nu\,[T^i]F_\nu,\qquad
 B=\frac{\sum_{j=-E}^E|g_j|}{g_0}.
```
Zero coefficients outside each polynomial's range are understood. At all sufficiently large primes one has the bound
```math
 \frac Sn\gg_C \min\left(1,\ \frac1{\ln(2K)+E/n},                                \frac{D_*}{E B^2}\right).                     \tag{4}
```
Indeed if any relation is accidental at $\alpha$, (2) proves the middle bound. Otherwise all the polynomials are multiples of $P$ and the cyclotomic case is excluded as above. The native coefficient-correlation theorem on the list $\sqrt{u_\nu}F_\nu$ gives $H\ge d/(81 E B^2)$. For a single return the same argument gives the last bound with $B$ replaced by $`\|F\|_1/\|F\|_\infty`$, with native constant $1/64$. [Coefficient correlation bounds for every multiple and every family](../../solved-conjectures/research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

In particular when $b=\lceil n^A\rceil$ and $E=O(m)$, along a hypothetical sequence with $S/n\to0$ every family consisting of native returns must have $B\gg\sqrt{n/S}$. An accidental relation must have $`\|F\|_1\ge\exp(c n/S)`$ by (2). Thus a certificate can use cancellations across many dense relations; the outstanding step is forcing such a family from small full-word support.

For a density-one variant fix $A,C$ and $b=\lceil n^A\rceil$, and allow all integer relations of degree $E\le Cm$ with coefficient magnitudes at most $n^{o(1)}$, for a prescribed rate in that bound. Outside $X^{o(1)}$ primes of each large dyad $[X,2X]$, all these modular equalities hold at the measured source whenever $S/n$ is below a fixed sufficiently small constant. Indeed the signed coefficient words number $\exp(o(n))$, as $m\asymp n/\ln n$. The possible measured-source polynomials of degree $O(n)$ and bounded Mahler measure also number $\exp(o(n))$ by the bounded-measure census. A nonzero resultant for any one pair has logarithm $O(n\ln n)$ by the same norm bound and therefore costs at most $O(\ln n)$ dyadic primes. The empty family supplies no certificate. With the same order hypothesis, the last term of (4), capped at one, now applies simultaneously to every nonempty family from this class without the coefficient-norm alternative. [Bounded-measure census, including fixed small-support cutoffs](counting-primes-with-small-binary-support-at-prescribed-orders.md)
