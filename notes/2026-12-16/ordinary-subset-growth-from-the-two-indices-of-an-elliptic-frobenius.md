# Ordinary subset growth from the two indices of an elliptic Frobenius

Let $p>3$ be prime, $n=\lceil\log_2p\rceil$, and $Y_n(x)$ the number of subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, with $x\ne0$. Let $E/\mathbb F_p$ be ordinary, $\pi$ its Frobenius and $t=p+1-\#E(\mathbb F_p)$. Write $K=\mathbb Q(\pi)$, $s=|\operatorname{disc}K|$, $\mathcal O=\operatorname{End}_{\overline{\mathbb F}_p}(E)$, and $D=|\operatorname{disc}\mathcal O|$. The two positive indices and their quotient satisfy

~~~math
 B=[\mathcal O:\mathbb Z[\pi]],\qquad C=[\mathcal O_K:\mathbb Z[\pi]],\qquad
 f=[\mathcal O_K:\mathcal O]=C/B.
~~~

Thus $R=4p-t^2=sC^2$, $D=sf^2=R/B^2$, and the ordinary invariant $j(E)$ is a root of the ring class polynomial $H_{-D}$ modulo $p$, by the ordinary CM lift. We will use

~~~math
                      W(E)=D\sqrt{s}=\frac{R^{3/2}}{B^2 C}.
~~~

The order inclusions and class-group action hold unconditionally. [Bisson and Sutherland, Sections 1 and 2](https://arxiv.org/pdf/0902.4670#page=1) · [Ordinary CM lift and reduction, Enge, Section 2.1](https://arxiv.org/pdf/cs/0601104#page=4)

## A lower bound at the original multiplier

Fix a finite set $\mathcal C$ of rational singular moduli containing zero. Fix $\tau,\kappa\ge0$ with $\tau+2\kappa<1$. On a density-one set of primes, simultaneously for all $x$, if

~~~math
 j(E)=c\pm x^a,\qquad c\in\mathcal C,\qquad 1\le |a|\le p^{\kappa+o(1)},
 \qquad W(E)\le p^{\tau+o(1)},
~~~

for some ordinary $E$, then

~~~math
                 Y_n(x)\ge p^{\max(1/2,\,1-\tau-2\kappa)-o(1)}.       \tag{1}
~~~

The two input $o(1)$ envelopes are prescribed in advance. There is no order requirement. In particular $B\ge p^b$ and $C\ge p^v$ suffice for the half exponent whenever $2b+v>1/2+2\kappa$, since $R\le4p$. For example $b=0.12,v=0.30,\kappa=0$ meet this condition. These two lower bounds imply $D\le4p^{0.76}$, which extends the discriminant range of the earlier estimate using $D$ alone. [Bound using the endomorphism discriminant alone](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#excluding-small-supports-with-a-catalogue-of-unit-polynomials)

To prove (1), write $h_{-D}=\deg H_{-D}$. The class number and coefficient height estimates are $h_{-D}\ll\sqrt D\ln(2D)$ and $\ln\|H_{-D}\|_1\ll\sqrt D\ln^2(2D)$. For $T\ge3$, sum them over fundamental $-s$ and integers $f\ge1$ with $f^2s^{3/2}\le T$. Since

~~~math
 \sum_{s\le T^{2/3}}\sqrt{s}\sum_{f\le T^{1/2}s^{-3/4}} f
       \ll T\sum_{s\le T^{2/3}}\frac1s\ll T\ln(2T),
~~~

the combined sum of the degrees and log norms is $O(T\ln^3(2T))$. For the translate $G(T)=H_{-D}(c\pm T)$ remove all factors $T$ and normalize the leading sign. Its remaining roots are nonzero differences of distinct singular moduli up to sign. Li's theorem excludes an algebraic unit among them. Its degree is at most $h_{-D}$ and $\ln\|G\|_1\le\ln\|H_{-D}\|_1+h_{-D}\ln(1+|c|)$. Removing the zero root is harmless since $x\ne0$. Inverting $x$ preserves $Y_n$ and the two-word collision probability by reversal, so positive strides suffice. [Class polynomial bounds for all orders](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#ring-class-polynomials-at-arbitrary-discriminants) · [Li, Theorem 1.1](https://arxiv.org/abs/1810.13214)

Put $X=2^{n-1}$, so $X<p\le2X$. At any fixed $\delta<1/2$, off a density-zero set of primes all $x$ with $Y_n(x)\le p^\delta$ are roots of a list of $X^{o_\delta(1)}$ monic unit polynomials $P$, of degrees $\le n^2$ and Mahler measure $O_\delta(1)$. The list includes cyclotomic polynomials of indices at most $n^2$. The nonzero integer $|\operatorname{Res}(P,G(T^a))|$ has logarithm at most $(\deg P)\ln\|G\|_1+a(\deg G)\ln M(P)$. For all the indicated $P,G,a$ together the log cost is $X^{\tau+2\kappa+o_\delta(1)}$. Each exceptional prime costs at least $\ln X$ and $\tau+2\kappa<1$. Letting $\delta\uparrow1/2$ on successively later dyadic tails proves the half exponent. [The fixed-rate polynomial list](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#excluding-small-supports-with-a-catalogue-of-unit-polynomials)

For the other exponent, sample two independent uniform binary words, and let $F$ be their difference polynomial. If $F\ne0$, its nonzero roots are units, its degree is below $n$ and $\|F\|_1\le n$. The nonzero integer $|\operatorname{Res}(F,G(T^a))|$ has logarithm at most $a(\deg G)\ln n+n\ln\|G\|_1$. Summing and averaging, the sum over primes of the probabilities of a distinct-word collision at some common root in the family is at most $X^{\tau+2\kappa+o(1)}/\ln X$. Thus outside a fraction $o(1)$ of primes this probability is at most $X^{-1+\tau+2\kappa+o(1)}$, by Markov's inequality with a factor tending slowly to infinity. Each original multiplier meeting the conditions has collision probability at most this bound plus $2^{-n}$ for identical words. The reciprocal of that probability bounds $Y_n(x)$ below by Cauchy–Schwarz. This gives (1). [Resultants of two independent binary words](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#the-cost-of-a-collision-over-a-prime-interval)

One can allow all positive and negative strides in a **single product condition**. On a density-one set of primes, uniformly over every hit $j(E)=c\pm x^a$, $a\ne0$,

~~~math
 a^2 W(E)\le p\exp\!\left(-\frac{\ln p}{\sqrt{\ln\ln p}}\right)
                \quad\Longrightarrow\quad Y_n(x)\ge p^{1/2-o(1)}.       \tag{2}
~~~

Indeed put $U=2X\exp(-\ln X/\sqrt{\ln\ln(2X)})$. For fixed $a\ge1$ sum over all $W\le U/a^2$. Their degrees and log norms total $O((U/a^2)\ln^3(2U))$ whenever the range is nonempty. Both archimedean terms per catalogue polynomial, summed over $a\le\sqrt U$, cost $O((n^2+\ln M(P))U\ln^4(2U))$, using $\sum_{a\le\sqrt U}1/a\ll\ln(2U)$. At fixed $\delta<1/2$, the polynomials of degree at most $n$ in the catalogue number $\exp(O_\delta(n/\ln(2n)))$, and only $O(n^2)$ additional cyclotomic polynomials are needed. Their combined log cost is $o(X)$. The same diagonal argument gives (2). More precisely each fixed $\delta$ works with the exponential factor $\exp(-C_\delta\ln p/\ln\ln p)$ for a sufficiently large constant. [Quantitative bounded-measure catalogue, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

A thin family of Frobenius fields permits arbitrary endomorphism conductor. For example, fix $\rho>0$. Restrict to curves for which $s\ge p^\rho$ and $s$ differs by at most a fixed integer $A$ from a perfect cube. Within a dyadic block $S\le s<2S$ there are $O_A(S^{1/3})$ such integers. Summing the same degrees and log heights, this time up to the full $D\le4p$, costs at most

~~~math
 O_A\!\left(X\ln^2(2X)\sum_{s\ge X^\rho\,\text{in the family}}s^{-1/2}\right)
       \ll_A X^{1-\rho/6}\ln^2(2X).
~~~

Here $\sum_{f\le\sqrt{8X/s}}f\ll X/s$ whenever the sum is nonempty. Consequently every such hit at $1\le |a|\le p^{\kappa+o(1)}$ gives $Y_n(x)\ge p^{1/2-o(1)}$ for $2\kappa<\rho/6$, even when $D$ is of order $p$. This states a conditional implication for the given field discriminant. It requires no distribution theorem about squarefree values near cubes.

## What fraction of each ordinary CM class can have small support?

For a fixed $\delta<1/2$ the same unit-polynomial list contains all slow $x$ on a density-one set of primes. Each member has at most $n^2$ roots, so the total number of $x$ with $Y_n(x)\le p^\delta$ is $p^{o_\delta(1)}$ there. Let $\mathcal J$ be a nonempty fiber of ordinary $j$-invariants of fixed trace $t$ and fixed geometric endomorphism order of discriminant $-D$ in $\mathbb F_p$. For $D>4$ its size is $h_{-D}$. In fact the fixed-trace, fixed-order classes have cardinality $h_{-D}$, and distinct classes have different invariants, since the two twists at a nonexceptional invariant have opposite nonzero traces. Exceptional invariants have $D=3,4$. By Siegel's theorem and the conductor class number formula, for every $\eta>0$ we have $h_{-D}\gg_\eta D^{1/2-\eta}$: writing $D=sf^2$, use $h_{-s}\gg_\eta s^{1/2-\eta}$ and $\prod_{\ell\mid f}(1-1/\ell)\gg_\eta f^{-\eta}$, with unit index at most three. [Cardinality of the ordinary fiber, Bisson and Sutherland, Section 2.1](https://arxiv.org/pdf/0902.4670#page=3) · [Class numbers and the discriminant, Enge, Section 2](https://arxiv.org/pdf/cs/0601104#page=3)

For any fixed $u<2/3$, the earlier class-polynomial sieve at stride one rules out every slow $x$ with $j=c\pm x$ and $D\le p^u$. On every other fiber, the proportion of $j$ for which $x=\pm(j-c)\ne0$ has $Y_n(x)\le p^\delta$ is at most $p^{-u/2+o_\delta(1)}$, by the global root count and the lower bound on $h_{-D}$. This is uniform in the fiber and in the fixed finite set of translates. Diagonalizing $u\uparrow2/3,\delta\uparrow1/2$ gives a density-one set and $\epsilon_p\to0$ such that in **every** ordinary fiber, the proportion with $Y_n(x)<p^{1/2-\epsilon_p}$ is at most $p^{-1/3+o(1)}$. A single prescribed multiplier can still be exceptional.

## An endpoint reduction imposing both discriminant bounds

Fix $0\le\rho\le\sigma$, $\kappa>0$ with $\sigma+\rho/2+2\kappa=1$, and a constant $L>0$. The positive-gap problem is equivalent to proving some $Y_n(x)\ge p^\epsilon$ uniformly on a density-one set of primes for the following restricted multipliers. Take $\sqrt p<\operatorname{ord}_p(x)\le(p-1)/2$. Require ordinarity of every $j=c\pm x^a$, $0<|a|\le Lp^{1/8}$, as in the earlier endpoint theorem. Also require that for $0<|a|\le Lp^\kappa$, no such $j$ is ordinary with both $D\le Lp^\sigma$ and $s\le Lp^\rho$. Both requirements hold simultaneously on the restricted set. Any fixed finite set of triples on this boundary may be imposed simultaneously. [The degree-one fixed-unit sieve and its converse](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#a-density-one-reduction-at-the-endpoint)

The log-free estimate required for the added restriction, with $B_0,S\ge1$, is

~~~math
              \sum_{s\le S}\ \sum_{f^2s\le B_0}h_{-sf^2}\ll B_0\sqrt S,             \tag{3}
~~~

where $-s$ runs over fundamental discriminants. The conductor formula gives $h_{-sf^2}\le h_{-s}f\prod_{\ell\mid f}(1+1/\ell)\le h_{-s}f\sum_{u\mid f}1/u$. For $V\ge1$,

~~~math
       \sum_{f\le V}f\sum_{u\mid f}1/u
          =\sum_{u\le V}\sum_{k\le V/u}k\ll V^2\sum_{u\ge1}u^{-2}.
~~~

It remains to bound $\sum_{s\le S}h_{-s}/s\ll\sqrt S$. This follows by partial summation from the reduced-form estimate $\sum_{s\le z}h_{-s}\ll z^{3/2}$. For the corresponding sum of log coefficient norms, summing $\ll\sqrt{s} f\ln^2(2B_0)$ over $f\le\sqrt{B_0/s}$ and then $s\le S$ gives $O(B_0\sqrt S\ln^2(2B_0))$. [Reduced-form count](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#a-density-one-reduction-at-the-endpoint)

For completeness let $\alpha$ be a fixed nontorsion unit, $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ and $F=\mathbb Q(\sqrt\alpha)$. Put $e=[F:\mathbb Q(\alpha)]\le2$. At each degree-one ideal of $F$ reducing to a forbidden ordinary invariant, a nonzero $H_{-sf^2}(c\pm\alpha^a)$ vanishes. For $X<p\le2X$, take $B_0=L(2X)^\sigma$, $S=L(2X)^\rho$ and $1\le|a|\le L(2X)^\kappa$. The sum of log norms is at most

~~~math
 O_{d,L,\mathcal C}(X^{\sigma+\rho/2+\kappa}\ln^2(2X))
      +O_{L,\mathcal C}(H X^{\sigma+\rho/2+2\kappa})
      =o_{d,L,\mathcal C}(X)+O_{L,\mathcal C}(HX).
~~~

Indeed the log norm of one tested integer is at most $e[d(\ln\|H_{-D}\|_1+h_{-D}\ln(1+|c|))+|a|h_{-D}H]$. Use (3) for its height term. The coefficient of $HX$ is independent of the unit and its degree. The square-root order cutoff and the supersingular exclusions in the earlier endpoint proof together have the same cost shape. If arbitrarily small positive $H$ exist, fix one sufficiently small. The prime ideal theorem then leaves positive prime-ideal weight in every sufficiently large dyad after all exclusions, and hence a positive lower proportion of rational primes depending on $F$. Their reductions have $Y_n(x)\le (6n)^d e^{nH}$. Taking $H<\epsilon\ln2/2$ as well contradicts the proposed restricted bound on any density-one set. The converse follows from the all-prime small-growth inverse theorem. This reduction still requires a uniform bound at each surviving multiplier.

The same equivalence permits excluding **all** ordinary hits satisfying either line below. Here $\omega(p)\to\infty$ is any prescribed positive function and $L$ is fixed.

~~~math
 \begin{aligned}
   &a^2W(E)\le Lp/\big((\ln p)^3\omega(p)\big), &&a\ne0,\\
   &a^2W(E)\le Lp/(\ln p)^2,                    &&|a|\ge(\ln p)^2.
 \end{aligned}                                                            \tag{4}
~~~

Indeed the conductor estimate proving (3) gives $\sum_{W\le V} h_{-D}\ll V\ln(2V)$, by summing $Vh_{-s}/s^{3/2}$ up to $s\le V^{2/3}$ and using the reduced-form count. For any test $a^2W\le U$ with $|a|\ge A\ge1$, the degree terms in the fixed-unit log norms total $O_{d,\mathcal C}(U\ln^3(2U)/A)$, by summing $1/a^2$. The height terms total $O_{\mathcal C}(H U\ln^2(2U))$, by summing $1/a$. At $U=2LX/((\ln X)^3\inf_{X<p\le2X}\omega(p))$, $A=1$, both costs are $o(X)$ for *each fixed unit*. For the second line take $U=2LX/(\ln X)^2$ and $A=(\ln X)^2$, which costs $o_{d,L,\mathcal C}(X)+O_{L,\mathcal C}(HX)$. The same positive prime-ideal weight remains even with (4) imposed alongside all the earlier finite boundary rectangles. Direct positive growth at every encountering multiplier has been established in (2) with its stated exponential factor.
