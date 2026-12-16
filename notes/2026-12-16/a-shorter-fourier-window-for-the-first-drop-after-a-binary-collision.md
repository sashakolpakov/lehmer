# A shorter Fourier window for the first drop after a binary collision

Write $\tau$ for the degree-ten Salem benchmark, $a=\ln\tau$, and $S_j(x)$ for the ordinary subset sums of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. Put $Q=\ln p$, $n=\lceil\log_2 p\rceil$, $b=\lfloor\sqrt{\ln n}\rfloor$, and $m=\lfloor(\ln n)^2\rfloor$. Retain the multipliers satisfying three conditions visible in the prime field:
~~~math
 \operatorname{ord}_p x\ge n,\qquad |S_b(x)|<2^b,\qquad
                   |S_m(x)|\le\exp(am+\sqrt m).                       \tag{1}
~~~
For sufficiently large $p$ let $W$ be the least even integer at least
~~~math
                  (Q-9\ln Q+\ln\ln Q)/a.
~~~
At this width form the holomorphic theta series
~~~math
 \Theta_{p,x}(z)=
 \sum_{\substack{v\in\mathbb Z^W\\\sum_{j<W}v_jx^j=1/2\bmod p}}
     q^{\sum_{j<W}(2v_j-1)^2},\qquad q=e^{2\pi iz},
~~~
where the positions run from $0$ to $W-1$. It has weight $W/2$ on $\Gamma(16p^2)$.

**The degree-ten benchmark is optimal if and only if, at every sufficiently large prime and every multiplier satisfying (1),**
~~~math
              \sum_{k=W}^{\lfloor7W/5\rfloor}[q^k]\Theta_{p,x}\ge1.     \tag{2}
~~~
It also suffices that (2) hold on a density-one set of primes. Every word counted here has at least $19W/20$ ordinary binary digits. The new window has budget $7W/5$ and starts at a width smaller by order $\ln\ln p$ than $Q/a$. The restriction (1) permits the sharper window and preserves witnesses from every fixed smaller unit. The result is a reduction. The lower bound (2) on the full set (1) remains open. [Earlier unrestricted $14W$ inequality and theta modularity](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md)

## A source determined by a short ordinary collision

Trim the zero ends from a nonzero difference of the colliding words of width $b$. Its two extreme coefficients have modulus one. Some irreducible monic factor $P$ of this difference vanishes at $x$ modulo $p$. It defines an algebraic unit $\alpha$ of degree $d<b$ and $H=\ln M(P)\le\frac12\ln b$ by Jensen and Parseval. It cannot be cyclotomic: a root of $\Phi_k$ has order dividing $k$ on reduction, while $k\le2\varphi(k)^2=2d^2<n$ for large $n$.

The equality pattern of the $m$-site binary words at $x$ agrees exactly with that at $\alpha$ for all sufficiently large $p$, uniformly in this choice of factor. A difference nonzero at $\alpha$ has nonzero integer norm with log modulus at most $d\ln m+(m-1)H=o(Q)$. Such a difference cannot vanish at $x$. Native equalities descend because $P(x)=0$.

The reflected Gaussian inequality for a binary collision at a unit bounds the log support per site below by the increasing function
~~~math
 A_3(H)=\frac13\ln\frac{\sum_{j\in\mathbb Z}e^{-j^2/3}}
                              {\sum_{j\in\mathbb Z}e^{-j^2 e^{6H}/3}} .
~~~
Indeed the collision probability is at least the reciprocal of the support size. At $H=0.16237$ one has $A_3(H)>0.1623606>a$. Thus (1) and the equality of supports imply $H<0.16237$ uniformly once $m$ is large. In particular $e^{2H}<1.39<7/5$. [Finite reflected Gaussian inequality and numerical margin](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

## Every retained multiplier if the benchmark is optimal

Assume $H\ge a$ for every nontorsion unit. The covering bound for the source $P$ gives, simultaneously at every residue $y$,
~~~math
 V_W(y)\le (e^{2H}+o(1))W+
       \exp(O(d\ln(2d)))\,(p/S_W)^{2/d},\qquad
 S_W=\prod_{P(z)=0}\left(\sum_{j=0}^{W-1}|z|^{2j}\right)^{1/2}.
~~~
Here $V_W(y)$ is the minimum squared cost of a word reaching $y$. The error terms are uniform because $H$ is bounded and $d\ln(2d)=o(\ln W)$. Since $S_W\ge e^{(W-1)H}$, at all $d\ge19$ the final term is at most $W^{18/19+o(1)}$. Indeed $Q-(W-1)H\le9\ln Q+O(1)$ and $W\asymp Q$. These estimates prove (2) for these degrees with room to spare. [Uniform projection and rounding theorem](uniform-covering-of-target-theta-cosets-at-growing-source-degree.md)

At $d=18$ the logarithmic allowance in $W$ bounds the projection term by $O(W/(\ln W)^{1/9})$, since $p/S_W\le O(Q^9/\ln Q)$. For $d\le17$ the existing low-degree classification under $6/5$ leaves only the degree-ten benchmark and its change of argument $X\mapsto-X$. This also covers polynomials obtained by substitution. If $P(X)=B(X^s)$ for $s\ge2$, then $B$ would be irreducible with the same measure and degree at most eight, excluded by the same low-degree result. The estimate at every degree from eighteen upwards uses no classification. [Low-degree list and its scope](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

For each benchmark root the first width covering **every** residue at budget $7w/5$ is $(Q-9\ln Q)/a+O(1)$ at every reducing prime. Since $\ln\ln Q\to\infty$, the prescribed $W$ exceeds that width for all sufficiently large primes. Padding by zeros preserves the budget. This finishes the forward implication. The term $\ln\ln Q$ can also be replaced by a sufficiently large fixed absolute constant, by enlarging it for the two benchmark polynomials and for the uniform degree-eighteen projection bound. [Fixed-unit first-width theorem](the-first-half-hit-and-full-coverage-at-every-reduction-of-a-fixed-unit.md)

## Every smaller unit produces violations

Fix a nontorsion unit $\alpha$ with $H<a$. Its native binary support through $j$ positions has size at most $(1+2j)^d e^{(j-1)H}$. This follows by embedding the values in their archimedean box and using that the absolute norm of a nonzero difference is at least one. In particular, a binary collision occurs at some fixed finite width, as $H<\ln2$. The collision continues to hold on reduction, and passing to the prime field can only decrease the support. Since $b\to\infty$ and $d$ is fixed, both support conditions in (1) hold at every sufficiently large reducing prime. This argument holds also for $H=a$, because $d\ln(1+2m)=o(\sqrt m)$. [Native packing bound](../2026-12-15/the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#why-the-radius-gives-the-unrestricted-infimum)

On a positive proportion of primes in every sufficiently large dyadic interval, the fixed minimal polynomial splits completely and all its roots have order at least $n$. Indeed dropping primes dividing any of the fixed nonzero norms of $\alpha^j-1$, $1\le j\le\lceil\log_2(2X)\rceil$ on $(X,2X]$, costs only $O_P((\ln X)^2)$ primes. Apply Chebotarev to the splitting field. At a root with $H<a$, the norm obstruction in (2) of the fixed-unit first-width theorem gives
~~~math
               V_W(1/2)\ \ge\ p^{(2/d)(1-H/a)+o(1)}.
~~~
This eventually exceeds $7W/5$. Every smaller fixed unit therefore violates (2) on a positive proportion of primes, which proves the converse including the density-one formulation.

Finally, replacing nine by any fixed $c>9$ in the displayed width makes the proposed coefficient bound fail **already for the benchmark**. Its reducing roots pass (1) at a positive proportion of primes by the preceding argument with $H=a$. Their first qualifying even width equals $(Q-9\ln Q)/a+O(1)$, which exceeds the altered width by an unbounded amount. This proves the sharpness of the logarithmic correction for this test independently of the existence of a smaller unit.

## A single modular value, and the ordinary binary count

One can state the open inequality using the value at the square torus. Optimality implies, at every sufficiently large input satisfying (1),
~~~math
                         \Theta_{p,x}(i)^{1/W}\ge e^{-14\pi/5}.
~~~
One term in (2) proves this. Conversely, even **some fixed positive lower bound** on this normalized value, throughout (1) on a density-one set of primes, suffices for optimality. At any smaller fixed unit the lower bound for $V=V_W(1/2)$ above gives $V/W\to\infty$. Splitting the exponential weight of every term in half yields
~~~math
 \Theta_{p,x}(i)\le e^{-\pi V}
              \left(\sum_{k\in\mathbb Z} e^{-\pi(2k-1)^2}\right)^W .
~~~
Its $W$th root tends to zero on the positive proportion of primes furnished by that unit.

There is an unconditional binary consequence at each individual retained multiplier. Along any sequence satisfying (1) and $V_W(1/2)=O(W)$, the original $n$-site ordinary support satisfies
~~~math
        \liminf \frac{\ln|S_n(x)|}{\ln p}
                    \ge \frac{A_3(a)}{\ln2}>0.2342 .
~~~
Indeed the half-word norm gives $Q\le(W-1)H+d\ln W+O(d)$ using $S_W\le e^{(W-1)H}W^{d/2}$. Consequently $H\ge a-o(1)$. Conversely the filter already gives $H<0.16237$. A nonzero native binary difference of width $n$ now has log norm at most $d\ln n+(n-1)H<Q$ for large $p$, since $d<\sqrt{\ln n}$ and $n/Q\to1/\ln2$. All $n$-site equalities therefore lift exactly. Applying the native $A_3$ support bound at this full width proves the claim at every prime along the sequence. [Lower estimate for the constant](a-sharp-theta-bound-for-binary-sums-and-one-short-word-hitting-one-half.md#a-short-ordinary-collision-raises-the-one-target-exponent)

## Recovering the modular approximation error from first widths

Let $h=\inf_P\ln M(P)$ over nontorsion units. The test also measures the size of a possible drop. At each $p$, take the maximum, over all $x$ passing (1), of the first even width $w$ satisfying $V_w(1/2)\le7w/5$. Denote this maximum by $J_p$, with value zero if (1) is empty. Alternatively take $J_p^{\rm CM}$ by using the test $\Theta_{p,x,w}(i)^{1/w}\ge e^{-14\pi/5}$ at each width, with the same convention for the empty set. Both widths are finite for each multiplier by padding any representative of $1/2$ with zeros. Then, with $1/0=+\infty$,
~~~math
            \limsup_{p\to\infty}\frac{J_p}{\ln p}
        =   \limsup_{p\to\infty}\frac{J_p^{\rm CM}}{\ln p}
        =   \frac1h.                                                    \tag{3}
~~~
Both identities survive restriction to any density-one set of primes.

Indeed, if $h>0$, take the first even $w\ge Q/h$. Each retained source has $H\ge h$ and $e^{2H}<1.39$. The uniform covering bound gives a projection term at most $w^{o(1)}$ since $wH\ge Q$. Hence every retained target passes the $7w/5$ budget, which also implies the CM test. This proves both upper bounds. For the reverse inequalities fix any source with $H<a$, or take the benchmark if $h=a$. On its positive proportion of retained primes, the CM test implies $V_w(1/2)\le14w/5$, by the split Gaussian bound above and $\sum_{k\in\mathbb Z}e^{-\pi(2k-1)^2}<1$. The fixed-source theorem with $E=14/5$ thus bounds the first CM width below by $Q/H-O_P(\ln Q)$ there. The first $7w/5$ width is at least as large. Taking the infimum over fixed sources proves (3), including $h=0$.

This connects the **raw dyadic log scores** to a family of genuine modular forms. For clarity, let $G_j$ be the minimum of $2^{\deg P}\|P^{[j]}\|_1$, where $P^{[j]}$ raises the roots of $P$ to power $j$ with multiplicity. Write $E(z)=\sum_{u\ge1,\ u\ {\rm odd}}\sigma_1(u)q^u$, and form
~~~math
 R(z)=\sum_{j\ge0}\big(\ln G_{64\cdot2^j}-64\cdot2^j a-15\ln2\big)E(2^j z).
~~~
Let $d_N$ be the distance of $R$ to holomorphic weight-two forms on $\Gamma_0(N)$ with trivial character, in the norm $\sup_{z=x+iy}y^2|f(z)|$. The exact dyadic approximation theorem gives $\lim_{N=2^k\to\infty}N d_N=4(a-h)$. Thus (3) expresses the limiting error entirely in terms of the first widths passing a fixed value at the square torus:
~~~math
  \lim_{k\to\infty}2^k d_{2^k}
       =4\left(a-\frac{1}{\displaystyle\limsup_{p\to\infty} J_p^{\rm CM}/\ln p}\right).
~~~
The convention is $1/(+\infty)=0$. A uniform upper bound on $J_p^{\rm CM}/\ln p$ on a density-one set would already prove a positive gap. An upper bound of $1/a+o(1)$ there would rule out the sharp benchmark drop. The proof supplies these widths for each fixed source and the stated growing-degree estimates. The uniform upper bound on the retained finite-group inputs is still missing. [Exact dyadic approximation error and its norm](a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)
