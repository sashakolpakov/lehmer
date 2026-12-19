# Each additional derivative costs more than the previous one

Consider the [selected near-minima at dyadic bit lengths](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Write $n=2^j$ and use the original prime field with the selected multiplier $y$. Given one binary polynomial $A$ of degree below $n$, read the first $r$ coefficients of $A(y+v)$ in ascending order. Let $B_r$ be the set of such tuples and $S_r=\ln|B_r|$, including $S_0=0$. Write

~~~math
 \begin{gathered}
 S=S_1,\qquad Q=2S-\ln|B_1+y^n\cdot B_1|,\qquad
 \rho=S/n,\qquad T=\ln(1/\rho),
 \\ R=\lfloor\rho^{-1/6}/T^7\rfloor,\qquad \Delta=Q\rho^{1/15}.
 \end{gathered}
~~~

The dot denotes scalar multiplication.

**Theorem.** There are absolute constants $c,C>0$ such that simultaneously for $1\le r\le R$,

~~~math
 \boxed{ cQ\le S_{r+1}-2S_r+S_{r-1}\le CQ .}                          \tag{1}
~~~

More precisely, writing $D=S_2-2S$,

~~~math
 \begin{aligned}
 Q-O(Q/T)&\le D\le 2Q+O(Q/T),
 \\ S_{r+1}-2S_r+S_{r-1}&=D+O(Q(1+\ln r)/T).
 \end{aligned}                                                       \tag{2}
~~~

Thus (2) identifies the leading term uniformly for $\ln(2r)=o(T)$. The log of the maximum number of possibilities for coefficient $r-1$ at fixed previous readings is $S_r-S_{r-1}+O(\Delta)$, for $1\le r\le R+1$. The same estimate applies to signed digits in $`\{-1,0,1\}`$ with every previous reading zero.

## Identifying all the collisions

Let $P$ be the minimal polynomial of the [unit lifting the multiplier](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), with degree $d$ and log measure $H$. We use the [bounds (4) and the individual powered estimates](a-uniform-divisor-law-for-growing-lists-of-powers.md) with $S,Q$ taken at $y$, asymptotic to those at the exact minimum,

~~~math
 \begin{gathered}
 \rho\gg(\ln j/j)^3,\qquad
 S/(j(\ln j)^2)\ll Q\ll S/j,\qquad H\sim\rho,
 \\ d\ll Q\rho^{1/3}/T,\qquad E_P(2n)\ll Q .
 \end{gathered}                                                       \tag{3}
~~~

Here $D_w(G)$ is the log Euclidean covolume of the fitting shifts of a monic polynomial $G$ at width $w$, and $E_G(v)=D_{v+\deg G}(G)-v\ln M(G)$.

Use $1\le r\le R+1$ and any $n\le w\le 2n$. For a polynomial of width $w$ with integer coefficients bounded by $a$ and $d\ln(2+a)\le n/4$, vanishing of its first $r$ readings is equivalent to divisibility by $P^r$ over the integers. Indeed the log of the absolute norm of any nonzero Hasse coefficient of order $i<r$ at the lifting unit is at most

~~~math
                d\ln(2+a)+(i+1)d\ln(2n)+2nH<\ln p
~~~

by (3). A zero reading would make this norm divisible by $p$. In the other direction $P(y)=0$ in the prime field. This proves both implications, including for differences of words provided the bound applies to the difference.

## An error smaller than one second difference

Write $G=P^r$, $g=rd$, $h=rH$ and $X=r^2Q$. Let $Z_w(G)$ be the orthogonal projection of the unit cube off the fitting shifts. Put $`V_w(G)=D_w(G)+\ln\mathrm{vol}\,Z_w(G)`$, the log volume of the real cube image in the power basis modulo $G$ by [complementary minors (5)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). Let $S_{r,w}$ use binary inputs of width $w$. We will show

~~~math
                       S_{r,w}=V_w(G)+O(\Delta) .                    \tag{4}
~~~

The key is the absolute size of the error even when $r^2Q$ is much larger than $Q$. We adapt the [ordinary binary volume argument](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection) to repeated factors. The proof below checks the changes in its parameters and in the coprimality step.

### Excluding additional nontorsion roots

We have $E_G(3n)\ll X$. Indeed divide an optimizing density for $r$ copies by $r$ in the [variational formula (3)](second-differences-of-the-gram-determinant-in-root-multiplicity.md#the-capped-density-at-fixed-word-length). This gives an admissible density for one copy at the same ambient width, with objective divided by $r^2$. Use (3) above and concavity of the excess in the number of shifts. Set

~~~math
                W=2\lceil Q\rho^{-4/3}\rceil=o(n),\qquad
                \lambda=T^{-8}.
~~~

In fact $W/n\ll1/\ln j$. For $W/T^3\le t\le W$ we have

~~~math
              XT^8/t\ll r^2\rho^{4/3}T^{11}\ll\rho/T^3.
~~~

At width $t$ minimize log covolume plus $\lambda$ times ambient codimension on sublattices of the integer kernel of reduction modulo $G$. Use the greatest-rank minimizer $M_t$, of codimension $k_t$. The trial using all shifts of $G$ costs at most $th+O(X)$. Thus $k_t=o(t)$ uniformly since $h=o(\lambda)$ and integral covolumes are at least one.

As in [the two short widths argument](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#two-short-widths-with-small-dimension), the minimizers nest under both translations, since multiplication by the variable acts invertibly. In each interval $[u,2u]$ in the range we have consecutive widths $t,t+1$ with equal codimensions $k$. At such a pair $M_t$ consists of all fitting shifts of a primitive polynomial $J$ of degree $k$ divisible by $G$. Both ends are active, and Jensen gives $\ln M(J)=o(1)$, so after changing sign it is monic with unit constant term. Write $J=GC$. Comparison with the trial gives

~~~math
           (\lambda-h)k+(t-k)\ln M(C)+E_J(t-k)\ll X .
~~~

In particular $k\ll XT^8$ and $E_J(t)\ll X$ by concavity. The [quotient bound (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) gives $Y=E_C(t)\ll XT^8$. A nontorsion root of $C$ would have log binary count $O(XT^8)$ at width $t$ by the [recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Concatenation at width $n$ costs $O(nXT^8/t)=o(S)$, contradicting the minimum over nontorsion units. Thus $C$ is cyclotomic, possibly one.

### Charging the cyclotomic part only once

Let $A=\lceil\rho^{-2/5}\rceil$ and use the $b\asymp A/T$ primes $q$ in $[A,4A]$. The polynomials with roots of $G$ raised to power $q$ are $P_q^r$, where $P_q$ is the minimal polynomial of the $q$-th power of the unit. Its degree is $d$ and its log measure is $qH$. Distinct primes thus give coprime polynomials even with the repetitions. By [interleaving (8)–(9)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
                     E_{P_q}(2n)\le E_P(4qn)+dqH\ll Q .
~~~

Here $\ln q=O(T)$ and $\ln(n/d)\gg T$. The same variational scaling as before gives $E_{P_q^r}(2n)\ll X$.

We claim

~~~math
               D_t(J)\ge D_t(G)+c_0Y-O(g+X/b)                        \tag{5}
~~~

with $c_0>0$ absolute. Suppose $k_0=k-g>0$, the other case being immediate. Put $l=t-k$, $b_0=\lfloor l/b\rfloor$, $v=l-b_0$. Since $t/k_0\gg T^3/\rho$, we have $\ln(b_0/k_0)\gg\ln(t/k_0)\gg T$. The disjoint block bound and the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
            Y\gg k_0\ln(t/k_0),\qquad E_C(b_0)\gg Y,\qquad
                             E_C(2qt)\ll Y .
~~~

Apply the [prime stride test (6)–(10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) with the optimizing density $\nu$ for $G$ at $v$ shifts. Its potential error is $O(X/t)$. Each pushforward has energy $O(X)$ by the powered excess bound. Cross terms are at most $O(g A(h+X/t))$ by the resultant inequality for distinct powered polynomials. Thus the sum of the pushforwards has energy $O(bX)$, since

~~~math
       bA(h+X/t)=o(1),\qquad h\ll\rho^{5/6},\qquad g\ll X .
~~~

In the cited test, orders divisible by the testing prime cost $O(\sqrt{XY/A})$ by the interior layer bound. With the energy estimate, this gives

~~~math
 \mathcal B(\nu,\mu_C)\ge
        -O\left(\sqrt{XY/b}+A k_0(h+X/t)+gY/t\right)
~~~

for the circle pairing against the roots of $C$. Adjoin the optimizer for $C$ at $b_0$ shifts. This adds at least a constant times $Y$ before the interaction and $O(k+k_0X/t)$ variational errors. Restoring the shift count for $G$ costs $O(X(k_0+b_0)/t)$ by concavity and the linear term loses $k_0h$. Absorb all terms proportional to $k_0$ and $Y$ into the gain. Use $\sqrt{XY/b}\le\epsilon Y+X/(4\epsilon b)$ with a small fixed $\epsilon$. This proves (5).

Minimality gives $D_t(J)+\lambda k\le D_t(G)+\lambda g$, whence $Y\ll g+X/b$. Consequently

~~~math
      k\ll g+X/b\ll\Delta,\qquad \ln\det M_t\ge D_t(G)-O(\Delta).
~~~

Indeed $g\ll Q\rho^{1/6}/T^8$ and $X/b\ll Q\rho^{1/15}/T^{13}$.

### Rounding on the longer interval

Choose such a pair with $W/2\le t\le W$. With $q_0=\lceil C_1T\rceil$ choose another pair starting between $\lfloor t/(8q_0)\rfloor$ and twice this integer. Both are in the range above. The [Gaussian block estimate (6)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#the-largest-atom-on-a-binary-suffix) bounds the negative log of the largest atom on $t$ independent bits with arbitrary probabilities in $[1/4,3/4]$ below by

~~~math
          \ln\det M_t-O(\Delta+t e^{-c C_1T})\ge D_t(G)-O(\Delta).
~~~

Here the codimension at the earlier pair is $O(\Delta)$, the number of colors is $O(C_1T)$ and its product with $\lambda$ tends to zero. Choose $C_1$ large enough that $W e^{-c C_1T}\ll\Delta$. The extension in either direction uses only the unit ends of the earlier polynomial and nesting.

Use [prefix rounding](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#completing-the-word-with-ordinary-digits) at width $w$ with this suffix of length $t$. The translated triangular columns from $M_t$ lie in the kernel for $G$, and the change in projected volume has determinant of absolute value $\exp(D_t(G)-D_w(G))$ since the constant coefficient is a unit. The resulting lower bound is the infimum of the suffix entropies plus $V_w(G)-D_t(G)-O(g)$. Each entropy dominates the negative log of its largest atom. Conversely the first $g$ power basis cells give $S_{r,w}\le V_w(G)+g\ln2$. This proves (4).

## Extracting the curvature

Write

~~~math
 F_r=E_{P^r}(n-rd),\qquad
 U=\frac12\sum_{P(z)=0}\ln^+\left(\frac{\min(n,1/|\ln|z||)}{d}\right),
~~~

with $F_0=0$ and $1/0=\infty$. The [projection estimate (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) counts multiplicities. The change of denominator from $d$ to $g$ costs at most $(g/2)\ln r$, so

~~~math
 \ln\mathrm{vol}\,Z_n(G)
   =rU+O\left(g(1+h+\ln r+\ln(1+X/g))\right)=rU+O(\Delta).
~~~

For the last bound use monotonicity of $g\ln(1+X/g)$ in $g$ and insert the upper bound in (3). Hence

~~~math
                  S_r=(n-rd)rH+F_r+rU+O(\Delta).                     \tag{6}
~~~

For $r=1$ apply the same calculation at $2n$. The change in $U$ is $O(d)$ and the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(2n-d)-F_1=O(Q/T)$ since $\ln(n/d)\gg T$. Subtracting yields

~~~math
               Q=F_1+U+O(Q/T).
~~~

The [triangular block bound](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#the-radial-contribution) gives $F_1\ge U-O(d+dH)$ by grouping the power columns into full blocks of length $d$. Thus

~~~math
                Q/2-O(Q/T)\le F_1\le Q+O(Q/T).                        \tag{7}
~~~

Take second differences of (6). The linear radial term disappears. By the [determinant estimate (1)](second-differences-of-the-gram-determinant-in-root-multiplicity.md#the-estimate), for $k=\lfloor n/r\rfloor-d$ the result is

~~~math
             2E_P(k)-2dH+O\left(\Delta+E_P(k)/\ln(n/(rd))\right).
~~~

Here $\ln(k/d)\gg\ln(n/d)\gg T$ by (3). The same width comparison gives $E_P(k)\asymp F_1$ and $F_1-E_P(k)\ll Q(1+\ln r)/T$. Together with (7) this proves (1) and (2).

## Counting in the chain of ideals

Let $\Lambda=\mathbb Z[Z]/(P^r)$ with the [Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at width $n$. For $0\le i\le r$ let $J_i=P^i\Lambda$, of rank $(r-i)d$. For $a>0$ and fixed $C\ge1$ we have

~~~math
 \boxed{\displaystyle
  \ln\#\{z\in J_i:a\|z\|\le C\sqrt g\}
         =\max_{i\le t\le r}\{S_r-S_t-(r-t)d\ln a\}+O_C(\Delta).}     \tag{8}
~~~

For the proof use widths $n\le w\le n+g$. In the Lewis metric at $w$ the centered unit cube image has volume between $1$ and $\exp(O(g))$. The lower bound is the [zonotope estimate (7)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) and the upper follows from containment in the ball of radius $\sqrt g$ by least squares. In the orthogonal quotient by the span of $J_t$, its image has volume between $\exp(-O(g))$ and $\exp(O(g))$. Indeed every section and every projection of that ball has volume at most $\exp(O(g))$, by integration of the standard Gaussian, and we can disintegrate the full lower bound over the quotient.

The quotient lattice is the power lattice modulo $P^t$, so passing to the power bases gives

~~~math
  -\ln\det_w J_t=V_w(P^r)-V_w(P^t)+O(g)=S_r-S_t+O(\Delta).
~~~

Use $V_w(1)=0$, (4) for both multiplicities, and the cost at most $g\ln 2$ of the extra bits.

At each width maximize minus log covolume in the metric scaled by $a$ over all sublattices of $J_i$, including zero. This gives the log ball count to $O_C(g)$ by the [ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls). The maximum at $n$ dominates the trials $J_t$ and is nondecreasing in width. The greatest-rank maximizer at the next width contains both the previous one and its multiple by $Z$, by the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks). Both contractions persist under a common scaling of the metrics.

At some width up to $n+g$ the maximizer must have invariant rational span. Otherwise its rank would strictly increase at each step until full rank, itself invariant. The rational invariant subspaces are precisely the ideals $(P^t)$ over the rationals by irreducibility. The maximizer is saturated inside $J_i$, and each $J_t$ is primitive in $\Lambda$ by monic division. Thus the maximizer at that width is $J_t$ for some $t\ge i$. Using its cost for an upper bound proves (8).

Finally the largest binary fiber over the first $r-1$ readings has at least $\exp(S_r-S_{r-1})$ distinct last values by averaging. Subtract a fixed representative on this fiber. The resulting distinct signed readings and all signed readings with zero earlier coefficients belong to $J_{r-1}$ in the ball of radius $\sqrt g$. Apply (8) at $a=1$. This proves the last claims of the theorem.
