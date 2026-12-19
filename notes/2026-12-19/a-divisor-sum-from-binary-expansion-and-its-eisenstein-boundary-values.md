# A divisor sum from binary expansion and its Eisenstein boundary values

We give a power series of nonnegative integers. Its coefficient of index $n$ uses only primes of bit length $n$ and strides dividing $n$. There are two alternatives. Either the series is rational with only finitely many poles, or it has the unit circle as a natural boundary and exactly the leading radial terms of the divisor sum series at **every** root of unity. The result uses actual counts of multipliers. A single exceptional multiplier at one prime makes a negligible contribution to the test.

## Finite counts

Put $`\mathcal P_n=\{p\text{ odd prime}:2^{n-1}<p<2^n\}`$. For $q\mid n$ and $p\in\mathcal P_n$, count the nonzero $x\in\mathbb F_p$ satisfying the following conditions. Write

~~~math
           y=x^q,\qquad
           A=\left\{\sum_{i=0}^{n-1} b_i y^i:b_i\in\{0,1\}\right\}.
~~~

Require

~~~math
       \mathop{\mathrm{ord}}_p(y)\ge n,\qquad |A|^{68}\le 2^n,\qquad
       |A+xA|^q\le 2^{\lfloor\sqrt n\rfloor}|A|^q .                  \tag{1}
~~~

Let $N_{n,q}$ be the total count over $\mathcal P_n$ and put $a_{n,q}=1$ if $\mathcal P_n$ is nonempty and $N_{n,q}\ge \lceil n^{1/3}\rceil|\mathcal P_n|$, and zero otherwise. Define

~~~math
             b_n=\sum_{q\mid n}\frac n q a_{n,q},\qquad
             F(z)=\sum_{n\ge1} b_n z^n .
~~~

These are finite integer tests at the indicated bit length. They involve no record over preceding lengths. We have $0\le b_n\le \sigma_1(n)=\sum_{j\mid n}j$.

## The boundary and the ordinary averages

Write $h$ for the infimum of log Mahler measure over nontorsion algebraic units, $u=(\ln2)/68$ and $`\mathcal Q=\{q\ge1:qh<u\}`$. For $\zeta$ a root of unity of order $m$, put $R_m=\sum_{q\in\mathcal Q,\ m\mid q}q^{-2}$.

**Theorem.** At every such $\zeta$,

~~~math
 \boxed{\displaystyle
       \lim_{r\uparrow1}(1-r)^2 F(r\zeta)
        =\lim_{X\to\infty}\frac{2}{X^2}\sum_{n\le X}b_n\zeta^n
        =R_m .}                                                      \tag{2}
~~~

* If $h>0$, then $F(z)$ differs from $\sum_{q\in\mathcal Q} z^q/(1-z^q)^2$ by a polynomial.
* If $h=0$, then $R_m=\pi^2/(6m^2)$ for every $m$. The nonzero limits at a dense set force a natural boundary. They agree with those of the full divisor sum series
  $\sum_n\sigma_1(n) z^n=(1-E_2(z))/24$, using the [normalized weight-two quasimodular Eisenstein series](https://math.vanderbilt.edu/rolenl/ModularFormsLecture11.pdf#page=5) in its Fourier variable.

The divisor weight is built into the definition. The part requiring proof is that the restricted counts retain either all the leading terms or only a finite initial list of stride contributions. We make no transformation law claim for $F$ itself.

## A zero count or many multipliers

First, at all sufficiently large $n$, **simultaneously** for every $q\notin\mathcal Q$, (1) is impossible. Indeed the [original-length dichotomy and its uniform bound](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#consequences-for-fixed-and-varying-strides) give $q\ln(|A+xA|/|A|)\gg n$, whereas (1) bounds this by $\sqrt n\ln2$.

Conversely fix $q\in\mathcal Q$. We prove that $a_{n,q}=1$ at every sufficiently large multiple of $q$. We will find $\gg_q n^{2/5}/\ln n$ distinct qualifying multipliers at each of a positive proportion of the primes. Constants may also depend on a fixed unit chosen below.

Choose a nontorsion unit $\alpha$ of smallest degree $d$ with $H(\alpha)<u/q$, where $H$ denotes log Mahler measure. Then $\beta=\alpha^q$ generates the same field $K$, by the [relative norm argument](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#realizing-bounded-expansion-at-the-original-length). Write $H=H(\beta)=qH(\alpha)<u$.

### Growing the number of roots at one prime

Take all primes $l$ in $[n^{2/5},2n^{2/5}]$. For large $n$ these are coprime to $q$, and $X^l-\alpha$ is irreducible over $K$. Indeed a proper monic factor of degree $j$ would give a product $b\in K$ of roots with $b^l=\alpha^j$. Since $\gcd(j,l)=1$, Bézout gives an $l$-th root of $\alpha$ in $K$. Such roots would be nontorsion units of degree at most $d$ and log measure at most $H(\alpha)/l$, impossible for unbounded $l$ by finiteness in bounded degree and bounded measure.

Let $\gamma^l=\alpha$ and $\theta=\gamma^q$. Since $\theta^l=\beta$ and $K=\mathbb Q(\beta)$, we can recover $\gamma$ from $\theta,\alpha$ by Bézout. Thus

~~~math
      \mathbb Q(\theta)=\mathbb Q(\gamma),\quad
      [\mathbb Q(\theta):\mathbb Q]=dl,\quad H(\theta)=H .
~~~

For the ordinary length-$`n`$ set $A_n$ at $\theta$ we have

~~~math
       \ln|A_n|=nH+O(dl\ln n),\qquad
       \ln\frac{|A_n+\gamma A_n|}{|A_n|}=O(dl\ln n).                  \tag{3}
~~~

For the lower bound use the [binary volume estimate (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) at $\theta$. For the upper bound, every embedding of a mixed sum is bounded in modulus by $3n\max(1,|\sigma\theta|)^n$ since $|\sigma\gamma|\le e^H$. Distinct elements are separated in some embedding by at least one by the integral norm. Counting small boxes in all coordinates gives (3).

### Simultaneous reduction

By the [prime ideal theorem and Brun–Titchmarsh argument](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes), a positive proportion of the primes $p\in\mathcal P_n$ admit a degree-one prime of $K$ above them, with every indicated $l$ coprime to $p-1$. Indeed excluding $p\equiv1\bmod l$ costs a proportion $O(1/l)$, whose sum is $O(1/\ln n)$ by the prime number theorem.

Fix such a reduction. For each $l$ take the unique $x$ with $x^l=\bar\alpha$ in $\mathbb F_p^\times$. The reduction extends to the ring generated over the integers of $K$ by $\gamma$ by sending it to $x$, since $X^l-\alpha$ is its monic minimal polynomial over $K$. Then $\theta$ reduces to $y=x^q$. A nonzero difference of readings in $A_n$ has log absolute norm at most

~~~math
                    dl\ln n+nH<\ln p
~~~

for large $n$. Thus no readings coalesce, and the same estimate for $\theta^j-1$ with $1\le j<n$ gives the order condition. Since the mixed sum can only shrink and $qdl\ln n=o(\sqrt n)$, (3) proves (1). If two primes $l,l'$ gave the same $x$, its order would divide $|l-l'|<n$, impossible. There are $\gg n^{2/5}/\ln n$ choices by the prime number theorem. This proves the assertion for fixed $q$.

## Abelian and Tauberian deductions

For each fixed $q$, $a_{qj,q}$ is eventually the indicator of $q\in\mathcal Q$. If $\mathcal Q$ is finite the stabilization is simultaneous by uniform exclusion of every other stride. Expanding $z^q/(1-z^q)^2=\sum_{j\ge1} j z^{qj}$ proves the polynomial correction assertion.

For all $\mathcal Q$, group the series by $q$. At $\zeta$ of order $m$ the contribution of any fixed $q$ to $(1-r)^2 F(r\zeta)$ tends to $1/q^2$ when $q\in\mathcal Q$ and $m\mid q$, and to zero otherwise. Indeed the finite initial exceptions have zero limit. Absolute values are dominated by

~~~math
          (1-r)^2\frac{r^q}{(1-r^q)^2}\le \frac{1}{q^2},
~~~

by arithmetic and geometric means on $1,r,\ldots,r^{q-1}$. This proves the radial formula by dominated convergence. With all indicators set to one the same proof gives $\pi^2/(6m^2)$.

For ordinary partial sums, the contribution of a fixed $q$ uses $\sum_{j\le X/q} j\zeta^{qj}$. This is $X^2/(2q^2)+O(X/q)$ for $m\mid q$, and $O_m(X/q)$ otherwise by partial summation. The normalized absolute contribution with the actual indicators is at most $2/q^2$, so dominated convergence proves the second formula in (2). This direct argument handles the oscillating weights without a positivity hypothesis on the twisted series.

In particular, for $L$ a positive integer, Fourier inversion in the $L$ residue classes gives

~~~math
 \lim_{X\to\infty}\frac{2}{X^2}
       \sum_{\substack{n\le X\\n\equiv a\bmod L}} b_n
       =\frac1L\sum_{\substack{q\in\mathcal Q\\\gcd(q,L)\mid a}}
                    \frac{\gcd(q,L)}{q^2}.                            \tag{4}
~~~

One may also obtain (4) from the radial formulas using the nonnegative coefficients in each progression. It suffices to prove a strict saving at a **single** root of unity in (2), or in a single progression in (4) compared with the full divisor sum. This would force $h>0$. The same conclusion follows from analytic continuation across any open arc.

## A proved deficit and what it lacks

For $X$ sufficiently large, put $L_X=C(\ln X/\ln\ln X)^3$ for a sufficiently large absolute $C$. If $n\le X$ and $a_{n,q}=1$, then $q\le L_X$. Indeed the [all-prime binary estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) imply $S=\ln |A|\gg n/(\ln n)^3$ at large $n$. By (1) the log expansion is at most $(\ln2)\sqrt n/q$, so the [quantitative inverse theorem](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#a-quantitative-inverse-theorem) supplies a nontorsion unit of degree at most $O(\sqrt n)$ and log measure below $u/q$. Dobrowolski gives the claim, absorbing the finitely many small lengths into $C$.

Consequently for $r=\exp(-1/X)$,

~~~math
 \begin{aligned}
  \frac{1}{X^2}\sum_{n\le X}(\sigma_1(n)-b_n)
    &\gg \left(\frac{\ln\ln X}{\ln X}\right)^3 ,
  \\ (1-r)^2\sum_{n\ge1}(\sigma_1(n)-b_n) r^n
    &\gg \left(\frac{\ln\ln X}{\ln X}\right)^3 .
 \end{aligned}                                                       \tag{5}
~~~

For the first estimate keep only $L_X<q\le 2L_X$ and sum $j$ over $qj\le X$, obtaining $\gg X^2/q^2$ per stride. The second follows since $r^n\ge e^{-1}$ through $X$.

Thus a discrepancy from the full series already persists far beyond any fixed power saving in the unnormalized scale. To settle the positive gap by this method, the required lower bound in (5) is a **positive constant**, even just along an unbounded subsequence. The existence of that constant remains open.
