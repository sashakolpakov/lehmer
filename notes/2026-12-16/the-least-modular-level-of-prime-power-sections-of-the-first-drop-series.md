# The least modular level of a prime-power section of the first-drop series

A first drop can be tested at the powers of **one prescribed odd prime**, for example three. More generally, let $B$ be any nonempty finite set of odd primes. Consider only the Fourier coefficients whose indices have all their prime factors in $B$, including index one. The two alternatives for the actual first-drop generating function have the following exact modular descriptions modulo two.

* If the degree-ten benchmark persists, the required set of level primes is exactly $B\cap\{31\}$. The level-one discriminant form suffices when $31\notin B$.
* After a first drop, let $p^{b_p}$ be the first omitted power of $p$ for each $p\in B$. The least possible level is exactly $\prod_{p\in B}p^{b_p}$. Every matching holomorphic form of integral weight at least two on $\Gamma_1(N)$ with integral positive-index coefficients has this product dividing $N$. A weight-two Eisenstein combination at that level matches even the original integer coefficients on these indices.

At the powers of three the actual integer series therefore has the usual weight-two Euler factor, with at most one binomial correction. After a drop even a match merely modulo two requires the full level of that correction. These statements allow mixed characters and arbitrarily large weights. The same result holds for each fixed measure threshold $1<s\le2$, with a level-one parity benchmark for every $B$.

## The series

For a minimal polynomial $P$ of a nontorsion algebraic unit, write $P^{[j]}$ for the polynomial of the $j$th powers of its roots, counted with multiplicity. Let $G_j$ be the minimum of $2^{\deg P}\|P^{[j]}\|_1$ over these polynomials. Set

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 A_n=\sum_{m\mid n}m c_m,\qquad
 L(q)=\frac54+\sum_{n\ge1} A_n q^n .
~~~

Use the representatives zero and one for $c_m$. The arithmetic input is that $c_1=1$ and $c_m=\mathbf1_{31\nmid m}$ if the degree-ten benchmark persists. If a nontorsion unit has measure below that benchmark, some dyadic score first falls below its benchmark and the set $S=\{m:c_m=1\}$ is finite. In the first case $L$ is exactly $(31E_2(31z)-E_2(z))/24$, for $q=e^{2\pi iz}$. At odd indices prime to 31 the coefficient parity is the parity of the number of divisors, hence the indicator of a square. These are the coefficients of $\Delta$ modulo two. If $31\in B$, the form $\Delta(z)+\Delta(31z)$ matches all odd indices: for $n=31^a u$, $31\nmid u$, its coefficient is one precisely when $u$ is a square. [Arithmetic alternatives](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [The mod-two discriminant](https://arxiv.org/abs/1204.1036)

At a fixed $1<s\le2$ one may instead take $c_m=\mathbf1_{m\ {\rm odd},\ G_m\ge s^m}$. The full set of odd indices is selected if every unit has measure at least $s$. A unit of smaller measure makes $S$ finite, with $1\in S$. This follows from $2^{\deg P}M(P)^m\le 2^{\deg P}\|P^{[m]}\|_1\le4^{\deg P}M(P)^m$. The square indicator at odd indices is again the full-selector parity. [Threshold comparison](a-cubic-modular-equation-at-any-fixed-growth-threshold.md)

## The integer Euler factor and its one possible correction

Suppose $p$ is odd, excluding 31 for the benchmark selector. After a drop let $M$ be the first omitted index among the eligible indices (respectively the indices prime to 31, or the odd indices for the fixed-threshold selector). Every eligible index below $M$ is selected. For the degree-ten selector every index $m\ge\kappa M$ is omitted with $\kappa=(17/6)^{1/6}$. For the ordinary threshold take $\kappa=2$. Indeed if $P$ wins with score below $s^M$, then $M(P)^M<s^M/2^{\deg P}$, and its upper score bound at $m\ge2M$ is strictly below $s^m$. In both settings no multiple greater than one of a failed eligible index can be selected. For the benchmark at 31, all multiples of 31 are omitted unconditionally. [Propagation from the first omitted index](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Thus on each power chain the selected indices form an initial segment. Let $b_p$ be the first exponent with $c_{p^{b_p}}=0$, with $b_p=\infty$ if there is none. The integer local series satisfies
~~~math
     \sum_{j\ge0} A_{p^j}T^j
       =\frac{1-(pT)^{b_p}}{(1-T)(1-pT)},                             \tag{A}
~~~
where the numerator is one for $b_p=\infty$. This follows by summing $A_{p^j}=\sum_{i=0}^j p^i c_{p^i}$. The same formula at $p=31$ uses $b_{31}=1$ for the benchmark selector in both alternatives. In the finite case at every eligible odd prime,
~~~math
                          M\le p^{b_p}<\kappa p M .                     \tag{B}
~~~
Indeed $p^{b_p}\ge M$ while the preceding power was selected, so $p^{b_p-1}<\kappa M$. At a single prime one can therefore recover the scale of the first omission to a fixed factor. The $p$-adic limit of the integer coefficients is $1/(1-p)$ on the full chain. On a truncated chain it differs from this value by a number of $p$-adic absolute value exactly $p^{-b_p}$.

## The local series at a good prime

Let $f$ be a holomorphic modular form as in the statement and $D=\dim_{\mathbb C}M_w(\Gamma_1(N))$, with $w$ its weight. Fix any odd prime $p\nmid N$. Write the series of its prime-power coefficients as $F_{f,p}(T)=\sum_{j\ge0}a_{p^j}(f)T^j$. There is a common integer denominator $Q_p(T)$ of degree $r\le2D$, with constant term one and odd leading coefficient. Each individual local series is either zero or has the form

~~~math
                   F_{f,p}=P_p/Q_p,\qquad
        P_p\in\mathbb Z[T],\qquad \deg P_p\le r-2 .                  \tag{1}
~~~

Indeed every normalized cuspidal or Eisenstein system contributes a scalar times $1/(1-a_pT+\chi(p)p^{w-1}T^2)$ by the good-prime Hecke recurrence. Old dilations by $d>1$ dividing the level vanish at all these indices, including one. The weight-two differences built from $E_2$ supply the system with $a_p=1+p$ and trivial character. Take the product of the quadratics for the distinct contributing systems, including their Galois conjugates in the full space. There are at most $D$ systems since distinct simultaneous good-Hecke systems are linearly independent. The product is Galois invariant, all its coefficients are algebraic integers, and its leading coefficient is up to sign a power of $p$. The numerator degree bound follows term by term, and its integrality follows by multiplying the integral coefficient series by $Q_p$. This argument includes congruences between different eigenforms and requires no integrality of their decomposition scalars. [Cuspidal Hecke recurrence](https://wstein.org/msri06/refs/stein-book-on-modular-forms.pdf#page=176) · [Eisenstein bases and degeneracy maps](https://wstein.org/books/modform/modform/eisenstein.html)

For the actual arithmetic sequence, over $\mathbb F_2$ the local series is

~~~math
             \sum_{j\ge0} A_{p^j}T^j
                       =\frac{\sum_{i\ge0}c_{p^i}T^i}{1-T}.           \tag{2}
~~~

After a drop the numerator $C_p(T)$ is a polynomial of degree $l_p=\max\{i:c_{p^i}=1\}\ge0$. The polynomial $C_p Q_p-(1-T)P_p$ modulo two has degree **exactly** $l_p+r$, since $\deg((1-T)P_p)\le r-1$. Hence (1) cannot match (2) through degree $l_p+r$. More quantitatively, a form that matches the coefficients at $1,p,\ldots,p^J$ after the drop must satisfy

~~~math
              p\mid N\qquad\text{or}\qquad 2D\ge J+1-l_p .           \tag{3}
~~~

A zero local series already disagrees at index one. This proves the asserted necessity for every prime of $B$. For $p$ exceeding the final selected index, $l_p=0$ in (3). At $p=31$ the benchmark selector itself gives $C_{31}=1$, so the same degree argument forces 31 into the level even when the benchmark persists.

## Every exponent in the level is necessary

Let $v=v_p(N)$ for any odd prime, including those dividing the modular level. For a nonzero rational function define its degree at infinity as numerator degree minus denominator degree. For any $f$ in the stated class its local series modulo two, unless zero, has degree at infinity at most $v-2$.

To prove this use the newform and Eisenstein decompositions in characteristic zero. For a primitive cuspidal system of local level exponent $a$, let $e$ be the degree of its local Euler denominator. When $a=0$ one has $e=2$. When $a>0$ the denominator is $1-a_pT$. The bad-prime newform theorem gives $a_p\ne0$ for $a=1$; whenever $a_p\ne0$ its squared complex absolute value is $p^{w-2}$ or $p^{w-1}$. Both $a_p$ and its complex conjugate are algebraic integers, so $a_p$ is a unit at every place above two. Thus $a+e\ge2$ and every local denominator has leading coefficient a unit at two. For primitive Eisenstein series the two character factors are present precisely for the characters unramified at $p$. Their number plus the sum of the two conductor exponents is at least two, and every nonzero parameter is a root of unity times a power of $p$. Weight-two $E_2$ differences can be treated as linear combinations of dilations of the formal unramified divisor-sum series. [Li, Theorem 3](https://doi.org/10.1007/BF01344466) · [Eisenstein coefficients](https://wstein.org/books/modform/modform/eisenstein.html)

A dilation by $p^i$ multiplies the local series by $T^i$, with $i\le v-a$. Dilations involving another prime contribute zero. Each term therefore has degree at infinity at most $i-e\le v-2$. To retain this inequality upon reduction, multiply all terms by a common product of local denominators over a finite extension of $\mathbb Q_2$. It has constant term one and unit leading coefficient. The resulting numerator is integral because it is the product of this denominator and the original integral series, and it has degree at most the denominator degree plus $v-2$. Reduction preserves the denominator degree and can only decrease the numerator degree. This proves the assertion also in the presence of congruences between constituents.

With $b_p$ finite the degree at infinity of (A) modulo two is exactly $b_p-2$. Hence matching after a drop forces $p^{b_p}\mid N$. At 31 this again forces $31\mid N$ unconditionally for the benchmark selector.

## A weight-two form matching all the integer coefficients

Write $B^*$ for the set of positive integers supported on $B$, including one, and $R=\prod_{p\in B}p$. Put $V_p f(z)=f(pz)$ and define
~~~math
 E_B=-\frac1{24}\prod_{p\in B}(1-pV_p)E_2,\qquad
 f_B(z)=\sum_{m\in S\cap B^*}m E_B(mz).                              \tag{4}
~~~
Since $B$ is nonempty, the first factor applied to $E_2$ gives a holomorphic weight-two form of level $p$. The other factors raise the level at most to $R$. For every $n\in B^*$ the positive coefficient of $E_B$ is one: for each $p^j\parallel n$, $j\ge1$, its factor is $\sigma_1(p^j)-p\sigma_1(p^{j-1})=1$. Thus $[q^n]f_B=\sum_{m\mid n}m c_m=A_n$ on the entire set of specified indices.

After a drop every selected $m$ satisfies $v_p(m)<b_p$: equality or a larger valuation would make it a multiple of the omitted $p^{b_p}$. Each preceding power $p^{b_p-1}$ is selected. It follows that $R\operatorname{lcm}(S\cap B^*)=\prod_{p\in B}p^{b_p}$. This bounds the level of (4) from above. The necessary divisibility proved from the local series gives equality. For $B=\{p\}$ formula (4) telescopes to $(p^{b_p}E_2(p^{b_p}z)-E_2(z))/24$. The same least level holds for exact integer matching and for parity matching in the finite case.

The construction and least-level formula also give a theorem for **any finite set $S$ of selected indices containing one**, without a hypothesis on the gaps in each power chain. The least level on $B^*$, for either parity or exact integer matching, is
~~~math
                 R\operatorname{lcm}\{m\in S:m\in B^*\}.                \tag{C}
~~~
For the lower bound fix $p\in B$, let $h=\max_{m\in S\cap B^*}v_p(m)$, and choose the smallest $t\in B^*$ coprime to $p$ such that $tp^h\in S$. At indices $tp^j$ the target series modulo two has numerator $\sum_{i\ge0}(\sum_{d\mid t}c_{dp^i})T^i$ over $1-T$. At $i=h$ only $d=t$ contributes by minimality, so the degree at infinity is $h-1$. The modular bound $v_p(N)-2$ still holds on this slice. A primitive local constituent dilated by $p^iu$, $p\nmid u$, contributes zero if $u\nmid t$, and otherwise a scalar times $a_{t/u}T^i$ divided by the same local Euler denominator, by coprime multiplicativity. The common-denominator reduction goes through on the integral slice. Thus $v_p(N)\ge h+1$. Applying (4) gives the reverse divisibility at all primes together. The special form of (C) for the score series follows from persistence of a missing index at its multiples.

## A sufficient conductor bound for a positive gap

Let $0<\delta\le\ln2$, take the ordinary threshold $s=e^\delta$ and prescribe just powers of three. Let $C(\delta)$ be the least possible $3^{v_3(N)}$ of a holomorphic modular form of integral weight at least two and integral positive-index coefficients matching the threshold parities there. Other factors of $N$ and the weight are unrestricted. Such a form always exists by the constructions above. There is an explicit excluded interval:
~~~math
 C(\delta)=1\quad\text{or}\quad
 C(\delta)>\frac{\ln2}{3\delta}\exp\!\left((2/\delta)^{1/3}\right).   \tag{D}
~~~
In the first case every nontorsion algebraic unit has measure at least $e^\delta$. Indeed the alternative would give $C(\delta)=3^{b_3}$ and a polynomial $P$ of degree $d$ with score below $e^{\delta C(\delta)}$ at that width. Writing $H=\ln M(P)$, the lower score bound gives $d\ln2<C(\delta)(\delta-H)$. Voutier's Corollary 2 gives $H>2/\ln^3(3d)$, so $d>\exp((2/\delta)^{1/3})/3$. These inequalities prove (D). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Thus it would suffice, at a single threshold, to construct a modular match whose three-part lies below the right side of (D). It may have arbitrarily high level at other primes. Equivalently, polynomial growth of that three-part in $1/\delta$ along any sequence tending to zero would prove a positive gap. The required upper bound for the unrestricted scores is open.

## Two coefficients on which every good-prime form returns

There is also a common subsequence for comparisons allowing errors. For $D\ge1$ put

~~~math
 h_D=2^{\lceil\log_2(2D)\rceil}
                \operatorname{lcm}_{1\le e\le2D}(2^e-1).
~~~

For every $j$ divisible by $h_D$, uniformly over odd good primes for the space, one has
~~~math
                 (a_{p^{j-1}}(f),a_{p^j}(f))\equiv(0,a_1(f))\pmod2.  \tag{5}
~~~
To see this set the local term at exponent $-1$ equal to zero. Formula (1) gives a homogeneous forward recurrence of order $r$ even for the step starting at $-1$, because its numerator has degree at most $r-2$. Its companion matrix modulo two is invertible. Every eigenvalue belongs to some $\mathbb F_{2^e}^\times$ for $e\le r$. Raising to the displayed least common multiple makes the matrix unipotent, and the power of two in $h_D$ kills the nilpotent part. This returns the initial state and proves (5). For $r=2$ the initial state already contains both terms. The zero series satisfies (5) directly. For normalized eigenforms with rational integral coefficients and trivial character the single quadratic suffices, so $j=6$ works regardless of the ambient dimension.

For fixed $p\in B$ different from 31 in the benchmark test, choose $j$ running over multiples of $h_D$. At the benchmark the target pair is always $(0,1)$. After a drop its two entries are equal for all $j>l_p$. Thus among these two coefficients **exactly one parity matches** a good-prime form with odd $a_1$ after any drop, at every sufficiently large such $j$. This gives a test at $p=3$ even for forms with several characters. At a fixed threshold $s>1$, establishing agreement on both entries infinitely often at $p=3$ with one such form of level prime to three would prove the threshold. Whether the unrestricted minima have this recurrence is open.
