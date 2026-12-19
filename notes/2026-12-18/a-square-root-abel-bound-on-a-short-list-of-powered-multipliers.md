# A square root Abel bound on a short list of powered multipliers

Fix an odd prime $p$, let $n=\lceil\log_2p\rceil$ and take $x\in\mathbb F_p^\times$ of order at least $n$. All logarithms without a subscript are natural. Use

~~~math
              L=\ln\ln n,\qquad m=\lceil4\log_2\ln n\rceil .
~~~

Consider the following list of strides, independent of the input multiplier,

~~~math
 \mathcal Q=
 \{2^j:0\le j\le m\}
 \ \cup
 \ \{2^j\ell^a:0\le j\le m,\ 1\le a\le3,
                     \ 16\ln n\le\ell\le32\ln n,\ \ell\text{ prime}\}.
~~~

There are $O(\ln n)$ entries and the largest is $O((\ln n)^7)$.

## One multiplier for all depths

At a multiplier $y$ put $\mathfrak m_y=(p,X-z)$ for any integer representative $z$ of $y$. Let $Y_t(y)$ count the binary polynomials of degree below $n$ up to equality modulo $\mathfrak m_y^t$. This reads the coefficient of $V^i$ in $W(z+V)$ modulo $p^{t-i}$ for $0\le i<t$. In particular $Y_1$ is the ordinary number of subset sums in $C_p$. Write

~~~math
        s_t(y)=\frac{\ln Y_t(y)}{n\ln2},\qquad
        g_y(u)=\sum_{t\ge0}(s_{t+1}(y)-s_t(y))u^t .
~~~

Here $s_0=0$ and $s_t=1$ for $t\ge n$ by reduction modulo $p$. Thus $g_y$ is a probability generating polynomial.

**Theorem.** For every sufficiently large prime and every such $x$, some $q\in\mathcal Q$ gives $y=x^q$ of order at least $n$ with

~~~math
 \boxed{\displaystyle
       g_y'(1)=\sum_{t\ge1}(1-s_t(y))\ll\sqrt{\ln\ln n}.}              \tag{1}
~~~

More precisely, at this same $y$ and every $t\ge1$,

~~~math
         1-s_t(y)\ll \exp\!\big(-c\exp(c\min\{L,t/\sqrt L\})\big).    \tag{2}
~~~

The constants are absolute. The proof gives a stronger tail at the cutoff $L$. The [Tauberian comparison (9)–(10)](#a-tauberian-estimate-at-every-individual-depth) also gives $\ln Y_t(y)\gg n\min(1,t^2/L)$ at every individual depth. In particular the selected multiplier gives at least $2^{(1-\epsilon)n}$ distinct readings by depth $C_\epsilon\sqrt L$ for every fixed $\epsilon>0$.

There is also a scalar formulation. For a proportion $1-o(1)$ of the $p^2$ lifts $z$ of $y$ in $[1,p^3)$, (1) holds with $Y_t$ replaced throughout by the ordinary number of different sums

~~~math
                  \sum_{i=0}^{n-1} b_i z^i \pmod{p^t},
                         \qquad b_i\in\{0,1\}.
~~~

One lift works simultaneously at every depth. We prove this after the selection argument.

The [earlier estimate at one prescribed high-order multiplier](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md) has the upper bound $O(1/H_n+\sqrt{\ln n})$, with $H_n$ the least positive log measure of an algebraic unit of degree at most $n$. The choice of a powered multiplier in (1) removes this dependence. A bound at positive depth of order $\sqrt L$ still allows very small ordinary support at depth one.

## A slope condition and the polynomial it supplies

Let $\lambda_t(y)$ be the minimum of $`\ln\det M/\mathop{\mathrm{rank}}M`$ over nonzero integer sublattices of $\mathfrak m_y^t$ in width $n$, with Euclidean covolume in the span. Fix a sufficiently large absolute $A$. Call $y$ good if

~~~math
   \lambda_t(y)\le L\quad\Longrightarrow\quad
                t\le A\sqrt L(1+\lambda_t(y))
                         \qquad(1\le t\le n).                         \tag{3}
~~~

The [Gaussian bound after (7)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#the-minimum-slope-at-one-root) gives $1-s_t(y)\ll\exp(-c\exp(2\lambda_t(y)))$ without an order condition. At a good multiplier this gives (2). For the sum, slopes above $L$ cost $O(n\exp(-c(\ln n)^2))=o(1)$ in total. For the other slopes use $\lambda_t\ge t/(A\sqrt L)-1$ and sum by comparison with an integral. This proves (1) once a good multiplier has been found.

For $F\in\mathbb Z[X]$ write $\nu_y(F)$ for its order at $\mathfrak m_y$, additive under multiplication by the initial homogeneous form in $p,X-z$. Write $D_F(k)$ for the log covolume of its first $k$ coefficient shifts. If $y$ fails (3), choose a witnessing $t$ and write $\lambda=\lambda_t(y)$. The [slope construction through (7)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#the-minimum-slope-at-one-root) gives a primitive polynomial $F$ with $F(0)\ne0$ and

~~~math
 \begin{gathered}
      \deg F\lt n,\qquad \ln M(F)\le\lambda\le L,\qquad
      D_F(n)\le 3n\lambda,\qquad
      \nu_y(F)\ge t-O(\sqrt\lambda)\ge t/2,
      \\ \sum_\alpha (\mathop{\mathrm{ord}}_\alpha F)^2\ll n\lambda .        \tag{4}
 \end{gathered}
~~~

The sum runs over distinct complex roots. For clarity, that construction takes a span of constant codimension at two successive widths between $2n$ and $3n$. Its saturation consists of the $h$ shifts of $F$ at the shorter width, with $n\le h\le3n$. The index in these shifts is $p^{b(b+1)/2}$ for $b=(t-\nu_y(F))_+$ by additivity of the local order. Hence $D_F(h)+\binom{b+1}{2}\ln p\le h\lambda$. The [quadratic multiplicity estimate (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) gives the last bound. This part of the construction uses only $y\ne0$. We allow nonmonic $F$.

Call a primitive irreducible factor marked if it vanishes modulo $p$ at $y$. When the order $r$ of $y$ is at least $n$, the entire cyclotomic part of $F$ contributes at most

~~~math
                         O(\sqrt{\lambda L})                           \tag{5}
~~~

to $\nu_y(F)$. Indeed, $\varphi(b)\ge\sqrt{b/2}$ gives $b\le2n^2<p$ for any conductor appearing in $F$. Thus the only possible marked cyclotomic polynomial is $\Phi_r$ and it has local order one by separability. Its degree is $\gg n/L$, so (4) bounds its multiplicity as claimed.

For the degree bound, $r\le2n^2$ suffices when this factor occurs. Put $u=\ln(2n^2)$. The product of $(1-1/\ell)^{-1}$ over primes $\ell\le u$ is $O(\ln u)$. Indeed compare to the Euler product for $\zeta(1+1/\ln u)\le1+\ln u$. The log ratio is $O((\ln u)^{-1}\sum_{\ell\le u}(\ln\ell)/\ell)=O(1)$ by partial summation from $\sum_{\ell\le u}\ln\ell=O(u)$, which also follows by dyadic decomposition from the central binomial coefficient. The primes larger than $u$ dividing $r$ contribute a bounded factor since there are at most $u/\ln u$ of them.

## Before a drop in order

Every $y$ with $n\le r<2n$ is good. Otherwise take $F$ from (4), write $`b=\mathop{\mathrm{ord}}_{\Phi_r}F`$ and set

~~~math
             a=2b+1,\qquad B=(X^r-1)^a,\qquad J=\gcd(F,B).
~~~

Then $\nu_y(J)=b$ and $\nu_y(B/J)=a-b$. By the [local resultant estimate (4)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#a-discriminant-estimate-including-repeated-factors),

~~~math
  (\nu_y(F)-b)(a-b)\ln p
       \le\ln|\mathrm{Res}(F/J,B/J)|
       \le D_F(ar)+D_B(n)\ll an(1+\lambda).
~~~

Indeed the leading coefficients are prime to $p$ by (4). For the upper bound combine the first $\deg(B/J)$ shifts of $F$ with the first $\deg(F/J)$ shifts of $B$. In the shift basis of $J$ their determinant is the resultant and that basis has volume at least one. Log volumes are nondecreasing by the new nonzero integral leading coordinate and subadditive by splitting columns. Finally each shift of $B$ has norm at most $2^a$. The choice of $a$ keeps a positive proportion of the marked cyclotomic multiplicity on the second side after cancellation.

It follows that $t\ll 1+\lambda+\sqrt{\lambda L}$ by (4) and (5), a contradiction. Thus any block $y_j=z^{2^j}$, $0\le j\le m$, starting at order at least $n$ either supplies a good multiplier of order at least $n$ or keeps this order bound throughout.

## Matching the depths across a block

Suppose the block supplies no good multiplier of order at least $n$. Take $t_j,\lambda_j,F_j$ from (4) at each index. The witnessing depths may all be different. Set

~~~math
     T=\max_j t_j,\qquad t_*=\min_j t_j,\qquad
     a_j=\lceil 2T/t_j\rceil,\qquad P_j=F_j^{a_j},
              \qquad W=\lceil 20nT/t_*\rceil .
~~~

Then $\nu_{y_j}(P_j)\ge T$ and $`d_j=\deg P_j\le 3nT/t_*`$. We claim that

~~~math
                \sum_{j=0}^m D_{P_j}(W-d_j)\ll nT^2/A^2.             \tag{6}
~~~

Indeed take $`k_j=\lceil W/a_j\rceil\ll nt_j/t_*`$. By the [power estimate with a change of width (5)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width), subadditivity and (4),

~~~math
 \begin{aligned}
 D_{P_j}(W-d_j)&\le a_j^2(D_{F_j}(k_j)+\deg F_j/2)
               \\ &\ll nT^2\left(\frac{\lambda_j}{t_jt_*}
                                    +\frac1{t_j^2}\right)
                 \ll \frac{nT^2}{A^2 L}.
 \end{aligned}
~~~

The last inequality uses $t_j>A\sqrt L(1+\lambda_j)$. Since $m=O(L)$ this proves (6).

Use a single integer coefficient space with positions

~~~math
                 I=\bigcup_{j=0}^m 2^j\{0,\ldots,W-1\}.
~~~

In it let $N$ be generated by $(X^i P_j)(X^{2^j})$ for $0\le i<W-d_j$ and all $j$. The log covolume of $N$ is at most (6). For two integer lattices the covolume of their sum times that of their intersection is at most the product of their covolumes, by projecting off the common span. The intersection has covolume at least one. Iterating proves the assertion even though the blocks overlap.

All of $N$ vanishes modulo $\mathfrak m_z^T$ because substitution sends $\mathfrak m_{y_j}$ into $\mathfrak m_z$. More precisely, substitution preserves local order. On the two initial variables over $\mathbb F_p$ it keeps the variable of $p$ and sends the other to a linear form with nonzero second coefficient $2^j z^{2^j-1}$.

## What saturation costs at the last multiplier

Form the primitive divisor $R$ of $P_m$ keeping precisely those roots $\beta$ for which some complex $\alpha$ satisfies

~~~math
             \beta=\alpha^{2^m},\qquad
                      P_j(\alpha^{2^j})=0\quad(0\le j\le m).
~~~

Keep the **full** multiplicity in $P_m$ at each retained root. Galois invariance and Gauss's lemma give an integer divisor. The empty selection gives $R=1$.

All vectors $(X^iR)(X^{2^m})$ with $0\le i<W-\deg R$ belong to the saturation $N^{\mathrm{sat}}$ of $N$ inside the integer coordinate space. Here are the details of the [recurrence on overlaps](ordinary-binary-sums-at-overlapping-power-strides.md#a-common-recurrence-on-overlaps). A complex vector annihilating $N$ restricts on block $j$ to a sequence obeying the recurrence $P_j$. Extend it to an infinite sequence $f_j$ by this recurrence, dividing by the leading coefficient. It is a sum of exponential polynomials $i\mapsto A_\gamma(i)\gamma^i$, with polynomial degree below the multiplicity at $\gamma$. No root is zero. The sequences $f_j(2i)$ and $f_{j+1}(i)$ agree on the first $\lceil W/2\rceil$ entries. Their difference obeys a recurrence of degree at most $d_j+d_{j+1}\le W/2$, so they agree everywhere. Every frequency surviving at the last block has an ancestor at each earlier block by tracing a contributing term backwards. Thus $R$ annihilates the last sequence. Taking the double annihilator gives the asserted inclusion of integer vectors.

Write $b=\nu_{y_m}(R)$. If $b<T$, then

~~~math
          [N^{\mathrm{sat}}:N]\ \ge
                         \ p^{(T-b)(T-b+1)/2}.                         \tag{7}
~~~

Indeed among the vectors just obtained take all $(BR)(X^{2^m})$ with $\deg B<T-b$, which fit since $W-\deg R\ge T$. Such a vector vanishes modulo $\mathfrak m_z^T$ exactly when $\nu_{y_m}(B)\ge T-b$, by additivity and order preservation. In the basis of powers of $X-z_m$ for any lift $z_m$ of $y_m$, the coefficients of $B$ are read with moduli $p^{T-b},\ldots,p$. This gives (7) as $N$ has zero image.

Since $\det N^{\mathrm{sat}}\ge1$, (6) and (7) imply $b>T/2$ for $A$ sufficiently large. But the cyclotomic contribution to $b$ is at most

~~~math
             O(a_m\sqrt{\lambda_m L})
                       \ll T\sqrt{\lambda_m L}/t_m\ll T/A
~~~

by (5). Consequently $R$ has a **marked nontorsion factor**. This is where the quadratic exponent in (7) is used.

## Excluding four unsuccessful blocks

Write $H(\gamma)$ for the log Mahler measure of the primitive minimal polynomial of an algebraic number and $d(\gamma)$ for its degree. Take a root $\beta$ of the marked nontorsion factor and the corresponding $\alpha$ at the start of the block. The height $H/d$ scales by the exponent, also for nonmonic primitive polynomials. This follows from the sum of the local positive logarithms over all places, each of which scales by the exponent. The [degree lower bound and bounded-degree finiteness](joining-short-windows-of-ordinary-power-strides-at-every-prime.md#joining-the-windows) give $H(\alpha)\gg(L/\ln n)^3$ for a nontorsion unit of degree at most $n$. A nonzero nonunit has $H\ge\ln2$. Hence by (4),

~~~math
  H(\beta)\le L,\qquad
  d(\beta)=\frac{d(\alpha) H(\beta)}{2^m H(\alpha)}
                \ll \frac{n}{(\ln n)L^2}.                            \tag{8}
~~~

Its primitive polynomial vanishes at $z^{2^m}$ modulo $p$.

Apply this first at $z=x$ if that block is unsuccessful. As in the [prime selection for short windows](joining-short-windows-of-ordinary-power-strides-at-every-prime.md#a-shorter-list-using-cubes-of-primes), choose a prime $\ell$ in our interval such that

~~~math
         \mathop{\mathrm{ord}}_p(x^{\ell^3})\ge n,\qquad
                   d(\beta^{\ell^3})=d(\beta).
~~~

Indeed if the first condition excludes any primes, the order of $x$ is below $n(32\ln n)^3$ and each excluded prime divides that order. This costs at most $(1+o(1))\ln n/L$ primes. For the second exclusion, at the first loss of degree a generator of $\mathbb Q(\beta)$ loses degree under powering by $\ell$. The product of $\ell-1$ for [all such primes](prime-strides-with-full-width-binary-growth-at-every-very-slow-prime.md#counting-the-prime-strides-that-preserve-degree) is at most $d(\beta)$. The field argument uses only nonzero generators. Thus the second exclusion also costs at most $(1+o(1))\ln n/L$ primes among the $(16+o(1))\ln n/L$ available.

If each block starting at $x^{\ell^a}$, $1\le a\le3$, is unsuccessful, obtain $\beta_a$ as in (8) for each one and set $\beta_0=\beta$. At step $a$ the primitive polynomials of $\beta_{a-1}^\ell$ and $\beta_a$ have the same root $x^{\ell^a2^m}$ modulo $p$. Indeed the primitive polynomial before powering divides the new one evaluated at $X^\ell$ by Gauss's lemma. The sum of degrees is $D\ll n/((\ln n)L^2)$ and the sum of log measures $H'\ll L\ln n$.

If the polynomials were different, the discriminant of their product would be nonzero and divisible by $p^2$. Its absolute value is at most $D^D\exp(2(D-1)H')$ by Hadamard on the Vandermonde rows, with the leading coefficient to the power $2(D-1)$ included. Thus $\ln p\ll D\ln D+DH'=o(n)$, impossible. By induction $\beta_3$ is conjugate to $\beta^{\ell^3}$, giving

~~~math
               L\ge H(\beta_3)=\ell^3 H(\beta)\gg L^3.
~~~

This contradiction supplies a good multiplier in the list and proves (1) and (2).

## A single lift at every depth

Here is the adjustment needed to use the [scalar lift comparison](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#preserving-the-whole-sum-with-a-single-integer-lift) throughout the stated order range. For a nonzero difference $Z$ of binary words put $h=\nu_y(Z)$. We claim that

~~~math
                      h_0=\max_{Z\ne0}h\ll\sqrt n\ln n .
~~~

Remove any initial power of $X$ and take positive leading sign, giving a monic polynomial $F$ of the same order. A constant has order zero. Otherwise $D_F(2n)\le n\ln n$ by the norms of its shifts. By the quadratic multiplicity bound used in (4), $`S=\sum_\alpha(\mathop{\mathrm{ord}}_\alpha F)^2\ll n\ln n`$. Factor $F=\prod_i P_i^{b_i}$ into distinct monic irreducibles with $e_i=\nu_y(P_i)$. The [confluent discriminant calculation before (6)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#a-discriminant-estimate-including-repeated-factors) gives

~~~math
  \left(h^2-\sum_i b_i^2 e_i\right)\ln p
          \le S\ln n+2n\ln M(F).
~~~

This uses the lower bound before any cyclotomic exclusion. Since $e_i\le\deg P_i$, the subtracted sum is at most $S$, proving the claim.

For completeness, write $z=y_0+pk$ with $1\le y_0<p$ representing $y$ and $k$ uniform modulo $p^2$ in $[0,p^2)$. Then $B(K)=p^{-h}Z(y_0+pK)$ is integral with nonzero reduction of degree at most $h$. At most $h$ classes of $k$ can give $v_p(B(k))\ge h+1$. Otherwise interpolate the remainder of $B$ modulo the monic product of $K-k$ over $h+1$ such distinct classes. Each Lagrange denominator has valuation at most $h$, so the remainder vanishes modulo $p$, contradicting the nonzero reduction of smaller degree than the product. Since $h_0 3^n/p^2=o(1)$, with probability $1-o(1)$ every nonzero difference has valuation at most $2h_0$ at the lift.

For $1\le t\le2h_0$ choose one representative per local class. A pair of distinct representatives has $h<t$ and collides in the scalar reading with probability at most $t/p$ by the nonzero reduction of $B$. The expected ordered pair count including the diagonal is at most $(1+2t)Y_t(y)$ since $2^n<2p$. By Markov and a union bound, simultaneously these counts are at most $n^2$ times that bound with probability $1-o(1)$. Cauchy–Schwarz gives scalar support at least $Y_t(y)/(n^2(1+2t))$. The sum of the differences of normalized logs is therefore $O(h_0\ln n/n)=o(1)$, since above $2h_0$ both readings are injective. This proves the scalar assertion.

## A Tauberian estimate at every individual depth

There is a quantitative way to pass back from the generating function to one depth. At every $y\ne0$ and for all positive integers $u\le t$,

~~~math
 \boxed{\displaystyle
       s_t(y)\ll (t/u)^2 s_u(y),\qquad
       g_y(e^{-1/u})\asymp s_u(y).}                                   \tag{9}
~~~

Both comparisons also hold for any single integer lift $z\ge2$ with scalar readings modulo $p^t$, using its own support sizes and generating polynomial. The same proof works for the Hasse readings modulo $(p,(X-y)^t)$.

To prove this, let $I_u$ denote the reading kernel in $\mathbb Z[X]$. In the scalar case $I_u=(p^u,X-z)$. All three filtrations satisfy $F\in I_u\Rightarrow F^a\in I_{au}$. Put $b=s_u$. We can assume $b$ sufficiently small and $a^2b$ sufficiently small for $a=\lceil t/u\rceil$, since otherwise the first estimate follows from $s_t\le1$.

By [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), the minimum of $`(n-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M`$ over sublattices in $I_u$ at width $n$ is $O(nb)$. By [the shift and saturation estimate (6)–(7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice), the primitive gcd $F$ of the minimizing rows belongs to $I_u$ and satisfies $\deg F+D_F(n)\ll nb$. Indeed the cost after shifting to width $5n$ is still $O(nb)$, giving saturation index below $p$ and preserving the local congruence. Thus $F^a$ belongs to $I_t$ with degree at most $n/2$. Its shifts that fit in width $n$ have log volume at most $a^2(D_F(n)+\deg F/2)$ by the power estimate. Using these shifts in the binary comparison proves $s_t\ll a^2b$.

For the second assertion, the terms at indices $0,\ldots,u-1$ of the generating polynomial contribute at least $e^{-1}s_u$. The terms with indices $ju,\ldots,(j+1)u-1$ contribute at most $e^{-j}s_{(j+1)u}\ll e^{-j}(j+1)^2s_u$. Sum over $j\ge0$ to get (9).

In particular, writing $D=g_y'(1)$, monotonicity gives $1-s_t\le D/t$. Apply the first estimate of (9) with $t=\max(u,\lceil2D\rceil)$ to obtain

~~~math
          s_u(y)\gg \frac{u^2}{(u+D)^2}.
~~~

Thus the **same** multiplier in (1) satisfies

~~~math
        \boxed{\displaystyle
            \ln Y_u(y)\gg n\min\{1,u^2/\ln\ln n\}
                                  \qquad(u\ge1).}                     \tag{10}
~~~

This also holds for the scalar lifts in the preceding section. The [ordinary short-window bound](joining-short-windows-of-ordinary-power-strides-at-every-prime.md#a-shorter-list-using-cubes-of-primes) gives a stronger exponent at $u=1$ alone with its own choice of stride. Equation (10) applies simultaneously from the ordinary reading to a positive exponential rate at depth of order $\sqrt{\ln\ln n}$.

At a prescribed original multiplier the desired positive ordinary rate is equivalent to bounding $g_x(e^{-1})$ below by an absolute positive constant, by (9). Uniform boundedness of $g_x'(1)$ would suffice. The list argument has both a growing derivative bound and a choice of multiplier.
