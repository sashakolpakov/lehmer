# A fourth root bound from successive resultants at prime strides

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $R=N/d$, and for independent fair bits put
~~~math
      A_N(\alpha)=-\ln\max_y
          \Pr\left(\sum_{i=0}^{N-1}B_i\alpha^i=y\right).
~~~
There are absolute constants $c_0,c_1>0$ such that for every sufficiently large $R$,
~~~math
             A_N(\alpha)\ge c_1 d R^{1/4}(\ln R)^{3/4}                 \tag{1}
~~~
under either of the following conditions.

* No quotient of two distinct conjugates of $\alpha$ is a root of unity. In particular this covers Salem numbers of arbitrary degree.
* The degree satisfies $\ln\ln(3d)\le c_0\sqrt{R/\ln R}$.

This improves the [degree-uniform fifth root bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers) in these ranges. The main estimate below also applies to an arbitrary monic integer multiple of the minimal polynomial. The multiple can have repeated factors and factors unrelated to $\alpha$.

The proof takes the relations on each prime stride by restricting a **single** lattice of shifts to a set of coordinates. We then adjoin the resulting polynomials one at a time by least common multiples. The resultant at each step pays for the increase in degree at that step. This permits many common factors across the strides, and the cost of any common factor in the resultant estimate depends only on the current stride.

## The degree of the union of the powered roots

Let $F$ be monic in $\mathbb Z[X]$, with $F(0)\ne0$ and degree $D\ge1$. Write $T_F(N)$ for the volume of the first $N$ coefficient shifts of $F$ and $T_F(0)=1$. Set
~~~math
                         E=D+\ln T_F(N).
~~~
For an integer $q\ge1$ let $B_q$ be the monic polynomial with roots $z^q$ for the roots $z$ of $F$, using the **maximum** multiplicity among roots with the same image. Equivalently $B_q$ is the monic generator over $\mathbb Q$ of the ideal of polynomials $C$ for which $F(X)$ divides $C(X^q)$. Indeed the substitution has nonzero derivative at all roots of $F$. The multiplicities are Galois invariant, and all roots are algebraic integers, so $B_q\in\mathbb Z[X]$.

Take any nonempty collection $\mathcal Q$ of $s$ primes in $[Q,4Q]$, $Q\ge2$, and put $B=\mathop{\mathrm{lcm}}_{q\in\mathcal Q}B_q$. We prove
~~~math
          \min\{N/Q,\deg B\}
             \ll \sqrt{s}\left(D+\frac{\ln T_F(N)}{\ln Q}\right).
                                                                         \tag{2}
~~~
No condition on degree losses is imposed in (2).

For a monic polynomial $C$ of degree at most $W$, write $\mathcal L_C(W)$ for the lattice of its integer multiples of degree below $W$. Its determinant, meaning covolume in its span, is $T_C(W-\deg C)$. Put $W=\lfloor N/(4Q)\rfloor$. At any $q\in\mathcal Q$ with $\deg B_q\le W$ we have
~~~math
                     \det\mathcal L_{B_q}(W)\le T_F(N).                \tag{3}
~~~
Indeed intersect $\mathcal L_F(N+D)$ with the coordinate space on $0,q,\ldots,(W-1)q$. Its intersection is isometric to $\mathcal L_{B_q}(W)$ by the divisibility criterion and Gauss's lemma. For an integer lattice, intersecting with a coordinate space cannot increase the determinant. To see this, factor the original determinant into the determinant of the intersection and that of the orthogonal quotient. Projecting the quotient onto the omitted coordinates is injective on its real span and contracts volume. Its image is an integer lattice, of determinant at least one. Here the real kernel of the coordinate projection is spanned by the lattice intersection by rationality. This proves (3).

For prime $q$, the polynomial obtained by raising the roots to the $q$-th power with **all** multiplicities reduces to $F$ modulo $q$, by Frobenius on the elementary symmetric functions. Since $B_q$ divides that polynomial, we have
~~~math
                             B_q\bmod q\ \mid\ F\bmod q.               \tag{4}
~~~

## Charging the degree at each step

Take $m=\lceil\sqrt{s}\rceil+1$ and $l=\lfloor m/2\rfloor$. Start at $C_0=F^m$ and process the primes in any order. At a step with current polynomial $C$, put
~~~math
         J=\gcd(C,B_q),\qquad C'=\mathop{\mathrm{lcm}}(C,B_q),\qquad
         g_q=\deg C'-\deg C=\deg(B_q/J).
~~~
Use monic representatives. We first give the estimate for any initial segment through which all $\deg C$ are at most $W$.

At a step of this segment, the two lattices $\mathcal L_C(W),\mathcal L_{B_q}(W)$ intersect in $\mathcal L_{C'}(W)$. Their sum has full rank in $\mathcal L_J(W)$, by the degree formula for $C'$. The [index comparison for shift lattices](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#comparing-the-index-with-covolumes-at-a-common-width) gives
~~~math
     \ln|\mathrm{Res}(C/J,B_q/J)|
       \le \ln\det\mathcal L_C(W)+\ln\det\mathcal L_{B_q}(W)
                                -\ln\det\mathcal L_{C'}(W).             \tag{5}
~~~
In detail, dividing by $J$ and reducing modulo the two coprime polynomials $C/J,B_q/J$ maps $\mathcal L_J(W)$ onto the finite ring $\mathbb Z[X]/(C/J,B_q/J)$ and kills the sum. Surjectivity follows from $W-\deg J\ge\deg(C/J)$ and monic division. The ring has order the absolute resultant, including order one for a constant factor. The determinant of $\mathcal L_J(W)$ is at least one. Now use the product bound for the determinants of a lattice sum and intersection by projection off their common span.

To lower bound the left side, for each irreducible factor $P$ of $F$ write $a_P$ for its multiplicity in $F$ and $b_P$ for its multiplicity in $J$. Remove from $F$ the full powers $P^{a_P}$ with $b_P>ma_P/2$, calling the product removed $U$. Then
~~~math
       \deg U\le 2\deg J/m\le 2D/m,\qquad (F/U)^l\mid C/J .            \tag{6}
~~~
The divisibility holds because $F^m\mid C$ at every step. By (4), the reduction of $B_q/J$ divides the reduction of $F$. Thus its gcd modulo $q$ with $F/U$ has degree at least $g_q-\deg U$, even when the reductions have repeated factors. For coprime monic integer polynomials a modular gcd of degree $a$ makes their resultant divisible by $q^a$. This follows by reducing their finite quotient ring modulo $q$, giving a quotient of size $q^a$. Apply this first to $F/U,B_q/J$ and then use (6) and multiplicativity to obtain
~~~math
        \ln|\mathrm{Res}(C/J,B_q/J)|
                          \ge l(g_q-2D/m)\ln Q .                        \tag{7}
~~~
If the right side is negative the inequality follows from integrality. In (6) the degree removed is controlled by the current $B_q$ even if the earlier least common multiple has large multiplicities.

At the end of the initial segment write $`C_*`$ for the current polynomial. Summing (5) telescopes. The final determinant is at least one. The [finite Toeplitz bound for a power, (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) and monotonicity in the number of shifts give
~~~math
             \ln\det\mathcal L_{F^m}(W)
                      \le m^2\big(\ln T_F(N)+D/2\big).
~~~
Here monotonicity follows since the monic leading coefficient of each new shift lies in a new coordinate. Equations (3), (5) and (7) therefore imply
~~~math
 \begin{aligned}
       l\left(\deg C_*-mD-\frac{2sD}{m}\right)\ln Q
             &\le m^2\big(\ln T_F(N)+D/2\big)+s\ln T_F(N),
       \\ \deg C_*&\ll\sqrt{s}
                         \left(D+\frac{\ln T_F(N)}{\ln Q}\right).
 \end{aligned}
~~~
If $mD>W$, then $N/Q<4(W+1)\le4mD$, proving (2) directly. Otherwise take the longest initial segment that fits. If all primes fit, $`B\mid C_*`$. If another step would exceed $W$, then $`\deg C_*+D\ge W+1`$ since every step adds at most $D$. This proves (2) in both cases.

## A multiple with one prescribed factor

Suppose $F$ contains the minimal polynomial of $\alpha$. For prime $q$ put $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. The minimal polynomial of $\alpha^q$ divides $B_q$. For different $q$ these minimal polynomials are distinct, since the maximum modulus among their roots is the $q$-th power of the maximum modulus for $\alpha$, which is greater than one by Kronecker's theorem. Consequently
~~~math
                       \deg B\ge d\sum_{q\in\mathcal Q}\frac1{e_q}.
~~~
Whenever $sQ\le R$ we obtain the weighted bound
~~~math
          D+\ln T_F(N)\gg \frac{d\ln Q}{\sqrt s}
                                      \sum_{q\in\mathcal Q}\frac1{e_q}. \tag{8}
~~~
Indeed if $D\le N/\sqrt Q$, then $\ln T_F(N)\gg D\ln Q$. To verify this, project $\mathbb Z^{N+D}$ off the span of $\mathcal L_F(N+D)$. The projected lattice has rank $D$ and determinant $1/T_F(N)$ by primitivity and basis completion. Every consecutive block of $D$ projected coordinate vectors is independent since $F(0)\ne0$. Apply the [disjoint block determinant estimate (6)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) to get
~~~math
       \ln T_F(N)\ge \tfrac D2\ln\left\lfloor\frac{N+D}{D}\right\rfloor
                      \ge\tfrac D4\ln Q .
~~~
Use (2) and $sd\le N/Q$ to conclude (8). If instead $D>N/\sqrt Q$, then $D>ds\sqrt Q\gg d\sqrt s\ln Q$, which suffices.

Take $Q=c_2\sqrt{R\ln R}$ with $c_2>0$ a sufficiently small absolute constant and all primes in $[Q,4Q]$. The [elementary prime estimates](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give $s\asymp Q/\ln Q$ and $sQ\le R$ for large $R$. If at least half these primes preserve the degree, (8) gives
~~~math
                   D+\ln T_F(N)\gg d R^{1/4}(\ln R)^{3/4}.              \tag{9}
~~~
The same holds with a changed absolute constant when a fixed positive proportion have $e_q$ bounded by a fixed constant. No degree restriction on the extra factors of $F$ is needed.

## Returning to ordinary binary words

We prove (1). For now assume the minimal polynomial $P$ of $\alpha$ is not of the form $P_0(X^a)$ with $a>1$. Write $A=A_N(\alpha)$. If $A\ge c_3 N$ for a fixed small absolute $c_3$, (1) holds for large $R$. Otherwise set $N'=\lfloor N/4\rfloor$. There is a monic integer multiple $F$ of $P$ with $F(0)\ne0$ and
~~~math
                         \deg F+\ln T_F(N')\ll A.                       \tag{10}
~~~
Here are the details. At each width $N'\le w\le2N'$ use a greatest-rank minimizer $M_w$ for
~~~math
            (w-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M
~~~
over integer relation lattices at $\alpha$. By the [binary atom comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) its codimension and log determinant are both $O(A)$, since adding independent sites cannot increase the largest atom. For $c_3$ small the [consecutive shift argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) supplies a width in $[3N'/2,2N')$ where the lattice consists of the shifts of a primitive polynomial $F$, with at least $N'$ shifts. The span uses both end coordinates by the [padding argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), valid here since $\alpha\ne0$. Saturation in $\mathbb Z^w$ follows because evaluation has torsion-free image and the minimizing lattice is primitive in its kernel. This gives (10), and $F$ is a multiple of $P$. Finally $\ln M(F)\le(\ln T_F(N'))/N'$ by Jensen applied to the successive Gram–Schmidt residuals. Taking $c_3$ small makes this less than $\ln2$, so the leading coefficient can be chosen one and the constant coefficient is $\pm1$.

Put $R'=N'/d\asymp R$. With the first hypothesis of (1), all primes preserve the degree, since the $q$-th powers of the conjugates are distinct. For Salem numbers a torsion quotient of distinct conjugates would, after moving the numerator to the unique expanding conjugate by a Galois automorphism, contradict uniqueness of its modulus. With the second hypothesis, note that $H=\ln M(\alpha)\le\ln M(F)<1$. The [simultaneous removal bound (4)](simultaneous-removal-of-roots-of-unity-at-prime-strides.md#counting-all-prime-degree-losses-at-once) gives
~~~math
                 \sum_{q:\ e_q>1}\ln e_q\le3\ln\ln(3d)+O(1).
~~~
Thus at least half the primes chosen for (9) at $R'$ retain the degree if $c_0$ is sufficiently small. Applying (9) in (10) proves (1) in both cases.

For general $P$, take $a$ maximal such that $P(X)=P_0(X^a)$. The unit $\gamma=\alpha^a$ has minimal polynomial $P_0$, degree $d/a$, and $1,\alpha,\ldots,\alpha^{a-1}$ are independent over $\mathbb Q(\gamma)$. Splitting sites into residue classes modulo $a$ therefore gives
~~~math
                    A_N(\alpha)\ge a A_{\lfloor N/a\rfloor}(\gamma).
~~~
The width divided by degree on the right lies in $[R-1,R]$. Under the first hypothesis necessarily $a=1$. Under the second, decreasing the final constant $c_0$ if needed makes the hypothesis for $\gamma$ hold as well. This completes the proof.

## The degree bound at a prime and the loss at the first bit

For $0<b<1$ write
~~~math
        Z(b)=b^{-4/3}\ln(1/b),\qquad f(b)=b Z(b).
~~~
Suppose $d\le n$ and $A_n(\alpha)\le nb$ for sufficiently large $n$ and
~~~math
                0\lt b\le c_4\big(\ln\ln(3n)\big)^{-3/2}                   \tag{11}
~~~
with a sufficiently small absolute $c_4$. With $j=\lfloor c_5 d Z(b)\rfloor$ and $c_5$ a sufficiently small fixed absolute constant, we claim
~~~math
                 j\le n,\qquad A_j(\alpha)-2jb\gg d f(b),
                 \qquad d\ll n b^{4/3}/\ln(1/b).                        \tag{12}
~~~
When all powers preserve degree, only a sufficiently small absolute upper bound on $b$ is needed.

Indeed $(j/d)/\ln(j/d)\asymp c_5 b^{-4/3}$ for small $b$, so (1) applies at $j$ by taking $c_4$ sufficiently small after $c_5$. It gives $A_j(\alpha)\gg c_5^{1/4} d f(b)$ with an absolute implied constant, while $jb\le c_5 d f(b)$. Take $c_5$ so small that $A_j>4c_5d f(b)$. If $j>n$, concatenation of independent maximizing words and monotonicity give $A_j\le\lceil j/n\rceil A_n\le2jb$, impossible. This proves (12).

In the [entropy minimizing experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#how-much-early-injectivity-costs) the first bit loss $C_n$ therefore satisfies $C_n\gg d b_n^{-1/3}\ln(1/b_n)$ whenever the minimizing Shannon rate $b_n$ satisfies (11). Indeed $A_n\le nb_n$, the shorter Shannon entropy dominates $A_j$, and the final information increment is at most $b_n$.

Finally take a prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. For a rank-$`h`$ integer matrix $A$ of $h>0$ rows giving relations on these $n$ powers put
~~~math
                \lambda=\frac{\ln\det(AA^{\mathsf T})}{2h}.
~~~
If $\lambda$ satisfies (11) in place of $b$ with a sufficiently small constant, then at all sufficiently large primes there is a nontorsion unit reducing to $x$ with
~~~math
          H(\alpha)\le\lambda,\qquad
          \deg\alpha\ll \frac{n\lambda^{4/3}}{\ln(1/\lambda)}.          \tag{13}
~~~
Indeed the [first-change estimate (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) gives $B_n(x,\ln\sqrt2)/n\ll\lambda$ since the first change occurs no later than $\lambda$. The [exact lattice lift (2)–(4)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a unit with $d\le n$, the same objective at $\alpha$, and $H(\alpha)\le\lambda$ by its first-change conclusion. Thus $A_n(\alpha)\le2B_n(\alpha,\ln\sqrt2)\ll n\lambda$ and (12) applies at a constant multiple of $\lambda$. This proves (13). It constrains every putative low-volume matrix in this range. The [uniform lower bound for $\lambda$](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) remains open.
