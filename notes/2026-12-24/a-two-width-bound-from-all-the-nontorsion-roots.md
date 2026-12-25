# A two-width bound from all the nontorsion roots

## The inequality

For a polynomial $P$ of degree $d_P$ let $t_w(P)$ denote the log Euclidean volume of its first $w-d_P$ coefficient shifts, starting with $P$. We use the Hermitian norm for complex coefficients. Suppose

~~~math
 \begin{gathered}
  G\mid F,\qquad G,F\in\mathbb Z[T],\qquad G(0)=\pm1,\quad F(0)\ne0,
  \\ \qquad d_G\le W/2,\quad d_F\le v/2,\quad v\le W,
  \qquad t_W(G)\le X,\quad t_v(F)\le S .
 \end{gathered}
~~~

Here $G$ is monic and $F$ is primitive. Write $f\ge1$ for the number of nontorsion roots of $G$ with multiplicities, and put

~~~math
       s=X/W,\qquad L=\ln(1/s),\qquad
       D=d_F,\quad T_F=\sum_{F(x)=0}\mathrm{mult}_x(F)^2,\qquad U=\frac{\sqrt{WfL}}{X}.
~~~

The sum defining $T_F$ runs over distinct complex roots.

**Theorem.** For sufficiently small $s$ and $S\le c v L$ with $c>0$ a small absolute constant,

~~~math
    \boxed{\displaystyle
         \min\left\{U,\frac{U^2f}D\right\}
                   \ll \sqrt{\frac{T_F}f}+\frac{S}{fL}.}              \tag{1}
~~~

One can replace $\sqrt{T_F/f}$ in (1) by **any** positive integer $J$ such that

~~~math
      \sum_{\substack{x:\ G(x)=0,\ x\ \mathrm{nontorsion}
         \\ \mathrm{mult}_x(F)> (J/2)\mathrm{mult}_x(G)}}
             \mathrm{mult}_x(G)\le f/10 .
~~~

Thus only the multiplicity increases on the long list matter in this term. If $S/v$ is sufficiently small and $\lambda=\ln(v/S)$, then

~~~math
       \boxed{\displaystyle
           S\gg f\min\{UL,\ U\sqrt{L\lambda},
                                         \ U^{4/3}\lambda\}.}           \tag{2}
~~~

In particular if $f\asymp Xs^{1/3}/L$ then $U\asymp s^{-1/3}$ and (2) gives $S\gg X\min(1,\sqrt{\lambda/L})$.

The estimates concern **all** nontorsion factors of the long polynomial, including repetitions. Neither the number of their different heights nor the ratio $d_G/f$ is restricted. The [application to ordinary binary sums](two-separated-lengths-cannot-both-have-small-binary-counts.md#the-two-length-bound) uses the nesting of the minimizing lattices at the two lengths.

## Parameters for a contradiction

Let $b_x,c_x$ denote the root multiplicities in $G,F$ respectively, zero where absent. By [the total nontorsion degree estimate](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) and [the quadratic multiplicity bound (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots),

~~~math
       f\ll Xs^{1/3}/L,\qquad U\ll s^{-1/3},\qquad
       D\le T_F\ll S/\ln(v/D),\qquad d_G\ll X/L .
                                                                    \tag{3}
~~~

First derive (2) from (1). Put $z=S/f$. By (3), $D\le T_F\ll S/\lambda$ since $D\ll S$ and $\lambda$ is large. Hence $\lambda\ll z$. If $`z=o(\min\{UL,U\sqrt{L\lambda},U^{4/3}\lambda\})`$ with both rates tending to zero, then $U\to\infty$ and

~~~math
    \sqrt{T_F/f}+z/L\ll \sqrt{z/\lambda}+z/L
               =o(\min\{U,U^2\lambda/z\}) .
~~~

For the last entry use $z^2=o(U^2 L\lambda)$ and $(z/\lambda)^{3/2}=o(U^2)$. This contradicts (1).

It suffices to prove the assertion with $J$, since $J=\lceil 7\sqrt{T_F/f}\rceil$ works by summing $b_x\le4c_x^2/J^2$ on the excluded inputs. Suppose that assertion fails along a sequence with $s\to0$ and $S/(vL)\to0$. Set

~~~math
 z=S/f,\qquad H=J+z/L,\qquad
 K=\min\{U,U^2f/D\},\qquad B=\sqrt{HK}.
~~~

Thus $1\le H=o(K)$, $U\to\infty$ and $S=o(X)$ since $fUL/X=sU^3\ll1$. In particular

~~~math
       H=o(B),\qquad B=o(K),\qquad B^2+BD/f=o(U^2).                  \tag{4}
~~~

Choose a large fixed constant $A$ and let $a=\lceil A X/(fL)\rceil$. Let $M=\lfloor aB\rfloor$ and take $M$ primes in $[Q,2Q]$ with $Q=10 M\ln M$, possible by the prime number theorem. Since $X/(fL)=1/(sU^2)$ and $1\ll U\ll s^{-1/3}$, we have $\ln Q\asymp L$ and $M=o(a^2)$. Use the common width

~~~math
                          V=4aD+3Mf .
~~~

Then $2QV\le W$ eventually. Indeed $QV\ll a^2 f L(BD/f+B^2)=o(W)$ by (4) and $a^2 f L U^2\sim A^2 W$.

## Prime outputs and the cost of their union

For each selected prime $q$ let $R_q$ be the [sorted powered polynomial](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) of $G$. Use the same rotations in each application at that prime. Let $C$ be their monic lcm, $u_x$ its multiplicities, and use angle brackets for averages over embeddings of one common Galois field. Each $R_q$ has $f$ nontorsion roots counted with multiplicity. By the [cyclotomic calculation (2)](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-exact-excess) its cyclotomic part adds at most $2d_G/q$ to the cyclotomic part of $G$. Hence

~~~math
              d_C\le Mf+d_G+2Md_G/Q\le Mf+2d_G .
~~~

This puts every intermediate lcm, as well as the lcm of $C$ with either $G^{3a}$ or $F^{3a}$, inside $V$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
                \langle t_V(C)\rangle
                 \le\sum_q\langle t_V(R_q)\rangle
                 \le\sum_q t_{qV}(G)\le MX .                          \tag{5}
~~~

Here the second step uses the sorted volume inequality. Nonzero complementary resultants have nonnegative mean log modulus by integrality.

For polynomials $J,K'$ denote by $[J,K']$ the resultant after dividing **both** by their monic gcd. We use this only when at least one argument is monic and both have algebraic integer coefficients. The quotient polynomials then still have algebraic integer coefficients by monic division. By [the scaled power estimate (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width), for $a\le j\le3a$,

~~~math
 \begin{aligned}
       t_V(G^j)&\le j^2(X+d_G/2),
       \\ t_V(F^j)&\ll j^2 S(1+Bf/v).
 \end{aligned}                                                       \tag{6}
~~~

For $G$ use $V\le W$. For $F$ use $\lceil V/j\rceil=O(D+Bf)$ and subadditivity of log volume in the number of shifts since $v-D\ge v/2$. The two complementary resultants therefore have the bounds

~~~math
 \begin{aligned}
        \langle\ln|[G^j,C]|\rangle&\ll a^2X,
        \\ \langle\ln|[F^{3a},C]|\rangle&\ll a^2S(1+Bf/v)+MX .
 \end{aligned}                                                       \tag{7}
~~~

For clarity, if $F$ has leading coefficient $l\ne1$, apply the volume inequality with $F^j/l^j$ against a monic $P$. The log cost of restoring the leading coefficient in the complementary resultant is at most $j d_P\ln|l|$. The change in $t_w(F^j)$ is $j(w-jD)\ln|l|$, enough whenever $w\ge jD+d_P$, as in both uses below.

## Roots lost on the input side

At any selected $q$ let $\mathbb E_q$ average over places above $q$ with normalized local degree weights, and write $\nu$ for the valuation with $\nu(q)=1$. For any nonzero algebraic integer $R$ in our field,

~~~math
                \sum_q\mathbb E_q\nu(R)\ll\langle\ln|R|\rangle/L       \tag{8}
~~~

by the product formula. We first bound the nontorsion mass lost when $C$ absorbs too many copies of a root of $G$,

~~~math
            \sum_{x:\ b_x>0,\ u_x\ge2a b_x} b_x
                           \ll X/(aL) .                              \tag{9}
~~~

The sum in (9) and the sums over input roots below are restricted to nontorsion roots. This is the [interpolation over multiplicities (6)–(7)](the-total-nontorsion-degree-without-counting-heights.md#controlling-deletion-on-the-input-side). We include the argument to track the change in the number of primes.

Set $`l_x=\min(1,(u_x/(a b_x)-1)_+)`$ on those inputs and $T=\sum b_x^2 l_x^3$. For each $y$ with $l_y>0$ choose a prime attaining $u_y$ and a dyadic integer $h\le u_y<2h$. At each place over that prime take one common [valuation matching](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#a-matching-at-every-place-above-the-prime) on the squarefree nontorsion layer $b_x\ge h$. The output layer is the corresponding threshold of $R_q$ because sorting respects thresholds. Use the same matching at a given prime, bin and place for every assigned column. Keep the column $y$ of that matching, written $p_{xy}$. It has sum one, $p_{xy}\le\nu(x-y)$, and its positive entries have $b_x\ge h\ge a b_y/2$. Row sums for a fixed prime and dyadic bin are at most one. Denote place averages by $\bar p_{xy}$.

For $a\le j\le2a$ and $\xi=j/a-1$, if $l_x<\xi<l_y$, the two multiplicities remaining in $[G^j,C]$ are at least $a b_x(\xi-l_x)$ and $a b_y(l_y-\xi)$. Each ordered pair is used at most once at a given prime. Averaging over $j$ in (7)–(8) gives

~~~math
          \sum_{x,y}\bar p_{xy} b_y^2(l_y-l_x)_+^3\ll X/(aL) .
~~~

Indeed the product of the two positive differences has average at least a constant times $(l_y-l_x)^3$ for $l_y-l_x\ge4/a$, by using the middle half of their interval. The other gaps cost at most $64a^{-3}\sum b_y^2\ll X/(aL)$ by the quadratic bound. Moreover

~~~math
     \sum_{x,y}\bar p_{xy} b_y^2 l_x^3
          \le\frac{4M}{a^2}\sum_x l_x^3
                     \sum_{h\le b_x,\ h\ {\rm dyadic}}h^2=o(T)
~~~

in the sense of a factor tending to zero times $T$. Use $`l_y^3\le4(l_y-l_x)_+^3+4l_x^3`$ and the unit column sums to get $T\ll X/(aL)$. This proves (9).

## Roots lost because the shorter polynomial has more factors

For each nontorsion input $x$, each selected prime and each place over it, the [terminal valuation estimate (3)](the-total-nontorsion-degree-without-counting-heights.md#following-a-root-to-an-output-outside-the-input) gives

~~~math
                \sum_{\substack{R_q(y)=0\\G(y)\ne0}}\nu(x-y)\ge1      \tag{10}
~~~

over distinct outputs. We need the same supply with $F(y)\ne0$. The extra deletions are controlled by one more resultant.

Discard inputs with $c_x>J b_x/2$, of total $b_x$ mass at most $f/10$ by the choice of $J$. For the remaining inputs the first polynomial in $[G^J,F]$ retains at least $J b_x/2$ copies. The second retains every $y$ with $F(y)=0$, $G(y)\ne0$. Its log resultant is $O(J^2 X)$. To see this use width $Jd_G+D$. The power bound applies to $G^J$ with $D$ shifts, and $F$ needs $Jd_G$ shifts, which cost $O(JS)$ by subadditivity since $d_G\le D\le v/2$.

It follows from (8) that the sum of the left sides of (10) lost to the extra deletions, weighted by $b_x$ over remaining inputs and averaged at each prime, totals at most

~~~math
                        O(JX/L)=o(M f).                              \tag{11}
~~~

Indeed $J=o(B)$ by (4) and $a f L\sim A X$. This argument counts valuations even when an output is shared by several inputs. Each ordered pair occurs once at a given prime, and (8) sums over all the primes.

In this comparison and the next, all roots used for a valuation lower bound are algebraic integers, being roots of $G$ or of a sorted output. Split off their monic linear factors first. All remaining resultant factors are algebraic integers by monic division and contribute nonnegative valuations, including when $F$ is nonmonic.

## The final comparison

Take $A$ sufficiently large so that (9) discards at most $f/10$ more mass. Every surviving input has more than $a b_x$ copies in the first argument of $[F^{3a},C]$ because $c_x\ge b_x$ and $u_x<2a b_x$. The second argument retains all the outputs of (10) outside $F$. Thus (10)–(11) and (8) yield

~~~math
      a M f L\ll \langle\ln|[F^{3a},C]|\rangle\ll a^2 S(1+Bf/v)+M X .
~~~

The constants here and in (9) are independent of $A$ since $\ln Q\asymp L$ with absolute constants for each fixed $A$. The term $MX$ is absorbed by choosing $A$ large. The ratio of $a^2 S(1+Bf/v)$ to $a M f L$ is asymptotic to $z/(BL)+S/(vL)=o(1)$ by (4) and the assumed failure. This contradiction proves (1).
