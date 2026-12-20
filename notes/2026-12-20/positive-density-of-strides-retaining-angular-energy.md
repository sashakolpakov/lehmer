# Positive density of strides retaining angular energy

At the same prime, pass from a multiplier $x$ to $x^m$. How often does the early mass in the [positive series of Gaussian drops](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-inequality-to-prove) retain a fixed proportion of its original value? For irreducible recurrences with no root-of-unity quotients we prove a positive proportion of strides in every sufficiently long interval, including intervals much shorter than their distance from zero. At the smaller strides even two consecutive integers suffice. We also give bounds for ordinary binary sums at the original bit length.

## The transfer at one prime

Let $\beta$ be a nontorsion algebraic unit of degree $d$ such that no quotient of two different conjugates is a root of unity. Write $P$ for its minimal polynomial and

~~~math
              H=\ln M(P)>0,\qquad T=1/H,\qquad L=\ln T .
~~~

For each positive integer $m$ the minimal polynomial $P_m$ of $\beta^m$ has degree $d$ and log Mahler measure $mH$, since all conjugates stay distinct. In particular $P_1=P$.

Let $p$ be an odd prime of bit length $n$, and $P(x)=0\bmod p$. Then $P_m(x^m)=0\bmod p$. Define $\nu_m$ from the recurrence $P_m$ and the multiplier $x^m$ in the [finite Gaussian test](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-inequality-to-prove). Explicitly $`\Theta^{(m)}_j`$ is the sum of $`\exp(-\pi^2\sum_{a<j}y_a^2)`$ over real sequences solving $P_m(S)y=0$ with initial vector in

~~~math
           \mathbb Z^d+\frac1p(1,x^m,\ldots,x^{(d-1)m})\mathbb Z .
~~~

Here $S$ is the forward shift and the positions start at zero. Write

~~~math
 c_k^{(m)}=\ln\frac{\Theta^{(m)}_{d+k-1}\Theta^{(m)}_{d+k+1}}
                       {(\Theta^{(m)}_{d+k})^2},\qquad
 \zeta_m=\nu_m([1,n])=\frac{\sum_{k=1}^n k c_k^{(m)}}{\ln\Theta^{(m)}_d},
 \qquad \zeta=\zeta_1 .
~~~

For a multiplier $z$ write $K_n(z)$ for the negative log probability of agreement of the sums of two independent uniform subsets of the first $n$ powers of $z$.

**Theorem.** Suppose $H$ is sufficiently small and $d\le\delta n$ for a sufficiently small absolute constant $\delta>0$. Uniformly over $1\le m\le T/4$,

~~~math
             \zeta_m\ll\zeta,\qquad
             mH\ll K_n(x^m)/n\ll mH+\zeta
                   \quad\text{when }\zeta\text{ is small}.            \tag{1}
~~~

Only the lower bound on $K_n(x^m)/n$ requires $\zeta$ sufficiently small. The bounds on $K_n$ also hold for the log number of distinct ordinary subset sums, by the [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the fact that collision entropy is between negative log peak and log support.

Fix $0<\epsilon<1/4$. For $X$ sufficiently large in terms of $\epsilon$, with $X\le T/4$, every interval $I$ of consecutive integers in $[1,X]$ with

~~~math
                   |I|\ge X^\epsilon\max(1,X^2/T^{4/3})              \tag{2}
~~~

contains $\gg_\epsilon |I|$ different strides satisfying

~~~math
                          \boxed{\zeta_m\asymp\zeta.}                  \tag{3}
~~~

In addition,

~~~math
                \zeta\gg\min\left(1,\frac{d T^{1/3}L}{n}\right).
~~~

The comparison constants in (3) are absolute. Moreover, in $[1,c T^{2/3}\sqrt L]$ **each pair of consecutive strides** contains one satisfying (3), for a small absolute $c>0$.

The order condition at these strides holds automatically. If $(x^m)^l=1$ with $1\le l<n$, the nonzero integer norm of $\beta^{ml}-1$ is divisible by $p$ but has absolute value at most $2^d e^{mlH}\le 2^d e^{n/4}<p$.

Thus for $X$ comparable to $T$ one can use intervals of length $\lceil X^{2/3+\epsilon}\rceil$. For $X=o(T)$ and $\zeta=o(1)$ all the powers in (1) through $X$ have subexponential growth. When also $mH\ge\zeta$, the growth rate is comparable to $mH$. The conclusion transfers a possibly small early mass. The uniform positive lower bound on that mass remains open.

## The angular estimate

For a monic polynomial $Q$ let $E_Q(k)$ be the log volume of its first $k$ coefficient shifts minus $k\ln M(Q)$. It is nondecreasing by Jensen and Parseval on each Gram–Schmidt residual, which is $Q$ times a monic polynomial. Write $E_m=E_{P_m}$, and choose a cap using

~~~math
       N_0=\lfloor c_0 d T^{4/3}L\rfloor,\qquad N=\max(n,N_0)
~~~

for a sufficiently small absolute $c_0>0$. We will show that for the selected strides,

~~~math
                       E_m(N)\gg E_1(N)\gg d T^{1/3}L .              \tag{4}
~~~

The second estimate follows at $N_0$ by the [fourth-root estimate after subtracting the measure](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree), then by monotonicity.

On the circle of length one take $V(u)=-\ln|2\sin(\pi u)|$ and let $\mu$ be the sum of the Poisson probabilities at the angles of the roots $z$ of $P$, with radii $\exp(-|\ln|z||)$, including atoms at radius one. The [optimizing density estimates (1)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds) at width $N$ give a density $\rho$ of mass $d$ bounded by $N+d$ and a number $\bar h\ge0$ with

~~~math
 \begin{aligned}
    &V*(\mu-\rho)\ge-\bar h,\qquad
      A=\sum_{l\ge1}|\widehat\rho_l|^2/l ,
    \\ & E_1(N)\le N\bar h+A/2\le E_1(N)+d/2,\qquad
                         N\bar h\ll A/\ln(N/d).
 \end{aligned}
~~~

Consequently

~~~math
          A\asymp E_1(N),\qquad
          \Delta=2d(H+\bar h)\ll A/(T^{4/3}L).                       \tag{5}
~~~

Indeed $dH=d/T\ll A/(T^{4/3}L)$ and $d/N\ll1/(T^{4/3}L)$.

Write $A_m=\sum_{l\ge1}|\widehat\rho_{ml}|^2/l$, the energy after pushing $\rho$ by multiplication by $m$. The [coprime transfer and cap test (3)–(4)](../2026-12-18/transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers) give

~~~math
 \begin{aligned}
     A_{ga}+A_{gb}&\ge A_g+A_{gab}-\Delta g(a-1)(b-1)
                                      &&(\gcd(a,b)=1),
  \\ E_m(N)+d/2&\ge A_m/2-dm\bar h .
 \end{aligned}                                                        \tag{6}
~~~

Both inequalities use the same density at width $N$. In the first, the rotated self-resultants give nonnegative losses $D_q$ with $A-A_m+\Delta(m-1)=\sum_{q\mid m,\ q>1}D_q$. Intersect the divisor lists at $ga,gb$ and bound their union by the list at $gab$. For the second inequality the push of $\rho$ still obeys the cap, the push of $\mu$ is the folded measure for $P_m$, and the lower bound on the difference of potentials becomes $-m\bar h$. These arguments use no upper restriction on $N$. For $m\le T$, (5) shows $dm\bar h=o(A)$. In particular $A_m\ge A/27$ suffices for (4).

## Many different products in a short interval

For consecutive $a,b\le cT^{2/3}\sqrt L$, apply (6) at $g=1$. Since $A_1=A$, (5) makes the error at most $A/3$ if $c$ is small enough. Thus at least one stride has energy at least $A/3$.

For (2) put $Z=\max(1,X/T^{2/3})$ and take primes in the interval

~~~math
                 Z X^{\epsilon/8}\le q\le Z X^{\epsilon/4}.
~~~

Their reciprocal sum is $\gg_\epsilon 1$, even after removing any one prime. Indeed divide into disjoint intervals of ratio four, discarding a leftover. There are $\gg\epsilon\ln X$ such intervals, and each $[Y,4Y)$ contributes $\gg1/\ln X$ by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Here $Z\le X^{1/3}$ and the lower endpoint tends to infinity.

Choose two prime factors in succession. At each step, if $g$ is the product so far, at most one prime $q$ fails $A_{gq}\ge A_g/3$, provided the earlier choice met its bound. In fact two different failures contradict (6), since $A_g\ge A/3$ before either choice and the error for the two candidate primes is at most

~~~math
         \Delta (Z X^{\epsilon/4})^3
                     \ll A\, T^{1+3\epsilon/4-4/3}/L=o(A).
~~~

Thus the products $g$ of two chosen primes have $A_g\ge A/9$ and satisfy

~~~math
     Z^2 X^{\epsilon/4}\le g\le Z^2 X^{\epsilon/2},
                  \qquad \sum_{g}\frac1g\gg_\epsilon 1 .
~~~

For the sum, the reciprocal sums multiply as lower bounds, with multiplicity at most two by unique factorization.

For each such $g$ pair off consecutive integers $u$ satisfying $gu\in I$. There are $\gg |I|/g$ pairs, since $|I|/g\ge X^{\epsilon/2}$. For a pair $u,u+1$, the error in (6) is at most

~~~math
             \Delta X^2/g\le \Delta T^{4/3}X^{-\epsilon/4}=o(A).
~~~

Thus at least one of $gu,g(u+1)$ has energy at least $A/27$. Finally an integer $m\le X$ has at most $8/\epsilon$ prime factors of size at least $X^{\epsilon/8}$ counting multiplicities. Hence only $O_\epsilon(1)$ of the chosen products $g$ can divide the same $m$. Summing over $g$ proves (4) for $\gg_\epsilon |I|$ distinct strides.

## From the cap to the original bit length

The [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives, for $a\ge b\ge C_0d$ with $C_0$ sufficiently large and any $m$,

~~~math
 \begin{aligned}
 E_m(a)&\le E_m(b)+d/2+
          O\left(\frac{1+\ln(a/b)}{\ln(b/d)}(E_m(b)+d)\right),
 \\ E_m(a)+d&\ll\frac{\ln(a/d)}{\ln(b/d)}(E_m(b)+d).
 \end{aligned}                                                       \tag{7}
~~~

In particular at every selected stride and also at $m=1$,

~~~math
                 E_m(n)+d\gg E_1(N)\frac{\ln(n/d)}{\ln(N/d)} .
~~~

Take $\delta$ small enough that the width comparison applies. If $N>n$, then $\ln(N/d)\asymp L$ and hence $E_m(n)\gg d T^{1/3}\ln(n/d)$, absorbing $d$. If $\ln(n/d)<L/4$, this already gives $E_m(n)\ge n$ for large $T$. Otherwise the ratio of logarithms is bounded below by a positive absolute constant. When $N=n$ we have (4) directly. Thus $E_1(n)/d$ tends uniformly to infinity as $H\to0$, and at selected strides

~~~math
                 \min(n,E_m(n))\gg\min(n,E_1(n)).                     \tag{8}
~~~

For the opposite comparison consider any $m\le T/4$. Denote by $G_j^{(m)}$ the sum of the outer products of the first $j$ power columns of $\beta^m$ in its power basis. The [Gram identity](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#opposite-bounds-from-shifted-lattices) gives

~~~math
      F_j^{(m)}=\tfrac12\ln\det G_j^{(m)}
                =(j-d)mH+E_m(j-d)                    \qquad(j\ge d).
~~~

Use $E_m(0)=0$. Let $B$ be multiplication by $\beta$ in its own power basis and $V$ the integer matrix expressing the power basis of $\beta^m$ in this basis. Then $|\det B|=1$ and $|\det V|\ge1$. Split the first $m(n+d)$ columns for $\beta$ by exponent modulo $m$. The matrices for the $m$ parts are

~~~math
             B^r V G_{n+d}^{(m)} V^{\mathsf T}(B^r)^{\mathsf T},
                         \qquad 0\le r\lt m .
~~~

Concavity of log determinant on their average gives $F_{m(n+d)}^{(1)}\ge F_{n+d}^{(m)}+\tfrac d2\ln m$. In particular

~~~math
                 E_m(n)\le E_1(m(n+d)-d)+(m-1)dH.
~~~

If $\ln(n/d)\ge L/4$, (7) bounds the right side by $O(E_1(n))$, since $\ln m\le L$ and $d=o(E_1(n))$. Otherwise $E_1(n)\ge n$. This proves the reverse of (8) for every stride in (1).

## What the first Gaussian drops measure

Put $b=\ln p$. Fix a stride $m\le T/4$, suppress its superscripts and write $h_j=b-\ln\Theta_j$. The [irreducible estimate (7)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#bounds-before-and-after-the-transition) gives at $j\ge 2d-1$

~~~math
        \min(b,F_{j-d+1})-O(d)\le h_j\le\min(b,F_j+d\ln\sqrt\pi).
~~~

Also $h_d=O(d)$ and $\ln\Theta_d\asymp n$. For $u=\lfloor n/2\rfloor$ or $u=n$, concavity of $F$ on $j\ge d$ and $F_d=0$ imply

~~~math
          F_{d+u}-F_{u+1}\le(d-1)F_{d+u}/u .
~~~

Define $J_u=2h_{d+u}-h_{d+2u}-h_d$. By the [positive series identity (4)](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-first-moment-and-the-two-directions-of-comparison),

~~~math
         J_u=\sum_{k\ge1}(2\min(k,u)-\min(k,2u))c_k,\qquad
          J_{\lfloor n/2\rfloor}\le \zeta_m\ln\Theta_d\le J_n .
~~~

We claim uniformly for all these strides

~~~math
          c_1\min(n,E_m(n))-C_1d
             \le n\zeta_m\le C_2(E_m(n)+d) .                         \tag{9}
~~~

For the lower bound take $u=\lfloor n/2\rfloor$. If $F_{d+u}\ge b$ then $J_u\ge(1-2d/u)b-O(d)\gg n$ for small $\delta$. Otherwise the lower estimate for $h_{d+u}$ and the upper estimate for $h_{d+2u}$ give, using $mH\le1/4$,

~~~math
          J_u\ge 2 E_m(u)-E_m(2u)
                         -O(d+(d/u)E_m(u)).
~~~

The first line of (7) bounds this below by $E_m(u)/2-O(d)$ after decreasing $\delta$. Its second line gives $E_m(n)\ll E_m(u)+d$. For the upper bound use $\zeta_m\le1$ if $E_m(n)\ge n/32$. Otherwise $F_{d+2n}\le2F_{d+n}\le 2(n/4+n/32)< b$ for large $n$. Hence $h_{d+2n}\ge F_{d+2n}-O(d)$ and $J_n\le2E_m(n)-E_m(2n)+O(d)$, proving (9).

At $m=1$, (9) and $E_1(n)/d\to\infty$ show

~~~math
                     \zeta\asymp\min(1,E_1(n)/n).                    \tag{10}
~~~

If $\ln(n/d)<L/4$ we saw that $E_1(n)\ge n$. Otherwise (4) and (7) give $E_1(n)\gg dT^{1/3}L$. This proves the stated explicit lower bound for $\zeta$.

The upper bound for $\zeta_m$ in (1) now follows from the reverse of (8) and (9). For the lower bound use (8) at the selected strides, decreasing $\delta$ and then taking $H$ small enough to absorb $C_1 d$. This proves (3).

## Ordinary sums at the same prime

The [collision entropy bound (1)](a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) applied to the fitting shifts of $P_m$ gives

~~~math
                K_n(x^m)\le F_n^{(m)}+d\ln2
                       \le n mH+E_m(n)+d\ln2 .
~~~

If $\zeta$ is sufficiently small, (10) and the reverse of (8) give $E_m(n)+d\ll n\zeta$ for every $m\le T/4$. The upper bound in (1) follows. For larger $\zeta$ use $K_n(x^m)\le n\ln2$.

To prove the lower bound suppose $\zeta$ is sufficiently small, so $F_n^{(m)}\le n/4+O(n\zeta)\le n/3$. Write $K=K_n(x^m)$. It suffices to treat $K/n$ sufficiently small since $mH\le1/4$. We recall how to produce a polynomial $Q$ vanishing at $x^m$ whose full lattice of shifts in width $n$ has log determinant $O(K)$.

For the initial $j$ positions let $B_j$ be the minimum of $`\ln\det A+(j-\mathrm{rank}\,A)\ln\sqrt2`$ on sublattices of the kernel there. Choose a minimizing lattice of greatest rank and write $d_j$ for its codimension. By the [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), for each $j\le n$,

~~~math
               d_j\ln\sqrt2\le B_j\le48K .
~~~

Indeed the negative log peak through that width is at most the full collision entropy. For $\lceil n/3\rceil\le j\le n$, the chosen lattices are nonzero, saturated in the ambient integers since $48K<\ln p$, and of codimension between one and $O(K)$. The [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives nonincreasing codimension and hence a tie $d_j=d_{j+1}=D$ with $j\le\lfloor n/2\rfloor$. At this $j$ the lattice consists of the $j-D$ shifts of a primitive integer polynomial $Q$ of degree $D$, with $Q(x^m)=0\bmod p$. In particular $j-D\ge n/4$ and their log volume is at most $48K$. The log volume of successive shifts is subadditive in the number of shifts, by projecting the second block off the first. It is also nondecreasing by Jensen and Parseval since $Q$ has nonzero integral leading coefficient. Thus the $n-D$ fitting shifts have log volume at most $192K$.

In fact $P_m$ divides $Q$. Otherwise the two polynomials are coprime over the rationals. Their spaces of multiples in width $n$ then span the full space, since the intersection consists of multiples of their product and $d+D\le n$. The sum of the two integer lattices of shifts has log determinant at most

~~~math
                     F_n^{(m)}+192K\le n/3+192K<\ln p .
~~~

For this determinant inequality first take the intersection lattice, primitive in either lattice, and extend its basis separately in each. Concatenating the two extensions with just one copy of the intersection basis gives a basis of the sum. Projection can only decrease volumes and the intersection lattice has determinant at least one. But the sum lies in the modular kernel of index $p$, a contradiction.

Finally the $j-D$ shifts of $Q$ have log volume at least $(j-D)\ln M(Q)$ by Jensen and Parseval. By divisibility, $(j-D)mH\le48K$, as required. This argument permits additional factors in the polynomial found from the collision count.
