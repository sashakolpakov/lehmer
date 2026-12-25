# Separation of cyclic quotients at record widths

## The common quotient

Suppose uniform exponential growth fails. Use a sufficiently large
[retained index](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands)
$j$, the width $n=2^j$ and any minimizing input at an $n$-bit prime.
Write $`\sigma_j`$ for the minimum log ordinary binary count per site.
For the fitted unit $\alpha$ write $P$ for its minimal polynomial and put

~~~math
 d=\deg P,\quad H=\ln M(P)\sim\sigma_j,\quad X=n(\sigma_j-H)>0,\qquad
 z_j=1-\sigma_{j+b}/\sigma_j
~~~

with the fixed offset $b$ of the [record construction](degree-descent-by-averaging-primitive-directions.md#which-indices-are-used).
Let $q=n$ or let $q$ be any prime in $[n/2,n]$. For $k$ invertible modulo $q$ define

~~~math
 \begin{aligned}
 D_q(k)&=\ln\left|\mathbb Z[T]/(T^q-1,P(T),P(T^k))\right|,
 \\ \ell_q(k)&=\min_{(a,c)\ne(0,0),\ c\equiv ka\bmod q}
                         \max(|a|,|c|),
 \end{aligned}
~~~

using integral pairs and a positive representative of $k$. The quotient
is finite since $P$ has no root of unity as a zero.

**Theorem.** For every integer $1\le l\le j/16$ satisfying
$`2j2^l\le H\ell_q(k)`$,

~~~math
 n\min\{H,\sigma_{j-l}-\sigma_j\}
       \ll X+(qH-D_q(k))_+.                                      \tag{1}
~~~

At any sufficiently large successive record low of $`z_j`$, put
$`\theta=\min(1,jz_j)`$. For every fixed $`0<\delta<1/2`$ there is
$`c_\delta>0`$ such that

~~~math
 \ell_q(k)\ge n^\delta\quad\Longrightarrow\quad
             D_q(k)\le qH-c_\delta\theta qH.                        \tag{2}
~~~

In particular the loss in (1) is controlled by the native excess $X$,
even when $dj$ is substantially larger. We give a finite field
consequence below.

## Measuring the full cyclic kernel

Put $u=\ln\sqrt2$. For a lattice $L\subseteq\mathbb Z^q$ and a mask
$`A\subseteq I_q=[0,q)\cap\mathbb Z`$ put

~~~math
 B_L(A)=\min_{M\subseteq L\cap\mathbb Z^A}
                 \{\ln\det M+u(|A|-\mathop{\mathrm{rank}} M)\}
~~~

using Euclidean covolumes and $\det 0=1$. Identify coefficient vectors
with polynomials of degree below $q$. Denote by $K$ the kernel of the
map to the common quotient, so $`\det K=\exp D_q(k)`$. We claim

~~~math
                   B_K(I_q)\ge D_q(k)-d\ln 2.                        \tag{3}
~~~

Take an optimizer of largest rank. The cyclic shift $S$ is an isometry
preserving $K$. The sum of the optimizer and its shift is also optimal
by the [intersection and sum inequality](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier)
for log covolumes and additivity of ranks. Its real span $W$ therefore
equals the original span, which is shift invariant. The optimizer equals
$K\cap W$ by saturation within $K$.

The orthogonal complement $U$ is rational and shift invariant.
Over the rationals the regular shift has one simple summand for each
cyclotomic divisor $`\Phi_h`$ of $T^q-1$. Hence $U$ consists of the
summands for a subset $\mathcal H$ of the divisors of $q$.
For orthogonal projection $\pi$ onto $U$,

~~~math
 \det(K\cap W)\det(\pi K)=\det K,\qquad
 \pi K\supseteq P(S)\pi\mathbb Z^q .
~~~

Indeed a basis of $K\cap W$ extends to one of $K$, and $\pi$ commutes
with $S$. The inclusion uses $P(S)\mathbb Z^q\subseteq K$.
The projected integer lattice has determinant at most one by choosing
a maximal independent subset of the projected standard vectors.
Taking the determinant of $P(S)$ on $U$ thus gives

~~~math
       \ln\det(\pi K)\le
          \sum_{h\in\mathcal H}\ln|\mathop{\mathrm{Res}}(P,\Phi_h)|.
~~~

If $\mathcal H$ is nonempty, its largest member $`h_{\max}`$ is divisible by
all the others, for both allowed choices of $q$. All resultants are
nonzero integers, so the sum is at most

~~~math
 \ln|\mathop{\mathrm{Res}}(P,T^{h_{\max}}-1)|
                       \le h_{\max} H+d\ln 2.
~~~

The price for the missing dimensions is at least
$`u\varphi(h_{\max})\ge uh_{\max}/2`$. Since $H\to0$, this proves (3).
For empty $\mathcal H$ there is equality with $`D_q(k)`$.
This projection argument needs no integral direct sum decomposition
into cyclotomic blocks.

## Transporting an interval

Let $L$ be the lattice of polynomials vanishing at $\alpha$ on the
$q$ sites. Then $L\subseteq K$. For any mask $A$,

~~~math
          B_L(A)+B_K(I_q)\le B_K(A)+B_L(I_q).                        \tag{4}
~~~

Intersect the optimizers on the right for the first cost on the left
and use their sum for the second. The same covolume inequality proves
(4), including when the lattices have different ranks.

By the [native cost comparison](degree-descent-by-averaging-primitive-directions.md#the-exact-excess-for-the-lattice-cost),
$`E(A)=B_L(A)-H|A|`$ is nonnegative and submodular, and $`E(I_w)\ll X`$
for every $w\le n$, interpreting the cost at $\alpha$ throughout.
Also $d\ll X$, by the [native degree estimate](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept).
For $m=\lfloor q/4\rfloor$, put $`A=k I_m\bmod q`$ with representatives
in $`I_q`$. The permutation of the positions by $k$ takes relations at
$\alpha$ on $`I_m`$ into $K$ on $A$, since substituting $T^k$ into a
multiple of $P$ gives a multiple of $P(T^k)$. Therefore
$`B_K(A)\le B_L(I_m)`$. Equations (3) and (4) yield

~~~math
                      E(A)\le qH-D_q(k)+O(X).                        \tag{5}
~~~

Write $g=k^{-1}\bmod q$. The Fourier sum on $A$ at $g/q$ has magnitude
$\gg n$ by the geometric sum formula. Take $h$ nearest to $ng/q$.
By summation by parts against $\exp(2\pi\mathrm i (g/q-h/n)i)$,
whose successive absolute differences sum to at most $\pi$, some
prefix $`A'=A\cap I_w`$ has Fourier sum of magnitude $\gg n$ at $h/n$.
Also $`E(A')\le E(A)+E(I_w)`$. The frequency $h$ is nonzero modulo $n$
since $1\le g\le q-1$ and $q\le n$.

We have $`\ell_q(k)=\ell_q(g)\le 2\ell_n(h)`$.
In fact a shortest pair $(a,c)$ at $h$ has $a\ne0$ since $h$ is
nonzero. Write $ha-c=nt$. Then $(a,ga-qt)$ is admissible at $g$
and $`|ga-qt|\le (q/n)(|a|/2+|c|)`$.
The [actual drop inequality (1)](the-cost-of-a-frequency-in-terms-of-an-earlier-drop.md#an-inequality-on-every-retained-band)
at $h,A'$ and price $u$ now gives (1). The cost agrees exactly with
the one at the original prime.

For (2) take $l=\lfloor\delta j/10\rfloor$. This is allowed since
$H\gg(\ln j/j)^3$. By the [disjoint earlier drops and excess bounds (11)–(12)](degree-descent-by-averaging-primitive-directions.md#which-indices-are-used),

~~~math
     \sigma_{j-l}-\sigma_j\gg_\delta j\sigma_j z_j,\qquad
                  X\ll n\sigma_j z_j=o(nH\theta).
~~~

The last estimate uses $`z_j\to0`$. Absorb the $X$ term to obtain (2).

## Frobenius orbits at almost every prime order

At the same records, take primes $q\in[n/2,n]$. Put

~~~math
    R_q=|\mathop{\mathrm{Res}}(P,\Phi_q)|,\qquad M_q=(q-1)/2 .
~~~

For a prime $p\ne q$ define $`w_p=v_p(R_q)\ln p`$ and let $`e_p`$
be the order of the class of $p$ in
$`\mathbb F_q^\times/\{1,-1\}`$. This is the orbit length of a
primitive $q$-th root in characteristic $p$ under Frobenius when
inverses are identified.

**Corollary.** Except for $O(d)$ choices of $q$, one has
$`q\nmid R_q`$, $`\ln R_q=qH+O(dj)`$ and, for every prime $`r\mid M_q`$,

~~~math
                     \sum_{p\ne q,\ r\nmid e_p} w_p
                            \gg \theta qH.                           \tag{6}
~~~

Consequently, for an absolute $c>0$,

~~~math
       \sum_{p\ne q,\ e_p\le M_q^{1-c\theta}} w_p
                           \gg \theta qH.                            \tag{7}
~~~

The weights include all prime powers. These bounds do not assert
a count of distinct prime factors.

### Size of the prime order quotient

First,
$dj=o(\theta nH)$. Indeed the [degree bound (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands)
gives
$`dj/(nH)\ll jz_j\sigma_j^{1/3}/\ln(1/\sigma_j)`$, and
$`jz_j\ll\ln(1/\sigma_j)`$ at records. In particular $d=o(n/j)$,
so $O(d)$ exceptions are negligible by the prime number theorem.

For every conjugate $\lambda$ take $\beta=\lambda$ if $`|\lambda|\le1`$
and $\beta=1/\lambda$ otherwise. For two distinct primes $q,q'$
in the interval, write $aq-bq'=1$ with $1\le a\le q'$ and
$0\le b\le q$. The identity
$1-\beta=(1-\beta^{aq})-\beta(1-\beta^{bq'})$ gives

~~~math
   |1-\beta|\le 2n\max(|1-\beta^q|,|1-\beta^{q'}|).
~~~

Thus at most one prime per conjugate has $`|\Phi_q(\beta)|<1/(2n)`$.
For the other choices $`|\Phi_q(\beta)|\le q`$ as well. Using reciprocity
of $`\Phi_q`$ gives $`\ln R_q=(q-1)H+O(dj)`$ outside $d$ exceptions.
Finally $`q\mid R_q`$ forces $q\mid P(1)$ since
$`\Phi_q(T)=(T-1)^{q-1}`$ in characteristic $q$. The nonzero integer
$P(1)$ has log absolute value at most $H+d\ln 2$, so this costs
$O(d)$ more exceptions.

### A common power of Frobenius

Every subgroup of $`\mathbb F_q^\times`$ of order greater than two
contains some $k$ with $`\ell_q(k)\ge(q/2)^{1/3}`$. Otherwise choose
for each element a representative $c/a$ with numerator and denominator
of absolute value below $(q/2)^{1/3}$. The representatives multiply
exactly in $\mathbb Q^\times$, because clearing a multiplication
identity gives a multiple of $q$ of absolute value strictly less than
$q$. Reduction back modulo $q$ gives the original elements, so this
would embed the subgroup into the rationals, whose only torsion is
$`\{1,-1\}`$.

For odd $r$ take this $k$ in the subgroup of order $r$. For $r=2$
use the subgroup of order four, which exists since $`2\mid M_q`$.
Whenever $`r\mid e_p`$, the cyclic subgroup generated by $p$ modulo
$q$ contains that whole subgroup. Indeed the ordinary order of $p$
is divisible by $r$ for odd $r$, and by four if $`2\mid e_p`$.
Thus $k\equiv p^a\bmod q$ for some $a$ depending on $p$.

At such $p\ne q$, the ring $`\mathbb Z_p[T]/(\Phi_q)`$ splits into
unramified integer rings, one per Frobenius orbit of primitive roots.
This follows by lifting the distinct irreducible factors modulo $p$.
On each factor $T\mapsto T^k$ acts as a power of Frobenius, since the
$q$-th roots lift uniquely from the residue field. Hence $P(T)$ and
$P(T^k)$ have the same valuation in each factor and generate the
same ideal there. In particular the common quotient with $`\Phi_q`$
in place of $T^q-1$ retains the whole $p$-part of $`R_q`$, the order
before adding $P(T^k)$. It is a quotient of the ring defining $`D_q(k)`$.
Therefore

~~~math
           \sum_{p\ne q,\ r\mid e_p} w_p\le D_q(k)
                      \le qH-c_{1/4}\theta qH
~~~

by (2). Subtracting from $`\ln R_q`$ proves (6).

Multiply (6) by $`v_r(M_q)\ln r`$ and sum over $r$. Since $`e_p\mid M_q`$,
the result is

~~~math
      \sum_{p\ne q} w_p\ln(M_q/e_p)\gg\theta qH\ln M_q .
~~~

Those terms with $`\ln(M_q/e_p)<c\theta\ln M_q`$ contribute at most
$`c\theta\ln M_q\ln R_q`$. Take $c$ sufficiently small and use
$`\ln(M_q/e_p)\le\ln M_q`$ for the others to obtain (7).

The estimate limits concentration on long Frobenius orbits. A
concentration on primes $p\equiv\pm1\bmod q$ would satisfy (6) and
(7), so this argument alone does not force uniform exponential growth.
