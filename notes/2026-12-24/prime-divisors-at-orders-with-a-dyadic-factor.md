# Prime divisors at orders with a dyadic factor

## A restriction on every prime divisor

Use the [record widths and notation](separation-of-cyclic-quotients-at-record-widths.md#the-common-quotient)
under failure of uniform exponential growth. Thus $n=2^j$, $P$ is the
minimal polynomial of a fitted unit $\alpha$ of degree $d$,
$H=\ln M(P)$, $`X=n(\sigma_j-H)`$ and $`\theta=\min(1,jz_j)`$.
We use $d\ll X$ and the [estimate](separation-of-cyclic-quotients-at-record-widths.md#size-of-the-prime-order-quotient)
$dj=o(\theta nH)$.

Take a power of two $B$ with

~~~math
             16\le B\le\min\{d,c_0 n/(dj)\}
~~~

for a sufficiently small absolute $`c_0>0`$. Take primes
$q\equiv3\bmod 4$ in $[n/(2B),n/B]$ and put

~~~math
       N=Bq,\qquad s=N/2,\qquad
       R_N=|\mathop{\mathrm{Res}}(P,\Phi_N)|,\qquad M_q=(q-1)/2 .
~~~

**Theorem.** For each such $B$, with at most $O(d)$ exceptional choices
of $q$, one has $`\ln R_N=sH+O(dj)`$ and

~~~math
   \boxed{\quad p\mid R_N,\ p\text{ prime}
         \quad\Longrightarrow\quad
              p\nmid 2q,\qquad p\equiv\pm1\pmod{B/2}.\quad}          \tag{1}
~~~

For these same $q$, write $`e_p`$ for the order of $p$ modulo $q$ up
to sign and $`w_p=v_p(R_N)\ln p`$. For every prime $`r\mid M_q`$, and
for an absolute $c>0$,

~~~math
   \sum_{p\mid R_N,\ r\nmid e_p}w_p\gg\theta sH,\qquad
   \sum_{p\mid R_N,\ e_p\le M_q^{1-c\theta}}w_p\gg\theta sH.         \tag{2}
~~~

All sums are over primes. Thus the congruence in (1) holds even
for prime factors outside the sums in (2).

The upper limit on $B$ tends to infinity. Indeed $d\to\infty$ by
finiteness of bounded-degree monic integer polynomials of bounded
measure, and $dj=o(n)$. Since $`B\le\sqrt{c_0n/j}`$, the [prime number
theorem in arithmetic progressions](https://kskedlaya.org/ant/chapter-5.html)
applied to $3\bmod 4$
gives $\asymp n/(Bj)$ candidate primes $q$. The exceptional constant
below is independent of $`c_0`$, so choosing $`c_0`$ small retains at
least half of them.

## Charging distinct orders to one resultant

In fact the congruence for primes $p\nmid 2q$ in (1) fails at only
$O(d)$ pairs $(N,p)$ across **all** the indicated dyadic factors
combined. The proof uses no lower bound on $`R_N`$.

The [exponent gcd](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted)
of $P$ is one. Thus $P$ and $P(-T)$ are coprime. Otherwise they agree
up to sign by irreducibility and must agree exactly by their nonzero
constant term, which would leave only even exponents.
Write $`P_2(T)=\prod_i(T-\alpha_i^2)`$ with $`\alpha_i`$ the roots of $P$.
It is monic integral with distinct roots. Since $\alpha$ is a unit,

~~~math
 \begin{aligned}
   |\mathop{\mathrm{Res}}(P,P(-T))|
    &=\prod_{i,h}|\alpha_i+\alpha_h|
      =2^d\frac{|\mathop{\mathrm{disc}}P_2|}{|\mathop{\mathrm{disc}}P|},
   \\ \ln|\mathop{\mathrm{disc}}P_2|
    &\le d\ln d+4(d-1)H .
 \end{aligned}
~~~

The inequality is Hadamard's bound for the squared Vandermonde
determinant on the squared roots. Hence the ring
$\mathcal A=\mathbb Z[T]/(P(T),P(-T))$ has log order $O(dj)$.

If $`p\mid R_N`$ and $p\nmid 2q$, some root $\zeta$ of $P$ in characteristic
$p$ has exact order $Bq$, since $T^{Bq}-1$ is separable there.
Suppose $p\not\equiv\pm1\bmod B/2$. Its order modulo $B$ is then
$2^a$ with $a\ge2$. Indeed $p^2\equiv1\bmod B$ would force one of
$p-1,p+1$ to be divisible by $B/2$, as the other has valuation one.
Now $p^{2^{a-1}}$ is a nonidentity involution congruent to one modulo
four, so it equals $1+B/2$ modulo $B$. Raising further to the odd
power $`M_q`$ preserves this residue and gives one modulo $q$, since
$`q-1=2M_q`$. Consequently

~~~math
           p^{2^{a-1}M_q}\equiv 1+Bq/2\pmod{Bq}.
~~~

After $`2^{a-1}M_q`$ iterations Frobenius carries $\zeta$ to $-\zeta$,
so $P(-\zeta)=0$. Evaluation gives a field quotient
$`\mathcal A\twoheadrightarrow\mathbb F_p(\zeta)`$ of size at least
$N+1$. Distinct pairs $(N,p)$ give distinct maximal ideals, since the
residue characteristic and the order of the image of $T$ are intrinsic
to the ideal. The Chinese remainder theorem charges their log sizes
additively to $`\ln|\mathcal A|`$. Each costs at least $\ln(n/2)$,
proving the claimed $O(d)$ bound.

## Removing ramified primes and estimating the order

For fixed $B$, reduction of $`\Phi_{Bq}`$ modulo two gives
$`\Phi_q^{B/2}`$, and reduction modulo $q$ gives $`\Phi_B^{q-1}`$.
These follow from

~~~math
    \Phi_{Bq}(T)=\frac{1+T^{Bq/2}}{1+T^{B/2}}=\Phi_q(-T^{B/2}).
~~~

Thus $`2\mid R_N`$ requires a root of $P$ modulo two of exact order $q$,
possible for at most $d$ choices. Also $`q\mid R_N`$ requires $q$ to
divide the nonzero integer $`\mathop{\mathrm{Res}}(P,\Phi_B)`$, whose log
absolute value is at most $(B/2)H+d\ln2=O(d)$. This proves (1) with
at most $O(d)$ exceptions per $B$.

For each conjugate put $`\lambda=-\alpha_i^{B/2}`$ and take
$\beta=\lambda$ or $\lambda^{-1}$ so that $`|\beta|\le1`$. The
[comparison of two prime orders](separation-of-cyclic-quotients-at-record-widths.md#size-of-the-prime-order-quotient)
applies to these $\beta$ as well. It gives
$`1/(2n)\le|\Phi_q(\beta)|\le n`$ outside one exception per conjugate.
Thus

~~~math
        \ln R_N=(q-1)(B/2)H+O(dj)=sH+O(dj)
~~~

outside at most $d$ further exceptions.

## A signed cyclic shift and the orbit lengths

For $k$ invertible modulo $2s$ put

~~~math
    D_s^+(k)=\ln|\mathbb Z[T]/(T^s+1,P(T),P(T^k))|.
~~~

For every fixed $`0<\delta<1/2`$ the [cyclic separation proof](separation-of-cyclic-quotients-at-record-widths.md#measuring-the-full-cyclic-kernel)
gives, with a constant depending only on $\delta$,

~~~math
          \ell_s(k)\ge n^\delta\quad\Longrightarrow\quad
                D_s^+(k)\le sH-c_\delta\theta sH.                    \tag{3}
~~~

Here are all the changes. The shift on $s$ sites now sends the last
basis vector to the negative of the first. It remains an isometry.
The two rational blocks are $`\Phi_B`$ and $`\Phi_{Bq}`$ by the displayed
factorization. For the largest-rank optimizer the same orthogonal
projection argument bounds the log determinant on the omitted blocks
by the sum of their log absolute resultants with $P$. If the larger
block is omitted, that sum is at most $sH+d\ln2$ since both resultants
are nonzero integers. The omitted rank is at least
$s-B/2\ge s/2$. If only the smaller is omitted, the bound is
$(B/2)H+d\ln2$ and the rank is $B/2$. Thus at price $u=\ln\sqrt2$
the cost of the full kernel is at least $`D_s^+(k)-d\ln2`$ in every
case for $j$ large.

Substitution $T\mapsto T^k$ now permutes positions modulo $s$ with
signs, still preserving covolumes. The interval transport and the
frequency comparison use the unsigned support modulo $s$ and are
unchanged. In particular $s\in[n/4,n/2]$ still gives amplitude $\gg n$
and the nearest frequency $h$ modulo $n$ satisfies
$`2\ell_n(h)\ge\ell_s(k)`$. This proves (3).

Each prime $`r\mid M_q`$ is odd. In the subgroup of order $r$ modulo $q$
choose $`k_0`$ with $`\ell_q(k_0)\ge(q/2)^{1/3}`$ by the
[rational representative argument](separation-of-cyclic-quotients-at-record-widths.md#a-common-power-of-frobenius).
Lift to $k\equiv1\bmod B$, $`k\equiv k_0\bmod q`$. Then
$`\ell_s(k)\ge\ell_q(k_0)\ge n^{1/8}`$ eventually since $q\gg\sqrt n$.
Whenever $`r\mid e_p`$, the subgroup generated by $p$ modulo $q$ contains
$`k_0`$. Raising $p$ first to its order modulo $B$, a power of two,
preserves the subgroup of order $r$ modulo $q$. Thus some power of
$p$ equals $k$ modulo $Bq$.

By (1) all primes under consideration are unramified at this order.
On each local factor of $`\mathbb Z_p[T]/(\Phi_{Bq})`$, substitution by
$T^k$ then acts by a power of Frobenius whenever $`r\mid e_p`$.
As in the [prime order argument](separation-of-cyclic-quotients-at-record-widths.md#a-common-power-of-frobenius),
the common quotient retains the entire $p$-part of $`R_N`$ for each such
prime. Therefore

~~~math
       \sum_{p\mid R_N,\ r\mid e_p} w_p
                    \le D_s^+(k)\le sH-c_{1/8}\theta sH .
~~~

Subtract from $`\ln R_N=sH+O(dj)`$ and use $dj=o(\theta sH)$.
This yields the first assertion of (2). Weighting by
$`v_r(M_q)\ln r`$ and summing gives
$`\sum w_p\ln(M_q/e_p)\gg\theta sH\ln M_q`$, which gives the second
assertion of (2) by the same truncation as at prime order.

These restrictions still allow the log mass to be supported entirely
on primes congruent to one modulo $Bq$. They leave positive uniform
growth open.
