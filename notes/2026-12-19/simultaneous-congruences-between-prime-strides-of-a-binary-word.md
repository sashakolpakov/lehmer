# Simultaneous congruences between prime strides of a binary word

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, and let $P_j$ be the monic minimal polynomial of $\alpha^j$. Put $R=N/d$ and

~~~math
  A_N=-\ln\max_y\Pr\left(\sum_{i=0}^{N-1}B_i\alpha^i=y\right)
~~~

for independent fair bits. This is a lower bound for the logarithm of the number of distinct binary sums.

Choose $s$ distinct primes $q$ in a set $\mathcal Q$ with

~~~math
 R^{1/3}\le s\le\sqrt R,\qquad Q=s\ln R,\qquad \mathcal Q\subset[Q,4Q] .
~~~

The interval contains at least $s$ primes for large $R$ by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Write

~~~math
 d_q=\deg P_q,\qquad \mu=\frac1{sd}\sum_{q\in\mathcal Q}d_q,\qquad
 L_\ell=\deg\mathop{\mathrm{lcm}}_{q\in\mathcal Q}(P_q\bmod\ell)
~~~

for any auxiliary prime $\ell$. The least common multiple retains the maximum multiplicity of each factor. If no quotient of distinct conjugates of $\alpha$ is a root of unity then $\mu=1$.

**Theorem.** For all sufficiently large $R$,

~~~math
 \frac{A_N}d\gg
    \min\left\{\frac R{s^{3/2}},
       \ \min(\ln\ell,\ln R)\frac{\mu^2sd}{L_\ell}\right\}.                \tag{1}
~~~

All implied constants are absolute. This includes $\ell$ in $\mathcal Q$, ramification and repeated factors in the reductions. The same estimate holds with $A_N$ replaced by $D+\ln T_F(N)$ for **any** monic $F\in\mathbb Z[X]$ of degree $D$ divisible by $P_1$ with $F(0)\ne0$. Here $T_F(k)$ is the Euclidean volume of the first $k$ consecutive shifts of $F$ starting with $F$ itself.

For example, take $0\le\gamma<1/4$ and $s=\lceil R^{2(1+\gamma)/5}\rceil$. If $\mu\gg1$ and $L_\ell\ll dR^\gamma$ for even one prime, then

~~~math
                         A_N\gg d R^{(2-3\gamma)/5}.                    \tag{2}
~~~

The exponent is $2/5$ for a bounded ratio $L_\ell/d$. This improves on the [unconditional fourth root estimate](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) under a hypothesis on the joint reductions. There is no upper bound on $d$ in terms of $R$. In comparison, the [discriminant argument for overlapping residual root sets](../2026-12-17/a-mahler-bound-from-overlapping-residual-root-sets-without-symmetry.md) uses an upper bound containing $\ln d$.

## The pairwise estimate

Set

~~~math
 w(q,r)=\min\left\{\min(d_q,d_r)\ln R,\quad
            \ln|\mathop{\mathrm{Res}}(P_q,P_r)|\right\},\qquad
 U=\frac1{sd}\sum_{\substack{q,r\in\mathcal Q\\q\lt r}} w(q,r).
~~~

These resultants are nonzero. Indeed the maximum modulus $a$ of the conjugates of $\alpha$ exceeds one by Kronecker's theorem, and the maximum modulus for $P_q$ is $a^q$.

We prove that for $E=D+\ln T_F(N)$,

~~~math
                   \frac E d\gg \min\{R/s^{3/2},\ \ln R+U\}.                 \tag{3}
~~~

If $E\ge dR/s^{3/2}$, there is nothing to prove. Otherwise $D\le dR/s^{3/2}$ and $N/D\ge s^{3/2}\ge R^{1/2}$. The [disjoint block lower bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives

~~~math
                E\ge\frac D2\ln(N/D)\ge\frac D4\ln R.                   \tag{4}
~~~

Let $V_q$ have the $`q`$th powers of the roots of $F$ as its roots, taking the maximum original multiplicity over each fiber. This is a monic integer polynomial of degree at most $D$ containing $P_q$. Put

~~~math
    V=\mathop{\mathrm{lcm}}_{q\in\mathcal Q} V_q,
                   \qquad W=\lfloor N/(4Q)\rfloor .
~~~

The [union degree bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) and (4) give

~~~math
     \min\{N/Q,\deg V\}\ll\sqrt s\left(D+\frac{\ln T_F(N)}{\ln Q}\right)
                       \ll \sqrt s\, E/\ln R.
~~~

If $\deg V>W$ then $E\gg N\ln R/(Q\sqrt s)=dR/s^{3/2}$, as required. Thus we may assume the whole least common multiple fits at width $W$. This permits a larger number of tests than requiring the sum of the degrees to fit.

Write $t_W(A)=\ln T_A(W-\deg A)$ for monic $A$ of degree at most $W$, with $T_A(0)=1$. The [coordinate restriction inequality (6)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime) gives $t_W(V_q)\le\ln T_F(N)$.

An index $r$ is exceptional if $P_r$ divides $V_q$ for any $q\ne r$ in $\mathcal Q$. Crucially,

~~~math
                       \sum_{r\ {\rm exceptional}}d_r\le D.             \tag{5}
~~~

Indeed, for such an ordered pair there is an irreducible factor $H$ of $F$ with a root $\beta$ satisfying $\beta^q=\alpha^r$. Thus $\deg H\ge d_r$. If $b$ is the maximum modulus of the roots of $H$ then $b^q=a^r$, since all conjugates of $\beta^q$ occur among the $`q`$th powers of those roots. Consequently $H$ determines $r/q$. The fraction is reduced because $q,r$ are distinct primes. Choosing one witness $H$ per exceptional $r$ therefore gives distinct factors of $F$, proving (5). All pairs involving an exceptional index have total weight at most $sD\ln R\le 4sE$.

Retain the other indices and adjoin their $V_q$ in increasing order, starting with $C=1$ and replacing $C$ by $`\mathop{\mathrm{lcm}}(C,V_q)`$. The running degrees never exceed $W$. With $J=\gcd(C,V_q)$, the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
 t_W(C)+t_W(V_q)\ge t_W(\mathop{\mathrm{lcm}}(C,V_q))+t_W(J)
                  +\ln|\mathop{\mathrm{Res}}(C/J,V_q/J)|.
~~~

For every earlier retained index $r$, the factor $P_r$ divides $C/J$, since it does not divide $V_q$. Also $P_q$ divides $V_q/J$, since it does not divide the earlier $C$. The earlier factors are pairwise coprime. Multiplicativity of the resultant and integrality of the other nonzero resultants give

~~~math
     \ln|\mathop{\mathrm{Res}}(C/J,V_q/J)|
        \ge \sum_{\substack{r\lt q\\ r\ {\rm retained}}} w(r,q).
~~~

Sum over $q$. The terms in the running polynomial telescope, $t_W(1)=0$, and the remaining shift volumes have nonnegative logarithms. The retained pairs have total weight at most $s\ln T_F(N)$. Together with (4) and (5) this proves (3).

## Congruences and the binary estimate

For any prime $\ell$ let $g_\ell(q,r)$ be the degree of the polynomial gcd of $P_q,P_r$ modulo $\ell$. For any finite set of auxiliary primes,

~~~math
    \ln|\mathop{\mathrm{Res}}(P_q,P_r)|\ge\sum_\ell g_\ell(q,r)\ln\ell.      \tag{6}
~~~

Indeed, the Sylvester matrix reduced modulo $\ell$ has corank $g_\ell(q,r)$. For reduced polynomials $A,B$ of the two prescribed degrees and $J=\gcd(A,B)$, relations $UA+VB=0$ with $\deg U<\deg B$ and $\deg V<\deg A$ consist precisely of multiples of $(B/J,-A/J)$ by polynomials of degree less than $\deg J$. Hence at least $g_\ell(q,r)$ diagonal entries in the integer Smith form are divisible by $\ell$. This proves (6), so in (3) one may replace the logarithmic resultant inside the minimum by the sum in (6).

For a single prime, set $\lambda=\min(\ln\ell,\ln R)$. We have $w(q,r)\ge\lambda g_\ell(q,r)$. Over an algebraic closure of the residue field, represent each reduced polynomial by the set of pairs $(z,j)$ with $z$ a root and $`1\le j\le\mathop{\mathrm{mult}}(z)`$. The sets have sizes $d_q$, union size $L_\ell$ and pairwise intersection sizes $g_\ell(q,r)$. The sum of their indicator functions has squared norm at least $(sd\mu)^2/L_\ell$ by Cauchy–Schwarz. Removing the diagonal gives

~~~math
     2U\ge \lambda\left(\frac{sd\mu^2}{L_\ell}-\mu\right).
~~~

Since $\lambda\mu\le\ln R$, (3) proves (1) for $E$.

To transfer (3) and (1) to $A_N$, we can assume $A_N$ is less than a sufficiently small absolute multiple of $N$. Otherwise both estimates follow from the first entry of their minimum. The [extraction of a monic multiple in (10)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) gives $F$ with $P_1\mid F$, $F(0)\ne0$ and

~~~math
                  D+\ln T_F(\lfloor N/4\rfloor)\ll A_N .
~~~

The extraction uses the minimizing lattices, consecutive shifts, saturation and Jensen's inequality. None of these steps requires a restriction on the powers appearing in $P_1$. By subadditivity of $\ln T_F$ in the number of shifts, at most five copies of the shorter bound give $E\ll A_N$. This proves the theorem.

## A necessary rank bound at the fourth root scale

The number $L_\ell$ can be calculated by a single rank test. Over $\mathbb F_\ell$ use $sd$ columns indexed by $0\le j<sd$, with column $j$ obtained by stacking the coefficient vectors of $X^j\bmod P_q$ in blocks of lengths $d_q$. The kernel of this matrix consists of the polynomials of degree below $sd$ divisible by the least common multiple. Thus the rank is $L_\ell$. If every reduction is squarefree, the same rank results from stacking instead the blocks

~~~math
         \left(\sum_{z:\, (P_q\bmod\ell)(z)=0} z^{i+j}\right)_{0\le i\lt d_q}.
~~~

These are the power traces. The change of rows in each block is the Gram matrix of the monomial basis for the trace pairing, a Vandermonde matrix transposed times itself over the splitting field. Its determinant is nonzero for distinct roots. The remainder version also works without squarefreeness.

Suppose for a fixed $K>0$ that $A_N/d\le K R^{1/4}(\ln R)^{3/4}$. Choose

~~~math
                 s=\left\lfloor c_K R^{1/2}(\ln R)^{-1/2}\right\rfloor
~~~

with $c_K>0$ sufficiently small. Then $R/s^{3/2}$ exceeds the assumed bound on $A_N/d$ by more than the reciprocal of the absolute constant in (1). Consequently every permitted choice of $\mathcal Q$ and every prime $\ell$ satisfy

~~~math
                \frac{L_\ell}d\gg_K
                \mu^2\min(\ln\ell,\ln R)\,
                 \frac{R^{1/4}}{(\ln R)^{5/4}}.                         \tag{7}
~~~

This restricts the reductions of a unit near the fourth root scale. The argument does not establish a prime giving a small rank in general.

## A square root at small slopes in the original cycle

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $\lambda$ be the minimum of log covolume divided by rank over nonzero lattices of integer relations on the first $n$ powers of $x$, starting with one. Write $H_j$ for the smallest positive log Mahler measure of a nontorsion algebraic unit of degree at most $j$. Assume

~~~math
                        \lambda<\min(c_0,2H_{n-1})
~~~

for a sufficiently small absolute constant $c_0>0$. The [comparison at the original multiplier (7)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#a-comparison-at-the-original-multiplier) supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, of degree $d<n$, with

~~~math
                  \ln M(P)\le\lambda,\qquad \ln T_P(n)\ll n\lambda .
~~~

The latter follows by adding $n\ln M(P)$ to the bound on the excess in that comparison. In particular $d\ll n\lambda$ by the disjoint block bound, since there are at least two full blocks.

Write $P(X)=P_0(X^a)$ with $a$ maximal, $d_0=d/a$ and $\beta$ a root of $P_0$. Take $R=n/d$, $s=\lfloor\sqrt R\rfloor$ and denote by $U_j$ the minimal polynomial of $\beta^j$. Use **all positive integer strides through $s$** and set

~~~math
     L^0_\ell=\deg\mathop{\mathrm{lcm}}_{1\le j\le s}(U_j\bmod\ell).
~~~

Writing $v_+=\max(v,0)$, for every auxiliary prime we have

~~~math
        \lambda\gg \frac{\ln\ell}{\sqrt R}
                   \left(\frac{d_0}{36L^0_\ell}-\frac1s\right)_+.         \tag{8}
~~~

In particular, if $L^0_\ell\le C d_0$ for fixed $C$ and $R$ sufficiently large in terms of $C$, then $\lambda\gg_C\ln\ell/\sqrt R$. For a fixed such prime this implies $d\ll_C n\lambda^2$.

To prove (8), put $n_0=\lfloor n/a\rfloor\ge s^2 d_0$. Splitting the first $a n_0$ shifts into the $a$ orthogonal residue classes gives

~~~math
              a\ln T_{P_0}(n_0)\le\ln T_P(n)\ll n\lambda .
~~~

Each $U_j$ is the polynomial obtained by powering the roots of $P_0$ and retaining maximum multiplicity. At common width $W=s d_0$ the polynomials have total degree at most $W$ and $jW\le n_0$. Thus $t_W(U_j)\le\ln T_{P_0}(n_0)$ by coordinate restriction, which works at any integer stride. Their maximum root moduli distinguish all the $U_j$, so the telescope applies without exceptional indices or any truncation of the resultant. It gives

~~~math
        \sum_{1\le i\lt j\le s}\ln|\mathop{\mathrm{Res}}(U_i,U_j)|
                         \le s\ln T_{P_0}(n_0)\ll sn\lambda/a .
~~~

The polynomial $P_0$ is irreducible with exponent gcd one and $\ln M(P_0)=\ln M(P)<2H_{n-1}\le2H_{d_0}$. By the [degree preservation bound (6)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) at least $s/6$ indices have $\deg U_j=d_0$. Apply (6) of the present note and the same Cauchy–Schwarz estimate on multiplicity layers. The sum on the left is at least

~~~math
              \frac{\ln\ell}{2}
                     \left(\frac{s^2d_0^2}{36L^0_\ell}-sd_0\right).
~~~

Since $n/a=R d_0$ and $s\asymp\sqrt R$, this proves (8), since $\lambda$ is nonnegative.
