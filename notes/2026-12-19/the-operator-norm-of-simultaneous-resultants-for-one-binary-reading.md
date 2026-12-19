# The operator norm of simultaneous resultants for one binary reading

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $P_j$ be the monic minimal polynomial of $\alpha^j$, and put $d_j=\deg P_j$. For $N$ independent fair bits write

~~~math
  R=N/d,\qquad A_N=-\ln\max_y\Pr\left(\sum_{i=0}^{N-1}B_i\alpha^i=y\right).
~~~

Take $R$ sufficiently large, an integer $R^{1/3}\le s\le\sqrt R$, and any $s$ primes in $[Q,4Q]$ with $Q=s\ln R$. This is possible by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Let $\mathcal T$ consist of these primes **and the index one**. Use the symmetric matrix $G$ on $\mathcal T$ with $G_{qq}=0$ and

~~~math
       G_{qr}=\frac1d\min\left\{\min(d_q,d_r)\ln R,\quad
                          \ln|\mathop{\mathrm{Res}}(P_q,P_r)|\right\}
                    \qquad(q\ne r).
~~~

The resultants are nonzero, since the largest modulus of a conjugate of $\alpha$ exceeds one by Kronecker's theorem and its different positive powers distinguish all the polynomials.

**Theorem.** With an absolute constant,

~~~math
       \boxed{\displaystyle
          \frac{A_N}{d}\gg\min\{R/s^{3/2},\ \|G\|_{2\to2}\}.}            \tag{1}
~~~

This applies to one reading at $\alpha$. The powers in $\mathcal T$ are used only in the lower bound. One may replace $A_N$ by $E=D+\ln T_F(N)$ for any monic integer multiple $F$ of $P_1$ of degree $D$ with $F(0)\ne0$, where $T_F(k)$ is the Euclidean volume of the first $k$ consecutive coefficient shifts beginning with $F$.

For a bound using reductions alone one may replace $`\ln|\mathop{\mathrm{Res}}(P_q,P_r)|`$ inside the minimum by

~~~math
          \sum_\ell\ln\ell\ \deg\gcd(P_q\bmod\ell,P_r\bmod\ell)         \tag{2}
~~~

over any finite set of primes, chosen separately for each pair. Indeed the modular gcd degree gives the corank of the Sylvester matrix modulo $\ell$ and hence a lower bound on the corresponding valuation of its determinant. See the [pairwise congruence calculation (6)](simultaneous-congruences-between-prime-strides-of-a-binary-word.md#congruences-and-the-binary-estimate). Decreasing nonnegative entries can only decrease the Euclidean operator norm.

## Concentration on a few rows

The [sum over all pairs](simultaneous-congruences-between-prime-strides-of-a-binary-word.md#the-pairwise-estimate) corresponds to the constant unit vector. The operator norm allows different weights at each stride. For example for disjoint nonempty sets $I,J\subset\mathcal T$ it gives

~~~math
             \|G\|_{2\to2}\ge
                  \frac{\sum_{q\in I,r\in J}G_{qr}}{\sqrt{|I||J|}}.
~~~

Suppose $|I|\gg s^\delta$, $|J|\gg s$ with $0\lt\delta\le1$, and on a fixed positive fraction of $I\times J$ both degrees and the sum in (2) are $\gg d$. No single auxiliary prime needs to account for many pairs. At $s=\lceil R^{2/(4+\delta)}\rceil$ this gives

~~~math
                        A_N\gg d R^{(1+\delta)/(4+\delta)} .            \tag{3}
~~~

The exponent exceeds $1/4$ for every fixed $\delta>0$. In particular this criterion can use pairs even when the joint rank at every individual prime is large. At $s\asymp\sqrt{R/\ln R}$ the first column alone gives the fourth root scale when $\sum_{q\ne1}d_q^2\gg sd^2$, since $P_q\bmod q$ divides $P_1\bmod q$ by Frobenius and $G_{1q}\ge(d_q/d)\ln q$.

## A degree estimate with arbitrary multiplicities

We prove (1) for $E$. Assume

~~~math
                      E\lt c dR/s^{3/2}                                   \tag{4}
~~~

with a sufficiently small absolute constant $c>0$. Otherwise the first entry of the minimum gives the claim. In particular $N/D\ge s^{3/2}\ge R^{1/2}$ and the [disjoint block estimate](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives $E\ge(D/4)\ln R$.

For every $q\in\mathcal T$ take the monic polynomial $V_q$ on the $`q`$th powers of the roots of $F$, keeping maximum multiplicities in each fiber. This gives $V_1=F$. All $V_q$ are integral by Galois invariance, have degree at most $D$, and are divisible by $P_q$. Also $V_q\bmod q$ divides $F\bmod q$ for prime $q$, since the polynomial with summed multiplicities reduces to $F$ by Frobenius.

Set $W=\lfloor N/(4Q)\rfloor$, and write $t_W(A)=\ln T_A(W-\deg A)$ with $T_A(0)=1$. For every positive integer $m$ with $m\deg V_q\le W$,

~~~math
      t_W(V_q^m)\le m^2\left(t_W(V_q)+D/2\right)\le m^2 E .            \tag{5}
~~~

Use the [finite Toeplitz inequality (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) at $W-m\deg V_q$ shifts and monotonicity in the shift count. The [coordinate restriction bound (3)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives $t_W(V_q)\le\ln T_F(N)$ since $qW\le N$.

Assign nonnegative integer multiplicities $m_q$ with

~~~math
                   1\le L=\Big(\sum_{q\in\mathcal T}m_q^2\Big)^{1/2}
                                \le 2\sqrt{s+1}.
~~~

We claim

~~~math
        \deg\mathop{\mathrm{lcm}}_{q\in\mathcal T}V_q^{m_q}
                        \ll L E/\ln R,\qquad
        \deg\mathop{\mathrm{lcm}}_{q\in\mathcal T}V_q^{m_q}\le W .      \tag{6}
~~~

The issue here is that the largest multiplicity can be of order $\sqrt s$ while many others are one.

Start at $C=F^a$ with $a=\lceil 4L\rceil$. This fits at width $W$ by $D\ll E/\ln R$ and (4), since $L E/\ln R\ll c N/Q$. Adjoin the $V_q^{m_q}$ with $q$ prime and $m_q>0$ in any order, taking the least common multiple at each step. For any initial segment fitting at width $W$ write at each step

~~~math
      J=\gcd(C,V_q^{m_q}),\qquad C'=\mathop{\mathrm{lcm}}(C,V_q^{m_q}),
                \qquad g_q=\deg C'-\deg C .
~~~

The [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
     \ln|\mathop{\mathrm{Res}}(C/J,V_q^{m_q}/J)|
                   \le t_W(C)+t_W(V_q^{m_q})-t_W(C').                  \tag{7}
~~~

Let $U$ be the product of the full powers of irreducible factors of $F$ whose multiplicity in $J$ exceeds $a/2$ times their multiplicity in $F$. Then

~~~math
       \deg U\le 2m_q D/a,\qquad (F/U)^{\lfloor a/2\rfloor}\mid C/J .
~~~

Factor $V_q^{m_q}/J$ into $m_q$ monic integer divisors of $V_q$, allowing constants. This is possible by distributing the copies of each irreducible factor among the $m_q$ places. For each such divisor $B$, its reduction divides $F\bmod q$, so its gcd with $F/U$ modulo $q$ has degree at least $\deg B-\deg U$. The two polynomials are coprime in characteristic zero. Applying the modular bound separately and multiplying resultants gives

~~~math
      \ln|\mathop{\mathrm{Res}}(C/J,V_q^{m_q}/J)|
             \ge\lfloor a/2\rfloor\big(g_q-2m_q^2D/a\big)\ln Q .
~~~

If the right side is negative use integrality. The separate divisors here keep the full factor $\lfloor a/2\rfloor$ on the degree increase even for high multiplicities.

Summing (7) telescopes. By (5) the sum of logarithmic resultants is at most $(a^2+L^2)E$, so at the end of the segment

~~~math
       \deg C=aD+\sum_q g_q
             \ll aD+L^2D/a+\frac{(a^2+L^2)E}{a\ln Q}
             \ll L E/\ln R .
~~~

Each additional step increases the degree by at most $LD$. For small enough $c$ in (4) the bound including this next increment is less than $W$, so the whole sequence fits. The starting $F^a$ covers $V_1^{m_1}$, proving (6).

## Adjoining in decreasing order of multiplicity

Use the same multiplicities and restart at $C=1$. Adjoin all the positive $V_q^{m_q}$, including the index one when present, in **nonincreasing order of** $m_q$. The calculations fit by (6). Summing (7) now bounds the total logarithmic resultant by $L^2E$.

For indices $i\ne j$ call the ordered pair $(i,j)$ a witness if $P_j\mid V_i$. There is a simultaneous bound

~~~math
                   \sum_{(i,j)\ {\rm witness}} d_j\le D .              \tag{8}
~~~

Indeed a witness requires a root $\beta$ of $F$ satisfying $\beta^i=\alpha^j$. Its irreducible factor has degree at least $d_j$. The maximum modulus of its conjugates is the maximum modulus for $\alpha$ raised to $j/i$, by taking all conjugates in the equality. This determines $j/i$. The fraction is in lowest terms, including when one index equals one. Thus distinct ordered pairs require distinct irreducible factors of $F$.

At the step adjoining index $r$, write $J=\gcd(C,V_r^{m_r})$.

* If some earlier $q$ has $P_r\mid V_q$, omit the whole contribution at this step. Its proposed weight is bounded by

~~~math
          d\sum_{q\ {\rm earlier}} m_qm_rG_{qr}
            \le d_r\ln R\sum_{q\ {\rm earlier}}m_q^2
            \le d_r L^2\ln R .
~~~

Here the ordering gives $m_r\le m_q$. By (8) these omissions in total cost at most $DL^2\ln R$.

* Otherwise $P_r^{m_r}$ divides $V_r^{m_r}/J$. For every earlier $q$, the power $P_q^{m_q}$ divides $C$ regardless of how it first arrived there. If $P_q\nmid V_r$, that power still divides $C/J$. Omit just the pairs for which $P_q\mid V_r$. Each costs at most $d_qL^2\ln R$ and by (8) the total of these omissions is at most $DL^2\ln R$.

The retained earlier factors are pairwise coprime. By multiplicativity the logarithmic resultant in (7) is at least the sum of $dm_qm_rG_{qr}$ on the retained pairs at this step. Here any unused factors give a nonzero integer resultant. Summing over the steps and including the omitted weights gives

~~~math
             \frac d2\,m^{\mathsf T}Gm
                    \le L^2 E+2DL^2\ln R\ll L^2 E .                   \tag{9}
~~~

## Passing to the norm and the binary word

Since $G$ is symmetric and entrywise nonnegative there is a nonnegative unit vector $v$ with $`v^{\mathsf T}Gv=\|G\|_{2\to2}`$. Indeed taking componentwise absolute values of an eigenvector for an eigenvalue of largest modulus gives a Rayleigh quotient at least that modulus. Choose

~~~math
                   m_q=\lceil\sqrt{s+1}\,v_q\rceil .
~~~

Then $L\le2\sqrt{s+1}$ and $`m^{\mathsf T}Gm\ge(s+1)\|G\|_{2\to2}`$. This gives $`d\|G\|_{2\to2}\ll E`$ under (4), proving the determinant statement.

If $A_N$ is at least a small fixed positive multiple of $N$, the first entry of the minimum in (1) suffices. Otherwise the [shift extraction and extension to the full shift count](simultaneous-congruences-between-prime-strides-of-a-binary-word.md#congruences-and-the-binary-estimate) supplies an $F$ as above with $E\ll A_N$. This proves (1).

## All integer strides without truncation at a small first slope

Here is an application at a single multiplier $x$ of order at least $n=\lceil\log_2 p\rceil$ in the field of odd prime order $p$. Write $\lambda$ for the least log covolume per rank of a nonzero lattice of integer relations on its first $n$ powers. Let $H_{n-1}$ be the least positive log Mahler measure of a nontorsion unit of degree below $n$. Suppose

~~~math
                     \lambda<\min(c_0,2H_{n-1})
~~~

for a sufficiently small absolute $c_0$. Use the [single factor comparison and removal of full substitutions](simultaneous-congruences-between-prime-strides-of-a-binary-word.md#a-square-root-at-small-slopes-in-the-original-cycle). It supplies a nontorsion unit polynomial $P=P_0(X^a)$ irreducible of degree $d<n$ with $P(x)=0\bmod p$, $d\ll n\lambda$, and, for $n_0=\lfloor n/a\rfloor$, $d_0=d/a$,

~~~math
                    \ln T_{P_0}(n_0)\ll n\lambda/a.
~~~

Take a root $\beta$ of $P_0$, and let $U_j$ be the minimal polynomial of $\beta^j$. Put $R=n/d$. This time take **any** set $\mathcal I$ of $k$ distinct positive integers with $2k\max\mathcal I\le R$. Form the symmetric matrix $H$ with zero diagonal and entries

~~~math
               H_{ij}=\frac1{d_0}\ln|\mathop{\mathrm{Res}}(U_i,U_j)|
                        \qquad (i\ne j).
~~~

Then, for independent fair bits and absolute implied constants,

~~~math
       -\frac1n\ln\max_y\Pr\left(\sum_{i=0}^{n-1}B_i x^i=y\right)
           \gg\lambda\gg\frac1R\|H\|_{2\to2}.                         \tag{10}
~~~

For the first inequality use the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). At threshold $\ln\sqrt2>\lambda$ every lattice of rank $r$ has cost at least $(n-r)\ln\sqrt2+r\lambda\ge n\lambda$.

For the second choose a nonnegative unit vector $v$ attaining the norm as before, and $`m_i=\lceil\sqrt k\,v_i\rceil`$. Then $\sum_i m_i^2\le4k$ and $\sum_i m_i\le2k$. The product of the $U_i^{m_i}$ fits at common width $W=2kd_0$, and $iW\le n_0$ for every chosen index. Hence coordinate restriction and the same Toeplitz estimate as in (5) give

~~~math
             t_W(U_i^{m_i})\le m_i^2\big(\ln T_{P_0}(n_0)+d_0/2\big)
                               \ll m_i^2 n\lambda/a
~~~

for each positive multiplicity. Since all the $U_i$ are pairwise coprime, summing (7) gives

~~~math
              \frac{d_0 k}{2}\|H\|_{2\to2}
                 \le \frac{d_0}2\,m^{\mathsf T}Hm
                 \ll k n\lambda/a .
~~~

This proves (10). In particular if $1\in\mathcal I$, then

~~~math
        R\lambda\gg\frac1{d_0}
           \left(\sum_{j\in\mathcal I\setminus\{1\}}
                  \ln^2|\mathop{\mathrm{Res}}(P_0,U_j)|\right)^{1/2}.
~~~

Here the full size of individual resultants counts even when the corresponding reductions have little overlap at any one prime.

These estimates permit concentration across different primes and different rows. A general lower bound on either norm exceeding the fourth root scale has not been established.
