# Negative angular overlap after removing an arbitrary family of frequencies

For every fixed $0<\epsilon<1/2$ we can delete **all centers through $d^{1/2-\epsilon}$** in the negative prime overlap test. Here $d$ is the degree. More generally we can delete a union of sets of divisors with total totient at most $d^{1-2\epsilon}$. For instance one can delete every divisor of a prescribed integer up to $d^{1-2\epsilon}$. For the original polynomial alone, the angular energy on the remaining frequencies satisfies the full lower bound at each of the short cutoffs. There is no hypothesis about torsion quotients in this latter statement.

The main estimate is for a rectangular matrix of Ramanujan sums. Keeping only the positive parts of the measurements still controls every real vector supported on the chosen columns. The proof splits at a small power of the degree. Large prime factors can be removed from the input by positive combinations of rows. For the part with small prime factors, an isometry controls the mean log distance to the set of divisors.

## Consequences for the degree bound

Let $P$ be the minimal polynomial of a nontorsion algebraic unit. Put $H=\ln M(P)$, $d=\deg P$, $J=\ln d$, $L=\ln J$ and let $Y$ be any finite set of positive integers satisfying

~~~math
    \mathcal S=\{s:s\mid n\ \text{for some }n\in Y\},\qquad
                      \sum_{s\in\mathcal S}\phi(s)\le d^{1-2\epsilon}.
~~~

Here $\phi$ is Euler's totient. The initial segment through $d^{1/2-\epsilon}$ qualifies by $\phi(s)\le s$. So does any set of integers whose sum is at most $d^{1-2\epsilon}$, by $\sum_{s\mid n}\phi(s)=n$. Each member of $Y$ is at most $d^{1-2\epsilon}$. For a monic real polynomial $F$ write $s_n(F)$ for its $`n`$th power sum after replacing each root $z$ outside the closed disk by $1/\bar z$. Put $s_n=s_n(P)$.

**Theorem 1.** For all sufficiently small $H>0$ and every integer $K\ge C dH^{1/3}$, with $C$ a sufficiently large absolute constant,

~~~math
 \boxed{\displaystyle
   \sum_{\substack{n\le K\\n\notin Y}}\frac{|s_n|^2}{dn}
      \gg_\epsilon H^{-1/3}
       \min\left\{\ln(1/H),\ 1+\ln\frac{K}{CdH^{1/3}}\right\}.}          \tag{1}
~~~

In particular, for any fixed $0<\theta<1/3$ the sum through $K=\lceil dH^{1/3-\theta}\rceil$ is at least a constant times $H^{-1/3}\ln(1/H)$.

**Theorem 2.** Suppose no quotient of distinct conjugates is a root of unity, $H\le1$ and $d$ is sufficiently large depending on $\epsilon$. Use the [prime columns, weights and bands](overlap-of-the-surviving-angular-prime-bands.md#one-polynomial-for-all-the-tests) with

~~~math
       k=\lceil 16d/L\rceil,\qquad
       a_n=s_n/\sqrt{dn},\qquad v_p(n)=s_{pn}/\sqrt{dn}.
~~~

There is a product $D$ of cyclotomic polynomials with $\deg D\ll_\epsilon d^{1-\epsilon/2}$ determined by $d,\epsilon$ and the $s_n$ on $Y$. Write $z_n=s_n(PD)/\sqrt{dn}$. Then

~~~math
 \sum_{n\in Y}|z_n|^2\ll Jd^{-\epsilon},\qquad
                    \sum_{n\lt k}|z_n|^2\ll_\epsilon J .
~~~

For every $J^2/L^2\le X\le J^3$ with $XH\le L/128$ and every prime $X\le p\le4X$, **using that same $D$**,

~~~math
       \boxed{\displaystyle
          \sum_{\substack{n\lt k\\n\notin Y}}w_n(k) z_n v_p(n)\le -3L/2.}                     \tag{2}
~~~

For any set of $t\ge1$ distinct primes in this interval with $tJH\le c_\epsilon L^2$, one may further omit every index divisible by any prime in the list. The resulting overlap is at most $-L$ with at most $O_\epsilon(tJ^2/(XL^2))$ exceptions. Its mean is at most $-L$ for $X\ge C_\epsilon J^2/L^2$.

Consequently the [directional estimate (6)](overlap-of-the-surviving-angular-prime-bands.md#a-directional-test-on-the-high-bands) holds for the new $z$ using just the portions of the bands with $n<k$ outside $Y$ and implied constants depending on $\epsilon$. In that estimate,

~~~math
 H\gg_\epsilon\max\left\{\frac{L^3}{J^3},
          \frac{L^4}{J^3D_0},\frac{L^2}{J^2D_1}\right\}.
~~~

Thus an unbounded gain over the first lower bound would follow from $D_0=o(L)$ on these shorter ranges. There is also a sufficient estimate using only the original polynomial, given in (8) below. Neither upper estimate is established here.

## A one-sided estimate for Ramanujan sums

Write $c_q(n)=\sum_{1\le j\le q,\ (j,q)=1}\exp(2\pi i jn/q)$ and $\phi$ for Euler's totient. Use the infinite matrix

~~~math
                U_{q,n}=\frac{c_q(n)}{\sqrt{\phi(q)n}},
                            \qquad q,n\ge1 ,
~~~

only with finitely supported real inputs. Write $U_R$ for restriction to a finite set of rows $R$. All vector norms below are Euclidean and the positive part acts coordinatewise.

**Lemma.** Fix $0<\sigma<1$ and use a sufficiently large parameter $N$. Let $S$ be a nonempty set closed under divisors such that $\sum_{s\in S}\phi(s)\le N^{1-\sigma}$. Take

~~~math
       R=\{s t:s\in S,\ 1\le t\le N^{\sigma/4}\}.
~~~

Then $\sum_{q\in R}\phi(q)\le N^{1-\sigma/2}$ since $\phi(st)\le t\phi(s)$. For every real vector $x$ supported on $S$,

~~~math
    \boxed{\displaystyle
       (\ln N)\|x\|^2\ll_\sigma \|(U_R x)_+\|^2
                        \le\|U_R x\|^2\ll(\ln N)\|x\|^2.}             \tag{3}
~~~

In particular the first $Q$ rows control every real vector supported through $Q^{1-\sigma}$ from the positive parts alone, with the same estimate using $\ln Q$. Take $N=Q^2$ and $S$ this initial segment, giving $R\subseteq[1,Q]$. The loss in the exponent cannot simply be set to zero. For $Q=p$ prime the vector $`e_1-\sqrt p\,e_p`$ has measurements zero except at $p$ among the first $Q$ rows, and there the measurement is negative.

The upper bound holds for all columns through $N$ and any set of rows of total totient at most $N$. Indeed in the [cyclotomic operator bound (6)](iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) use weights $w_n(\lceil 2N+2\rceil)$ and the indicated rows. By the nonzero integral resultant between two different cyclotomic polynomials the weighted row Gram entry is at most $C\sqrt{\phi(q)\phi(r)}/N$ off the diagonal. The nonzero integral discriminant and the coincident pairs give the same bound plus $C\ln N$ on the diagonal. This proves the estimate for nonnegative row coefficients by Cauchy–Schwarz using the total totient. Split arbitrary row coefficients into positive and negative parts and use that the weights are bounded below through $N$. Duality proves the claim for the columns.

### Small prime factors

Fix $\delta>0$ sufficiently small in terms of $\sigma$ and put $P_0=N^\delta$. Call a positive integer smooth if all its prime factors are at most $P_0$. First assume $x$ is supported on smooth integers. On smooth rows and columns the matrix factors over primes $p\le P_0$ into local matrices

~~~math
           T_p(j,a)=\sqrt{1-1/p}\,
                  \frac{c_{p^j}(p^a)}{\sqrt{\phi(p^j)p^a}},
                             \qquad j,a\ge0,
~~~

with a total scalar factor $\sqrt Z$, where
$Z=\prod_{p\le P_0}(1-1/p)^{-1}\ge\sum_{m\le P_0}1/m\gg_\sigma\ln N$. This follows by multiplicativity since the local entries depend only on the prime valuation.

The columns of $T_p$ are orthonormal. Indeed $c_{p^j}(p^a)=\phi(p^j)$ for $j\le a$, then $-p^a$ at $j=a+1$, then zero. The unscaled diagonal inner sum before multiplying by $(1-1/p)p^{-a}$ is $p^a+p^a/(p-1)$ and for $a<a'$ it is $p^a-p^a=0$. In particular $|T_p(a+1,a)|^2=1/p$.

For any finitely supported vector $v$ and $\lambda>0$,

~~~math
 \sum_{j\ge t}|(T_p v)_j|^2
   \le (1+\lambda)\sum_{a\ge t}|v_a|^2
                 +\frac{1+1/\lambda}{p}|v_{t-1}|^2\qquad(t\ge1).
~~~

Indeed only the last column below $t$ reaches that tail and it reaches only the first row of the tail. To track the support after transformation, put

~~~math
       h(q)=\min_{s\in S}\ln(q/\gcd(q,s)).
~~~

Thus $h$ vanishes on $S$. Increasing the $p$-valuation by one increases $h$ by a number in $[0,\ln p]$. If $h(q)\le(\sigma/4)\ln N$, choose a minimizing $s$. Then $\gcd(q,s)\in S$ and $q\in R$. The same argument puts $q$ in the smaller set $`R'=\{s t:s\in S,\ 1\le t\le N^{\sigma/8}\}`$ when $h(q)\le(\sigma/8)\ln N$.

Transform one prime coordinate at a time. On a line with the other coordinates fixed, multiply the tail inequality by the increment of $h$ from $t-1$ to $t$ and sum over $t$. Isometry cancels the value at zero, so the increase in the sum of $h$ times squared entries is at most

~~~math
    (\ln p)\left(\lambda\sum_a a|v_a|^2+
               \frac{1+1/\lambda}{p}\sum_a |v_a|^2\right).
~~~

The sum of the input $p$-valuations against the squared entries is unchanged by all preceding coordinates, since those transform each slice of fixed $p$-valuation isometrically. Therefore $`y_q=(Ux)_q/\sqrt Z`$ on smooth rows satisfies

~~~math
 \begin{aligned}
 \sum_{q\ {\rm smooth}} |y_q|^2&=\|x\|^2,
 \\ \sum_{q\ {\rm smooth}} h(q)\, |y_q|^2
    &\le \lambda\sum_n\ln n\, |x_n|^2+
                (1+1/\lambda)\left(\sum_{p\le P_0}\frac{\ln p}{p}\right)
                         \|x\|^2 .
 \end{aligned}                                                         \tag{4}
~~~

These sums are finite by the support of each local column. The prime sum is at most $C\ln P_0$ by dyadic summation of the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Take $\lambda=\sigma/32$ and then $\delta<\sigma/16$ small enough that $C(1+1/\lambda)\delta\le\sigma/32$. Since every input index is at most $N$, the second line is at most $`(\sigma/16)(\ln N)\|x\|^2`$. Hence at least half the squared norm in the first line lies on $R'$.

For every smooth row $q\in R'$ and prime $N^{\sigma/16}<p\le N^{\sigma/8}$,

~~~math
                    (Ux)_{qp}=-(Ux)_q/\sqrt{p-1}.
~~~

All these rows lie within $R$ and have distinct labels since $p$ is their unique large prime. They are separate from the smooth rows. The sum of $1/(p-1)$ in this range is bounded below by a positive constant by summing the cited lower prime bound over disjoint intervals of ratio four. Each negative measurement therefore supplies positive measurements of comparable total square. Multiply by $Z$ to prove (3) for smooth inputs.

### Removing a large prime factor with positive coefficients

For $p>P_0$ prime define $`x^{(p)}_n=x_{pn}`$. The local Ramanujan identities give

~~~math
        (Ux^{(p)})_q=
         \begin{cases}
             (Ux)_{pq}, &p\mid q,
             \\ \sqrt{1-1/p}\,(Ux)_{pq}+p^{-1/2}(Ux)_q,&p\nmid q .
         \end{cases}                                                   \tag{5}
~~~

When $p\mid q$ we have $c_{pq}(pn)=p c_q(n)$ and $c_{pq}(m)=0$ if $p\nmid m$. Otherwise $`c_{pq}(m)+c_q(m)=p\,1_{p\mid m}c_q(m)`$, and $c_q(pn)=c_q(n)$.

Induct on the largest number of prime factors above $P_0$, counted with multiplicity, at a supported index. This number is at most $1/\delta$, and the smooth case starts the induction. For each such prime use the divisor-closed set $`S_p=\{n:pn\in S\}\subseteq S`$, giving rows $`R_p=\{s t:s\in S_p,\ 1\le t\le N^{\sigma/4}\}`$. Both $q$ and $pq$ belong to $R$ whenever $q\in R_p$, so all rows needed in (5) are available. Each nonzero $`x^{(p)}`$ has at least one fewer large prime factor in the maximum. Use (3) at the preceding induction step for $S_p,R_p$ and sum over $p$. Since the coefficients in (5) are nonnegative, this gives

~~~math
 \begin{aligned}
   (\ln N)\sum_{p>P_0}\|x^{(p)}\|^2
   &\ll_\sigma\sum_{P_0\lt p\le N}\sum_{q\in R_p}
               \left(((Ux)_{pq})_+^2+p^{-1}((Ux)_q)_+^2\right)
   \\ &\ll_\sigma \|(U_R x)_+\|^2 .
 \end{aligned}                                                         \tag{6}
~~~

All sums over $p$ are over primes. Each row index $pq$ in the first term lies in $R$ so is at most $N$. It can occur at most $1/\delta$ times, and $\sum_{P_0<p\le N}1/p\ll_\delta1$ by the same prime counts. Write $x=x_0+x_1$ for the smooth and remaining parts. The sum on the left controls $`(\ln N)\|x_1\|^2`$. Apply the smooth case to $x_0$ using

~~~math
  \|(U_Rx_0)_+\|\le\|(U_Rx)_+\|+\|U_Rx_1\|
                          \ll_\sigma\|(U_Rx)_+\|
~~~

by the upper bound of (3) and (6). There are only boundedly many induction steps for fixed $\sigma$. This proves the lemma.

## Angular energy of the original polynomial

We may assume $Y$ nonempty. For the empty set use the original bound for (1) and $D=1$ in the argument for (2). Take $N=d$, $\sigma=2\epsilon$ and $S=\mathcal S$ in the lemma. To prove (1), by monotonicity we can take $K\le d$, since the right side for $K=d$ is within a constant factor of its supremum. Use the weights $w_n(K)$ of the [angular minorant](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) and let $b_n=w_n(K)a_n$, taking zero for $n\ge K$. Coprimality of $P$ and every cyclotomic polynomial gives

~~~math
       (Ub)_q\le\sqrt{\phi(q)/d}\,(H+d\ln 2/K)
~~~

by [the resultant estimate preceding (5)](iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound). Thus $`\|(U_R b)_+\|^2\ll d^{-\epsilon}(H+d/K)^2=o(1)`$. Indeed $H^{-1/3}\ln(1/H)\ll J$ by the [discriminant loss bound (1)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-bound-below-the-degree) and the nonzero integer discriminant.

Apply (3) to $b_Y$. The operator on the remaining columns up to $K$ has norm $O(\sqrt J)$ by the same upper estimate with columns extended through $d$. Hence

~~~math
     J\|b_Y\|^2
         \ll_\epsilon \|(U_R b)_+\|^2+ J\|b_{Y^c}\|^2 .
~~~

Since $K>2\max Y$ eventually and $1/8\le w_n(K)\le1$ for $n\le K/2$, this bounds the energy on $Y$ by a constant times the energy through $K$ outside $Y$ plus $o(1)$. The [two-cutoff lower bound (1)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-bound-below-the-degree) for the sum of both energies through $K$ yields (1).

## One simultaneous choice of cyclotomic factors

Keep $R$ as above and write $V$ for the restriction of $U_R$ to the columns in $Y$. The [diagonal inequality (5)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs) gives $\sum_{n<k}|a_n|^2\ll J$. Minimize over real vectors $x$ on these columns the function

~~~math
          \frac12\|(Vx)_+\|^2+\langle a_Y,x\rangle .
~~~

The function is coercive by (3). Use the minimizer of least norm to settle any ties, unique by convexity. At a minimum the derivative vanishes. Comparison with zero and (3) give

~~~math
     f=(Vx)_+,\qquad V^{\mathsf T}f=-a_Y,\qquad
          \|x\|\ll_\epsilon J^{-1/2},\qquad \|f\|\ll_\epsilon1 .         \tag{7}
~~~

Take the nearest integers $m_q$ to $f_q\sqrt{d/\phi(q)}$, rounding ties down, and put $`f'_q=m_q\sqrt{\phi(q)/d}`$, $D=\prod_{q\in R}\Phi_q^{m_q}$. The integers $m_q$ are nonnegative, and

~~~math
        \|f'-f\|^2\le d^{-1}\sum_{q\in R}\phi(q)\le d^{-\epsilon},\qquad
        \deg D\le \sqrt{d\sum_{q\in R}\phi(q)}\,\|f'\|\ll_\epsilon d^{1-\epsilon/2}.
~~~

The new moments are $z=a+U_R^{\mathsf T}f'$ through $k-1$. The asserted two bounds on their norms follow from (7) and the operator upper estimate. With $\deg D=o(d)$ and $`\|z_Y\|=O(\sqrt J\,d^{-\epsilon/2})`$, the [signed pairing argument](overlap-of-the-surviving-angular-prime-bands.md#the-signed-pairing) applies directly. In detail the full weighted pairing through $k-1$ is at most

~~~math
       H+(1+\deg D/d)pH+(d+\deg D)\ln 2/k-\ln p
~~~

by the lower bound $p^d$ on the absolute resultant from Frobenius and integrality. This is at most $-(2-1/32-(\ln2)/16-o(1))L$. Removing $n\in Y$ costs $O(J d^{-\epsilon/2})$ by the diagonal estimate on $v_p$. This gives (2).

### Removing multiples of the test primes

For a list $\mathcal Q$ as in Theorem 2 let $E$ be the integers divisible by one or more of its primes, and $\gamma=\sum_{p\in\mathcal Q}1/p\le t/X\ll1/L$. Use $E$ also to restrict rows or columns of finite matrices. The [rectangular estimates used for (5)](overlap-of-the-surviving-angular-prime-bands.md#the-cost-of-multiples-for-the-same-choice-of-factors) give

~~~math
      \|a_E\|^2\ll J\gamma,\qquad
      \|(U_R)_{E,E^c}\|_{\rm op}^2+\|(U_R)_{E^c,E}\|_{\rm op}^2
                   \ll J\gamma
~~~

on columns through $k-1$. Indeed the prime-column diagonal estimates give the first inequality. For the two rectangular matrices use $c_q(pn)=c_q(n)$ if $p\nmid q$ and $c_{pq}(n)=-c_q(n)$ if $p\nmid nq$, while $c_{p^2q}(n)=0$ for $p\nmid n$. Assign each multiple to one prime and apply the upper bound for the operator on columns extended through $d$, using that the row set $R$ is closed under divisors and has total totient at most $d$. The estimates pass to $V$.

On the vector $x_E$ padded by zeros apply (3) and remove rows $E^c$ by the rectangular bound. As $\gamma=o(1)$ this gives

~~~math
      \sqrt J\|x_E\|\ll_\epsilon\|(V_{E,E}x_E)_+\|
          \le\|f_E\|+O_\epsilon(\sqrt\gamma)
~~~

using (7). On the other hand $`f=(Vx)_+`$ implies

~~~math
 \begin{aligned}
     \|f_E\|^2&=\langle f_E,V_{E,E}x_E\rangle+
                         \langle f_E,V_{E,E^c}x_{E^c}\rangle
       \\ &=-\langle (a_Y)_E,x_E\rangle
           -\langle f_{E^c},V_{E^c,E}x_E\rangle
           +\langle f_E,V_{E,E^c}x_{E^c}\rangle
       \\ &\ll_\epsilon \sqrt{J\gamma}\|x_E\|+\sqrt\gamma\|f_E\|.
 \end{aligned}
~~~

Combining the two inequalities gives $`\|f_E\|\ll_\epsilon\sqrt\gamma`$. Since $\gamma\ge1/(4J^3)$, the rounding error obeys the same estimate. It follows that $`\|z_E\|^2\ll_\epsilon J\gamma`$ by the operator bounds.

If $s$ primes lose the bound $-L$ when multiples are omitted, (2) and the [long-cutoff estimate (7)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs) for their sum now give

~~~math
       s^2L^2\ll_\epsilon \frac{Jt}{X}(sJ+s^2XH).
~~~

For $tJH\le c_\epsilon L^2$ the last term is absorbed. The same calculation with $s=t$ if the mean fails proves the claimed mean estimate. The [directional estimate](overlap-of-the-surviving-angular-prime-bands.md#a-directional-test-on-the-high-bands) uses only (2), this mean estimate and $\sum_I W_I\ll J$, unchanged under further restriction. This completes the proof.

The negative scalar products here use $P D$ for the first column. The proof of (1) controls the original moments directly in squared norm. It leaves open the sign of their unmodified high-frequency pairing.

## A bound with individual summands capped

The following form uses just the original $P$ and permits exceptional centers chosen **after** seeing the prime averages. Under the hypotheses on $P$ in Theorem 2, write $\mathcal P_X$ for all $b$ primes in $[X,4X]$. For $1\le n<k$ set

~~~math
   u_n=\frac1b\sum_{p\in\mathcal P_X}\frac{s_{pn}}{\sqrt{dn}},\qquad
   T_X(I)=\frac bJ\sum_{n\in I}
        \min\left\{|u_n|^2,\ \frac{L^2 n}{J d^{1-2\epsilon}}\right\}
~~~

for a subset $I$ of these centers. Call a center clean when it is divisible by none of the primes in $\mathcal P_X$. Let $T_0$ be the maximum of one and $T_X$ on all clean centers over integers $J^2/L\le X\le J^2$. Let $T_1$ be the analogous maximum over $J^2/L\le X\le J^3$ using all centers. Then

~~~math
          \boxed{\displaystyle
             H\gg_\epsilon \max\left\{\frac{L^3}{J^3},
                      \frac{L^4}{J^3 T_0},\frac{L^2}{J^2 T_1}\right\}.}  \tag{8}
~~~

To prove it, suppose $XH\le L/128$ and take all centers. We can instead take the clean centers if $`XH\le c'_\epsilon L^3/J`$ for sufficiently small $`c'_\epsilon`$, since $b\asymp X/L$ makes the mean estimate of Theorem 2 applicable. Put $Y$ equal to the centers in the chosen set $I$ where $|u_n|^2$ exceeds its cap. If $\sum_{n\in Y}n>d^{1-2\epsilon}$ then the sum in $T_X(I)$ before multiplying by $b/J$ already exceeds $L^2/J$. Otherwise Theorem 2 applies to this particular $Y$. Averaging (2) or its clean version gives

~~~math
      L\le-\sum_{n\in I\setminus Y}w_n(k)z_n u_n
             \ll_\epsilon\sqrt J\left(\sum_{n\in I\setminus Y}
                                                |u_n|^2\right)^{1/2}.
~~~

These summands are all below or at their cap. In either case $T_X(I)\gg_\epsilon XL/J^2$. The first term of (8) is the [angular degree bound (11)](prime-dilations-in-a-band-of-angular-frequencies.md#turning-localization-into-a-lower-bound-on-the-measure). Use $`X=\lfloor c''_\epsilon L^3/(JH)\rfloor`$ for the clean estimate and $`X=\lfloor c''_\epsilon L/H\rfloor`$ for the unrestricted one, with $`c''_\epsilon`$ sufficiently small. The first term ensures the upper endpoints, and a choice below the lower endpoint already gives the corresponding bound in (8). This proves (8).

Thus the sufficient estimate $T_0=o(L)$ can ignore the excess above the cap. We have no such upper bound.
