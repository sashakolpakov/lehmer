# Resultants of neighboring records in the first collision series

We bound a part of the [first collision series](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#one-alphabet-and-two-lengths) by comparing each selected polynomial to the preceding degree record. There is no upper bound assumed on the fraction of injective columns. The comparison uses **ordinary nonzero integer resultants**. A separate estimate counts the effects of exceptionally close roots.

## A summable error with no cutoff on the ranks

At the maximizing input of index $k$, let $P$ be the monic polynomial supplied by the [first collision argument](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#why-the-first-collision-recovers-the-rank-exactly). Its degree is $`d=r_k`$, and $`c_k=d/(k-d)`$. Use sufficiently large indices. For $Q$ choose a polynomial of least positive log measure among nontorsion units of degree less than $d$, taking the least possible degree $f$ at that measure. If no such unit exists, use $Q=P$. The result allows any choices at ties. Both polynomials are reduced, meaning no quotient of distinct roots is a root of unity, by [norm descent at a strict record](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices).

The selected log measure is at most $0.34$. For $d>2$ the golden ratio gives a competitor below one in log measure for the previous minimum. Fix a sufficiently large absolute integer $`a_0`$. For any integer $`a\ge a_0`$, take the uniform distribution on **coprime** pairs

~~~math
         U\le u<2U,\quad V\le v<2V,\qquad U=af,\quad V=ad .
~~~

Write $`P_v,Q_u`$ for the polynomials on the $`v`$th and $`u`$th powers of the respective roots. Define

~~~math
 \begin{aligned}
       R_{uv}&=\ln|\mathop{\mathrm{Res}}(P_v,Q_u)|,
       \\ B_{uv}&=\sum_{P(z)=Q(y)=0}\max(v\ln|z|,u\ln|y|),
       \\ G_{uv}&=\sum_{\ell\ \mathrm{prime}}(\ln\ell)
                    \deg\gcd(P_v\bmod\ell,Q_u\bmod\ell).
 \end{aligned}
~~~

Thus $`B_{uv}`$ uses just the absolute values of the conjugates. With $`H_P=\ln M(P)`$ and $`H_Q=\ln M(Q)`$,

~~~math
     0\le G_{uv}\le R_{uv},\qquad
     adf\max(H_P,H_Q)\le B_{uv}\le 2adf(H_P+H_Q).                  \tag{1}
~~~

Indeed the degrees of the roots are preserved under powering. Different degrees rule out a common root, and for $P=Q$ the positive heights at distinct powers do so. The modular gcd degree gives a lower bound on the valuation of the resultant by the rank deficiency of the Sylvester matrix. The bounds for $`B_{uv}`$ follow by summing first in either root list, using the unit norm.

**Theorem.** At any fixed $`a\ge a_0`$,

~~~math
   \boxed{\displaystyle
   \sum_k\frac{c_k}{k}\,
          \mathbb E\left(\frac{R_{uv}}{B_{uv}}-1\right)_+<\infty.}    \tag{2}
~~~

In particular the same holds with $`G_{uv}`$. At the slowly growing choice

~~~math
     a=a_0+\left\lceil(\ln\ln(3d))^{1/2+\epsilon}\right\rceil,
                 \qquad \epsilon>0,
~~~

we have the two-sided estimate

~~~math
   \boxed{\displaystyle
   \sum_{k\ge A}\frac{c_k}{k}\,
         \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|
                   \ll_\epsilon (\ln\ln A)^{-2\epsilon}.}           \tag{3}
~~~

Both results also hold on the dyadic indices $k=2^t$ with weights $`r_k/k`$ in place of $`c_k/k`$, with the same tail convention $k\ge A$.

For example, for **any** fixed $`a\ge a_0`$ and $\eta>0$, the indices at which at least an $\eta$ fraction of exponent pairs satisfy $`G_{uv}\ge\eta df`$ have a convergent first collision series. Indeed if the full series diverges, $`H_P\to0`$ and $d\to\infty$ by the [measured maximum (6)–(8)](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#the-function-measured-by-the-last-missing-residue). The previous minimum $`H_Q`$ then tends to zero too. Hence $`B_{uv}=o(df)`$ at fixed $a$, and (2) gives the assertion. Similarly (3) rules out a divergent contribution from indices where a fixed fraction of ordinary log resultants differ by a fixed relative amount from the radial sum. The estimates do not exclude divergence on the remaining indices.

## The estimate for one pair of polynomials

In fact suppose only that $P,Q$ are reduced monic irreducible polynomials of nontorsion units with $`2\le f<d`$ or $P=Q$, and both log measures are at most one. For $`a_0\le a\le d`$ we prove

~~~math
 \begin{aligned}
   \mathbb E\left(\frac{R_{uv}}{B_{uv}}-1\right)_+ &\ll d^{-1/5},
   \\ \mathbb E\left|\frac{R_{uv}}{B_{uv}}-1\right|&\ll d^{-1/5}+a^{-2}.
 \end{aligned}                                                       \tag{4}
~~~

The term $a^{-2}$ comes from at most $df$ exceptional pairs of exponents. For bounded $d$ in (2)–(3) any finitely many extra choices of $a$ are harmless by boundedness of the measures and finiteness of the polynomials. The number of available pairs is $\gg UV$. In fact the number with a common divisor greater than one is at most

~~~math
 \sum_{j=2}^{2U}(U/j+1)(V/j+1)
     \le (\pi^2/6-1)UV+O(V\ln(2U))
~~~

since $V\ge U$.

We first compare the radial sum with a truncated logarithm at

~~~math
       x_{uv}(z,y)=\frac{|z^v-y^u|}{\max(|z|^v,|y|^u)},\qquad
       \delta=d^{-100},\qquad
       S_{uv}=B_{uv}+\sum_{z,y}\ln\max(x_{uv}(z,y),\delta).
~~~

We will show

~~~math
      \mathbb E |S_{uv}-B_{uv}|\le \sqrt{df}\,d^{o(1)}.               \tag{5}
~~~

Then we bound the loss $`S_{uv}-R_{uv}`$ by counting how often a pair of roots can require truncation at different pairs of exponents.

## The angular estimate

For a root list $F$ let $`r_z=\ln|z|`$ and $`\theta_z=\arg z`$. Put

~~~math
    A_j(F,G)=\sum_{z\in F,\ y\in G}
             e^{-j|r_z-r_y|}\cos(j(\theta_z-\theta_y)),\qquad
    A_j(F)=A_j(F,F).
~~~

These are Gram pairings by the [positive kernel for log distances](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#a-positive-kernel-for-the-log-distances). For $F=P,Q$ or the singleton $`\{1\}`$ the same reference, (6), gives

~~~math
         \sum_{j\ge1}\frac{e^{-\rho j}}j A_j(F)
                               \ll (\deg F)\ln d
          \quad (d^{-301}\le\rho\le d^{-1}).
~~~

Here each polynomial has a nonzero integer discriminant, since its roots are distinct. The radial part of that kernel is positive semidefinite and can be dropped. For the singleton use degree one.

Take $\rho=d^{-300}$, and write

~~~math
   E_F(m)=\sum_{m\mid j}\frac{e^{-\rho j}}j A_j(F),\qquad
   \sum_{m\ge1} E_F(m)\le(\deg F)d^{o(1)} .                          \tag{6}
~~~

In fact the sum inserts the divisor count $\tau(j)$. For each $b>0$ one has $`\tau(j)\ll_b j^b`$ by bounding $v+1\le p^{bv}$ for all sufficiently large primes $p$, and using a constant per smaller prime. Absorb $j^b$ by changing $\rho$ to $\rho/2$ at cost $`O_b(\rho^{-b})`$ and take $b$ arbitrarily small.

For $`|w|\le1`$ and $`0<\gamma<1`$,

~~~math
     \ln|1-e^{-\gamma^2}w|-\gamma
          \le \ln\max(|1-w|,\gamma)
          \le \ln|1-e^{-2\gamma}w|+\gamma .                           \tag{7}
~~~

The lower estimate uses the triangle inequality. For the upper estimate $`e^\gamma|1-e^{-2\gamma}w|`$ is at least both $`|1-w|`$ and $2\sinh\gamma$. Take $w$ with modulus $`e^{-|v r_z-u r_y|}`$ and argument $`v\theta_z-u\theta_y`$. Then $`|1-w|=x_{uv}(z,y)`$. Expand each bounding logarithm at $\gamma=\delta$ in its absolutely convergent series. For $\beta=\delta^2,2\delta$, Cauchy–Schwarz gives

~~~math
  \left|\sum_{j\ge1}\frac{e^{-\beta j}}j A_j(P_v,Q_u)\right|
             \le \sqrt{v E_P(v)\,u E_Q(u)} ,
~~~

because $`A_j(P_v)=A_{jv}(P)`$ and $\beta\ge\rho\max(u,v)$. Average over the pairs, enlarging the nonnegative bound to all choices from the two intervals. A further Cauchy–Schwarz and (6) give

~~~math
 \mathbb E |S_{uv}-B_{uv}|
      \ll df\delta+
         \sqrt{\left(\sum_v E_P(v)\right)\left(\sum_u E_Q(u)\right)} ,
~~~

proving (5).

We will use a second consequence at a single return to one. For $F=P,Q$ and $1\le J\le 8UV$,

~~~math
  \sum_{z\in F}\ln_+\frac{d^{-80}}{|z^J-1|}
                 \ll JH_F+\sqrt{J\deg F}\,\ln d .                    \tag{8}
~~~

Indeed the ordinary log resultant with $T-1$ is nonnegative. Truncating the normalized distance at $\gamma=d^{-80}$ increases it by at least the left side. The truncated log resultant is at most the radial sum $`JH_F`$ plus $`O(\gamma\deg F+\sqrt{J E_F(J)\ln d})`$ by (7) and the same angular estimate with the singleton $`\{1\}`$. Here $J\le8d^4$ ensures $2\gamma\ge\rho J$. Use $`E_F(J)\ll(\deg F)\ln d`$.

## Two different exponent pairs force a common denominator

For every fixed $z,y$ mark **one** exponent pair maximizing

~~~math
                      L_{uv}(z,y)=\ln_+\frac{\delta}{x_{uv}(z,y)}
~~~

if the maximum is positive. Write $\mathcal B$ for the union of all marked pairs. It has size at most $df$. We bound the sum of all losses after omitting each root pair's own marked pair.

Suppose $(u,v)$ gives positive loss and differs from the pair $(u',v')$ marked for $z,y$. Put $`D=|vu'-v'u|`$. This is nonzero by coprimality and $D\le4UV$. Then

~~~math
             |z^D-1|+|y^D-1|\ll (U+V)x_{uv}(z,y).                      \tag{9}
~~~

Indeed $z^v/y^u$ and $z^{v'}/y^{u'}$ are within $`2x_{uv}(z,y)`$ of one. Raise them to $u',u$ respectively and divide. The analogous calculation with $v',v$ eliminates $z$. All the errors before exponentiation are at most $2d^{-100}$, and the powers are at most $2d^2$, so passing to either inverse preserves the indicated bound.

For each root $z$ on the first side, (9) places $`\theta_z/(2\pi)`$ within $O(d^{-98})$ of a rational of denominator dividing $D$. All such rationals from **every** occurrence of that root agree modulo one, since distinct ones of denominator at most $4UV\le4d^4$ have circular distance at least $(4d^4)^{-2}$. Denote the common reduced denominator by $`J_z`$. Likewise write $`J_y`$ for a root on the other side. Use only roots occurring in at least one such comparison. In particular both denominators divide $D$. Also

~~~math
             |z^{J_z}-1|+|y^{J_y}-1|\ll (U+V)x_{uv}(z,y).
~~~

For example $`|D r_z|`$ and the error in $`D\theta_z`$ from the corresponding multiple of $2\pi$ are bounded by the right side of (9). Multiplication by $`J_z/D`$ keeps the angle reference an integral multiple of $2\pi$ and only decreases the errors.

Write $`T_z=\ln_+(d^{-80}/|z^{J_z}-1|)`$ and define $`T_y`$ likewise. Each unmarked positive loss for this pair of roots is at most $`\min(T_z,T_y)`$ by the last estimate. Its determinant $D$ is a multiple of $`\mathop{\mathrm{lcm}}(J_z,J_y)`$. For each **signed** determinant there are at most two possible pairs $(u,v)$, since two solutions differ by an integer multiple of the primitive pair $(u',v')$. Thus there are $`O(UV/\mathop{\mathrm{lcm}}(J_z,J_y))`$ unmarked positive losses for this root pair.

## Summing the return losses

Define

~~~math
     a_J=\sum_{J_z=J}\sqrt{T_z/J},\qquad
     b_J=\sum_{J_y=J}\sqrt{T_y/J}.
~~~

The mean over the exponent pairs of the unmarked losses, summed over the roots, is at most an absolute constant times

~~~math
    \sum_{z,y}\frac{\min(T_z,T_y)}{\mathop{\mathrm{lcm}}(J_z,J_y)}
          \le \sum_{J,K\le 4UV} a_J b_K\frac{\gcd(J,K)}{\sqrt{JK}} .
~~~

By (8) and Cauchy–Schwarz,

~~~math
              \sum_J a_J^2\ll d^{3/2}\ln d,\qquad
              \sum_J b_J^2\ll f^{3/2}\ln d.
~~~

Indeed each squared sum is at most the number of roots in the class times $`O(H_F+\sqrt{\deg F/J}\ln d)`$ for that class.

The gcd matrix displayed above has Euclidean operator norm $d^{o(1)}$. For $N=4UV$ and any real $`a_J`$, use $`\gcd(J,K)=\sum_{q\mid J,\ q\mid K}\varphi(q)`$ to write its quadratic form as

~~~math
       \sum_{q\le N}\varphi(q)
           \left(\sum_{m\le N/q}\frac{a_{qm}}{\sqrt{qm}}\right)^2
           \le (1+\ln N)\sum_{J\le N}\tau(J)a_J^2 .
~~~

Here $\varphi$ is Euler's totient. Use the same divisor bound as in (6). Thus the expected total unmarked loss is at most

~~~math
                            (df)^{3/4}d^{o(1)} .                      \tag{10}
~~~

Since $`0\le R_{uv}\le S_{uv}`$, (5) already bounds the positive excess $`R_{uv}-B_{uv}`$. Outside $\mathcal B$, estimates (5) and (10) bound the mean absolute difference, with the indicator of that complement inserted and no renormalization. By (1) and the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) we have $`B_{uv}\ge adf\,d^{-o(1)}`$. Division therefore gives $O(d^{-1/5})$ in each case. Finally the relative shortfall is at most one everywhere by integrality, and $`|\mathcal B|/(UV)\le a^{-2}`$. This proves (4).

## Summation on the first collision indices

The [first collision theorem (1)–(2)](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#one-alphabet-and-two-lengths) gives partial sums $O(\ln\ln M)$ up to $k=M$ for the weights $`c_k/k`$. The dyadic weights obey the same bound by the forward comparison with $W(2k)/W(k)$ there. On $d\le\sqrt k$, the weights are at most $2k^{-3/2}$ in the first sum and $k^{-1/2}$ on the dyadic indices. The normalized errors in (4) are bounded throughout. On $d>\sqrt k$ the first error in (4) is $O(k^{-1/10})$, and at the varying choice of $a$ its second error is $`O_\epsilon((\ln\ln k)^{-1-2\epsilon})`$. Split the tail into blocks $`2^j\ln\ln A\le\ln\ln k<2^{j+1}\ln\ln A`$. On each block the sum of weights is $O(2^j\ln\ln A)$, so the desired bounds follow by geometric summation. No estimate on the individual ranks beyond the first collision theorem was used.
