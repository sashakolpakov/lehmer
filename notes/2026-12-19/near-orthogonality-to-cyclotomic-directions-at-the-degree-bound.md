# Near orthogonality to cyclotomic directions at the degree bound

At the usual degree scale, the angular vector of the original polynomial has vanishing projection onto every sufficiently small family of cyclotomic directions. The estimate allows **all orders through $`\sqrt d\,\ln d/\ln\ln d`$ simultaneously**. The family can also be chosen after the polynomial and the primes have been inspected. Deleting these directions from both sides of a Frobenius pairing preserves its negative sign and order of magnitude.

This is an orthogonal projection with a long Poisson weight. The directions are the vectors of Ramanujan sums across the frequencies. Deleting these directions and deleting individual frequency indices are different operations.

## The two estimates

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ of sufficiently large degree $d$. Write

~~~math
   H=\ln M(P),\qquad J=\ln d,\qquad L=\ln J,\qquad
   H_*=\max(H,J^{-3}),\qquad K=d^8 .
~~~

Assume $H\le1$ and that the powers $\alpha^s$ have degree $d$ through $s\le J^3$. In particular it suffices that distinct conjugates of $\alpha$ have no torsion quotients, as at the [strict degree records](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record).

For a root $z$ of $P$ put $x_z=z$ inside the closed disk and $x_z=1/\bar z$ outside. Let $s_n=\sum_z x_z^n$, and let $c_q(n)$ denote the sum of the $`n`$th powers of all primitive $`q`$th roots of unity. Use real vectors on $n\ge1$,

~~~math
      v_i(n)=\frac{e^{-n/(2K)}s_{in}}{\sqrt{dn}},\qquad
      r_q(n)=\frac{e^{-n/(2K)}c_q(n)}{\sqrt{\varphi(q)n}},\qquad
      U_q=\langle v_1,r_q\rangle .
~~~

**Theorem 1.** There is an absolute constant $C$ such that

~~~math
   \boxed{\displaystyle
       \sum_{q\ge1}\left(|U_q|-C\sqrt{\frac{\varphi(q)}d}\sqrt{JH_*}\right)_+^2
                         \ll J\sqrt{JH_*}.}                           \tag{1}
~~~

For any finite set $I$ of orders write $D=\sum_{q\in I}\varphi(q)$, and let $\Pi_I$ be orthogonal projection onto the span of their $r_q$. For $D\le dJ^2$,

~~~math
      \boxed{\displaystyle
             \|\Pi_I v_1\|_2^2\ll \sqrt{JH_*}+D H_*/d .}               \tag{2}
~~~

In particular if $H=O((L/J)^3)$, the sum in (1) is $O(L^{3/2})$ and the right hand side of (2) is $O(L^{3/2}/J)$ whenever $D\le dJ^2/L^{3/2}$.

**Theorem 2.** Either $H\gg L^4/J^3$ or the following holds simultaneously for every $I$ with $D\le dJ^2/L^2$ and every prime $p$ with $J\le p\le J^3$, $pH\le L/4$. Writing $R_I=1-\Pi_I$,

~~~math
         \boxed{\displaystyle
                  \langle R_I v_1,R_I v_p\rangle\le-L/2 .}            \tag{3}
~~~

We can take every order through $`\lfloor\sqrt d\,J/L\rfloor`$ since $\varphi(q)\le q$. More generally, at $H=o(L^4/J^3)$ the change in these scalar products is $o(L)$. Already one exceptional projection would therefore yield a gain over the usual $(L/J)^3$ scale. We prove this alternative and leave open the exclusion of the simultaneous negative pairings.

## A weighted version of the stride recursion

For finite nonnegative real coefficients $b_q$ put

~~~math
       A(n)=\sum_q b_q c_q(n),\qquad
       m=\sum_q b_q\varphi(q),\qquad Y=\sum_q b_q^2\varphi(q),
       \qquad
       F_s(A)=-\sum_{n\ge1}\frac{e^{-sn/K}s_{sn}A(n)}n .
~~~

The coefficients may have arbitrary support. We prove

~~~math
   |F_1(A)|\ll
           \sqrt{d J Y\sqrt{JH_*}}+m\sqrt{JH_*}.                      \tag{4}
~~~

The proof uses the [composite stride recursion (7)–(9)](averaging-all-strides-to-bound-the-cyclotomic-correction.md#correcting-a-composite-stride) with real weights. We give the pairing estimates and recursion here.

For $|w|\le1$ and $u>0$,

~~~math
           -\ln|1-e^{-u}w|\le-\ln|1-w|+u/2 .
~~~

Indeed $|1-e^{-u}w|^2\ge e^{-u}|1-w|^2$. Also

~~~math
             |z-y|\le\max(1,|z|)\max(1,|y|)
                                      |1-\bar x_z x_y|
~~~

by folding the two points into the disk. After Poisson smoothing, the log kernel is the absolutely convergent series with terms $`e^{-un}\mathop{\mathrm{Re}}(w^n)/n`$. Consequently a pairing of the folded moments of two coprime monic integral polynomials of degrees $d_1,d_2$ and log measures $H_1,H_2$ with these weights is at most

~~~math
            d_1 H_2+d_2 H_1-\ln|\mathrm{Res}|+u d_1d_2/2 .           \tag{5}
~~~

For a squarefree polynomial paired with itself use the same calculation over distinct roots, replacing the resultant by the discriminant. The diagonal costs at most $-\ln(1-e^{-u})$ per root.

Put $`R=\sqrt{J/H_*}`$, so $R\le J^2$. For $1\le s\le R^{5/4}$ the polynomial of the powered roots is irreducible of degree $d$ and log measure $sH$. Distinct powers give coprime polynomials by their different heights. By (5) applied to individual cyclotomic factors,

~~~math
                       -F_s(A)\le 2sH_* m .                           \tag{6}
~~~

To bound $F_s$ from above after averaging introduce the vectors

~~~math
        x_s(n)=\frac{e^{-(s-1/2)n/K}s_{sn}}{\sqrt n},\qquad
        y_A(n)=\frac{e^{-n/(2K)}A(n)}{\sqrt n}.
~~~

Then $F_s(A)=-\langle x_s,y_A\rangle$. The diagonal calculation and (5) yield

~~~math
 \begin{aligned}
   \|x_s\|^2&\ll dJ,\qquad
   \langle x_s,x_t\rangle\le 2d(s+t)H_*\quad(s\ne t),
   \\ \|y_A\|^2&\ll JY+m^2/K .
 \end{aligned}
~~~

Indeed $`sH\le R^{5/4}H_*\le J^{5/8}`$. For the last bound use nonnegativity of the coefficients and the nonzero integral resultants and discriminants of the cyclotomic polynomials. For any set $\mathcal I$ of $r$ indices at most $U\le R^{5/4}$, Cauchy–Schwarz gives

~~~math
     \frac1r\sum_{i\in\mathcal I} F_i(A)
       \le O\left(\sqrt{d J Y (J/r+UH_*)}+m H_*\right).                \tag{7}
~~~

The contribution from $m/\sqrt K$ is absorbed since $\sqrt{dJ/K}=o(J^{-3})$.

For a prime $p$ write $`A'_p`$ for the weights $b_{pq}$ at order $q$. Its mass and square sum satisfy $`m'_p\le m/(p-1)`$ and $`Y'_p\le Y/(p-1)`$ by the totient formula. Given an integer $a\ge1$, the sequence

~~~math
                a\,\mathbf 1_{a\mid n}A(n)+\sum_{p\mid a}p\,\mathbf 1_{p\mid n}A'_p(n)-A(n)
~~~

is a nonnegative combination of cyclotomic moment sequences, with mass $O(am)$. Indeed the first term is the moment sequence of all $`a`$th roots of the weighted points. It covers each point of order coprime to $a$ at its original weight. For each other order $q$, choose a prime $p\mid\gcd(q,a)$. The term for $p$ covers every point of order $q$ by taking the $`p`$th roots of the primitive points of order $q/p$. All weights are constant on each primitive orbit. Thus (6) gives

~~~math
        F_s(A)\le F_{sa}(A)+\sum_{p\mid a} F_{sp}(A'_p)+O(samH_*)
                        \qquad(sa\le R^{5/4}).                       \tag{8}
~~~

For $R_s=R/s^{4/5}$ define

~~~math
       B_s(A)=\sqrt{d J Y (J/R_s+sR_sH_*)}+m s R_sH_* .
~~~

We have $R_s\ge1$, $sR_s\le R^{5/4}$ and, for $p\le R_s$,

~~~math
              B_{sp}(A'_p)\le C_0 p^{-1/10}B_s(A)
~~~

with an absolute $C_0$. In the first term under the square root the factor is at most $p^{4/5}/(p-1)$ and in the second at most $p^{1/5}/(p-1)$. The latter bound also applies to the mass term.

Fix a sufficiently large constant $P_0$ and the product $M$ of all primes up to $P_0$. We prove $F_s(A)\le C_1 B_s(A)$ by descending induction on $s$. For $R_s\le M^2$ use (7) at the single index $s$. Otherwise average (8) over $1\le a\le R_s$, $a\equiv1\bmod M$. There are at least $R_s/(2M)$ choices. Each prime $P_0<p\le\sqrt{R_s}$ divides the chosen $a$ with probability at most $1/p+2M/R_s\le3/p$, and there is at most one larger prime divisor. Therefore

~~~math
          C_0\,\mathbb E_a\sum_{p\mid a}p^{-1/10}
             \le C_0\left(3\sum_{j>P_0}j^{-11/10}+M^{-1/10}\right)
             \le 1/2 .
~~~

The average of $F_{sa}$ is bounded above by $O_M(B_s(A))$ by (7). The average sum of the corrections is at most $C_1 B_s(A)/2$ by induction. Taking $C_1$ large enough proves the claim. At $s=1$ we have $`J/R=RH_*=\sqrt{JH_*}`$. Combining with (6) proves (4).

To derive (1), take any finitely supported real vector $u$. Apply (4) with $`b_q=(u_q)_+/\sqrt{\varphi(q)}`$ and then with the negative part. Divide by $\sqrt d$. This gives

~~~math
 \left|\sum_q u_q U_q\right|
   \le C\sqrt{J\sqrt{JH_*}}\,\|u\|_2
          + C\sqrt{JH_*/d}\sum_q|u_q|\sqrt{\varphi(q)} .
~~~

On a finite set of indices take $u_q$ equal to the positive part in (1) times the sign of $U_q$. Subtract the second term on the right and then exhaust the positive integers. This proves (1).

## A lower bound for the Gram matrix

For $D\le dJ^2$ we claim

~~~math
             \left\|\sum_{q\in I} u_q r_q\right\|^2
                                \gg J\sum_{q\in I}|u_q|^2             \tag{9}
~~~

for all real coefficients. Split into individual roots of unity $\zeta$ of the indicated orders and give each point of order $q$ the coefficient $a_\zeta=u_q/\sqrt{\varphi(q)}$. There are $D$ points with $\sum_\zeta |a_\zeta|^2=\sum_q|u_q|^2$.

Retain in the squared norm only the nonnegative weight

~~~math
                  \frac{e^{-n/K}-e^{-n/K_0}}n,\qquad K_0=d^6.
~~~

The diagonal of the resulting quadratic form on points is

~~~math
             \ln\frac{1-e^{-1/K_0}}{1-e^{-1/K}}=2J+o(1).
~~~

All orders are at most $2D^2$, since $\varphi(q)\ge\sqrt{q/2}$ by the prime-power formula. Two distinct points therefore have distance $\gg D^{-4}$. Their entry in the real quadratic form is

~~~math
             \ln\left|\frac{1-e^{-1/K_0}\bar\zeta\eta}
                               {1-e^{-1/K}\bar\zeta\eta}\right|
                       =O(D^4/K_0).
~~~

The absolute row sums off the diagonal are $O(D^5/K_0)=o(1)$. This proves (9). In particular the long cutoff separates the directions even above the square root of the degree.

By (1), $`\sum_{q\in I} U_q^2\ll J\sqrt{JH_*}+D JH_*/d`$. Apply (9) and duality on the span to obtain (2).

## The surviving Frobenius pairing

For $J\le p\le J^3$ prime with $pH\le L/4$, the polynomial of the $`p`$th powers is congruent to $P$ modulo $p$ by Frobenius. Its resultant with $P$ is nonzero by distinct heights and divisible by $p^d$, by taking the norm at $\alpha$. Thus (5) gives

~~~math
       \langle v_1,v_p\rangle
          \le (1+p)H+d/(2K)-\ln p\le -3L/4+O(1).
~~~

Also $`\|v_p\|^2\ll J`$ by the diagonal estimate. For every $D\le dJ^2/L^2$ the loss in this pairing under projection is at most

~~~math
 \begin{aligned}
 \left|\langle\Pi_I v_1,\Pi_I v_p\rangle\right|
     &\ll \sqrt J\left((JH_*)^{1/4}+\sqrt{D H_*/d}\right)
     \\ &\ll (J^3H_*)^{1/4}+\sqrt{J^3H_*}/L .
 \end{aligned}
~~~

For $H\le c L^4/J^3$ with $c$ sufficiently small this is at most $L/8$, proving (3) for large $d$. For $H=o(L^4/J^3)$ it is $o(L)$.

In particular, for any nonempty collection $\mathcal P$ of the primes tested in (3), the surviving mean satisfies

~~~math
       \left\|R_I\left(\frac1{|\mathcal P|}\sum_{p\in\mathcal P}v_p\right)\right\|^2
                          \gg L^2/J
~~~

in the second alternative, by Cauchy–Schwarz and $`\|v_1\|^2\ll J`$. An upper bound $o(L^2/J)$ on such a surviving mean would give the indicated gain in the degree estimate. The bounds here still allow joint alignment away from all the chosen cyclotomic directions. They do not establish a degree-independent gap.
