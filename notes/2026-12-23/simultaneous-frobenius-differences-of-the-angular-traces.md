# Simultaneous Frobenius differences of the angular traces

A single prime $p$ gives a difference between the angular profiles at powers $1$ and $p$. Its squared norm costs at least a constant times $p/H$ when $pH$ is small. We can use all the divisors of a composite integer at once and sum the estimates, with a gain of nearly the square root of a logarithm in the Dirichlet energy. For one minimal polynomial the [first crossing estimate (12)–(13)](#a-nearly-full-logarithm-for-a-single-polynomial) improves this to nearly a full logarithm, with the full logarithm for Salem polynomials. For an [isolated outer root (23)](#a-larger-exponent-for-an-isolated-outer-root) one can go further and obtain an exponent arbitrarily close to $7/4$. The comparison permits arbitrary cyclotomic corrections, which can depend on the original polynomial. The [cluster argument](a-full-logarithm-from-one-cluster-of-the-angular-traces.md) obtains the full logarithm in every signature. For an [isolated outer root](#a-larger-exponent-for-an-isolated-outer-root) a longer interval gives an exponent arbitrarily close to $7/4$.

## Two finite estimates

Let $P$ be the minimal polynomial of a nontorsion algebraic unit. Put

~~~math
     d=\deg P,\quad H=\ln M(P),\quad L=\max_{P(z)=0}\ln|z|,
     \quad Y=1/H,\quad X=\ln Y,\quad K_*=\min(HX/L,Y^2).
~~~

Take $H>0$ sufficiently small. For each root $z$ count either its argument in turns or its contribution to the log modulus of $P$ on the circle, using throughout the corresponding moments

~~~math
          s_n=\sum_{P(z)=0} w(z)^n,\qquad
       w(z)=z/|z|\quad\text{or}\quad w(z)=z/\max(1,|z|)^2.
~~~

Let $`u_n`$ be the power sums of any quotient of cyclotomic products, counting poles negatively, and set $`y_n=(s_n-u_n)/n`$. There is no restriction on the degrees or multiplicities of the cyclotomic factors. As in the [signed Fourier bound (1)](signed-products-and-angular-changes-between-degree-records.md#a-finite-fourier-bound-for-signed-multiplicities), the absolute values $`|y_n|`$ are $2\pi$ or $2$ times the absolute values of the positive Fourier coefficients of the corrected centered count discrepancy or logarithm, respectively.

Let $\mu$ be the Möbius function and $`\Gamma(q)=\prod_{p\mid q}(1+1/p)`$ over prime divisors. For a positive integer $q$ put

~~~math
         y^{(q)}_n=\sum_{g\mid q}\frac{\mu(g)}g y_{qn/g}.
~~~

**The individual bound.** There are absolute constants $`C,c_0>0`$ such that for $`qH\Gamma(q)\le c_0`$,

~~~math
  \boxed{\displaystyle
     \sum_{n\le N}|y^{(q)}_n|^2\gg\frac1{qH\Gamma(q)},\qquad
                          N=\left\lceil C d\ln(2d)/L\right\rceil .}   \tag{1}
~~~

All sums over indices start at one. In particular at every prime with $`(p+1)H\le c_0`$ we have simultaneously

~~~math
           \sum_{n\le N}\frac{|s_{pn}-s_n-u_{pn}+u_n|^2}{n^2}
                            \gg p/H .
~~~

Using just the cost of the two powered lists in an ordinary signed estimate would give a lower bound of order $1/(pH)$. The factor $p^2$ comes from an integral constraint surviving division by $p$.

**The simultaneous bound.** For any fixed $`0<\epsilon<1`$ we have

~~~math
  \boxed{\begin{aligned}
       \sum_{m\le YN}m|y_m|^2
        &\gg_\epsilon \frac{Y^2}{\sqrt X}\,K_*^{1-\epsilon}
        \\ &=Y^2 X^{1/2-\epsilon}
                     \min(H/L,Y^2/X)^{1-\epsilon}
         \ \ge\ Y^2 X^{1/2-\epsilon}.
  \end{aligned}}                                                     \tag{2}
~~~

The cutoff $YN$ is independent of the correction. In particular a logarithmic gain holds even when a single root accounts for all the positive log radius. The estimate is designed for unrestricted corrections. For products of records with a bound on the degree cost, the [degree-dependent energy estimate (9)](signed-products-and-angular-changes-between-degree-records.md#a-degree-factor-for-differences-of-records) can be much larger. These lower bounds do not rule out $H\to0$.

## The integral coordinates that remain after division

Write $`t_n=\sum_{P(z)=0}z^n`$. The integer Euler factorization of $`\prod_z(1-zT)`$ gives $`t_n=\sum_{k\mid n}k\lambda_k`$ with integer $`\lambda_k`$. The same is true of $`u_n`$. Using just $`t_n`$ for now define

~~~math
       f^{(q)}_n=\frac1{qn}\sum_{g\mid q}\mu(g)t_{qn/g},\qquad
       R^{(q)}_n=\frac1{qn}\sum_{g\mid q}\mu(g)(t_{qn/g}-s_{qn/g}).
~~~

The divisor sum over $g$ kills every $k\mid qn$ for which $(qn/k,q)>1$, since its coefficient includes $`\sum_{g\mid(qn/k,q)}\mu(g)`$. Consequently

~~~math
           f^{(q)}_n=\sum_{\substack{a\mid n\\(a,q)=1}}
                                  \lambda_{qn/a}/a .                 \tag{3}
~~~

Thus $y^{(q)}=F-R^{(q)}$, where $`F_n`$ has the form
$`\sum_{a\mid n,(a,q)=1}l_{n/a}/a`$ for integers $`l_k`$, by subtracting the correction from (3). Every sequence of this form satisfies

~~~math
                    |F_n|\le\sum_{\substack{a\mid n\\(a,q)=1}}
                                     \frac{|F_{n/a}|^2}{a}.          \tag{4}
~~~

Indeed write $n=bu$ with all prime divisors of $b$ dividing $q$ and $(u,q)=1$. For fixed $b$ apply the [integer Fourier inequality (2)](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality) at $u$ to the sequence $`F_{bu}`$ with exponents $`l_{bk}`$. Keeping the full power of every prime dividing $q$ in $b$ is essential here.

## A prefix valid for every correction

Write $h=qH\Gamma(q)$. Take the lists of roots $z^{q/g}$ for $g\mid q$ with $\mu(g)\ne0$, assigning them the sign $\mu(g)$. The sum of the positive log radii ignoring signs is $h$. Both choices of $w$ commute with powering. Thus the signed trace error of these lists is precisely $qR^{(q)}$.

For brevity put $R=R^{(q)}$ in this section. The [recurrence with both signs (3)](../2026-12-22/separating-rational-functions-modulo-cyclotomic-factors.md#the-recurrence-with-both-signs) and the [bound over multiples](../2026-12-22/separating-rational-functions-modulo-cyclotomic-factors.md#why-this-point-of-the-lattice-is-closest), divided by $q$, give

~~~math
 \begin{aligned}
       |R_m|&\ll \sqrt h\left(q^{-1}+\|R_{\lt m}\|_2\right),
       \\ \sup_{r\ge1}\sum_{a\le m/r}\frac{|R_{ar}|}{a}
               &\ll \sqrt h\left(q^{-1}+\|R_{\le m}\|_2\right).
 \end{aligned}                                                        \tag{5}
~~~

These estimates allow repeated roots and signs. Any cancellation between the lists only reduces their unsigned log cost.

Let $M$ be the first index with $`\|R_{\le M}\|_2\ge c/\sqrt h`$ for a small absolute $c>0$. We check that $M\le N$. The maximum radius in these lists is $e^{qL}$, attained only from $g=1$, so at least one root at that radius survives. Let $b$ count the distinct uncancelled roots. They form a union of complete conjugate sets, with $`b\le d\,2^{\omega(q)}\le dq`$, where $\omega(q)$ counts distinct prime divisors. Write $`\sigma_n`$ for their signed power sum with multiplicities. The [Vandermonde estimate (4)–(5)](signed-products-and-angular-changes-between-degree-records.md#how-long-one-must-follow-the-integer-traces) at the maximal root gives

~~~math
       e^{-C_1 b\ln(2b)}
             \le e^{-NqL}2^b e^h N^{3/2}
                      \left\|(\sigma_n/n)_{n\le N}\right\|_2 .
~~~

Indeed $N\ge b$ since $`qL\le qH<1`$. By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $Y\ll(\ln(2d))^3$ and $1/L\le dY$. Hence $q\le Y$, $\ln(2b)\ll\ln(2d)$ and $`\ln N\ll_C\ln(2d)`$. Taking $C$ large makes $`\|(\sigma_n/n)_{n\le N}\|_2`$ larger than $10dq+q/\sqrt h$. The corresponding folded or projected sequence has norm at most $`2d\,2^{\omega(q)}\le2dq`$ by the triangle inequality. Their difference is $qR$, proving the claim.

At $M$, the first bound in (5) gives $`\|R_{\le M}\|_2\le2c/\sqrt h`$ for sufficiently small $h$. Choose $c$ and then $`c_0`$ small enough that the second bound in (5) is at most $1/4$. For every integer sequence of exponents as in (4),

~~~math
       \sum_{n\le M}|F_n R_n|\le
          \sum_{r\le M}|F_r|^2\sum_{a\le M/r}\frac{|R_{ar}|}{a}
          \le \tfrac14\sum_{r\le M}|F_r|^2 .
~~~

Expanding the square gives

~~~math
            \sum_{n\le N}|F_n-R_n|^2
                        \ge c^2/h+\tfrac12\sum_{n\le M}|F_n|^2 .      \tag{6}
~~~

This proves (1) and permits arbitrary further changes of the integral coordinates within (3).

## Moving the cost out of the first modes

Set $\nu=\epsilon/8$ and put $`D_\nu(a)=\sum_{b\mid a}b^{-\nu/2}`$. Fix a large constant $A$ depending only on $\nu$, to be specified below, and take $`0<\theta<1/2`$ fixed so that $`2\theta A\le c_0`$. We use

~~~math
      \mathcal Q=\{q\in\mathbb N:\theta Y\le q\le2\theta Y,
                                      \ D_\nu(q)\le A\}.
~~~

For such $q$ the parameter $h$ is between $\theta$ and $`c_0`$ since $`\Gamma(q)\le D_\nu(q)`$. We claim, uniformly in these $q$ and in the corrections,

~~~math
                E_q=\sum_{n\le N} n^{1-\nu}|y^{(q)}_n|^2
                          \gg_\epsilon K_*^{1-\epsilon}.              \tag{7}
~~~

To see this put $`K=\lfloor K_*^{1-2\nu}\rfloor`$. We have $`K\le Y^2<N`$ for sufficiently small $H$, by the degree bound. For $n\le K$, the mean value theorem on each radial factor bounds the uncorrected error by

~~~math
       |R^{(q)}_n|
          \le 2H\Gamma(q)\exp(qnL)
          \le Y^{-1+o(1)} .                                         \tag{8}
~~~

Indeed $`qnL\le 2\theta X K_*^{-2\nu}=o(X)`$ since $`K_*\ge X`$. Let $F=y^{(q)}+R^{(q)}$ and define
$`v_n=\sum_{a\mid n,(a,q)=1,\ n/a\le K}l_{n/a}/a`$, truncating its integral exponents. Then $`v_n=F_n`$ for $n\le K$. For the part past $K$ we have

~~~math
 \begin{aligned}
      \sum_{n>K}|v_n|^2
           &\ll_\nu K^{-1+\nu}\sum_{k\le K} k|l_k|^2
            \ll_\nu K^{-1+2\nu}\sum_{k\le K} k|F_k|^2 .
 \end{aligned}                                                        \tag{9}
~~~

These are the [divisor sum bounds (8)](signed-products-and-angular-changes-between-degree-records.md#charging-low-modes-to-the-dirichlet-energy) with the sums restricted to $(a,q)=1$. In detail Cauchy–Schwarz costs at most the divisor count $`\tau(n)\ll_\nu n^\nu`$, so the coefficient of $`|l_k|^2`$ in the first bound is at most $`\sum_{a>K/k}\tau(ak)/a^2\ll_\nu kK^{-1+\nu}`$. Inverting within each fixed $b$ of (4) gives $`l_k=\sum_{a\mid k,(a,q)=1}\mu(a)F_{k/a}/a`$. The next Cauchy–Schwarz estimate costs at most $`\sum_{a\le K/u}\tau(au)/a\ll_\nu K^\nu`$ on $`u|F_u|^2`$.

Now apply (6) with $F-v$ in place of $F$, and use (8) and (9). We obtain

~~~math
 \begin{aligned}
       1&\ll \sum_{n\le N}|y^{(q)}_n-v_n|^2
        \\ &\ll_\nu K Y^{-2+o(1)}+K^{-1+\nu} E_q
                  +K^{-1+2\nu}\left(K^\nu E_q+K^2Y^{-2+o(1)}\right).
 \end{aligned}
~~~

Since $K^{1+2\nu}\le Y^{2(1-4\nu^2)}$, both terms involving $Y^{-2+o(1)}$ tend to zero. Hence $`E_q\gg_\nu K^{1-3\nu}`$, proving (7) since $(1-2\nu)(1-3\nu)>1-\epsilon$.

## Summing without a large multiplicity at one frequency

Cauchy–Schwarz on the squarefree divisors of $q$ gives

~~~math
 \begin{aligned}
     \sum_{q\in\mathcal Q}\frac{q}{2^{\omega(q)}}E_q
       &\le
        \sum_{q\in\mathcal Q}\sum_{g\mid q}\frac{q}{g^2}
                         \sum_{n\le N} n^{1-\nu}|y_{qn/g}|^2
       \\ &\ll_\nu \sum_{m\le YN} m|y_m|^2 .
 \end{aligned} \tag{10}
~~~

For the second line write $q=ag$ and $m=an$. For fixed $m$ the factor on $`m|y_m|^2`$ is at most

~~~math
  \sum_{\substack{a\mid m\\D_\nu(a)\le A}}
       (m/a)^{-\nu}\sum_{\theta Y/a\le g\le 2\theta Y/a}1/g
        \ll \sum_{\substack{a\mid m\\D_\nu(a)\le A}}(m/a)^{-\nu} .
~~~

Let $`a_0`$ be the largest divisor of $m$ in this sum and write $`n_0=m/a_0`$. The other quotients $m/a$ are at least $`n_0`$. Hence the sum on the right is at most

~~~math
       n_0^{-\nu/2}D_\nu(m)
            \le n_0^{-\nu/2}D_\nu(a_0)D_\nu(n_0)\ll_\nu1 ,
~~~

by submultiplicativity and $`D_\nu(n_0)\le\tau(n_0)\ll_\nu n_0^{\nu/2}`$. This keeps (10) uniform even at a highly divisible index.

## How many multipliers survive

We finish by showing

~~~math
              \sum_{q\in\mathcal Q}2^{-\omega(q)}
                            \gg_\nu Y/\sqrt X .                       \tag{11}
~~~

Take a fixed small $\kappa>0$. First choose a squarefree $m$ made of primes at most $Y^\kappa$, giving it weight $2^{-\omega(m)}/m$. The total weight is

~~~math
             \prod_{p\le Y^\kappa}(1+1/(2p))\gg_\kappa \sqrt X .
~~~

Indeed its square times $`\prod_{p\le Y^\kappa}(1-1/p)`$ is bounded below by a positive constant by convergence of $`\sum_p p^{-2}`$, and the inverse of the latter product includes the harmonic sum through $Y^\kappa$. After normalization the primes are independent inclusions with probabilities $1/(2p+1)$. Thus

~~~math
        \mathbb E\ln m=\sum_{p\le Y^\kappa}\frac{\ln p}{2p+1}
                      \ll \kappa X,\qquad
        \mathbb E D_\nu(m)
           =\prod_{p\le Y^\kappa}\left(1+\frac{p^{-\nu/2}}{2p+1}\right)
                      \ll_\nu1 .
~~~

The first bound follows by partial summation from the prime number theorem. Choose $`\kappa<1/3`$ small enough and $A$ sufficiently large in terms of $\nu$ so that $m\le Y^{1/3}$ and $`D_\nu(m)\le A/2`$ together retain at least half the weight by Markov's inequality.

For each retained $m$ append a prime $p$ in $[\theta Y/m,2\theta Y/m]$. The prime number theorem gives $`\gg_\theta Y/(m X)`$ choices uniformly. For sufficiently large $Y$ the appended prime exceeds $Y^{1/3}$, so $q=mp$ determines the decomposition uniquely. We have $`D_\nu(q)\le2D_\nu(m)\le A`$, and $2^{-\omega(q)}=2^{-\omega(m)}/2$. This proves (11), taking $\theta$ to depend only on $\nu$.

Combining (7), (10) and (11) proves (2). The lower bound comes from the whole interval of composite and prime multipliers. The shared Fourier modes in that interval are counted with the uniform bound in (10).

## Signed products

The same proof of (1) and (2) works for a quotient of products of minimal polynomials of nontorsion units. In this case use signed moments, let $d$ count all roots with absolute multiplicities, and let $H$ be the sum of the log measures with absolute multiplicities. Use the largest log radius $L$ on either side. It suffices that one root of maximal radius has no quotient by an opposite-side root that is a root of unity. Indeed this guarantees survival of its $q$-th power for every $q$, which is the only noncancellation condition used in the proof. The degree bound used for $1/H$ and $1/L$ follows by applying it to any one factor.

This includes products of distinct strict degree records, with one choice of powering for each record. By the [powering property in the signed product estimate](signed-products-and-angular-changes-between-degree-records.md#a-degree-factor-for-differences-of-records), two roots from different records have different degrees even after any further powering. Thus their quotient cannot be a root of unity.

## A nearly full logarithm for a single polynomial

Return to $P$ with positive root multiplicities and allow arbitrary signed cyclotomic corrections as before. Put $U=H/L$. If $1\le U\le X^{2/3}$, we have

~~~math
  \boxed{\displaystyle
     \sum_{m\le 3X/(2L)}m|y_m|^2
        \gg_\epsilon Y^2 X^{1-\epsilon}.}                             \tag{12}
~~~

For $U$ bounded above by a fixed constant we can omit $\epsilon$ with an implied constant depending on that bound. This includes Salem polynomials, for which $U=1$. For $U>X^{2/3}$ use (2) with $\epsilon=1/10$, obtaining an exponent of $-1/2+(1+2/3)(9/10)=1$ on $X$. Hence in every case

~~~math
         \sum_{m\le YN}m|y_m|^2\gg_\epsilon Y^2 X^{1-\epsilon}.        \tag{13}
~~~

The main new point of (12) is to test the integral coordinates at the first time the radial error is of constant size. This happens on a short interval well before degree-dependent estimates become necessary. An estimate for the divisor count on that interval prevents corrections at smaller indices from cheaply recreating this error.

### Locating the first crossing

Write $`r_m=(t_m-s_m)/m`$, let $`z_1,\dots,z_b`$ be all roots with $`\ln|z_i|>L/2`$, and put $`S_m=\sum_{i\le b} z_i^m`$. Then $1\le b\le 2U$, and for positive $m$,

~~~math
       |r_m|\le 2H e^{mL},\qquad
       |r_m-S_m/m|\le 2H e^{mL/2}+b/m.                               \tag{14}
~~~

The second estimate removes the ordinary powers of the $b$ selected roots and bounds their folded or projected powers by one. Both bounds use the unit norm for the sum of the negative log radii.

There is a first $J$ with $`|r_J|\ge1/8`$, and for sufficiently large $Y$ it satisfies

~~~math
                    0.9X/L\lt J\le 1.5X/L.                              \tag{15}
~~~

The lower estimate follows from (14). For the upper one choose a root $`z_*`$ of maximal modulus and put $`h_0=\lfloor 3X/(10 b L)\rfloor`$, $`w_i=(z_i/z_*)^{h_0}`$. The numbers $`w_i`$ lie in the closed unit disk, including at least one copy of $1$. For $`a_n=\sum_{i\le b}w_i^n`$ we have

~~~math
             \max_{4b\le n<5b}|a_n|\ge \exp(-C_2 b\ln(2b)).           \tag{16}
~~~

Indeed put $v=1-1/(10b^2)$. The real part of $`\sum_i(1-v w_i)^{-1}`$ is at least $10b^2$ by the term at one, while the terms of its power series through $4b-1$ contribute at most $4b^2$ in absolute value. The generating series starting at $4b$, namely $`\sum_{n\ge0}a_{4b+n} Z^n`$, has denominator $`\prod_i(1-w_i Z)`$ and numerator of degree less than $b$. Its numerator has coefficient one-norm at most $`2^b b\max_{4b\le n<5b}|a_n|`$. Evaluation at $v$ proves (16) since the denominator has modulus at least $(1-v)^b$.

For the index from (16), $`m=n h_0`$ satisfies $1.1X/L\le m\le1.5X/L$ for large $Y$. Now $b\ln(2b)=o(X)$ and $\ln m=X+o(X)$. Hence $`|S_m|/m=e^{mL}|a_n|/m`$ tends to infinity and the error in (14) tends to zero. This proves (15).

### Energy just before the crossing

Put $T=\lfloor1/L\rfloor$ and $`I=\{J-T,\ldots,J-1\}`$. Define $`v_m=S_m/J`$ for $m\in I$ and $`W=\sum_{m\in I}|v_m|^2`$. We have

~~~math
                 \max_{m\in I}|v_m|\le1,\qquad
                 W\gg T/b^2\gg Y/U .                                \tag{17}
~~~

The first statement follows from (14) and (15). For the second consider sequences $`f_k=\sum_{i\le b} c_i z_i^{-k}`$ for $k\ge0$ and arbitrary complex coefficients $`c_i`$. We claim that

~~~math
                 |f_0|^2\ll (b^2/T)\sum_{0\le k\lt T}|f_k|^2 .          \tag{18}
~~~

Here is a proof uniform in the spacings. Denote the positive definite Gram matrix of the sum on the first $u$ indices by $`G_u`$ for $u\ge b$, acting on the column of coefficients $`(c_i)`$. Distinctness of the $`z_i`$ gives positive definiteness. Let $`\ell_u`$ be the supremum of the quotient with numerator $`|f_0|^2`$ and denominator the sum on those indices, so $`\ell_u`$ is nonincreasing. Removing index zero and using the matrix determinant lemma yields

~~~math
      1-\ell_u=\left(\prod_i |z_i|^{-2}\right)
                                  \frac{\det G_{u-1}}{\det G_u}
               \qquad (u>b).
~~~

For $s=\lfloor T/2\rfloor$, we have $`G_T\le e^{C_3 b}G_s`$ in the order on quadratic forms. To check this, split indices into residue classes modulo $\lfloor s/b\rfloor$. In each class at least $b$ initial samples lie below $s$, and there are at most $8b$ samples below $T$. These samples are sums of $b$ geometric sequences with ratios of modulus at most one. As in (16), their generating series has numerator of coefficient one-norm at most $2^b b$ times the maximum of the first $b$ samples in modulus. The reciprocal of its denominator has coefficients through index $8b$ bounded by $\binom{9b}{b}$, by counting weak compositions. This gives the stated comparison by summing the squares over all classes.

Thus $`\ln(\det G_T/\det G_s)\ll b^2`$. Summing $`-\ln(1-\ell_u)`$ from $s+1$ to $T$ bounds $`(T-s)\ell_T`$ by $O(b^2+TbL)=O(b^2)$, proving (18). Apply (18) to $`f_k=S_{J-k}/J`$. We have $`|f_0|\ge 1/9`$ by (14) and (15). The factor multiplying the sum in (18) tends to zero, so deleting $k=0$ leaves squared norm $\gg T/b^2$. This proves (17).

### Divisor weights on a short exponential sum

The estimate needed is

~~~math
                  \sum_{m\in I}\tau(m)|v_m|^2
                                  \ll_\epsilon WX^{1+\epsilon}.      \tag{19}
~~~

For bounded $U$ we can omit $\epsilon$ in (19). In that case $`\sum_{m\in I}\tau(m)\le2\sum_{k\le\sqrt J}(T/k+1)\ll TX`$, and $`T\ll_U W`$. For general $U\le X^{2/3}$ we prove (19) by separating the prime factors up to $Z=X^{20}$.

Write $`m=m_0 m_1`$ with all prime factors of $`m_0`$ at most $Z$ and all prime factors of $`m_1`$ larger. The integers with $`\tau(m_0)>X^\epsilon`$ contribute negligibly in (19). Indeed for each fixed positive integer $a$,

~~~math
   \sum_{m\le J}\tau(m)\tau(m_0)^a
        \le J\prod_{p\le Z}\left(\sum_{\ell\ge0}(\ell+1)^{a+1}p^{-\ell}\right)
                  \prod_{Z\lt p\le J}(1-1/p)^{-2}
        \ll_a J(\ln Z)^{C_a} X^2.
~~~

This follows by inserting $J/m$ and applying the Mertens product estimate. Take $a>10/\epsilon$ and use $J/W\ll X b^2$, together with (17). For the remaining indices, it suffices to show

~~~math
   \sum_{\substack{q\le\sqrt J\\p\mid q\Rightarrow p>Z}}
              \ \sum_{\substack{m\in I\\q\mid m}}|v_m|^2\ll WX.     \tag{20}
~~~

Indeed at least half the divisors of $`m_1`$ are at most $\sqrt J$.

Let $e(x)=\exp(2\pi\mathrm i x)$, and define trigonometric polynomials
$`V(x)=\sum_{m\in I}v_m e(mx)`$ and $`B(x)=\sum_{m\in I}|v_m|^2e(mx)`$. With circle norms in probability measure, we have

~~~math
           \|B\|_1\le\|V\|_1^2\ll b(\ln T)^4 .                       \tag{21}
~~~

The first inequality follows by convolution with the polynomial having conjugated coefficients. To see the second let $`u_j=v_{J-T+j}`$ for $`0\le j<T`$. The matrix $`(u_{i+j})_{0\le i<s,\,0\le j<t}`$ with $s+t=T+1$ and $s,t$ as equal as possible has rank at most $b$ by the exponential representation. The same holds for $`(u_{i+j}r^{i+j})`$ for $`0<r<1`$. Thus

~~~math
      \left\|\sum_{i\lt s,\,j\lt t} u_{i+j}r^{i+j}e((i+j)x)\right\|_1
                  \le\sqrt b\sum_{i=0}^{T-1} r^{2i}.
~~~

Here $i,j$ start at zero. Indeed each unit rank-one term in a singular value decomposition costs at most one in this norm by Cauchy–Schwarz and Parseval. The sum of the singular values is bounded by $\sqrt b$ times the Frobenius norm, to which (17) applies. Integrating over $`0<r<1`$ costs $O(\sqrt b\ln T)$. For the first $\min(s,t)$ coefficients the number of pairs with $i+j=k$ is $k+1$, which cancels the integral of $r^k$. Keeping the first $\lfloor T/2\rfloor$ coefficients costs at most another $O(\ln T)$ in the norm by convolution with the corresponding geometric sum. Reversing the sequence, whose matrix still has rank at most $b$, gives the other $\lceil T/2\rceil$ coefficients at the same cost. This proves (21).

Expand the divisibility condition in (20) by additive characters modulo $q$. The zero frequencies cost at most $`W\sum_{q\le\sqrt J}1/q\ll WX`$. In the rest, each reduced fraction of denominator $d$ has $`Z<d\le\sqrt J`$ and weight at most $`\sum_{d\mid q,\,q\le\sqrt J}1/q\ll X/Z`$. These distinct fractions have spacing at least $1/J$ on the circle. For any such set $\mathcal F$ we have

~~~math
               \sum_{\theta\in\mathcal F}|B(\theta)|
                                      \ll J\|B\|_1 .
~~~

For example, reproduce $B$ by convolution with $`2F_{2J}-F_J`$ using the Fejér kernel $`F_k(x)=k^{-1}|\sum_{j=0}^{k-1}e(jx)|^2`$. This kernel combination has coefficients one through frequency $J$ in both directions and absolute value $`O(J/(1+J^2\mathop{\mathrm{dist}}(x,\mathbb Z)^2))`$. Its absolute values sum to $O(J)$ on every translate of $\mathcal F$. By (21) the nonzero frequencies therefore cost

~~~math
        O\!\left((X/Z)J b(\ln T)^4\right)=o(W),
~~~

using $J/W\ll X b^2$ and $b\le2X^{2/3}$. This proves (20) and (19).

### Testing the integral coordinates

For $m\in I$ the quantity $`\sum_{a\mid m}\mu(a)(y_{m/a}+r_{m/a})/a`$ is integral by inversion of (3) at $q=1$. The terms involving $`r_{m/a}`$ for $a>1$ together cost $O(XY^{-1/4})$ by (14) and (15). As $`|r_m|<1/8`$, its distance from the nearest integer equals $`|r_m|`$. Therefore

~~~math
      |v_m|\le |r_m|+O(Y^{-1/4})
              \le \sum_{a\mid m}\frac{|y_{m/a}|}{a}+O(XY^{-1/4}).
~~~

Multiply by $`|v_m|`$ and sum. The errors are $o(W)$ by (17). By Cauchy–Schwarz,

~~~math
  W^2\ll\left(\sum_{k\le J} k|y_k|^2\right)
      \sum_{k\le J} k\left(
              \sum_{\substack{m\in I\\ k\mid m}} |v_m|/m\right)^2 .
~~~

For each $k$ the inner sum has at most $1+T/k$ terms. A second Cauchy–Schwarz bound shows that the last factor satisfies

~~~math
   \sum_{k\le J} k\left(\sum_{\substack{m\in I\\ k\mid m}} |v_m|/m\right)^2
    \ll J^{-2}\sum_{m\in I}|v_m|^2
                    \left(\sum_{k\mid m}k+T\tau(m)\right)
       \ll_\epsilon \frac{WX^\epsilon}{J}.                            \tag{22}
~~~

Indeed $`\sum_{k\mid m}k\ll m\ln\ln(3m)`$ by splitting the Euler product at $\ln(3m)$, using the Mertens estimate below that point and the bound $\omega(m)\ll\ln(3m)$ above it. The remaining term is bounded by (19), since $J\asymp TX$. For bounded $U$ one may omit $\epsilon$ in (22), using instead $`\sum_{m\in I}\sum_{k\mid m} k/m\le\sum_{a\le J}(T/a+1)/a\ll T`$ and $`T\ll_U W`$.

Thus the corrected energy is $`\gg_\epsilon WJ X^{-\epsilon}\gg_\epsilon Y^2 X^{1-\epsilon}`$, as claimed. In the bounded case the same argument gives $`\gg_U Y^2 X`$. These estimates force a cost below a cutoff determined solely by $H$ and $L$ in (12). They do not supply a positive lower bound on $H$.

## A larger exponent for an isolated outer root

For a Salem polynomial one can move a little beyond the first crossing and obtain a larger lower bound. More generally take a signed product as above with just one distinct root $`z_*`$ of log radius $L$ and suppose for some fixed $`0<\delta\le1`$ that

~~~math
          \ln|z_i|\le (1-\delta)L\quad(z_i\ne z_*),\qquad
                               H\le L^{1-\delta/4}.
~~~

Put $D=1/L$, $B=\ln D$, $\eta=\delta/8$ and $M=(1+2\eta)DB$. Then for every fixed $\epsilon>0$ and sufficiently large $D$,

~~~math
   \boxed{\displaystyle
         \sum_{m\le M}m|y_m|^2
                    \gg_{\delta,\epsilon} D^2 B^{7/4-\epsilon}.}     \tag{23}
~~~

This includes Salem polynomials with $\delta=1$, $D=1/H$. We still permit either Fourier profile and arbitrary cyclotomic corrections. The proof uses the integral coordinates at indices with relatively few small prime factors.

### Sampling the distance from integers

Let $I=[(1+\eta)DB,M]$ and let $a$ be the absolute multiplicity of $`z_*`$. It is a real root by uniqueness, and $1\le a\le H/L\le D^{\delta/4}$. Put

~~~math
        F(t)=a e^{t/D}/t,\qquad
        S=\{m\in I\cap\mathbb N:\mathop{\mathrm{dist}}(F(m),\mathbb Z)
                                                   \ge1/4\}.
~~~

Write $`r_m=(t_m-s_m)/m`$ with signed traces. The proof of (14) gives
$`|r_m-(\pm F(m))|\le 2H e^{(1-\delta)m/D}+a/m=o(1)`$ for $m\in I$, with a sign depending on $m$. Indeed $-1+\delta/4+(1-\delta)(1+2\eta)\le-\delta/2$. Also $`\sum_{b\mid m,\,b>1}|r_{m/b}|/b\ll B H e^{M/(2D)}=o(1)`$. Thus inversion at $q=1$ just as in (22) gives

~~~math
                     \sum_{k\mid m}\frac{k}{m}|y_k|\ge1/8
                                \qquad (m\in S).                     \tag{24}
~~~

Uniformly for $1\le q\le D^{1/8}$,

~~~math
     \#\{m\in S:q\mid m\}
       =\frac{|I|}{2q}+O_\delta\left(\frac{M}{q}D^{-\eta}\right),     \tag{25}
~~~

where $`|I|`$ denotes interval length. Indeed $F$ is increasing and convex there, with minimum derivative $`\gg_\delta D^{\eta-1}/B`$ and $F(M)\ll D^{1/2}$. The continuous preimage in $I$ of the middle halves of unit intervals has length $`|I|/2+O_\delta(BD^{1-\eta})`$. This follows by changing variables to $F(t)$ and integrating a periodic function of mean zero against the decreasing derivative of the inverse, using a bounded primitive. Counting multiples of $q$ in these intervals after division of their lengths by $q$ adds error $O(1+F(M))$, proving (25).

### A weight on the sampled indices

Put $Z=D^{1/(\ln B)^2}$ and $`\rho(m)=2^{-\#\{p\le Z:p\mid m\}}`$, counting primes. Then

~~~math
                         \sum_{m\in S}\rho(m)\gg_\delta M B^{-1/2}.   \tag{26}
~~~

To see this expand the product of $`1-\mathbf1_{p\mid m}/2`$ over $p\le Z$ through the first odd order $l\ge20\ln B$. The truncated sum is a lower bound by the Bonferroni inequalities, or by independently selecting each prime with probability $1/2$ and estimating the probability that none of the selected primes divides $m$. Every product in this expansion is at most $Z^l\le D^{1/8}$ for large $D$. Apply (25). The errors sum to $`O_\delta(MD^{-\eta}\prod_{p\le Z}(1+1/(2p)))=o(M/B)`$ by Mertens' estimate. The omitted main terms have total absolute value at most

~~~math
         M\sum_{j>l}\frac{(\sum_{p\le Z}1/(2p))^j}{j!}=o(M/B),
~~~

since the prime sum is at most $\ln B$ for large $D$. The full main term is $`|I|\prod_{p\le Z}(1-1/(2p))/2\gg_\delta M/\sqrt B`$, proving (26).

### Bounding the cost of the test

For $`0<\gamma<1`$ fixed, define $`f(n)=\gamma^{\#\{p\le Z:p\mid n,\ p\nmid k\}}`$ for some integer $1\le k\le M$. Uniformly for $1\le A\le M$ we have

~~~math
       \sum_{n\le A} f(n)
                 \ll_\gamma A(\ln B)^{C_\gamma}
                                      (\ln(2A))^{\gamma-1}.          \tag{27}
~~~

In fact multiplying the sum by $\ln(2A)$ and separating $\ln n$ from $\ln(2A/n)$ costs at most

~~~math
      O(A)+\sum_{m\le A} f(m)
                      \sum_{p^j\le A/m} j\ln p
                 \ll A\sum_{m\le A} f(m)/m .
~~~

Here we used multiplicativity at the exact power of each prime, $f\le1$, and the prime number theorem for the inner sum including powers. The Euler product for the harmonic sum is bounded by

~~~math
       C_\gamma \ln(2A)\big(\ln(2\min(A,Z))\big)^{\gamma-1}
                             \prod_{p\mid k}(1-1/p)^{-1}.
~~~

This follows from the Mertens product estimate using the first-order term of each local factor. The last product is $O(\ln B)$ by the argument in (22), and $\ln(2A)/\ln(2\min(A,Z))\ll(\ln B)^2$. This proves (27).

Multiply (24) by $\rho(m)$ and sum over $S$. By (26) and Cauchy–Schwarz,

~~~math
    \frac{M^2}{B}\ll_\delta \left(\sum_{k\le M}k|y_k|^2\right)
            \sum_{k\le M}\frac{k}{M^2}
                      \left(\sum_{b\le M/k}\rho(kb)\right)^2 .
~~~

Use (27) with $\gamma=1/2$ for the function $\rho(kb)/\rho(k)$ of $b$. The last factor satisfies

~~~math
     \sum_{k\le M}\frac{k}{M^2}\left(\sum_{b\le M/k}\rho(kb)\right)^2
     \ll (\ln B)^C\sum_{k\le M}\frac{\rho(k)^2}{k\ln(2M/k)}
                    \ll (\ln B)^{C'} B^{-3/4}.
~~~

Indeed group $k$ in $`2^j\le k<2^{j+1}`$ for $`0\le j\le J_0=\lfloor\log_2 M\rfloor`$. Applying (27) to $\rho^2$ with $\gamma=1/4$ and excluded integer one bounds the sum apart from powers of $\ln B$ by
$`\sum_{j=0}^{J_0}(1+j)^{-3/4}/(1+J_0-j)\ll B^{-3/4}\ln B`$, by splitting at the midpoint. Since $M\asymp DB$, this proves (23) after absorbing the powers of $\ln B$ into $B^\epsilon$.

This estimate needs separation of the largest radius. It gives a cost for the corrected angular profile and leaves the uniform lower bound on the log measure open.
