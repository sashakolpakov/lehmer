# The first negative cumulant and the zeros of the binary collision series

The logarithm of a generating function for ordinary binary collisions starts with strictly positive coefficients. We locate the first sign change, including its constant, from a count of near-maximal frequencies. The proof controls every coefficient before the transition. It also locates the first complex zeros of the generating function at an additive scale. For the uniform exponent problem, it suffices to bound the negative part of [a single cumulant at the full width](#a-one-sided-bound-at-the-full-width) by any fixed exponential.

## One binary distribution

Let $p$ be prime, $n=\lceil\log_2 p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Use any $w\le n$ and any $`I\subseteq\{0,\ldots,w-1\}`$ of size $m\ge w^\delta$ for fixed $0<\delta\le1$. We take $w\to\infty$ uniformly over these choices. With independent fair bits $b_i$ let

~~~math
   W=\sum_{i\in I} b_i x^i\pmod p .
~~~

Write $\mu_0=1$ and use independent copies to form

~~~math
   \mu_j=\Pr(W_1+\cdots+W_j=W'_1+\cdots+W'_j),\qquad
   G(z)=\sum_{j\ge0}\mu_j\frac{z^j}{j!},\qquad
   \kappa_j=j![z^j]\log G(z)\quad(j\ge1).
~~~

All these coefficients are rational. For example, compute the signed ones in order by

~~~math
      \kappa_j=\mu_j-\sum_{a=1}^{j-1}
               \binom{j-1}{a-1}\kappa_a\mu_{j-a}.
~~~

Put

~~~math
 \begin{aligned}
   D&=-\ln\Pr_\xi\left(\left|\sum_{i\in I}e^{2\pi i \xi x^i/p}\right|
                                                            \ge m-1\right),
       \qquad \xi\ \text{uniform in }\mathbb F_p,
   \\ \eta&=\frac{\ln\ln m}{\ln m},\qquad
   J_0=\min\{j\ge1:\kappa_j\le0\},\qquad
   J_-=\min\{j\ge1:\kappa_j<0\}.
 \end{aligned}
~~~

**Theorem.** Both indices exist for all sufficiently large $m$, and

~~~math
    \boxed{\displaystyle
         J_-\ln 2=D(1+O_\delta(\eta)),\qquad
         0\le J_--J_0\le1 .}                                         \tag{1}
~~~

All coefficients from $J_-$ through $\lfloor1.9D\rfloor$ are strictly negative. In particular at $w=m=\lfloor\log_2 n\rfloor$ the [original uniform positive exponent](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) is equivalent to strict positivity of **every** $\kappa_j$ up to $cm$ for some absolute $c>0$ and all sufficiently large eligible inputs. The supremum of those $c$ is the optimal frequency exponent divided by $\ln 2$. The unconditional range here includes $j\ll m/(\ln m)^3$ with a sufficiently small absolute constant. We have no uniform linear range.

Let $\beta>0$ solve $G(\beta)=2$. The solution exists and is unique since $\mu_j\ge 1/p$ for $j\ge1$. We also prove

~~~math
    \boxed{\displaystyle
      \beta=D(1+O_\delta(\eta)),\qquad
      G(\beta+z)=1+e^z+O_{\delta,R}(\eta)
                           \quad (|z|\le R).}                          \tag{2}
~~~

Here $R$ is arbitrary and fixed. There are no zeros in $|z|\le\beta$. For every fixed integer $k$ there is a simple zero

~~~math
                    \beta+(2k+1)\pi i+O_{\delta,k}(\eta).
~~~

In particular the convergence radius of $\log G$ is $\beta+O_\delta(\eta)$. The [macroscopic count](#the-zero-count-on-larger-scales) below gives the limiting zero density on the entire vertical line after rescaling.

## The frequencies that contribute to large moments

With $\xi$ as above define

~~~math
       X=\prod_{i\in I}\cos^2(\pi\xi x^i/p),
       \qquad F=\sum_{i\in I}\sin^2(\pi\xi x^i/p).
~~~

Fourier inversion gives $\mu_j=\mathbb E X^j$ and $G(z)=\mathbb E e^{zX}$. In particular $\kappa_j$ are the cumulants of $X$. We use $1-F\le X\le e^{-F}$.

Let $\Lambda$ be the lattice of integer relations on the powers in $I$. As in [the comparison with the entire digit support](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md) set

~~~math
       v=\tfrac12\ln m,\qquad
       B=\min_{M\subseteq\Lambda}
               ((m-\mathop{\rm rank}M)v+\ln\det M),
~~~

using covolumes in the real spans. Equations (1) and (3) of that comparison give

~~~math
      D=B(1+O_\delta(\eta)),\qquad
      m/(\ln m)^3\ll_\delta B\le mv .                                 \tag{3}
~~~

Set $q=m^{-1000}$, $Q=\Pr(X>q)$, $`Q_*=\Pr(X\ge1-1/\ln m)`$. We need

~~~math
           e^{-B-O_\delta(\eta B)}\le Q_*\le Q
                                      \le e^{-B+O_\delta(\eta B)}.   \tag{4}
~~~

Indeed $X>q$ forces $F<1000\ln m$. Write $\Gamma=\Lambda^\vee$. The nearest representatives of the phase vectors in $\Gamma$ have squared norm at most $F/4$, by $`|\sin\pi t|\ge2\|t\|_{\mathbb R/\mathbb Z}`$. Thus with $T=\sqrt m/(\ln m)^5$, the [dual Gaussian estimate (4)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-gaussian-upper-bound-on-the-dual-lattice) gives

~~~math
     Q\le e^{250\pi T^2\ln m}\frac1p\sum_{y\in\Gamma} e^{-\pi T^2\|y\|^2}
                     \le \exp(-B+O_\delta(\eta B)).
~~~

Here the change from $v$ to $v-6\ln\ln m$ loses at most $6B\ln\ln m/v$, since the intercepts are nonnegative, and $T^2\ln m=o(\eta B)$ by (3).

For the opposite estimate take a minimizing $M$ of codimension $k\le B/v$. The lattice $\Gamma\cap M^\perp$ has determinant $\det M/p$ as in the same comparison. If $k=0$ use the zero frequency. Otherwise a translate of the ball of radius $1/(2\pi\sqrt{\ln m})$ in this span contains at least its volume divided by that determinant many lattice points, by averaging. Subtract one of these points from the others and itself. The differences give distinct frequencies since their pairwise distances are less than one. Each has $F\le1/\ln m$. The inscribed cube gives

~~~math
     -\ln Q_*\le\ln\det M+\tfrac k2\ln k+O(k\ln\ln m)
                   \le B+O(\eta B),
~~~

as claimed.

Let $r$ be the largest size of a subset of the sites with all binary sums distinct. We also use $r\ln2\le2B$ and $B\ll r\ln m$. Indeed all the steps belong to the signed span of such a maximal subset. The digit sums with digits from $0$ to $\lceil\sqrt m\rceil-1$ therefore have at most $(1+2m\lceil\sqrt m\rceil)^r$ values and at least $2^r$. Apply the support part of the same comparison. In particular $r\gg_\delta m/(\ln m)^4$.

## Positivity at small orders

There is a short argument directly in any finite abelian group. The probability measure tilted by $X/\mu_1$ has mean cosine at least $1/2$ on each step. To see this write $X=Y(1+C)/2$, with $C$ the cosine on that step and $Y$ the product on all the other sites. Then

~~~math
       \mathbb E X(C-1/2)=
             \tfrac14\mathbb E Y(C+\cos(2\theta))\ge0,
                        \qquad C=\cos\theta,
~~~

by nonnegativity of the Fourier coefficients of $Y$.

On a dissociated subset of size $r$ the product $\prod_i(1+C_i/4)$ has mean one, by expansion and the absence of signed relations there. Take logarithms and use $\ln(1+t)\ge t-t^2$ for $|t|\le1/4$. Under the tilted measure the mean logarithm of this product is at least $r/16$. By Jensen applied first to the product divided by the density, then to the density itself, we get

~~~math
   \frac r{16}\le \mathbb E\frac X{\mu_1}\ln\frac X{\mu_1}
                    \le\ln\frac{\mu_2}{\mu_1^2}.
~~~

Log convexity of the moments shows that $\mu_a\mu_b/\mu_{a+b}$ decreases in each positive integer argument. Thus every merger of two positive parts gains at least a factor $e^{r/16}$ in the moment. In the log expansion

~~~math
     |\kappa_j-\mu_j|\le
          \mu_j \sum_{\ell=2}^j \ell^{j-1} e^{-(\ell-1)r/16}.
~~~

Indeed $\ell!$ times a Stirling number of the second kind counts the surjections onto the $\ell$ labelled parts, at most $\ell^j$. Since $\ln\ell\le\ell-1$, all $j\le r/32$ have $\kappa_j>0$ for large $r$.

## Two terms suffice through the first sign change

Work throughout $r/32\le j\le2B$. Put

~~~math
    H(z)=\mathbb E[(e^{zX}-1)1_{\{X>q\}}],\qquad
    R(z)=\mathbb E[(e^{zX}-1)1_{\{X\le q\}}].
~~~

Thus $G=1+H+R$. For independent copies $X_a$ define

~~~math
   U_{\ell,j}=\mathbb E\left[(X_1+\cdots+X_\ell)^j
                                      1_{\{\min_a X_a>q\}}\right],
       \qquad A_j=U_{1,j},\qquad C_j=U_{2,j}.
~~~

The main estimate is

~~~math
      \kappa_j=A_j-\tfrac12 C_j+O(m^{-5})(A_j+C_j).                  \tag{5}
~~~

For $\ell=1,2$ use the bounds

~~~math
   Q_*^\ell\left(\ell(1-1/\ln m)\right)^j
               \le U_{\ell,j}\le Q^\ell \ell^j .
~~~

By (4) they give

~~~math
    \ln U_{\ell,j}=j\ln\ell-\ell B+O_\delta(\eta B),\qquad
    d_\ell=(Q^\ell/U_{\ell,j})^{1/j}\le m^{o(1)}.                     \tag{6}
~~~

For the second inequality we used $B/j\ll\ln m$.

We detail the coefficient errors because discarding a small part of a moment need not preserve the sign of its cumulant. Write $[f]_j=j![z^j]f(z)$. A term with $\ell\ge1$ factors of $H$ and $s\ge1$ factors of $R$ has

~~~math
        [H^\ell R^s]_j
             \le\sum_{a=s}^j\binom ja(sq)^a U_{\ell,j-a}.
~~~

All series in this inequality have nonnegative coefficients. For $\ell=1,2$ Hölder gives $U_{\ell,j-a}\le U_{\ell,j}d_\ell^a$. For $\ell\ge3$ use $U_{\ell,j-a}\le Q^\ell\ell^j$ instead. Since $\binom ja\le(ej/a)^a$, the sum divided by the respective bound $U_{\ell,j}$ or $Q^\ell\ell^j$ is at most

~~~math
          \sum_{a=s}^j(ej q\max(1,d_1,d_2))^a .
~~~

Only $\ell+s\le j$ contributes. The placement factor $\binom{\ell+s}s$ is at most $j^s$, so summing over $s\ge1$ costs $O(m^{-10})$ times that same bound. The terms with $\ell=0$ contribute at most $j(jq)^j$. This is $o(m^{-5} A_j)$ since (3) and the digit support bound give $B\le2r\ln m$ eventually, hence $B/j\le64\ln m$, while $q=m^{-1000}$.

For the terms with $\ell\ge3$, including those with $s=0$, we have

~~~math
          \sum_{\ell=3}^j Q^\ell\ell^j=o(m^{-5}C_j).
~~~

In fact $\ln(\ell/2)\le(\ell-2)\ln(3/2)$ and $2\ln(3/2)<1$, so by (4) and (6) the ratio of the $\ell$-th term to $C_j$ is at most $e^{-c(\ell-2)B}$ for an absolute $c>0$. Finally $[H]_j=A_j$ and $[H^2]_j=C_j-2QA_j$. Combining these bounds in the expansion of $\log(1+H+R)$ proves (5).

By (6),

~~~math
         \ln\frac{C_j}{2A_j}= j\ln2-B+O_\delta(\eta B).
~~~

Thus the sign is fixed except within $O_\delta(\eta B)$ of $B/\ln 2$. Inside this window the ratio $C_j/(2A_j)$ increases by a factor $2+O_\delta(\eta)$ at every step. Indeed for $\ell=1,2$, Hölder and (6) give

~~~math
     \ell\ge\frac{U_{\ell,j+1}}{U_{\ell,j}}
                    \ge (U_{\ell,j}/Q^\ell)^{1/j}
                    \ge\ell(1-O_\delta(\eta))
                      \qquad(B\le j\le 2B).
~~~

Consequently as soon as $\kappa_j\le0$ in the window, (5) forces all subsequent signs through $\lfloor2B\rfloor$ to be strictly negative. Together with small-order positivity and (3) this proves (1).

## Additive location of the first zeros

For $t\ge0$,

~~~math
       Q_* e^{t(1-1/\ln m)}\le G(t)\le e^{tq}+Q e^t .
~~~

Evaluating these bounds at $B(1\pm C_\delta\eta)$ with large enough $C_\delta$ and using (4) proves $\beta=B(1+O_\delta(\eta))$. At $\beta$ the contribution of $X\le q$ is $1+O(Q+\beta q)$, so that of $X>q$ is also $1+O(Q+\beta q)$. Moreover for some sufficiently large fixed $L_\delta$,

~~~math
     \mathbb E[e^{\beta X}1_{\{q\lt X<1-L_\delta\eta\}}]
                       \le Q e^{\beta(1-L_\delta\eta)}
                       \le e^{-\eta B}.
~~~

Thus at $\beta+z$, for bounded $z$, the low part changes by $O_R(q)$, and on $X\ge1-L_\delta\eta$ the factor $e^{zX}$ equals $e^z+O_{\delta,R}(\eta)$. This proves (2). Rouché's theorem on a circle of radius a sufficiently large constant times $\eta$ around each specified simple zero of $1+e^z$ proves the zero approximation. On $|z|\le\beta$ the triangle inequality gives $|G(z)-1|\le1$, with equality possible only at $\beta$ because every positive-order Taylor coefficient is strictly positive. This proves the zero exclusion and the assertion on the convergence radius.

This also gives a one-sided bound with additive precision for the sign change. For $j=\beta/\ln2+O(1)$ we have $A_j\le(1+o(1))e^{-\beta}$ because $X^j\le e^{-\beta(1-X)}$ and the tilted mass above $q$ is $1+o(1)$. On the event that both copies are at least $1-L_\delta\eta$,

~~~math
      \left(\frac{X_1+X_2}2\right)^j
                    \ge e^{-\beta(2-X_1-X_2)}
~~~

for large $m$, since $j/(2\beta)\to1/(2\ln2)<1$. Integrating gives $C_j\ge(1-o(1))2^j e^{-2\beta}$. Thus for every fixed $\epsilon>0$, (5) at $j=\lceil1+\beta/\ln2+\epsilon\rceil$ gives

~~~math
                   J_-\le\left\lceil1+\frac{\beta}{\ln2}
                                              +\epsilon\right\rceil
~~~

eventually.

## The zero count on larger scales

In fact for **any** sequence $s=s_m\to\infty$ and every compactly supported continuous function $f$ on $\mathbb C$,

~~~math
      \boxed{\displaystyle
         \frac1s\sum_{G(\zeta)=0} f\left(\frac{\zeta-\beta}{s}\right)
                    \longrightarrow\frac1{2\pi}\int_\mathbb R f(iy)\,dy .}
                                                                         \tag{7}
~~~

Zeros are counted with multiplicity. Thus the disk of radius $s$ about $\beta$ contains $(1+o(1))s/\pi$ zeros. Taking $s=D$ puts the line at real part one in the original coordinates divided by $D$.

Here is a proof using the disk mean inequality. Set

~~~math
    u(z)=s^{-1}\ln|G(\beta+sz)|,\qquad h(z)=\max(0,\Re z),
                 \qquad v(z)=h(z)+s^{-1}\ln2-u(z).
~~~

Since $0\le X\le1$ and $G(\beta)=2$, $v\ge0$. For each fixed real $t$ we have $v(t)\to0$. For $t>0$ use only $X\ge1-L_\delta\eta$ in the integral, and for $t<0$ use only $X\le q$. Their respective weights at $\beta$ tend to one by the preceding estimates.

On either open half-plane $v$ is superharmonic. Every compact subset of one of these half-planes lies in a disk contained there and centered on the real axis, by taking the center sufficiently far from zero. The mean inequality therefore gives $\int_K v\to0$ on every such compact set $K$.

To handle the remaining strip $|\Re z|\le a$, $|\Im z|\le R$, fix $0<a<1$ and divide it into $O_R(1/a)$ rectangles of height at most $a$. For each rectangle choose a point $z_0$ within $a/4$ of its center shifted right by $2a$ with $v(z_0)=o(1)$, possible by the preceding integral estimate at fixed $a$. The disk of radius $5a$ about $z_0$ covers the rectangle. The subharmonic mean inequality for $u$ and the Lipschitz bound for $h$ show that the mean of $v$ there is at most $v(z_0)+5a$. Hence the limsup of the integral of $v$ over the strip is $O_R(a^2)$. Letting $a$ decrease to zero proves $u\to h$ locally in $L^1$.

Taking distributional Laplacians gives (7) first for smooth tests. Indeed $\Delta\ln|z|=2\pi\delta_0$ and the log modulus of a nonvanishing holomorphic function is harmonic, while $\Delta h$ is length measure on the imaginary axis. Smooth majorants on compact sets then bound the local masses, giving the assertion for continuous tests by approximation. The boundary circle in the disk count has zero limiting mass.


## One coefficient at one prescribed fraction

The search for the first sign is avoidable. Here take $w=m=\lfloor\log_2 n\rfloor$ and the full initial interval. Then **the following are equivalent**.

1. There is a uniform positive exponent, meaning $D\ge c_0m$ for some $c_0>0$ at all sufficiently large primes and all multipliers of order at least $n$.
2. For some integer $t\ge3$, with $j=\lfloor m/2^t\rfloor$, the single rational inequality $`\kappa_j\ge-2^{\lfloor j/6\rfloor}\mu_j`$ holds on a density-one set of primes for every multiplier of order in $(\sqrt p,(p-1)/2]$.

In fact if the first assertion fails, for **every** fixed $0<c<1/4$ the same inequality with $j=\lfloor cm\rfloor$ fails for some multiplier in this interval on a positive lower proportion of primes in each sufficiently large dyadic interval. We force the chosen index strictly inside the first negative interval. No assertion about later sign changes is required.

The forward implication follows from (1) by taking $2^{-t}<c_0/\ln2$. For the converse we give the details of the change of multiplier.

### From failure to a unit of prescribed measure

Suppose $D/m\to0$ along a sequence. By (3), $B=o(m)$. An optimizer $M$ for $B$ has rank $a=m-o(m)$ and $\ln\det M=o(m)$. By the [common factor argument](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-lower-bound-needed-for-the-error-terms), every row of $M$ vanishes at a common nontorsion algebraic number $\alpha$. In detail, multiply a basis matrix on the left by the adjugate of a nonsingular $a$-column minor. The new entries are bounded by $\det M$ by the minors formula. A primitive irreducible factor of the first new row vanishing at $x$ modulo $p$ divides every new row, since each resultant is divisible by $p$ but has log magnitude $O(m^2\ln m)=o(\ln p)$ if nonzero. It cannot be cyclotomic by the order bound, as in that argument. Inverting the row transformation proves the claim. The [outer factor estimate](a-discrete-stam-inequality-for-one-bit-prediction.md#entropy-of-the-polynomial-reading) now gives

~~~math
       0\lt H(\alpha)\le a^{-1}\ln\det M=o(1),
~~~

where $H$ denotes the log Mahler measure of the primitive minimal polynomial. Thus $\alpha$ is a unit eventually, since the leading and constant coefficients have absolute value at most $e^{H(\alpha)}<2$.

Replace each class of conjugates with root-of-unity quotients by the product in that class. The classes have equal size by transitivity, so the products are a single conjugacy orbit with no root-of-unity quotient between distinct products. Their common log Mahler measure is unchanged, since all members of each class have the same modulus. This is the [class product argument](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md). Now taking a positive integer power multiplies the log measure by exactly that integer since the conjugates stay distinct. For each fixed $0<c<1/4$, start with log measure sufficiently small and take a power to get a fixed unit with

~~~math
                     0.55c\le H\le0.56c .
~~~

### The resulting negative sign

Let $P$ be the minimal polynomial of this fixed unit. The [order interval argument](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) with a square root adjoined gives a positive lower proportion of primes in each sufficiently large dyadic interval having a root $x$ of $P$ in the required order range. Indeed the extension degree over the unit field is at most two and $2H<1$.

At all these roots $B/m\to H$. For the upper estimate, the [recurrence box estimate (1)](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#how-a-failed-exponent-gives-a-fixed-polynomial) gives $D\le mH+O_P(\ln m)$, and we use (3). Conversely in any optimizing lattice of positive rank, transform its basis as above, now with entries at most $e^{mv}$. Taking resultants with the fixed $P$ again forces divisibility by $P$. The outer factor estimate yields $B\ge(m-a)v+aH\ge mH$ for large $m$, which also holds for rank zero.

Put $j=\lfloor cm\rfloor$. Eventually $B<j<2B$, so (5) and (6) apply. Also $\mu_j=A_j+O(q^j)=A_j(1+o(1))$. Hence

~~~math
        \ln\frac{C_j}{2A_j}
            = j\ln2-B+o(m)
            \ge j(\ln2-0.56-o(1)).
~~~

Since $\ln2-0.56>(\ln2)/6$, (5) gives $\kappa_j<-2^{\lfloor j/6\rfloor}\mu_j$, as required. This proves the reduction. A proof of the stated one-coefficient inequality at any one of the indicated fractions remains open.

## A one-sided bound at the full width

One can remove the choice of a fraction, the normalization by $\mu_j$, and the need to know any numerical constant in advance. Keep $m=\lfloor\log_2 n\rfloor$ and the full interval. Write $`H_*`$ for the infimum of the log Mahler measures of all nontorsion algebraic units.

**Theorem.** The uniform positive exponent is equivalent to the existence of **any finite $C\ge1$** such that

~~~math
                          \boxed{\kappa_m\ge-C^m}                       \tag{8}
~~~

for all multipliers of order in $(\sqrt p,(p-1)/2]$ on a density-one set of primes. There is a quantitative implication in each direction.

* If $`H_*>0`$, then uniformly over all multipliers of order at least $n$, $`\limsup |\kappa_m|^{1/m}\le 1/(e H_*)`$.
* If (8) holds as stated, then $`H_*\ge 1/(15e^{6/5} C)`$.

The second bound uses only the four fixed powers $3,4,6,12$ of a unit after the class product reduction. To handle cancellations between positive and negative terms we arrange a strictly dominant term of even index in the logarithm.

### An estimate for the individual terms of the logarithm

For $j=\lfloor cm\rfloor$ with any fixed $c>0$ write

~~~math
      \kappa_j=\sum_{\ell=1}^j(-1)^{\ell-1} L_{\ell,j},\qquad
      L_{\ell,j}=\frac1\ell[(G-1)^\ell]_j\ge0.
~~~

We continue to use the high and low parts $H(z),R(z)$ and cutoff $q=m^{-1000}$ from (5). In the next estimates $a$ denotes the number of high factors in a product. For $1\le a\le j$,

~~~math
   [H^a]_j\le a^j Q^a,\qquad
   \sum_{b=1}^{j-a}\binom{a+b}b [H^aR^b]_j
                                    \le O_c(m^{-10})a^j Q^a.           \tag{9}
~~~

Indeed in the mixed coefficient estimate preceding (5) use $U_{a,j-i}\le Q^a a^j$ at every $i\ge b$. The same binomial bound and placement count work since $j=O_c(m)$. All terms with $a=0$ together cost at most $j(jq)^j$.

For a fixed unit of log measure $h>0$ and its eligible reductions as above we have $B/m\to h$ and $\ln Q=-hm+o(m)$. We claim that for each fixed $a\ge1$,

~~~math
   \frac1m\ln[H^a]_j\longrightarrow c\ln a-ha,\qquad
   \sum_{b=1}^{j-a}\binom{a+b}b [H^aR^b]_j=o([H^a]_j).                 \tag{10}
~~~

To see the first estimate directly, restrict the $a$ independent copies to $X_i\ge1-1/\ln m$. The number of maps of the $j$ labels onto the $a$ factors is at least $a^j-a(a-1)^j$. Thus

~~~math
       [H^a]_j\ge Q_*^a(1-1/\ln m)^j (a^j-a(a-1)^j).
~~~

For the relative error, $`[H^a]_j=(1+o(1))U_{a,j}`$ since omitting any factor in the expansion of the power costs at most $a(a-1)^jQ^a$, exponentially smaller by (4). Hölder gives $U_{a,j-i}\le U_{a,j}(Q^a/U_{a,j})^{i/j}$ as in (6). Here $(Q^a/U_{a,j})^{1/j}=O_{a,c,h}(1)$ by the lower bound just proved. Substituting this in the proof of (9) gives the second part of (10).

Suppose the function $a\mapsto c\ln a-ha$ on positive integers has a unique maximum at $k$. Then

~~~math
    \boxed{\displaystyle
        \kappa_j=\frac{(-1)^{k-1}}{k}[H^k]_j(1+o(1)),\qquad
        |\kappa_j|^{1/j}\longrightarrow k e^{-kh/c}.}                  \tag{11}
~~~

Indeed (10) treats every bounded set of indices. For the rest, (9) bounds each contribution grouped by $a$ by $2\exp(m(c\ln a-ha/2))$ for large $m$. Beyond a fixed threshold this exponent divided by $m$ is at least one below the maximum, since it tends to minus infinity with $a$. Summing at most $j$ terms is harmless, and $j(jq)^j$ is smaller still. This proves (11) without any assumption on the sign of the discarded terms.

### From a positive exponent to the full-width bound

The preceding fixed-unit and common factor arguments give equivalence of $`H_*>0`$ and the uniform positive exponent. Indeed failure of the exponent gave units of log measure tending to zero, and each fixed unit of log measure $0<h<1/2$ gives reductions with $D/m\to h$ in the order interval.

There is a finite unconditional estimate too. Let $H_{m-1}$ be the least log measure of a nontorsion unit of degree at most $m-1$. Then $B\ge mH_{m-1}$ uniformly for large $m$. To see this use the common factor argument for every optimizer of positive rank $a$, now allowing entries up to $e^{mv}$ after the adjugate operation. The same resultant bound $O(m^2\ln m)=o(\ln p)$ applies. The common nontorsion factor has degree at most $m-1$. Its log measure is at least $H_{m-1}$ even for a nonunit, since in this case it is at least $\ln2$ and the unit with polynomial $T^2-T-1$ has log measure below $\ln2$. Thus $B\ge(m-a)v+aH_{m-1}\ge mH_{m-1}$, also true at rank zero.

By (4), $Q\le e^{-\tau m}$ with $\tau=(1-C_1\eta)H_{m-1}$ for a sufficiently large absolute $C_1$ and all large $m$. At $j=m$, (9) gives

~~~math
       |\kappa_m|\le m(mq)^m+2\sum_{a=1}^m(ae^{-\tau a})^m
                    \le m(mq)^m+2m(e\tau)^{-m}.
~~~

Taking $`m`$th roots and using the [degree bound in the proof of (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md) gives

~~~math
       \boxed{\displaystyle
          |\kappa_m|^{1/m}\le\frac{1+O(\eta)}{eH_{m-1}}
                       \ll\left(\frac{\ln m}{\ln\ln m}\right)^3.}
~~~

Since $`H_{m-1}\ge H_*`$, this also proves the claimed upper estimate and (8) for a sufficiently large finite constant whenever $`H_*>0`$.

### Four powers suffice in the converse

Suppose (8) holds and consider any nontorsion unit of log measure $0<h_0<1/24$. Apply the class product reduction and put $N=1/h_0$. Among the five points $0,N/24,2N/24,3N/24,4N/24$ modulo one, two are within circular distance $1/5$. Thus some $`d\in\{1,2,3,4\}`$ has $`\|dN/24\|_{\mathbb R/\mathbb Z}\le1/5`$. Take the power $b=12/d$ of the reduced unit. Its log measure $h=bh_0$ satisfies

~~~math
              h<1/2,\qquad |1/h-k|\le 2/5
                         \quad\text{for some even integer } k\ge2 .
~~~

For this $k$,

~~~math
    \ln(1+1/k)<\frac1{k+2/5}\le h\le\frac1{k-2/5}
                                      <\ln(k/(k-1)).
~~~

Indeed the integral of $1/t$ on $[k,k+1]$ is strictly less than the trapezoid bound $(1/k+1/(k+1))/2\le1/(k+2/5)$ for $k\ge2$. On $[k-1,k]$ it exceeds $1/(k-1/2)$ by convexity. Hence $k$ uniquely maximizes $\ln a-ha$ on the positive integers.

Apply the order interval argument to this fixed powered unit. The positive proportion of primes supplying a marked root meets the density-one set in (8) at arbitrarily large primes. Equation (11) at $c=1$ has negative sign and forces

~~~math
             C\ge k e^{-kh}\ge\frac{1}{15e^{6/5}h_0}.
~~~

Indeed $k\ge N/12-2/5\ge N/15$ and $kh\le1+2h/5\le6/5$. For $h_0\ge1/24$ the implied bound on $h_0$ is automatic since $C\ge1$. This proves the quantitative converse.

### Quantitative form of the fraction test

Suppose the earlier inequality $\kappa_j\ge-2^{\lfloor j/6\rfloor}\mu_j$ holds at $j=\lfloor cm\rfloor$ with fixed $0<c<1/4$ in the same order interval on a density-one set. Then

~~~math
                        H_*\ge\frac{5\ln2}{18}c .
~~~

In fact put $u=\ln(3/2)$ and $v_0=(5/6)\ln2$. Any fixed reduced unit of log measure $h$ with $u<h/c<v_0$ gives a contradiction. It has $h<1/2$, and at its marked reductions (11) has unique maximum at $k=2$. Also $\mu_j^{1/j}\to e^{-h/c}$ by (10) at $a=1$ since the low part contributes at most $q^j$. Hence $(-\kappa_j/\mu_j)^{1/j}\to2e^{-h/c}>2^{1/6}$.

Finally the intervals $(u/b,v_0/b)$ for integers $b\ge3$ cover $(0,v_0/3)$, since $4u<3v_0$ makes each consecutive pair overlap. A unit of smaller log measure than $cv_0/3$ would therefore give a forbidden unit by class products followed by taking a power. This proves the claim.

The direct bound from counting labelled partitions is $|\kappa_m|\le\sum_{\ell=1}^m\ell^{m-1}\le m^m$. The degree estimate above reduces the $`m`$th root to a power of a logarithm. What remains is to bound that root by a constant for the negative part alone.

## Recovering the exact gap from negative coefficients alone

We can recover the **uncapped value** of $`H_*`$ using ordinary binary words at the original bit length. This time take $m=w=n$ at primes of bit length $n$. For each allowed pair compute the same $\kappa_j$ from these $n$ bits. Write $u_+=\max(u,0)$ and put

~~~math
      T_n=\max_{\substack{2^{n-1}\lt p<2^n,\ p\ {\rm prime}
                     \\ \sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2
                          \\ n\le j\le2n}}
                 \frac n j\,(-\kappa_j(p,x))_+^{1/j} .
~~~

Use zero if the list is empty. Then

~~~math
                      \boxed{\lim_{n\to\infty} T_n
                              =\frac1{e H_*}}                         \tag{12}
~~~

with infinity allowed. One can replace the order interval in the maximum by all orders at least $n$. One can also delete any density-zero set of primes. The normalization by $n/j$ lets us place a single even term at the continuous maximum of the coefficient estimate.

For the upper bound assume $`H_*>0`$. By the [cycle estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) we have $`B\ge nH_*`$, using $`H_*<\ln(6/5)<(\ln2)/3`$ from the [degree-ten example](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#equality-of-the-admissible-exponents). Thus for any fixed $`0<\tau<H_*`$ we have $Q\le e^{-\tau n}$ eventually by (4). With $q=n^{-1000}$ the proof of (9) is uniform in $n\le j\le2n$ and gives

~~~math
         |\kappa_j|\le j(jq)^j+2\sum_{a=1}^j a^j e^{-\tau n a}
                    \le j(jq)^j+2j\left(\frac{j}{e\tau n}\right)^j .
~~~

The last step maximizes over positive real $a$. This gives the required upper limit by letting $\tau$ increase to $`H_*`$. In fact the same argument using the degree cutoff gives

~~~math
             T_n\le \frac{1+O((\ln\ln n)/\ln n)}{e H_{n-1}}
~~~

unconditionally for large $n$, with $H_{n-1}$ the least log measure at degrees below $n$. Use $B\ge nH_{n-1}$ and $\tau=(1-O((\ln\ln n)/\ln n))H_{n-1}$.

For the reverse inequality fix any unit of log measure $0<h<\ln(6/5)$. By the order interval argument already used above, a positive lower fraction of primes in every sufficiently large bit interval have a marked root $x$. Some survive any density-zero deletion. At each such root one still has $B/n\to h$ even though the word is now as long as the bit length.

To check this last assertion, take digits from zero through $\lceil\sqrt n\rceil-1$. Distinct readings at the unit stay distinct at the marked root. Indeed the norm of a nonzero difference at the unit has log magnitude at most $(n-1)h+O_P(\ln n)<\ln p$, whereas any new equality would make it divisible by $p$. The log native count is at most $nh+O_P(\ln n)$ by algebraic norm packing. It is at least $nh$ by the [logarithmic alphabet bound (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) applied to the native powers with $t=e^h$, since every relation lattice of rank $r$ there has log covolume at least $rh$ by the outer factor argument. The [digit comparison (1)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-finite-comparison) now gives $B/n\to h$.

Choose $k$ to be the smallest even integer at least $1/h$. Put $c=kh$, so $1\le c<1+2h<2$, and use $j=\lfloor cn\rfloor$. The real function $c\ln a-ha$ on $a>0$ has its strict maximum at $a=k$. The proof of (11) uses only $B/n\to h$ and the estimates valid at every width. It gives an eventually negative cumulant and

~~~math
            \frac n j(-\kappa_j)^{1/j}\longrightarrow
                      \frac{k}{c}e^{-kh/c}=\frac1{e h}.
~~~

Taking the supremum over fixed units proves (12).

In particular, it suffices to bound $T_n$ by a finite constant on **any unbounded sequence** of bit lengths. A bound $T_n\le C$ there with $C>0$ would give $`H_*\ge1/(eC)`$, hence by the [full binary transfer (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) at every eligible prime,

~~~math
        \ln Y\ge n\min\{1/(eC),10^{-14}/144\}.
~~~

The existence of this bounded subsequence remains open.
