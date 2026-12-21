# A collision error exponential in the order at nearby lengths

## The estimate at two integer lengths

For a prime of bit length at least $N$ and a multiplier $x$ of order at least $N$, let $u$ be minus the log probability that two independent fair binary polynomials of length $N$ agree at $x$. Let $w_k(M)$ be the cost defined the same way at length $M$ for agreement modulo $(T-x)^k$. Include identical pairs, start powers at zero and use natural logarithms. Alternatively, for any monic integer unit polynomial $P$ with a nontorsion root take agreement over the integers modulo $P$ and $P^k$.

**Theorem.** There are absolute $c,c_0,C>0$ such that for all sufficiently large $k$, uniformly in both models,

~~~math
 \begin{aligned}
     M&=kN(1+s)\in\mathbb Z,\qquad
          e^{-c_0 k/\ln k}\le s\le1/k,
     \\ \frac{w_k(M)}u
         &\le\boxed{\displaystyle k^2(1+s)+C e^{-ck}.}
 \end{aligned} \tag{1}
~~~

In the polynomial model a strict violation $w_k(M)> k^2(1+s)u$ requires $N/\deg P\gg e^{ck}$, after decreasing $c$ if necessary.

In particular for the lengths $N=kj$ and $M=(k^2+1)j$, the exponent in (1) is $k^2+1+C e^{-ck}$. The extra unit in the exponent matches the increase in length. At exactly $M=kN$ the [varying weight estimate](a-varying-gaussian-weight-for-the-error-at-the-square.md) gives an error $C\exp(-c k\ln\ln k/\ln k)$.

The initial interval needed to estimate the ordinary collision has already paid more per site than the final rate. If it is long enough to obstruct an exponential error, it forces a saving on every added site. We keep the initial width as a variable until applying this saving.

## Retaining the first width

Put $t=u/N$. For $t>1/k$, identical pairs give $w_k(M)/u\le k^2(1+s)\ln 2$, so assume $t\le1/k$. Write $L=\ln(1/t)$ and first suppose $k\ge L$.

Use the [lattice notation](a-varying-gaussian-weight-for-the-error-at-the-square.md#the-lattice-at-each-width) with

~~~math
                     \lambda=1/L .
~~~

Write $r_0$ for the first width at which the greatest rank minimizer of log determinant plus $\lambda$ times codimension among ordinary relation sublattices is nonzero. The cost through width $N$ is bounded by $48u$, so

~~~math
               (r_0-1)\lambda\le48u .
~~~

The first interval argument gives a monic unit polynomial $Q$ of degree $d$ and consecutive minimizers at $m,m+1$ consisting of the fitting shifts of $Q$, where

~~~math
                2r_0\le m\le(2+4\lambda)r_0,\qquad
                1\le d\le4\lambda r_0 .
~~~

In particular $r_0\to\infty$ uniformly as $t\downarrow0$. Set

~~~math
          \tau=t+r_0/N,\qquad J=\ln(1/\tau).
~~~

We have $t\le\tau\ll Lt$, $J\sim L$ and

~~~math
                 m+Ld+u\ll N\tau .                                    \tag{2}
~~~

The first width can be much shorter than its upper bound.

At the last simultaneous tie for thresholds $v=-J/2+C_0$ and $3$ take the two monic polynomials $B\mid A\mid Q$ of degrees $b,a$, with $1\le b\le a\le d$. Write $\ell=a-b$ and $F_R(w)$ for the log volume of the fitting shifts of $R$ at width $w$. With the nonnegative slack $E$ from [the comparison of the two thresholds](a-varying-gaussian-weight-for-the-error-at-the-square.md#controlling-the-loss-between-the-two-thresholds), we have

~~~math
 \begin{aligned}
 F_A(N),F_B(N)&\ll N\tau,
 \\ F_A(N)-F_B(N)&\le (J/2-C_0)\ell-E+O(a\tau),
 \\ u&\ge F_B(N)+(\kappa-0.001)b-C_1 E/J
               -O(a\tau+\ell e^{-c/\sqrt\tau}+N e^{-c/\tau}),
             \qquad\kappa=\tfrac12\ln\pi .
 \end{aligned}                                                        \tag{3}
~~~

Here $C_1$ is independent of the fixed large $C_0$. Both polynomials vanish in the ordinary reading.

To check the change of parameters in (3), in equations (4)–(5) of the varying weight argument the log determinant and the sum of the restricted increments are both $O(u+(J+3)d)$, hence $O(N\tau)$ by (2). The initial weight in its equation (10) is still a sufficiently small constant divided by $\tau$ since $m\ll N\tau$. The needed hypotheses on the first interval are that $\lambda$ is small, the initial quotient determinants are at most $e^\lambda$ per rank, and all subsequent increments are between zero and $\lambda$. Thus (6)–(12) there apply with the present $\tau$. In the final comparison $N-n=O(a)$ at the tie still costs $O(a\tau)$ by concavity. This gives (3).

## The slope gained on additional positions

For either $R=A,B$, the fitting lattice at width $r_0-1$ is an admissible trial for the original minimum. Its degree is at most $d=o(r_0)$, so

~~~math
             F_R(r_0-1)\ge\lambda(r_0-1-\deg R)
                                  \ge \lambda r_0/2.                  \tag{4}
~~~

This uses the defining equality for every width before $r_0$. In particular it does not use an asymptotic estimate on Mahler measure.

Let $N'=\lceil M/k\rceil$ and $\sigma=N'/N-1$. Then $s\le\sigma\le s+1/N\le3/k$ since $N\ge k\ln2$. The log volumes have nonincreasing increments by orthogonalization and shifts. From (4), $\tau=o(\lambda)$ and (3),

~~~math
 \begin{aligned}
   F_R(N')&\le F_R(N)+\sigma N
                      \frac{F_R(N)-F_R(r_0-1)}{N-r_0+1}
           \\ &\le (1+\sigma)F_R(N)-c_2\sigma\lambda r_0 .
 \end{aligned}                                                        \tag{5}
~~~

In fact the saving uses $F_R(r_0-1)-(r_0-1)F_R(N)/N\ge\lambda r_0/3$ for small $t$.

Choose a large fixed $D_0>C_1+1$ and let $\theta=\lceil kD_0/J\rceil/k$. Thus $D_0\le\theta J\le D_0+1$. Use $A^{k\theta}B^{k(1-\theta)}$ as an order-$`k`$ relation. Apply the [mixed determinant comparison (1)](a-saving-for-products-of-two-different-recurrences.md#a-determinant-bound-at-the-same-total-width) at width $N'$ and rate $\tau$, as permitted by (3) and (5). The [collision bound for a relation lattice](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group), monotonicity in the word length and (5) give

~~~math
 \begin{aligned}
  w_k(M)/k^2
     &\le (1+\sigma)(F_B(N)+\theta(F_A(N)-F_B(N)))
                       -c_2\sigma\lambda r_0
     \\ &\quad+\left(\tfrac12+\frac{\ln2}{k}\right)(b+\theta\ell)
                     -\frac{\theta(1-\theta)}2\ell(J-O(1)).
 \end{aligned}
~~~

On inserting (3), the coefficient of $\theta\ell$ outside the error terms is at most

~~~math
            -(1+\sigma) C_0+(\theta+\sigma)J/2+O(1).
~~~

Since $\sigma J\le3$, choose $C_0$ after $D_0$ to make this at most $-2$. The term $-(1+\sigma)\theta E$ covers $(1+\sigma)C_1 E/J$. The margin $\kappa-0.001-1/2-(\ln2)/k$ exceeds $0.05$. The errors in $a\tau$ and $\ell e^{-c/\sqrt\tau}$ are $o(b+\ell/J)$, and the rounding error $(\sigma-s)u\le t$ is absorbed by $0.01b$. It follows that

~~~math
 \boxed{\displaystyle
    w_k(M)/k^2\le(1+s)u-0.02 b
          -c_3\left(\frac{\ell}{J}+\frac{s r_0}L\right)
                                      +C N e^{-c_4/\tau}.}           \tag{6}
~~~

If $r_0\le Nt$, then $\tau\le2t$, so we have the required exponential error. Otherwise $r_0/N>t$, and $\tau\ll Lt$. For a sufficiently small absolute $c_0>0$,

~~~math
       C e^{-c_4/\tau}
          \le C e^{-c_5/(tL)}
          =o\big((t/L)e^{-c_0 k/\ln k}\big)
          =o\big(s r_0/(NL)\big).
~~~

Indeed $1/(tL)\ge k/\ln k$ and $1/(tL)\gg L^2$ as $t\to0$. Thus the extra positions absorb the entire positive error in this case.

## Very small ordinary rates and conclusion

If $k<L$, use instead the [signed bound at the square](the-quadratic-collision-exponent-to-within-one-integer.md#using-both-polynomials-at-the-long-length). In the notation of its proof the trial polynomial $S$ of degree $D\le ka$ satisfies

~~~math
       F_S(kN)+D\ln2
            \le k^2(u-0.03a+C N e^{-c/\sqrt t}),\qquad
                     a\ll Nt .
~~~

The estimate holds for the trial itself by equations (6) and (7) there. Concavity in the number of shifts, with value zero for no shifts, gives

~~~math
          F_S(M)\le\left(1+\frac{s kN}{kN-D}\right)F_S(kN).
~~~

Replacing the parenthesis by $1+s$ costs $O(sat)$ after division by $k^2$, since $D/(kN)\ll a/N$ and $F_S(kN)\ll k^2 Nt$. This is absorbed in the degree saving. Here $1/\sqrt t>e^{k/2}$.

Combining the cases, when $t\le1/k$ the upper bound for $w_k(M)/k^2$ is $(1+s)u$ minus at least $0.01$ times the degree of a monic polynomial vanishing in the ordinary reading, plus $O(N e^{-c/t})$ for $k\ge L$ or $O(N e^{-c/\sqrt t})$ otherwise. Division by $u=Nt$ and multiplication by $k^2$ prove (1), absorbing the polynomial factors into the exponent. In the integer model the vanishing polynomial is divisible by $P$. The saving yields the necessary length bound.

## A series with a gap in its radius

Take $k\ge3$, $N=kj$, $M=(k^2+1)j$. Write $U=e^{-u}$ and $W=e^{-w_k(M)}$. Average over all $M$-bit primes, taking the sum at each prime over $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$. For $0\le r\le1$ put

~~~math
      S_{k,r}=\lim_{j\to\infty}\frac1{kj}
                      \ln\left(1+\mathbb E_p\sum_x
                              \frac{U^{k^2+1-r}}{W}\right).
~~~

For any sufficiently large fixed integer $q$ put $r_k=2^{-\lceil k/q\rceil}$. Consider

~~~math
        G(z)=\sum_{k\ge3}\frac{k}{r_k}S_{k,0}z^k,\qquad
        D(z)=\sum_{k\ge3}\frac{k}{r_k}
                                  (S_{k,r_k}-S_{k,0})z^k .
~~~

**Theorem.** Unconditionally $G$ has radius strictly greater than one. The coefficients of $D$ are nonnegative and bounded. Under uniform exponential growth of the ordinary subset sums both series are polynomials. Under failure,

~~~math
        \boxed{\displaystyle
          \lim_{z\uparrow1}
              \frac{D(z)}{\ln(1/(1-z))}=+\infty .}                  \tag{7}
~~~

In particular, a finite lower limit here, or even a radius greater than one for the perturbed series $G+D$, would prove uniform growth. Establishing either upper estimate is open. The estimate on $G$ alone does not give (7) or its negation.

Here are details of the passage to the rates. For a monic irreducible nontorsion unit polynomial $P$ write $B_i(l;P)$ for minus the log collision probability modulo $P^i$ at length $l$. Put $a=k^2+1-r$. Then

~~~math
      S_{k,r}=\sup_{P,\,l\ge1}
       \frac{\big(B_k((k^2+1)l;P)-a B_1(kl;P)\big)_+}{kl}.           \tag{8}
~~~

This is the [two-length formula (6)](recovering-the-collision-radius-at-the-full-prime-width.md#an-ordinary-average-over-all-the-primes-and-multipliers) at a rational length ratio. To check the extension, its upper proof uses short length $kj$ and long length $M$, and $a\ge2M/(kj)$. This absorbs the identical pairs and gives $a-1\ge M/(kj)$ in the large-measure estimate. Convexity and the second moment apply also at real $a$. For each dominant polynomial label use the right side of (8) with $l=j$.

In the reverse direction a strictly positive trial requires $B_1(kl;P)/(kl)<(\ln2)(k^2+1)/(ka)<(\ln2)/2$, hence $\ln M(P)<1/2$ by the truncated Gaussian estimate in that proof. For fixed $l,P,k$ use its two choices of prime repetition factors $b\sim j/l$ and $P(T^b)$. Splitting the short and long words into residue classes modulo $b$ gives class sizes $kl$ and $(k^2+1)l$, respectively, except in $o(b)$ classes, with sizes differing by at most one for large $j$. The log costs are therefore $b$ times their respective fixed costs plus $o(b)$. The same prime reduction and norm estimate at both lengths cost $O(\ln M)$ in the log probabilities on a positive fraction of the $M$-bit primes. This proves (8), including existence of the limit.

Positive trials in (8) require $B_1(kl;P)/(kl)\le C/k$. Comparing a positive trial with the same trial at $r=0$, and using (1) with $s=1/k^2$, gives

~~~math
           0\le S_{k,0}\le C e^{-ck},\qquad
           0\le S_{k,r}-S_{k,0}\le Cr/k.
~~~

Choose $q$ so that $(\ln2)/q<c$. These estimates give the two unconditional conclusions. Under growth the ordinary rates are bounded away from zero by the [linear alternative](the-number-of-ordinary-collisions-needed-for-convergence.md#the-linear-alternative-and-the-rounding-error), so both series terminate.

Suppose growth fails. For any fixed $A>0$ and $0<r\le1$ choose $P$ so that

~~~math
                 h=k\ln M(P)\sim A/\ln((k^2+1)/r)
~~~

as $k\to\infty$, using [density of the positive log measures](an-abel-test-one-collision-below-the-square.md#under-failure-every-small-positive-rate-can-be-tested). First let $l$ tend to infinity at these fixed $k,P$. The ordinary limiting rate is at most $h/k$. The [uniform collision error (1)](a-uniform-collision-error-at-small-total-log-measure.md#statement) gives the order-$`k`$ limiting rate at least $`h(1-\exp(-cL_*/h))`$, for $`L_*\to\infty`$ as $h\to0$. Consequently

~~~math
        S_{k,r}\ge \frac{rh}{k}
                    -\frac{k^2+1}{k}h\exp(-cL_*/h)
                    =(1-o(1))\frac{rh}{k}
~~~

as a lower estimate along every choice of $r$. Letting $A$ increase gives

~~~math
         \inf_{0\lt r\le1}\frac{k\ln((k^2+1)/r)}r S_{k,r}
                                     \longrightarrow\infty.
~~~

At $r=r_k$ the logarithm is asymptotic to $k(\ln2)/q$. Hence $k$ times the coefficient of $D$ tends to infinity, since the coefficient of $G$ decreases exponentially. Comparing the tail with arbitrarily large multiples of $\sum_{k\ge1}z^k/k$ proves (7). This last comparison is Abelian. It needs no Tauberian regularity assumption on the coefficients.
