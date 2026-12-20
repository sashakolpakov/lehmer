# The Hamming distance of two agreeing ordinary subsets

Choose two independent uniform subsets of the first $N$ powers of $x$ in an $n$-bit prime field, where $N\le n$ and $x$ has order at least $n$. Condition on equality of their sums. Let $J$ be the number of positions where the two subsets differ, and set

~~~math
       \eta_N=N-2\mathbb E[J\mid\text{agreement}],\qquad
       K_N=-\ln\Pr(\text{agreement}),\qquad a=K_N/N .
~~~

The unconditioned mean distance is $N/2$. We bound the change by dimensions of two real spaces obtained from integer relations at the given prime. The upper bound needs information on slightly correlated binary words. A direct test of the conditional means of the bits gives the sharp leading factor.

## The bounds

Assume $a$ is sufficiently small and put $L=\ln(1/a)$. Write $\Lambda$ for the relation lattice of $1,x,\ldots,x^{N-1}$. For $u>0$ choose the greatest-rank minimizer $U$ over sublattices of $\Lambda$ of

~~~math
                 \ln\det U+(N-\mathrm{rank}\,U)u .
~~~

Put $P$ equal to orthogonal projection off its span, $`d_u=\mathrm{tr}\,P`$ and $p_i=P_{ii}$. For all sufficiently large $u$,

~~~math
     \boxed{\displaystyle
       \eta_N\ge \frac{d_u}{2}+\frac1{16}\sum_i p_i^2
                           -O(d_u e^{-c e^{2u}}).}                    \tag{1}
~~~

Use also the [recurrence chosen at an early width](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#choosing-one-recurrence-from-an-early-width) with threshold $\lambda=\sqrt{aL}$. Let $d$ be its degree. Then $d\ll K_N/L$, $d_u\le d$ for $u\ge\lambda$, and for every fixed $B\ge2$,

~~~math
      \boxed{\displaystyle
         \eta_N\le \tfrac12 d+O_B\left(d(aL)^{1/4}+N a^B\right).
         }                                                           \tag{2}
~~~

In particular $0\le\eta_N\ll K_N/L$ on **every** input of sufficiently small rate. For $u=c_1L/a$ with a small enough absolute $c_1>0$, the [common minimizing lattice](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-uniform-comparison-for-all-masks) consists of relations of a nontorsion algebraic unit reducing to $x$. Hence $d_u$ is at least the degree of that unit, since the bound $d_u\le d<N$ forces a nonzero relation of length at most $N$ and the first $D$ powers of a unit of degree $D$ are linearly independent over the rationals. The bounds do not require the early polynomial to be irreducible.

## Agreement and prediction of individual signs

For any list of $N$ labels in an abelian group, encode the membership bits by fair signs $X_i$ and their independent copies $X_i'$. Thus the original bits are $(1+X_i)/2$. Write $Y,Y'$ for the subset sums and $\mathcal C$ for their agreement. Given $\mathcal C$ and the common value $y$ the two words are independent with their original conditional laws given this sum. Put

~~~math
     m_i(y)=\mathbb E[X_i\mid Y=y],\qquad
     M=\mathbb E[m(Y)m(Y)^{\mathsf T}\mid\mathcal C],\qquad
     Z=(X-X')/2,\quad V=\mathbb E[ZZ^{\mathsf T}\mid\mathcal C].
~~~

Then $M=\mathbb E[XX'^{\mathsf T}\mid\mathcal C]$, so $`\eta_N=\mathrm{tr}\,M\ge0`$. There is an exact additional identity

~~~math
                  V+M=\tfrac12(I+\mathrm{diag}\,M).                  \tag{3}
~~~

Here $`\mathrm{diag}\,M`$ keeps just the diagonal. Indeed one may exchange $(X_i,X_i')$ for $(-X_i',-X_i)$ at a single site, preserving the difference and the conditional law. For $i\ne j$ this gives $\mathbb E[X_iX_j\mid\mathcal C]=-M_{ij}$. Expanding $V$ proves (3). Both matrices are positive semidefinite and bounded by $I$.

For the minimizer $U$ let $\Gamma=P\Lambda$. Its rank-$`l`$ sublattices have determinant at least $e^{ul}$, by lifting them and comparing with the minimum. Since $U$ is saturated in $\Lambda$, for each $\gamma\in\Gamma$ the event $Z\in\Lambda,\ PZ=\gamma$ prescribes a single coset of $U$. The [displacement inequality (1)](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-bound-for-a-single-displacement) bounds its probability by $`e^{-\|\gamma\|^2/2}\Pr(Z\in U)`$. Therefore

~~~math
 \begin{aligned}
         \tfrac14\mathrm{tr}(PV)
            &\le\ln\mathbb E[\exp(\|PZ\|^2/4)\mid\mathcal C]
              \le\ln\sum_{\gamma\in\Gamma} e^{-\|\gamma\|^2/4}
              \ll d_u \exp(-c e^{2u}) .
 \end{aligned}                                                       \tag{4}
~~~

The last step is the [Gaussian bound for weakly stable lattices](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) after rescaling by $e^{-u}$.

From (3) we get

~~~math
       \eta_N=\frac{d_u}2+\frac12\sum_i p_i M_{ii}
             -\mathrm{tr}(PV)+\mathbb E[\|(I-P)m(Y)\|^2\mid\mathcal C].
                                                                         \tag{5}
~~~

Also $`p_i/2\le\langle Pe_i,Me_i\rangle+\langle e_i,PVe_i\rangle\le\sqrt{p_i M_{ii}}+\|PVe_i\|`$ by (3) and $M^2\preceq M$. Square and sum, using $\mathrm{tr}(PV^2)\le\mathrm{tr}(PV)$, to get $\sum_i p_i^2\le8\sum_i p_iM_{ii}+8\mathrm{tr}(PV)$. This proves (1).

Together (2), (4) and (5) show that

~~~math
 \mathbb E[\|(I-P)m(Y)\|^2\mid\mathcal C]
 \le \frac{d-d_u}2+O_B\left(d(aL)^{1/4}+Na^B+d_u e^{-c e^{2u}}\right).
~~~

Thus if $d_u/d\to1$, $u\to\infty$, $a\to0$ and $Na^B=o(d)$ for some fixed $B$, then $\eta_N\sim d/2$ and all but $o(d)$ of the expected squared prediction lies in the range of $P$.

## A correlation inequality for every partition of the cube

Let $C(r)$ be the agreement probability when the two signs in each position are fair with correlation $r$ and the pairs are independent across positions. Thus $C(0)=e^{-K_N}$. For any function $Y$ of independent signs, with $Y'$ the same function of the second word, we claim that for $0\lt r\le1/2$,

~~~math
       \boxed{\displaystyle
          \ln\frac{C(r)}{C(0)}\ge r(1-O(r))\eta_N .}                  \tag{6}
~~~

For a fixed value $y$ of positive probability let $f$ be the conditional density of $X$ given $Y=y$ relative to the uniform cube. Its Walsh coefficients are $\widehat f(S)=\mathbb E[\prod_{i\in S} X_i\mid Y=y]$. By orthogonality and independence of the pairs,

~~~math
          \frac{C(r)}{C(0)}
            =\mathbb E\left[\sum_S r^{|S|}\widehat f(S)^2
                                      \ \middle|\ \mathcal C\right],
~~~

where the conditional expectation uses the original independent words and $f$ is taken at the common sum. For each $y$ test against $g(X)=\exp(r\sum_i m_i(y)X_i)$. Jensen on the conditional cube and weighted Cauchy–Schwarz on Walsh coefficients give

~~~math
     \sum_S r^{|S|}\widehat f(S)^2
       \ge\frac{(\mathbb E[g(X)\mid Y=y])^2}
                    {\sum_S r^{-|S|}\widehat g(S)^2}
       \ge\frac{\exp(2r\sum_i m_i(y)^2)}
                    {\prod_i(\cosh^2(rm_i(y))+r^{-1}\sinh^2(rm_i(y)))} .
~~~

The logarithm of the denominator is at most $(r+O(r^2))\sum_i m_i(y)^2$ since $|m_i(y)|\le1$. Jensen over the common value now proves (6). Keeping only the singleton coefficients in the Walsh sum would instead give $1+r\eta_N$ before taking logarithms.

## Gaussian comparison for correlated signs

Use the monic recurrence $Q$ of degree $d$ chosen above, and take $T_j$ to be the lattice of all fitting shifts of $Q$ at width $j$. The [choice of the recurrence](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#choosing-one-recurrence-from-an-early-width) gives a width $m\ll Na/\lambda$ where $T_m,T_{m+1}$ minimize at $\lambda$, with $d\lt m$. By [nesting and shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) their translates lie in $U$ for $u\ge\lambda$. In particular $T_N\subseteq U$ and $d_u\le d$.

Let $\Pi$ project off the span of $T_N$ and write $\Gamma_Q=\Pi\Lambda$. With $\tau=1-r$ define

~~~math
       G_\tau=\frac1{(\pi\tau)^{d/2}\det T_N}
                    \sum_{\gamma\in\Gamma_Q} e^{-\|\gamma\|^2/\tau}.
~~~

There is an absolute $r_0>0$ such that for $0\le r\le r_0$ and $q$ sufficiently large with $qm/N\le1/4$,

~~~math
 \begin{aligned}
   \ln C(r)&\le\ln G_\tau+
       O\left(d(\lambda+qm/N)+m e^{-cq}+N e^{-c/\lambda}\right),
       \\ \ln C(0)&\ge\ln G_1-O(d\lambda).
 \end{aligned}                                                       \tag{7}
~~~

The second line is the [matching boxes bound](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#matching-two-gaussian-samples-in-the-same-boxes), since each projected coordinate has squared norm at most $2\lambda$. We detail how to obtain the first line from the [weighted integral comparison](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#extending-the-initial-gaussian-integral).

At a single site the difference $Z_i$ has probabilities $\tau/4,1-\tau/2,\tau/4$ at $-1,0,1$. Its Fourier transform at turn $y$ is $1-\tau\sin^2(\pi y)$. After a tilt by $e^{2bZ_i}$, the modulus is at most $1-\tau\sin^2(\pi y)+\tau\sinh^2 b$ by the triangle inequality on the mixture of the zero digit and the fair difference. For $\tau$ sufficiently close to one, uniformly for $|v|\le\pi/2$ and real $b$,

~~~math
      1-\tau\sin^2 v+\tau\sinh^2 b
           \le e^{\tau b^2-\tau w(b)v^2},\qquad
      c_0\le w(b)\le1,\qquad 1-w(b)\ll b^2 .                          \tag{8}
~~~

Indeed $1-\tau\sin^2v\le e^{-\tau v^2}$ and $1+\tau\sinh^2b\le e^{\tau b^2}$. Both inequalities are strict away from zero at $\tau=1$. The difference of right and left sides in each case starts with $(\tau^2/2-\tau/3)$ times the fourth power at zero. This gives uniformity by compactness, using also quadratic domination over linear growth in the logarithm for large $|b|$. For small $|b|$ factor out $e^{-\tau v^2}$ and use

~~~math
     1+\tau e^{\tau v^2}\sinh^2 b
         \le (1+\tau\sinh^2 b)\exp(C\tau b^2 v^2).
~~~

For $|b|$ bounded away from zero, the uniform positive gap $\tau b^2-\ln(1+\tau\sinh^2 b)$ allows a fixed sufficiently small $w(b)=c_0$.

At a prescribed displacement $\Pi Z=\gamma$, use $b_i=\gamma_i/\tau$. As in the [displacement integral](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#the-probability-at-a-prescribed-displacement), Fourier inversion in the integer remainder columns $v_i$ of $Q$ and (8) give the upper bound

~~~math
        e^{-\|\gamma\|^2/\tau}
           \int_{\mathbb T^d}
           \exp\left(-\pi^2\tau\sum_i w(b_i)\|v_i^{\mathsf T}y\|^2\right)dy ,
~~~

using distance to the nearest integer. Apply the weighted integral comparison with weights $\tau w(b_i)$. For clarity, on the starting interval of $m$ sites use weights $\tau c_0 q$ and elsewhere $(1-2qm/N)\tau w(b_i)$. The mean weights over starting intervals are at most the original weights. The initial Gaussian error in the logarithm is $O(m e^{-c q})$ and the extension error is $O(N e^{-c/\lambda})$ exactly as there, since $\tau$ stays bounded away from zero. The determinant of the weighted Gram matrix gains a factor $\tau^d$ by scaling out $\tau$. The remaining log determinant loss by the squared-minor average is

~~~math
          O\left(dqm/N+\sum_i\|\Pi e_i\|^2 b_i^2\right)
                     =O\left(dqm/N+\lambda\|\gamma\|^2\right).
~~~

Hence the integral is at most

~~~math
       \frac{\exp(O(dqm/N+\lambda\|\gamma\|^2+m e^{-cq}
                                            +N e^{-c/\lambda}))}
            {(\pi\tau)^{d/2}\det T_N}.
~~~

Sum over $\gamma\in\Gamma_Q$. Replacing $1/\tau$ by $1/\tau-O(\lambda)$ in the theta sum costs at most $O(d\lambda)$ in its logarithm by Poisson summation in the span of $\Gamma_Q$. This proves (7).

Since $G_\tau\le \tau^{-d/2}G_1$, combining (6) and (7) gives

~~~math
    r(1-O(r))\eta_N
        \le -\frac d2\ln(1-r)+
             O\left(d(\lambda+qm/N)+m e^{-cq}+N e^{-c/\lambda}\right).
~~~

Take $q=A_B L$ for a sufficiently large constant $A_B$ and $r=\sqrt\lambda$. Then $qm/N\ll_B\lambda$ and $m e^{-cq}+Ne^{-c/\lambda}\ll_B Na^{B+1}$. This proves (2).

One can instead take $q=1/\lambda$ and $r=1/\sqrt L$. Since $qm/N\ll a/\lambda^2=1/L$, this gives the alternative uniform estimate

~~~math
             \eta_N\le\tfrac12 d+
                     O\left(d/\sqrt L+N e^{-c/\sqrt{aL}}\right).
~~~

In particular the prediction concentration after (5) also holds when $Ne^{-c/\sqrt{aL}}=o(d)$ replaces the polynomial error condition, for a suitable absolute $c>0$.

## A purely combinatorial test

At full width $N=n$ put

~~~math
       b=\max\{k\in\mathbb Z_{\ge1}: C(0)^k\ge2^{-n}\}
                           =\lfloor\ln2/a\rfloor .
~~~

Uniform exponential growth of ordinary subset sums is equivalent to the following assertion. For some integer $b_0\ge2$ and an unbounded set of bit lengths, at all eligible inputs of those lengths with $b\ge b_0$,

~~~math
   \boxed{\displaystyle
          5^b\left(n-2\mathbb E[J\mid\mathcal C]\right)\ge n .}         \tag{9}
~~~

Here both the test and $b$ use only counts of pairs of ordinary subsets. One can replace $5^b$ by $e^{c/a}$ for any prescribed $0\lt c\lt\pi^2/8$. The required lower bounds are open.

In fact positive growth bounds $b$ by the [shattering argument](the-first-return-of-the-normalized-binary-collision-count.md#why-the-two-tests-suffice). For the converse assume growth fails. Use the [slow choice of reductions](an-exponentially-small-excess-at-one-prescribed-size.md#choosing-the-reductions-slowly-enough) to obtain an eligible input at every sufficiently large bit length preserving all binary equalities of a nontorsion unit of degree $d'$ and log measure $H\to0$, with $d'\ln(8(n+1))/n=o(e^{-A/H})$ for every fixed $A>0$. On these inputs

~~~math
                  \frac{\eta_n}{n}
            \ll a^{-1/2}\exp\left(-\frac{\pi^2}{8a}\right).            \tag{10}
~~~

Indeed the support estimate gives $a\le H+d'\ln(8(n+1))/n$. For every $0\le r\le r_0$ the first one-variable inequality in the proof of (8) and the [Gaussian comparison for powers](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) give

~~~math
     -\frac1n\ln C(r)\ge\Phi_{\pi^2(1-r)}(H)
        \ge H-O\left(\sqrt H\exp\left(-\frac{\pi^2(1-r)}{8H}\right)\right),
~~~

using the [truncation error](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). At $r=0$ this gives $1/a=1/H+o(1)$. At $r=H$ insert the estimate into (6) to prove (10). Finally $\ln 5\ln 2\lt\pi^2/8$, so (10) contradicts (9).

The conditional probability of a match at a uniformly selected site is $(1+\eta_n/n)/2$. Thus (9) asks for a small positive bias in a single coordinate chosen after the two subsets agree on their total sum.
