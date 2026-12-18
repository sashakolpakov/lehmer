# The scale where the actual diagonal counts depart from the modular counts

Let $S_0$ be the positive odd integers, $P_S(x)=\prod_{m\in S}(1+x^m)^{24}$ and $Z_n(S)=[x^n]P_S(x)^n$. A uniform full partition is a uniformly chosen way of selecting parts totaling $n$ from $24n$ distinguishable copies of each positive odd size. For $n\ge1$ put $R_n(S)=Z_n(S)/Z_n(S_0)$. This is the probability that all its parts lie in $S$.

Write $t=e^{-\pi}$. If $1\in S\subsetneq S_0$, let $M$ be the first missing size and
~~~math
  J_S=\sum_{j\ge0:\,M+2j\notin S}t^{2j},\qquad 1\le J_S\le (1-t^2)^{-1}.
~~~
At every $n\ge1$ there are absolute constants for which
~~~math
         1-R_n(S)\ll nt^M,\qquad R_n(S)\ll e^{-c nt^M}.                 \tag{1}
~~~
In the transition range $n,M\to\infty$, $nt^M=O(1)$, the more precise formula is
~~~math
                          R_n(S)=\exp(-24nt^M J_S)+o(1).                \tag{2}
~~~
In particular, if $N$ is the first index with $R_N(S)\le1/2$, then as $M\to\infty$,
~~~math
                     Nt^M=\frac{\ln2}{24J_S}+o(1).                     \tag{3}
~~~
The uncertainty from the later omissions is small enough to recover $M$ itself by rounding $\ln(24N/\ln2)/\pi$ to the nearest integer, for all sufficiently large $M$. These results concern the individual coefficients of the modular period and apply to every selector. The finite value of the sum $\sum_n Z_n(S)64^{-n}$ after an omission has a related asymptotic. [The elliptic saddle point](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64) · [The value of the sum at the elliptic point](the-first-nonsquare-coefficient-of-the-positive-partition-period.md#the-finite-part-at-the-modular-critical-point)

## Conditioning at the elliptic point

Independently mark each copy of size $m$ with probability $t^m/(1+t^m)$. After conditioning its total selected weight to be $n$, each full partition has the same probability. In one block of $24$ copies per size the full mean weight is $1$, by the level-two identity $t P_{S_0}'(t)/P_{S_0}(t)=1$. Write $\sigma^2>0$ for the variance of a full block. The sum $T$ of $n$ full blocks satisfies $\Pr(T=n)\sim1/\sqrt{2\pi n\sigma^2}$.

Here the needed lattice estimates hold uniformly on deleting any set of sizes above $M-1$. One block has a uniformly bounded third absolute moment by summability of the full tilted weights. It has a variance converging to $\sigma^2$ as $M\to\infty$. The $24n$ common independent size-one marks bound the absolute characteristic function of the total by $\exp(-c n\theta^2)$ for $|\theta|\le\pi$. Fourier inversion therefore gives a uniform upper bound $C/\sqrt n$ for every atom. This still holds on removing one specified copy. The estimate at the mean follows by the same inversion after rescaling the frequency by $\sqrt n$. Taylor expansion at zero gives the centered Gaussian pointwise limit, and the displayed Gaussian bound supplies domination. The same local asymptotic holds for each integer within $o(\sqrt n)$ of the mean, for any sequence of the truncated block laws with $n,M\to\infty$.

Conditioning increases the probability that one particular copy is marked by at most an absolute factor, by the preceding atom upper bound for the remaining total and the lower bound for $\Pr(T=n)$. Summing the probabilities of the missing copies proves the first inequality in (1). For the other inequality require all copies of the first missing part to be unmarked. Their unconditioned probability of absence is $(1+t^M)^{-24n}$. The remaining total has maximum atom $O(1/\sqrt n)$ from the size-one marks, so conditioning again costs at most an absolute factor.

For (2) let $T_S$ be the total using only sizes in $S$. Independence gives
~~~math
 R_n(S)=\prod_{m\notin S,\,m\in S_0}(1+t^m)^{-24n}
                                      \frac{\Pr(T_S=n)}{\Pr(T=n)} .
~~~
The deficit in the mean of $T_S$ is $O(nMt^M)$. In the stated regime it is $o(\sqrt n)$: when $M\le 2\ln n/\pi$ it is $O(\ln n)$, and for larger $M$ it is still smaller by the eventual decrease of $M t^M$. Thus the probability ratio tends to one. The log of the product is $-24nt^M J_S+O(nt^{2M})$, proving (2). Equations (1) and (2) prove (3) by bracketing the crossing. Indeed any sequence of earlier crossings has $nt^M$ bounded below away from zero by (1), and (2) rules out an earlier crossing by more than $o(1)$ in this scaled coordinate. Conversely any fixed positive increase above the predicted coordinate makes the ratio strictly less than one half. Finally $\ln J_S/\pi\le-\ln(1-e^{-2\pi})/\pi<0.001$.

The transition also describes how many copies of missing sizes occur. Let $K_n$ count them in the uniform full partition. If $nt^M J_S\to\lambda$ with $n,M\to\infty$, then $K_n$ converges in law to a Poisson random variable of mean $24\lambda$. Indeed, for each $0\le y\le1$, weighting a missing copy by $y$ replaces its odds $t^m$ by $y t^m$. The ratio of the weight normalizations is
~~~math
  \prod_{m\in S_0\setminus S}\left(\frac{1+y t^m}{1+t^m}\right)^{24n}
                 =\exp\bigl(-24(1-y)nt^M J_S+O(nt^{2M})\bigr).
~~~
The ratio of the two total-weight probabilities at $n$ again tends to one by the same local estimate. The conditional probability generating functions therefore converge to $\exp(24\lambda(y-1))$, proving the law.

## Averaging directly over the arithmetic scores

For a nontorsion algebraic unit with monic minimal polynomial $P$, let $H(P)=\ln M(P)$ be its log Mahler measure, $d=\deg P$ and $P^{[m]}$ the polynomial of the $`m`$th powers of its roots with multiplicity. Let $`G_m=\min_P 2^d\|P^{[m]}\|_1`$, $s_m=\min(\ln 2,\ln G_m/m)$ and $h=\inf_P H(P)$. Retain sizes $m\in S_0$ with $s_m\ge s$ in $S_s$. For $0\le s\le\ln2$, this is the full set if $s\le h$. If $s>h$, some fixed polynomial with $H(P)<s$ omits every sufficiently large size because $`M(P)^m\le\|P^{[m]}\|_1\le2^d M(P)^m`$.

In a full uniform partition of $n\ge1$ take the minimum score $s_m$ among its selected sizes. Its mean $A_n$ and the largest half-probability threshold $u_n$ satisfy
~~~math
 A_n=\int_0^{\ln2} R_n(S_s)\,ds,\qquad
 u_n=\sup\{s\in[0,\ln2]:R_n(S_s)\ge1/2\},\qquad
 A_n,\ u_n\longrightarrow h .                                        \tag{4}
~~~
Indeed the partition minimum is at least $s$ precisely when it uses only retained sizes. Now use (1) at each fixed $s>h$, and full agreement below $h$. Bounded convergence proves the mean limit. Monotonicity in $s$ proves the quantile limit. Consequently a positive lower bound for the mean along any unbounded sequence would prove the gap without choosing the test threshold in advance.

There are explicit finite bounds in terms of just a narrow range of prefix lengths. For real $L\ge1$ let $`a_L=\min_{m\in S_0,\,m\le L}s_m`$ and put $L=(\ln n)/\pi$. For $0\le w\le L-1$,
~~~math
  a_{L+w}-C e^{-\pi w}\ \le A_n\le
                 \ a_{L-w}+C\exp(-c e^{\pi w}).                         \tag{5}
~~~
By the conditioned one-copy bound the chance that any chosen part exceeds $L+w$ is $O(n t^{L+w})$. On its complement the minimum is at least $a_{L+w}$. On the other side take one minimizing odd $m\le L-w$. By the same conditioning argument as in (1) its absence costs probability $O(\exp(-c nt^m))$. For $m=1$, the $24n$ untouched size-three copies supply the same maximum-atom bound by the binomial formula. If the minimizing size is present the minimum is at most $a_{L-w}$. This proves (5).

There is also a direct generating function formulation. Let $F_s(z)=\sum_{n\ge0}Z_n(S_s)z^n$ and put $`\mathcal F(z)=\int_0^{\ln2}F_s(z)\,ds`$. In the following display $F_0$ is the full modular period. Then
~~~math
                       \lim_{z\uparrow1/64}\frac{\mathcal F(z)}{F_0(z)}=h .
~~~
Tonelli's theorem identifies the coefficients of $\mathcal F$ for $n\ge1$ with $A_n Z_n(S_0)$. At $z=1/64$ the full coefficients weighted by $64^{-n}$ are $\Pr(T=n)\asymp n^{-1/2}$, by $P_{S_0}(t)/t=64$. Therefore $F_0$ diverges radially there, and the quotient is a weighted mean of the convergent sequence in (4) giving vanishing mass to every fixed prefix. Positivity of this normalized singular coefficient remains open.

## Exact degree constant at the diagonal transition

For large real $v$ write $K(v)=(\ln v/\ln\ln v)^3$ and put
~~~math
      \mathcal D=\liminf_{\deg P\to\infty} K(\deg P)H(P).
~~~
The arithmetic estimates at the diagonal scale are
~~~math
  \liminf_{n\to\infty}K(\ln n)\,u_n
       =\liminf_{n\to\infty}K(\ln n)\,A_n=\mathcal D                   \tag{6}
~~~
in the extended reals. For every fixed $0<c<\mathcal D$ and fixed $B>0$ the actual count satisfies $R_n(S_s)=1-O_{c,B}(n^{-B})$ for all sufficiently large $n$, uniformly over $0\le s\le c/K(\ln n)$. Louboutin's degree bound allows every $c<9/4$ unconditionally. Thus the modular coefficient approximation reaches thresholds of order $(\ln\ln\ln n/\ln\ln n)^3$. [Degree bound and the distinct Euler-product coefficient threshold](how-many-nonzero-partition-counts-the-retained-score-prefix-forces.md#what-the-integer-coefficients-detect-at-powers-of-thirteen)

Indeed let $L=C\ln n$ for a fixed $C>(1+B)/\pi$. This entire prefix survives for every such $s$ at all sufficiently large $n$. Otherwise a witness has $H(P)<s$ and $d\ln2<sL$. Along a violating sequence the degrees must tend to infinity, since bounded-degree nontorsion units below any fixed bound on their measure give only finitely many polynomials. Eventually $d\le L$, hence $K(d)H(P)\le K(L)c/K(\ln n)=c+o(1)$, contradicting $c<\mathcal D$. Equation (1) proves the uniform approximation. It gives the lower bounds in (6) by (4) and monotonicity.

For the reverse bounds suppose $\mathcal D$ is finite. Choose degrees $d\to\infty$ with $K(d)H(P)\to\mathcal D$ and take $s=H(P)+(\ln d)^{-4}$. Let $m$ be the least positive odd integer greater than $`2d\ln2\,(\ln d)^4`$. The upper powered coefficient bound omits $m$ at this threshold. At $n=\lceil e^{2\pi m}\rceil$ we have $R_n(S_s)\ll\exp(-c nt^m)$ by the single-size absence estimate. Therefore $u_n\le s$ and $A_n\le s+(\ln2)R_n(S_s)$. Since $K(\ln n)/K(d)\to1$ and $sK(d)\to\mathcal D$, these sequences give the asserted upper limits on the two lower limits in (6).

## The singularity of the generating function across the transition

Put $u=24t^M J_S$ and $z=e^{-\beta}/64$. As $M\to\infty$ and $\beta\to0$ with $\Re\beta\ge0$, for every fixed $A<\infty$ one has
~~~math
        F_S(e^{-\beta}/64)
        =\frac{1+o(1)}{\sqrt{2\sigma^2}\sqrt{\beta+u}},
       \qquad |\Im\beta|\le A(\Re\beta+u).                               \tag{7}
~~~
The square root is positive on the positive real axis. The error tends to zero uniformly over subsequent omissions and the indicated approaches. On the positive radius the ratio to the full modular period is asymptotic to $\sqrt{\beta/(\beta+u)}$ even when this ratio tends to zero. The half-height scale is $\beta\sim u/3=8J_S e^{-\pi M}$. There is also a saddle-point expansion for the additive finite part at the real critical point. [Expansion at the modular critical point](the-first-nonsquare-coefficient-of-the-positive-partition-period.md#the-finite-part-at-the-modular-critical-point)

Indeed write $b_n=64^{-n}Z_n(S_0)\sim(2\pi n\sigma^2)^{-1/2}$ from the conditioning proof. Then $F_S=\sum_{n\ge0} b_n R_n(S)e^{-\beta n}$, with $R_0=1$. Put $\gamma=\Re\beta+u$. On any compact subinterval of $0<\gamma n<\infty$, equation (2) yields $R_n(S)=e^{-un}+o(1)$ uniformly by its sequential formulation. In the sum multiplied by $\sqrt\gamma$, the term at $n\ge1$ has magnitude at most $C\gamma(\gamma n)^{-1/2}\exp(-c'\gamma n)$ by (1). The two tails of the resulting Riemann sum give uniformly vanishing errors as the cutoffs approach zero and infinity. For the main term, take any subsequence along which $\Im\beta/\gamma\to v$. With variable $y=\gamma n$, the limiting integral is
~~~math
      \frac{1}{\sqrt{2\pi\sigma^2}}\int_0^\infty
                y^{-1/2}e^{-(1+i v)y}\,dy
             =\frac{1}{\sqrt{2\sigma^2}\sqrt{1+i v}} .
~~~
This value is bounded away from zero for $|v|\le A$, proving the relative formula. The full radial estimate follows from the same sum with $R_n=1$.

For the score average $\mathcal F$, the radial liminf at the next scale satisfies the following equality.
~~~math
 \liminf_{\beta\downarrow0}
 K(\ln(1/\beta))\,\frac{\mathcal F(e^{-\beta}/64)}{F_0(e^{-\beta}/64)}
                         =\mathcal D .                                  \tag{8}
~~~
Take $N=1/\beta$ real. For the normalized positive full weights $b_n e^{-n/N}$ the mass below $\sqrt N$ is $O(N^{-1/4})$, and the mass above $N^2$ is exponentially small in $N$. On the intervening indices $K(\ln n)/K(\ln N)\to1$ uniformly. This and (6) give the lower bound in (8), including infinite $\mathcal D$. For the reverse when $\mathcal D$ is finite take the same degrees, threshold $s$ and omitted size $m$ as in the upper proof of (6), now setting $N=e^{4\pi m}$. Every $n\ge\sqrt N$ satisfies $`A_n\le s+C\exp(-c\sqrt N\,t^m)`$ by monotonicity in threshold and (1). The small initial mass is negligible even after multiplication by $K(\ln N)$. Since $sK(\ln N)\to\mathcal D$, the upper bound follows.
