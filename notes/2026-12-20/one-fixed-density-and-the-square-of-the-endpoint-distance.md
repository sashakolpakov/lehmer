# One fixed density and the square of the endpoint distance

## A single comparison of integer counts

Use an odd $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. Let $C_k(v)$ count ordered lists of $k$ exponents from $0,\ldots,n-1$, repetitions allowed, whose powers of $x$ sum to $v$ modulo $p$. Fix

~~~math
        c=10^{-5},\qquad k=\lfloor cn\rfloor,\qquad
        E=\frac1{2n^k}\sum_{v\bmod p}|C_k(v)-n C_{k-1}(v-1)|.
~~~

Take $n$ large enough that $k\ge1$, with the empty list counted at zero. Thus $E$ is the total variation distance between the ordinary reading and the reading with one slot forced to contribute one. The density $c$ is prescribed before any putative growth constant is known.

**Inverse theorem.** Along any sequence with $n\to\infty$ and $E\to0$, there is a nontorsion algebraic unit $\beta$ of degree $d=o(n)$ whose minimal polynomial vanishes at $x$ modulo $p$ and

~~~math
                \boxed{\displaystyle
                     H=\ln M(\beta)\le(\pi+o(1))c E^2 .}               \tag{1}
~~~

The error is uniform. The same proof works for any smaller fixed positive $c$. On [long reductions of units](the-forced-power-distance-at-any-fixed-positive-density.md) with $H\to0$ and $d\ln(6n)=o(nH)$, the distance satisfies $\pi cE^2\sim H$ without any condition on how the conjugates are distributed.

The remaining finite-group question is whether there exists $\epsilon>0$ such that

~~~math
            \sum_{v\bmod p}|C_k(v)-nC_{k-1}(v-1)|
                                      \ge\epsilon n^k                 \tag{2}
~~~

for all sufficiently large eligible inputs. Even a positive lower bound on an unbounded sequence of bit lengths, uniform over the primes and multipliers at those lengths, would suffice. The proof of this last claim is below. The bound remains open.

The issue in proving (1) is that the number of samples is a **fixed** fraction of the bit length. Thus the [early crossing argument](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md) alone gives no vanishing error. We first extend the interval until the lattice of relations has small codimension compared with the **original** bit length. This permits an increasingly accurate comparison at the original prime.

## Extending the interval at low entropy cost

Put $a=c+n^{-1/4}$ and $\epsilon_n=E+n^{-1/2}$. For a length $l$ let $Z_l(t)$ be the sum on exponents $0,\ldots,l-1$ with independent Poisson digits of mean $t$. Write $F_l(t)$ for its entropy, $J_l(t)=F_l(t)-F_{l-1}(t)$ with $F_0=0$, and $V_l(t)$ for its distance from its translate by one. By comparing the slices at counts $i$ and $i+1$ as in [the proof of (5)](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#transferring-the-test-one-endpoint-at-a-time),

~~~math
       V_n(a)\le E+O_c(n^{-1/2}) .
~~~

Indeed a Poisson variable of mean $na$ has largest mass $O_c(n^{-1/2})$ and is below $k$ with probability $O_c(n^{-1/2})$ by Chebyshev. The fixed-length distances are nonincreasing by convolution. Here we keep the Poisson digit at site zero.

Removing this digit costs at most a multiplicative $e^{2a}$ in translation distance. The inverse under convolution of the Poisson law on that site is the signed measure $e^a\sum_{j\ge0}(-a)^j\delta_j/j!$, of total absolute mass at most $e^{2a}$. Consequently for $a\le t\le1$ the sum on the remaining sites has translation distance $O_c(\epsilon_n)$ by adding independent noise. It follows that

~~~math
                        J_n(t)\ll_c\epsilon_n\qquad(a\le t\le1).       \tag{3}
~~~

Indeed write a Poisson digit $N$ of mean $t$ as the sum of the indicators of $N\ge j$ for $j\ge1$. By the [dependent digit inequality (2)](one-unit-translation-of-a-biased-binary-sum-around-the-middle.md#a-linear-bound-even-for-dependent-digits) adding these indicators at site zero increases entropy by at most the original translation distance times the sum of their individual entropies. This sum is uniformly bounded since $\Pr(N\ge j)\le1/j!$ by factorial moments. Truncate and use continuity on the finite group.

The [two endpoint identities and derivative bound](one-forced-endpoint-and-the-entropy-of-all-the-powers.md#entropy-increments-at-the-two-ends) give $F_{2n}'(t)\le2n J_n(t)/t$ and $J_l(1)\le J_n(1)$ for $l\ge n$. Thus for every $m\ge2n$,

~~~math
            F_m(1)\le 2n h(a)+O_c(m\epsilon_n),\qquad
            h(a)=(1+a)\ln(1+a)-a\ln a .                               \tag{4}
~~~

Here $F_{2n}(a)\le2n h(a)$ by the maximum entropy of a geometric random variable of prescribed mean. We integrated only from $a$ to one in the derivative bound.

For the integer relation lattice $\Lambda_m$ of the first $m$ powers at $x$, put

~~~math
       B_m(t)=\min_{A\subseteq\Lambda_m}
                    \big(\ln\det A+t(m-\mathop{\rm rank}A)\big),
                    \qquad u=\ln\sqrt2 .
~~~

Use Euclidean covolume in the span, including $\det 0=1$. We have $B_m(u)\le24\mathrm e F_m(1)$. Indeed the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds this cost by 48 times the entropy of a fair binary sum. Each Poisson digit at intensity one uses a fair bit with probability $2/\mathrm e$ and an independent residual law otherwise. Reveal the flags and all residual digits. The expected conditional entropy of the remaining bit sum is at least $2/\mathrm e$ times the full binary entropy. To see this add the selected bits in order. Each selected bit contributes at least its information gain when all preceding sites are used, since adding independent noise can only decrease that gain.

Take $L=\lceil n/\sqrt{\epsilon_n}\rceil$. For all sufficiently large inputs under consideration, (4) gives

~~~math
                      B_{4L}(u)\le0.017 n,                              \tag{5}
~~~

since $48\mathrm e h(10^{-5})<0.0164$ and $L\epsilon_n=o(n)$.

## Raising the precision at the same prime

Write $A_m(t)$ for the greatest-rank minimizer and $j_m(t)$ for its codimension. We use the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). At fixed $t$ the cost increases weakly with width and the codimension decreases weakly once the minimizer is nonzero. Padded minimizers are contained in the greatest-rank minimizer at any greater width and threshold. Below cost $\ln p$ the minimizer is saturated in the ambient integer lattice. At two consecutive widths of equal codimension and cost below $\ln p$, the first minimizer consists of the integer multiples fitting in that width of one primitive polynomial with nonzero constant coefficient and degree equal to the codimension.

Put $B=B_{4L}(u)$. Throughout $[L,4L]$ at threshold $u$, the codimension is positive since a full-rank relation lattice has determinant at least $p$. It is at most $B/u<L$. Thus there is a $w\in[L,2L)$ with equal successive codimensions $j$. The [block determinant bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives

~~~math
                 \tfrac12 j\ln\lfloor w/j\rfloor\le B .
~~~

Indeed the projection off the minimizing span has rank $j$. Every consecutive block of $j$ projected coordinate vectors is independent by the polynomial description. The squared determinant of each block is at least the inverse squared lattice covolume, and the outer products over all sites sum to the identity. Concavity of log determinant applied to the disjoint blocks gives the bound. Since $j\le0.017n/u$ and $w\ge n/\sqrt{\epsilon_n}$, this yields

~~~math
                 j_m(u)\le 4B/\ln(1/\epsilon_n)\qquad(m\ge2L).
~~~

Raise the threshold to $T=5\ln(1/\epsilon_n)$. On $[2L,4L]$ testing the old minimizer gives

~~~math
                    B_m(T)\le B+Tj_m(u)\le21B<\ln p.                  \tag{6}
~~~

The new codimensions are at most the old ones by nesting. Choose another pair of equal successive codimensions starting at $m\in[2L,4L)$. The resulting polynomial $G$ vanishes at $x$ modulo $p$ and has degree $o(n)$. Choose an irreducible primitive factor $P$ vanishing at $x$. Its degree $d$ is also $o(n)$.

All rows of $A_n(u)$ vanish at a root $\beta$ of $P$ by nesting. Their rank is at least $n-B/u>0.95n$ and their log covolume at most $B$. As in the [echelon argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection), each orthogonal residual in order of increasing leading position has norm at least $M(P)$ by Parseval and Jensen, since its quotient by $P$ has leading coefficient of magnitude at least one. Thus $M(P)<2$ and both extreme coefficients are units since $P(0)\ne0$. If $\beta$ were torsion its order would be at least $n$ by reduction. The [cycle determinant bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give log covolume greater than $0.95n(\ln2)/3$, a contradiction. This proves that $\beta$ is a nontorsion unit.

## Transferring the full translate

At intensity $a$ denote the length-$`l`$ sum at $\beta$ by $X_l$, its reduction by $Z_l$, and the distance of $X_l$ from its translate by one by $V_l^\beta$. Put $D_l=\mathsf H(X_l\mid Z_l)$. All rows of $A_{2L}(T)$ vanish at $\beta$ by nesting into $A_m(T)$. Therefore the [conditional entropy estimate (4)](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#how-much-information-reduction-can-lose) gives

~~~math
                    D_{2L}\ll L T e^{-2T} .
~~~

That proof uses only $a\le1$, vanishing of the minimizing rows and the threshold $T$. Also $D_l-D_{l-1}=I(N_0;X_l\mid Z_l)$ by removing the first digit $N_0$.

Here both laws in the comparison include the random first digit. Let $p_i=\Pr(N_0=i)$, and let $b_i$ be the distance between the law of $X_l$ given $N_0=i$ and the law reconstructed by drawing the residue given that digit and then sampling from the ordinary conditional law of $X_l$ given its residue. As in the [conditional Pinsker comparison](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#transferring-the-test-one-endpoint-at-a-time),

~~~math
                    \sum_i p_i b_i^2\le(D_l-D_{l-1})/2 .
~~~

The unshifted law is reconstructed exactly after mixing with $p_i$. The shifted law has mixing weights $p_{i-1}=(i/a)p_i$, with zero mass at zero. Its reconstruction uses the shifted residue and the very same conditional sampling rule. Thus

~~~math
       V_l^\beta\le V_l(a)+\sum_i p_i(i/a)b_i
              \le V_l(a)+\sqrt{(1+1/a)(D_l-D_{l-1})/2}.
~~~

Average this inequality over $L<l\le2L$. Both distances decrease weakly with length, so

~~~math
     V_{2L}^\beta\le V_n(a)+O_c(\sqrt T e^{-T})
                  \le E+O_c(n^{-1/2})+o_c(\epsilon_n).                \tag{7}
~~~

In particular keeping the random digit avoids any fixed additive error of order $c$.

## The constant from a one-dimensional observation

For the contracting conjugates of $\beta$, let $\Pi$ project onto the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of their power sequences. Set $b=\Pi e_0$, $a_0=1-e^{-2H}$ and $v_j=b_j/a_0$. By the [contracting projection identities](the-forced-power-distance-at-any-fixed-positive-density.md#a-bounded-linear-statistic),

~~~math
                 v_0=1,\qquad |v_j|\le1,\qquad \sum_{j\ge0}v_j^2=1/a_0 .
~~~

The sum $X_{2L}$ determines the real statistic $A=\sum_{j<2L}v_j N_j$ by taking a linear combination of embeddings. Translation by one adds one to $A$. Write $\sigma^2=a\sum_{j<2L}v_j^2\le a/a_0$. Every half-open interval of length one has probability at most $V_{2L}^\beta$, by differencing the two distribution functions. Hence $\sigma\to\infty$ by Chebyshev and (7), and $H\to0$.

The standardized statistic converges to a standard normal since at each fixed frequency $s$ the error after the quadratic term in its log characteristic function is at most

~~~math
        \frac{|s|^3a}{6\sigma^3}\sum_{j<2L}|v_j|^3
                                    \le\frac{|s|^3}{6\sigma}.
~~~

For every fixed $z>0$ cover the central interval of radius $z\sigma$ by at most $2z\sigma+2$ unit intervals. With $\Phi$ the standard normal distribution function this yields

~~~math
       \liminf \sigma V_{2L}^\beta\ge\frac{2\Phi(z)-1}{2z}.
~~~

Let $z$ decrease to zero. Since $\sigma^2\le a/a_0$ and $a_0\sim 2H$, we obtain $H\le(\pi+o(1))c(V_{2L}^\beta)^2$. By [Voutier's degree bound](https://arxiv.org/abs/1211.3110) and $d\le n$ eventually, $H\gg(\ln\ln n/\ln n)^3$ for large $n$, using finiteness at bounded degree and measure. Thus $n^{-1/2}=o(V_{2L}^\beta)$ in (7), which proves (1).

## What the minimum measures

Let $e_n$ be the minimum of $E$ over eligible $n$-bit inputs. These sets are nonempty for large $n$ by Bertrand's postulate and cyclicity. Let $H_m$ be the least positive log Mahler measure of a nontorsion algebraic unit of degree at most $m\ge2$. Write $`h_*=\lim H_m`$ and $m(n)=\lfloor n/(\ln n)^4\rfloor$. Then

~~~math
  \begin{aligned}
     h_*>0 &\quad\Longrightarrow\quad \liminf e_n>0 ,
       \\ h_*=0 &\quad\Longrightarrow\quad
     (1-o(1))H_n\le\pi c e_n^2\le (1+o(1)) H_{m(n)} .
  \end{aligned}                                                         \tag{8}
~~~

The first implication follows from (1) by contradiction. For the second, take a unit attaining $H_{m(n)}$. The minimum exists by coefficient bounds for bounded degree and measure. Its degree $d$ satisfies $d\ln(6n)=o(n H_{m(n)})$ by the degree bound above. The [moving prime estimate](../2026-12-18/the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) gives a root modulo an $n$-bit prime for every sufficiently large $n$. Here one uses the [degree-one prime count](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier) at $X=2^{n-1}$, whose conditions hold since $d\ln(2d)=o(n)$ and $H_{m(n)}\le1$. The [fixed-density asymptotic (1)](the-forced-power-distance-at-any-fixed-positive-density.md#the-finite-experiment) gives the upper bound in (8), including eligibility. Thus $e_n\to0$ and (1) applied at minimizers gives the lower bound.

This proves the claim about unbounded sequences of widths. It also gives the unconditional bound $e_n\gg_c(\ln\ln n/\ln n)^{3/2}$. More locally, the argument of [the all-prime lower bound (8)](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#a-lower-bound-at-every-prime) gives

~~~math
                  E\gg_c\max\left\{\sqrt{\frac{\ln p}{r}},
                             \left(\frac{\ln\ln n}{\ln n}\right)^{3/2}
                                  \right\},\qquad r=\mathop{\rm ord}_p x.
~~~

Indeed along any sequence violating this estimate by an unbounded factor we have $E\to0$, and (1) supplies a unit of degree $o(n)$ to which both lower bounds apply.

## Comparing two finite cyclic minima

Let $s_n$ be the minimum over the same inputs of $(\ln Y)/n$, where $Y$ counts distinct binary sums on $1,x,\ldots,x^{n-1}$. Then

~~~math
             \liminf s_n>0\quad\Longleftrightarrow\quad
             \liminf e_n>0\quad\Longleftrightarrow\quad h_*>0 .
~~~

Indeed [the endpoint estimate (1)](one-forced-endpoint-and-the-entropy-of-all-the-powers.md#a-test-using-only-the-original-list) gives $s_n\ge k e_n^2/(128 n)$. When $`h_*=0`$ use the very same inputs as in the upper bound of (8). The [embedding box argument](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) with each binary digit at most one gives $\ln Y\le nH_{m(n)}+d\ln(8(1+n))$. Thus $s_n\to0$. Moreover

~~~math
                (1-o(1))H_n\le s_n\le (1+o(1))H_{m(n)} .
~~~

For the lower bound apply the [common lift estimate (4)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) to all $n$ positions of a minimizing input. It gives $s_n\ge H_n-\exp(-C\ln(1/s_n)/s_n)$ for an absolute $C>0$. The error is $o(s_n)$.

## An Abel mean and the individual coefficients

For sufficiently large $j_0$ define the series

~~~math
     A(z)=\sum_{j\ge j_0}\ln\frac1{\pi c e_{2^j}^2}\, z^j,\qquad
     B(z)=\sum_{j\ge j_0}\ln\frac1{H_{2^j}}\,z^j .
~~~

The coefficients are $O_c(\ln j)$ by the preceding estimates. In particular the first series uses only finite cyclic counts and its coefficients are nonnegative. A positive gap is equivalent to boundedness of $(1-z)A(z)$ as $z\uparrow1$ by (8). In the case $`h_*=0`$ the latter mean diverges and we have the more precise conclusion

~~~math
      \boxed{\displaystyle
           (1-z)\sum_{j\ge j_0}
               \left|\ln\frac{\pi c e_{2^j}^2}{H_{2^j}}\right|z^j
                         \longrightarrow0.}                           \tag{9}
~~~

In particular $(1-z)(A(z)-B(z))\to0$ in this case.

To see the control on individual coefficients, put $b_j=\ln(1/H_{2^j})$ and $\ell_j=\lceil 5\log_2 j\rceil$. For all large $j$, $2^{j-\ell_j}\le m(2^j)$. By (8) the absolute error in (9) is bounded by $b_j-b_{j-\ell_j}+o(1)$. The nonnegative differences up to $J$ sum to $O((\ln J)^2)$ since every increment of $b$ occurs at most $\ell_J$ times and $b_J=O(\ln J)$. Thus the ordinary arithmetic means of the absolute errors tend to zero. Partial summation gives (9). In fact $\pi c e_{2^j}^2/H_{2^j}\to1$ outside a set of indices of finite harmonic sum. On $2^l\le j<2^{l+1}$ discard indices where $b_j-b_{j-\ell_j}>1/l$. There are $O(l^3)$ such indices and $\sum_l l^3 2^{-l}<\infty$.

The identical argument applies to $s_{2^j}$ in place of $\pi c e_{2^j}^2$. Consequently, if uniform exponential growth fails, **the two finite cyclic minima** must satisfy

~~~math
           \frac{\pi c e_{2^j}^2}{s_{2^j}}\longrightarrow1
           \qquad\text{outside a set of finite harmonic sum}.
~~~

The reductions chosen for (8) then minimize both quantities up to a factor tending to one on these same indices. The Abel mean of the absolute logarithm of the displayed ratio tends to zero by the triangle inequality. Thus even a fixed relative separation of these two minima on a set of dyadic indices of divergent harmonic sum would prove uniform growth. Establishing such a separation, or bounding the Abel mean of $A$ itself, remains open.

## Uniform extension to smaller sample sizes

In fact put $\rho=k/n$ with any $1\le k\le cn$, keeping the same definition of the distance $E=E_k$ at this new length. Whenever $E\to0$ and $n\to\infty$, there is a nontorsion unit reducing to $x$ of degree $o(n)$ with

~~~math
                  \boxed{H\le(\pi+o(1))\rho E^2 .}                    \tag{10}
~~~

Here are the changes needed when $\rho$ varies. First $k\to\infty$ by the [lower bound for the first crossing](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#a-lower-bound-at-every-prime), since eventually $E\le1/2$. Put $\epsilon'=E+k^{-1/2}$ and $a'=(1+k^{-1/4})\rho$. Comparing count slices as before gives $V_n(a')\le E+O(k^{-1/2})$.

* If $\rho\ge\epsilon'$, use the long interval construction (3)–(6) at the original fixed density $c$, with $\epsilon'$ in place of $\epsilon_n$. It is valid because the distance at $\lfloor cn\rfloor$ is at most $E$ and $\epsilon'\ge E+n^{-1/2}$. Thus $L=\lceil n/\sqrt{\epsilon'}\rceil$, $T=5\ln(1/\epsilon')$ and we have the same vanishing of the minimizing lattice at width $2L$.
* If $\rho<\epsilon'$, then $\rho\to0$ along these inputs. Use the [small-density lattice construction](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#how-much-information-reduction-can-lose) with $\eta=1/2$. Take $L=n$. Its threshold $T\gg1/\rho$ applies at width $2n$ because the exact lattice profile there extends through $\lfloor n/(256b)\rfloor$ with $b\to0$. Its degree bound is $o(k)$.

In either case apply the full translate argument (7) at $a'$. The error from reconstruction is now $`O(\sqrt{T/a'}\,e^{-T})=o(\epsilon')`$ by the respective bounds on $T$. Thus the distance of the lifted sum of length $2L$ from its translate is at most $E+O(k^{-1/2})+o(\epsilon')$. The normal approximation above used only $\sigma\to\infty$ and $|v_j|\le1$, so it still gives

~~~math
                H\le(\pi+o(1))\rho
                        \left(E+O(k^{-1/2})+o(\epsilon')\right)^2 .
~~~

Since $nH\to\infty$ by the degree bound and $\rho/k=1/n$, we must have $\sqrt k E\to\infty$. This proves (10).

For instance with $\gamma$ the minimum of $1/100$ and the positive log measures of units of degree at most $n/20$ reducing to $x$, we obtain **at every sufficiently large eligible prime and every such length**

~~~math
              E_k\gg\min\left(1,\sqrt{\frac{n\gamma}{k}}\right).
~~~

Otherwise a sequence violating this by unbounded factors would have $E_k\to0$ and contradict (10). Together with the [asymptotic for long reductions (2)](the-forced-power-distance-at-any-fixed-positive-density.md#the-finite-experiment), the inverse estimate identifies the same quadratic dependence throughout the range where the distance vanishes.
