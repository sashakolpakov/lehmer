# A summable Tauberian error at the original near-maximal cutoff

The pointwise comparison between the [near-maximal frequency count and the entire digit support](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md) has relative error $O(\ln j/j)$ at width $2^j$. That error cannot be summed as it stands. We prove **absolute summability of the relative errors of the minima**, even when the finite experiment is changed at every width. We also get monotonicity after adding a single exponentially small correction to any of the normalized minima.

The key estimate is a doubling inequality with two different thresholds. It charges the number of dimensions contributing to the error to the *next decrease*, including when the minimizing prime and multiplier change.

## Four finite experiments

For integers $j\ge1$ put $n=2^j$, $q=\lceil\sqrt n\rceil$. Use primes $p$ and $x\in\mathbb F_p^\times$ with

~~~math
           \lfloor\log_2\lceil\log_2 p\rceil\rfloor=n,\qquad
                     \mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2 p\rceil .
~~~

We may instead require exactly $2^n$ bits for $p$ with the same order condition. For $\xi\in\mathbb F_p$ put

~~~math
             W(\xi)=\sum_{i=0}^{n-1}e^{2\pi i\xi x^i/p},\qquad
             F(\xi)=\sum_{i=0}^{n-1}\sin^2(\pi\xi x^i/p).
~~~

Let $K(y)$ count words with digits $0,\ldots,q-1$ on the same powers giving $y$ modulo $p$. Use any one of

~~~math
 \begin{aligned}
       D&=\ln\frac p{\#\{\xi:|W(\xi)|\ge n-1\}},&
       A&=-\ln\left(p^{-1}\sum_\xi e^{-n F(\xi)}\right),
       \\ P&=\ln\frac{q^n}{\max_y K(y)},&
       S&=\ln\#\{y:K(y)>0\}.
 \end{aligned}
~~~

Thus $D$ has the original cutoff and a free common phase. $A$ is a Laplace transform in logarithmic form. The support in $S$ is the sum of $q-1$ copies of the binary set. Let $g_j$ be the minimum of the chosen quantity over the indicated pairs, divided by $n$. Both the statistic and the prime range can be chosen independently at each $j$.

For comparison define a fifth minimum $f_j$. At the same pair let $\Lambda_w$ be the integer relation lattice in width $w$ and set

~~~math
        B_t(w)=\min_{M\subseteq\Lambda_w}
                    ((w-\mathrm{rank}\,M)t+\ln\det M),\qquad
            v=\tfrac12\ln n,\qquad f_j=\min_{p,x} B_v(n)/n .
~~~

Use Euclidean covolume in the span, including $\det 0=1$. This last minimum is eventually independent of the prime range. It is finite to compute, since the zero lattice bounds the candidate covolumes and the integer maximal minors of a basis are bounded by its covolume.

## The tail and the sign

**Theorem.** At all sufficiently large $j$, $f_{j+1}\le f_j$ and, writing $\delta_j=\ln(f_j/f_{j+1})$,

~~~math
       \boxed{\displaystyle
       |\ln(g_j/f_j)|\ll \frac{\ln j}{j}\,(1-e^{-\delta_j})+j^{-6}.}    \tag{1}
~~~

In particular for $J$ sufficiently large,

~~~math
       \boxed{\displaystyle
       \sum_{j\ge J}|\ln(g_j/f_j)|\ll\frac{(\ln J)^2}{J}.}            \tag{2}
~~~

With $h$ the infimum of log Mahler measure over nontorsion algebraic units, the sequence $G_j=g_j+2^{-j/100}$ satisfies

~~~math
                G_{j+1}\le G_j,\qquad \lim_j G_j=h .                   \tag{3}
~~~

The monotonicity is eventual and holds even with arbitrary switching. In particular, for any sufficiently late $J$, define

~~~math
        \mathcal D_G(z)=\sum_{j\ge J}\ln(G_j/G_{j+1})z^{j-J},
              \qquad
        \mathcal D_f(z)=\sum_{j\ge J}\delta_j z^{j-J}.
~~~

Both series have nonnegative coefficients. Their difference has absolutely summable coefficients, and on the closed unit disk it satisfies

~~~math
  \boxed{\displaystyle
       \mathcal D_G(z)-\mathcal D_f(z)
          =\ln(G_J/f_J)+O\left(|1-z|\,\frac{(\ln J)^2}{J}\right).}     \tag{4}
~~~

At boundary points this means the series of differences. In particular any divergence at one has exactly the same leading term in all these tests. The conclusion needed for uniform exponential growth is $\sup_{0<z<1}\mathcal D_G(z)<\infty$. This remains open. The utility of (2) is that switching to a smoothed count at every index, or returning to the original sharp cutoff, incurs a finite total error even in the divergent case.

## An inequality for shifted relations

For any one multiplier in either the native or modular setting let $M_t(w)$ denote the greatest-rank minimizer and $k_t(w)$ its codimension. Recall [nesting and the slope formula](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). The right derivative of $B_t(w)$ in $t$ is $k_t(w)$, and any isometric copy of a minimizing lattice inside a larger relation kernel lies in the corresponding minimizer at the same or a higher threshold.

Suppose $M_b(n)\ne0$. Then for $m\ge n$ and $v'\ge v\ge b$,

~~~math
 B_{v'}(m)\le B_v(n)+B_b(m)-B_b(n)+(v'-v)k_v(n).                      \tag{5}
~~~

Indeed for each $t\ge b$ the translates of $M_t(n)$ through width $m$ add at least one dimension at each step, by the rightmost nonzero coordinate. Hence $k_t(m)\le k_t(n)$. Integrate from $b$ to $v$, then use $k_v(m)\le k_v(n)$ for the final interval.

Take $b=v/4$, $v'=\tfrac12\ln(2n)$, $k=k_{v/2}(n)$. Disjoint copies give $B_b(2n)\le 2B_b(n)$, whereas $B_v(n)-B_b(n)\ge(v/4)k$. Thus eventually

~~~math
            \boxed{\displaystyle
         B_{v'}(2n)\le 2B_v(n)-c j k .}                              \tag{6}
~~~

Here $c>0$ is absolute. At the next width the codimension at $v'/2$ is at most $k$ as well. The argument uses two thresholds because we need to charge the dimensions **below** the final threshold.

## Transporting a low cost to the next prime range

At either of our thresholds $t=v/2,v$ the minimizing rows can be replaced by independent rows of the same span with integer coefficients at most $e^{nt}$ in modulus. Indeed the zero trial bounds the determinant by $e^{nt}$, and the adjugate of a nonsingular maximal minor of a basis matrix gives these rows by the maximal minors formula. The same argument works at any intermediate threshold.

Let a modular pair have $B_v(n)\le0.21n$. In particular $M_{v/4}(n)\ne0$ eventually. A primitive irreducible factor $P_0$ of the first replacement row at $v$ vanishes at $x$ modulo $p$. The content cannot be divisible by $p$. This factor divides all the replacement rows, since otherwise a nonzero integer resultant divisible by $p$ would have log absolute value $O(n^2\ln n)=o(\ln p)$. Here the first row bounds the log measure of $P_0$ by $O(n\ln n)$ and we use the coefficient one-norm bound on every other row. Thus all of $M_v(n)$ vanishes at a complex root $\alpha$ of $P_0$.

The root is nonzero and nontorsion. A cyclotomic index divisible by $p$ costs degree at least $p-1$, while an index prime to $p$ must be at least $2^n$ by the order condition, also impossible by $\varphi(r)\ge r/(1+\log_2 r)$. Moreover

~~~math
      (n-k_v(n))\ln M(P_0)\le \ln\det M_v(n)\le B_v(n).
~~~

For this inequality use a basis in increasing last-pivot positions. Each orthogonal residual is still divisible by $P_0$ over the reals, and the quotient has nonzero integer leading coefficient by Gauss's lemma and the pivot order. Jensen and Parseval give the bound. Since $k_v(n)\le0.21n/v$, we have $\ln M(P_0)<0.3$ eventually. Hence $P_0$ has unit end coefficients after sign normalization.

Every native relation at $\alpha$ is a modular relation, so the native and modular minima agree at $v$, with the same minimizing lattice. They also agree at every smaller threshold by nesting. In particular we can apply (6) at $\alpha$ with the **original** $k$.

Conversely, at width $n$, any nontorsion unit of degree at most $n$ and log measure below $0.4$ has a reduction of the required order at some prime of exactly $2^n$ bits. This is the [uniform prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment), using [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2), with bit length $2^n$, since $n\ln(2n)=o(2^n)$. At this reduction every cost can only decrease. The same assertion applies to width $2n$ with the new prime range. The fact that our intervals are so far apart poses no compatibility requirement.

For a fixed nontorsion unit of degree $d$ and log measure $H$, the fitting shifts of its minimal polynomial give

~~~math
                        B_v(n)\le nH+O_d(\ln n).                       \tag{7}
~~~

Indeed the complementary Vandermonde formula bounds the shift volume by $n^{d/2}e^{(n-1)H}$, as in the [proof of (16)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment). In particular the fixed degree-ten example of log measure below $0.17$ gives $f_j<0.18$ eventually.

The native infimum of $B_v(n)/n$ equals $f_j$. A native competitor below $0.21$ has degree below $n$ and log measure below $0.3$ by exactly the pivot bound, hence can be reduced. The reverse direction follows by the modular lift. In particular $f_j$ does not depend on the prime range. Also

~~~math
        f_j\ge H_n^*\gg(\ln j/j)^3,\qquad \lim_j f_j=h ,              \tag{8}
~~~

where $`H_n^*`$ is the least positive log measure through degree $n$. Indeed the codimension term pays at least the log measure times the omitted dimension at the lifting unit. Use the [degree bound (7)–(8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) and apply (7) to each fixed unit of small log measure for the upper limit.

Thus for every modular pair below the cost cutoff, writing $B=B_v(n)$, (6) gives

~~~math
                     2n f_{j+1}\le 2B-cjk .                           \tag{9}
~~~

In particular $f_{j+1}\le f_j$. The same construction supplies a pair at the next width with cost at most the right side. When we need its dimension too, the inclusion of the translated native minimizing lattices in the modular ones gives $k_{v'/2}(2n)\le k$.

## Keeping the intermediate dimension in four estimates

We prove for each pair, with $Z$ any of $D,A,P,S$, and $10\le l\le(\ln n)/80$,

~~~math
       |Z-B|\le (3l+C) k+C n (1+\ln n)e^{-l}.                         \tag{10}
~~~

The upper bound alone holds with $l/2+C$ in place of $3l+C$. Constants are absolute. We include the proof because an error proportional to the total number of dissociated sites would be too large here.

Use $`T=\sqrt n\,e^{-2l}`$, $b=v-3l$ and $`\rho_s(U)=\sum_{z\in U}e^{-\pi\|z\|^2/s^2}`$. For the full relation lattice $\Lambda=\Lambda_n$ put $\Gamma=\Lambda^\vee$. Then

~~~math
      \ln(\rho_{1/T}(\Gamma)/p)
           \le -B_b(n)+O(k+1)
           \le -B+3lk+O(k+1) .                                        \tag{11}
~~~

To prove this, split off $M=M_{v/2}(n)$. Write $J_0$ for the projection of $\Lambda$ off $M$. As in the [two orthogonal lattices argument (8)–(10)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension), the part of $\Gamma$ perpendicular to $M$ is $J_0^\vee$, of determinant $\det M/p$, and its projection on the span of $M$ is $M^\vee$. Thus

~~~math
       \rho_{1/T}(\Gamma)\le
                 \rho_{e^{-b}}(J_0^\vee)\rho_{1/T}(M^\vee).
~~~

Every sublattice of $e^{v/2} M^\vee$ has determinant at least one by optimality. The stable Gaussian bound there shows that the second factor has log $O(n e^{-cT^2e^{-v}})=o(1)$ since $`T^2e^{-v}=\sqrt n\,e^{-4l}`$. For the first factor apply Poisson summation and the general Gaussian bound (10) there in dimension $k$,

~~~math
     \rho_{e^{-b}}(J_0^\vee)
       =\frac{p e^{-bk}}{\det M}\rho_{e^b}(J_0)
       \le \frac{p e^{-bk+Ck}}{\det M}
                  \max_{U\subseteq J_0}\frac{e^{b\,\mathrm{rank}U}}{\det U}
       =p\exp(-B_b(n)+Ck).
~~~

The last equality uses nesting $M\subseteq M_b(n)$ and the lift of each projected trial. This proves (11) since the slope from $b$ to $v$ is at most $k$.

For the lower bound on $D$, the frequency vectors are the $p$ cosets of $\mathbb Z^n$ in $\Gamma$. If $|W|\ge n-1$, the sum of squared distances of the phases to their common direction is at most two. Use a mesh of $\lceil\sqrt n\rceil$ equally spaced directions. Replacing the common direction by its nearest mesh point raises that bound to at most an absolute constant. Thus for some mesh point of argument $a$ in turns, the frequency has a representative in an absolute-radius ball about $(a,\ldots,a)$. This follows from $`|e^{2\pi i y}-1|\ge4\|y\|_{\mathbb R/\mathbb Z}`$. The translated Gaussian sum is bounded by the centered one by Poisson summation. The union over mesh points and (11) give

~~~math
                  D\ge B-3lk-O(k+1+T^2+\ln n).
~~~

For $A$ we directly have $`e^{-nF(\xi)}\le e^{-4n\|y\|^2}`$ on the representative $y$ in the centered unit cube. Thus $e^{-A}\le\rho_{1/T}(\Gamma)/p$.

For $P$, add independent discrete Gaussian coordinates of weights proportional to $e^{-\pi i^2/T^2}$ to each word in a single fiber. With probability at least half they all have modulus at most $a_0=\lceil T\ln n\rceil$ by the one-dimensional Gaussian tail. For each resulting vector the total probability from these words is at most the largest Gaussian reading probability, by distinctness of the differences. The [box enlargement proof (6)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-largest-fiber-by-enlarging-the-digit-box) bounds this probability by $\rho_{1/T}(\Gamma)/p$. Hence

~~~math
            P\ge B-3lk-O(k+1+n a_0/q).
~~~

These estimates give the lower half of (10), since $S\ge P$.

For the upper half put $k'=k_v(n)\le k$. The [small ball volume estimate after (5)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-sharp-cutoff-with-a-free-common-phase) gives $D\le B+O(k')$ using $k'\le n$. Also $A\le B+O(k')$ by the [entropy upper estimate (6)](a-tauberian-estimate-for-small-phase-balls-at-every-radius.md#slopes-and-the-upper-bound-on-the-transform) at $t=n$, using the optimizer at $v$ directly for the covariance bound. Finally the [projected cube estimate](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#counting-the-entire-support) gives

~~~math
      P\le S\le B+O(k')+\tfrac12 k'\ln(n/k')
           \le B+(l/2+C)k+O(n e^{-l}),
~~~

by maximizing $y\ln(n/y)-ly$ and interpreting the term at zero by continuity. This finishes (10).

## Summing through changes of minimizer

With $l=10\ln j$ the error in (10) is at most

~~~math
                          C k\ln j+O(n j^{-9}).
~~~

Always $k\le 2B/v$ by nonnegative intercepts. Thus every minimizing pair for any of the four experiments has $B\le0.21n$ eventually, by comparison with a pair attaining $f_j<0.18$. For each pair under this cutoff (9) gives

~~~math
         j k/n\ll B/n-f_{j+1}.
~~~

Use first a pair attaining $f_j$ as an upper trial for $g_j$, then the minimizing pair for $g_j$ for a lower bound. For the latter the function $y\mapsto y-C(\ln j/j)(y-f_{j+1})$ is increasing for large $j$, so we can replace $B/n$ by $f_j$. This gives

~~~math
        |g_j-f_j|
             \ll (\ln j/j)(f_j-f_{j+1})+j^{-9}.
~~~

Divide by (8) and take logarithms to prove (1). For (2) use $1-e^{-\delta_j}\le\delta_j$ and $\sum_{J\le j<2J}\delta_j=\ln(f_J/f_{2J})=O(\ln J)$ by (8). Sum over successive dyadic blocks beginning with $J$. The estimate is uniform even if the statistic is selected after all four minima are seen.

For monotonicity take the minimizing pair for $g_j$ and the pair supplied by (9) at the next width, with intermediate dimension at most $k$. In (6) the saving before rounding constants is $(\tfrac18\ln n-\tfrac12\ln 2)k$. Use (10) now with $l=(\ln n)/80$ and the sharper upper estimate with $l'=(\ln(2n))/80$ at the next width. We obtain

~~~math
       2n(g_{j+1}-g_j)\le
          \left(-\tfrac18\ln n+6l+l'/2+O(1)\right)k
                        +O(n^{1-1/80}\ln n).
~~~

The coefficient of $k$ is negative eventually. The remaining error after division by $2n$ is $o(2^{-j/100})$, so the decrease of the added correction in (3) absorbs it. Convergence to $h$ follows from (1) and (8).

Finally put $e_j=\ln(G_j/f_j)$. The correction contributes $O(j^3 2^{-j/100})$ to this log by (8) and (1), so (2) still applies. Thus the coefficient differences $e_j-e_{j+1}$ are absolutely summable. For $|z|\le1$,

~~~math
       \sum_{j\ge J}(e_j-e_{j+1})z^{j-J}
                  =e_J-(1-z)\sum_{j>J}e_j z^{j-J-1}.
~~~

This proves (4). By positivity and telescoping, boundedness of either original series as $z$ increases to one is equivalent to $h>0$. By the [ordinary minimum and prime-cycle comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) this is exactly the uniform exponential growth problem at the bit length of the prime. The error estimates do not bound the common nonnegative series at one.
