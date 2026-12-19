# An ordered character test without a reserve of middle powers

The [integer prescription test](exact-integer-digits-on-all-but-a-fixed-small-set-of-powers.md) allows corrections on a small exceptional set. We give a different finite test using only characters. There is no exceptional set in its definition. One pays for the two outside blocks and only the middle positions already visited. Each next position and both of its frequencies can be chosen adaptively. The total score is bounded in terms of the ordinary binary entropy rate. We also construct the frequencies under the positive growth hypothesis.

Use the [same prime-cycle experiment](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test),

~~~math
     m=k^2,\qquad N=k\lceil\log_2 k\rceil^2,\qquad
       2^{m-1}\lt p<2^m,\qquad \mathop{\mathrm{ord}}_p(x)\ge m ,
~~~

with distinct binary sums on $I=[0,k)$. Put $L=[-N-k,-k)$, $R=[2k,2k+N)$ and $w=N+2k$. All intervals here consist of integers. Let $b=h_N/N$, where $h_N$ is the Shannon entropy in nats of the ordinary fair binary sum on $N$ consecutive powers.

For a pair $\xi,\eta\in\mathbb F_p$ set

~~~math
       d_j(\xi,\eta)=
       \begin{cases}
           \sin^2(\pi\xi x^j/p) & j\in L,
           \\ \sin^2(\pi\eta x^j/p) & j\in R,
           \\ \sin^2(\pi(\xi+\eta)x^j/p) & j\in I.
       \end{cases}
~~~

Take an ordered list of distinct middle sites $i_1,\ldots,i_l$. At each step let $a_t$ be the maximum

~~~math
       a_t=\max_{\xi,\eta}
          \frac{d_{i_t}(\xi,\eta)}
               {d_{i_t}(\xi,\eta)+
                 \sum_{j\in L\cup R}d_j(\xi,\eta)+
                    \sum_{s\lt t} d_{i_s}(\xi,\eta)}                     \tag{1}
~~~

with $0/0=0$. One may omit all other middle positions. For $0<u\le1$ let $D(u)$ be the largest length of such a list with $a_t\ge u$ throughout. There is no requirement that different positions use the same pair.

**Finite bound.** For an absolute $C$,

~~~math
       \boxed{D(u)\le C k b/u,\qquad
            \max_{\text{lists}}\sum_t a_t
                        \le C k b\ln(2/b).}                          \tag{2}
~~~

For ordered disjoint blocks there is a [simultaneous bound on all character rows](#covering-all-signed-phase-rows-at-once). If each row has bounded squared norm through its current block, any fixed positive lower bound on its distance from the preceding rows in that block allows only $O(bk)$ such choices in total. This permits constructing a certificate even when every individual phase is small.

**Growth criterion.** The following three assertions are equivalent.

1. For some $c>0$ every sufficiently large prime and every multiplier of order at least its bit length $n$ has at least $e^{cn}$ ordinary binary sums at that length.
2. There are fixed positive $u,\rho$ such that $D(u)\ge\rho k$ at every sufficiently large test where the width $w$ has a binary collision.
3. There exists $u>0$ such that at every sufficiently large such test, the **natural order** $0,\ldots,k-1$ gives $a_t\ge u$ throughout, even with $\eta=0$.

An injective width $w$ can be dropped from the criterion since then $b=\ln2$. In particular finding a list of positive relative length is sufficient even if the construction uses both sides and chooses the order to suit $x$. There is also a concrete lower bound at all colliding tests in terms of a rank, proved below.

## Random thinning at a fixed score

Delete the sites scoring below $u$ from any list. The surviving scores can only increase. Fix witnesses in (1) for the shorter list. For each witness take a positive integer multiple of its two frequencies so that the new phases satisfy

~~~math
      d_{i_t}\ge1/4,\qquad
       \sum_{j\in L\cup R} d_j+\sum_{s\lt t}d_{i_s}\le 4/u .             \tag{3}
~~~

Indeed if the target already has centered distance $a\ge1/6$ in turns from the nearest integer, leave the frequencies alone. Otherwise multiply them by $\lceil1/(6a)\rceil$. This places the target at distance between $1/6$ and $1/3$. Under multiplication by $l$ every squared sine grows at most by $l^2$. Since $a>0$ and $\sin^2(\pi a)\le\pi^2a^2$, the bound follows from $l\le1/(3a)$ in this case. Relabel the rescaled witnesses.

Independently keep each outside and each listed middle site with probability $v=u/32$. Use the two readings on the retained outside blocks with a common retained middle sum added to both. All digits are fair bits and the mask is known. The expected joint entropy increase from adding the middle sum to the two outside readings is at most $4kb$. Indeed bound the joint entropy above by the two marginal entropies and fill the missing middle sites and gaps at the same thinning probability. The outside readings before adding the middle sum are independent. The resulting upper bound is $2(H_{N+2k}(v)-H_N(v))$ for the mean entropy $H_j(v)$ at width $j$ on this mask. Its increments decrease by data processing, since an increment equals $v$ times the information about a forced first bit in the presence of the remaining masked bits. Hence the upper bound is at most $4kH_N(v)/N\le4kb$.

Add the retained middle positions in the chosen order. Conditional on retention of the target, the expected total of the other squared sines appearing in (3) on the mask is at most $1/8$. Thus with probability at least $3/4$ their sum is at most $1/2$. At that mask the squared modulus of the joint characteristic function of the current noise at the target's two frequencies is

~~~math
                 \prod_{j\ {\rm retained\ earlier}}(1-d_j)
                          \ge1-\sum_{j\ {\rm retained\ earlier}}d_j
                          \ge1/2 .
~~~

This includes the two outside masks. The two translates corresponding to the forced bit have total variation distance at least $\sqrt{d_{i_t}/2}\ge1/\sqrt8$, by testing the character and dividing the modulus of the difference by two. Their information about the bit is at least $1/16$ by Pinsker's inequality applied to each law against the midpoint. The expected entropy gain at this step is therefore at least $3v/64$. Summing proves (2) for the length. For the sum of the scores integrate the bound $\min(k,Ckb/u)$ from zero to one.

The choices may depend on the multiplier and all previous witnesses. They are fixed before the auxiliary mask is drawn. In particular a construction may keep searching for a next position and character until the score test fails.

## Covering all signed phase rows at once

A block version allows many different target directions in a single step. Take any ordered list of disjoint nonempty middle subsets $U_t$ and put $P_t=L\cup R\cup\bigcup_{s\le t} U_s$. For any two frequencies use the signed half-angles $\theta_j\in[-\pi/2,\pi/2]$ given by $\pi$ times the centered representatives in turns in the definition of $d_j$. Thus $\sin^2\theta_j=d_j$.

Fix $K\ge1$. At each step take **all** the rows

~~~math
             r=(\sin\theta_j)_{j\in U_t},\qquad
                       \sum_{j\in P_t}\sin^2\theta_j\le K .          \tag{4}
~~~

For this order of blocks there exist positive semidefinite matrices $M_t$ of sizes $|U_t|$, independent of the frequencies, with

~~~math
           \boxed{\quad rr^*\preceq M_t
              \text{ for every row in (4)},\qquad
                     \sum_t\mathop{\mathrm{tr}}M_t\le C K^2 b k .}  \tag{5}
~~~

Here rows are regarded as columns in outer products. For example, within each block one may select rows successively, each with Euclidean distance at least $\delta$ from the linear span of those previously selected in that block. The **total** number selected across blocks is at most $C K^2 b k/\delta^2$. Indeed the successive normalized orthogonal residuals are orthonormal within each block, and each consumes at least $\delta^2$ of the trace. Taking maximal selections in each block gives subspaces of total dimension at most this bound which approximate all rows within $\delta$. A positive proportion of such independent choices at fixed $K,\delta$ would suffice for uniform exponential growth, even when no individual site of most rows has a large phase.

To prove (5), keep positions independently with probability $v=1/(2K)$ as before. At step $t$ write $Y_t$ for the two readings of the retained bits in $P_t$, and $\mathcal M$ for the mask. For the active block let $Z_t$ have entries $1_{j\in\mathcal M}(2B_j-1)$, using the independent fair bits $B_j$ there, and put $m_t=\mathbb E(Z_t\mid Y_t,\mathcal M)$. The entropy increment in adding that block given the mask is the information about its bits. It is at least the sum of their individual informations by independence. Each individual information is at least half the mean squared posterior sign by Pinsker. The outside comparison in the preceding proof gives

~~~math
                       \sum_t\mathbb E\|m_t\|^2\le 8kb .             \tag{6}
~~~

For a fixed pair of frequencies use the complex variable

~~~math
       W=\exp\left(\mathrm i\sum_{j\in P_t\cap\mathcal M}
                             \theta_j(2B_j-1)\right)
              \prod_{j\in P_t\setminus\mathcal M}
                        \frac{1-v\cos\theta_j}{1-v}.
~~~

This is a function of $(Y_t,\mathcal M)$, since its exponential factor is the corresponding character at $Y_t$ times a mask-dependent constant phase. Also

~~~math
        |W|\le\exp\left(\frac{v}{1-v}
                          \sum_{j\in P_t}(1-\cos\theta_j)\right)
                  \le e
~~~

by (4) and $1-\cos\theta_j\le\sin^2\theta_j$. The weight on the omitted sites makes the mean of each single-site factor **exactly one**. At a site in $U_t$, inserting the retained sign instead gives $\mathrm i v\sin\theta_j$. Independence now gives

~~~math
                  \mathbb E(Wm_t)=\mathbb E(W Z_t)=\mathrm i v r .
~~~

Cauchy–Schwarz in every real direction proves (5) with $`M_t=e^2 v^{-2}\mathbb E(m_t m_t^*)`$. The trace bound follows from (6).

## Turning real predictions into actual prime-cycle characters

Suppose there is a binary collision through width $w$. By the [short collision lift](the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle) there is a monic irreducible polynomial $P$ of a nontorsion unit $\alpha$, with $P(x)=0\bmod p$, degree $d<w$ and $H=\ln M(P)\le(\ln w)/2$. We need accuracy on an entire character row. Let $D=w^5$. Any integer relation

~~~math
                  \sum_{j=0}^{w-1} n_j x^j=0,\qquad |n_j|\le D
~~~

holds also at $\alpha$. Indeed the absolute algebraic norm at $\alpha$ is at most $(wD)^d e^{(w-1)H}<p$ for sufficiently large $k$, by $w\ln w=o(k^2)$, and is divisible by $p$. The same assertion holds after shifting the whole interval by any integer, by dividing out a common power.

Take consecutive indices of length at most $w$ and real numbers $t_j$ that are values of a real linear functional on the power-basis columns of $\alpha^j$. There exists $\xi\in\mathbb F_p$ with

~~~math
           \sum_j\|\xi x^j/p-t_j\|_{\mathbb R/\mathbb Z}^2
                             \le w/(8D).                             \tag{7}
~~~

Here is a finite way to find one. On uniform frequencies use the nonnegative weight

~~~math
        W(\xi)=\prod_j F_D(\xi x^j/p-t_j),\qquad
        F_D(y)=D^{-1}\left|\sum_{a=0}^{D-1}e^{2\pi\mathrm i a y}\right|^2 .
~~~

All surviving terms in the mean of the Fourier expansion have phase one by the lifting property, since $\sum n_j t_j=0$ on those terms. The mean is at least one. Multiplying the weight by $\cos(2\pi(\xi x^j/p-t_j))$ at any one site replaces its coefficient $`c_l=(1-|l|/D)_+`$ by $(c_{l-1}+c_{l+1})/2$, which is at least $(1-1/D)c_l$. The new support still has $|l|\le D$, so again the surviving phases equal one. Thus under the normalized weight the expected cosine is at least $1-1/D$ at each site. Use $`1-\cos(2\pi y)\ge8\|y\|_{\mathbb R/\mathbb Z}^2`$ and sum to get (7).

## Witnesses in the natural order

Write $v_j$ for the real column of $\alpha^j$ in the power basis and $`G_l=\sum_{j<l}v_jv_j^*`$ for nonnegative indices. At a site $i$ of the natural order use the consecutive powers from $-k-N$ through $i$, including the intervening gap. By invertibility of multiplication by the unit we can shift the indices to $0,\ldots,l$, where $l=N+k+i$. The endpoint leverage

~~~math
                \lambda=v_l^* G_{l+1}^{-1} v_l
~~~

is taken as one for $l<d$, by independence. For $l\ge d$ the matrix determinant lemma and the [doubling bound for the Gram ratio](which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#doubling-the-window) give

~~~math
    \frac1{1-\lambda}
       =\frac{\det G_{l+1}}{\det G_l}
       \ge \max(e^{2H},2^{d/l}).
~~~

Indeed the consecutive determinant ratios decrease by shifting real monic multiples of $P$. The product of $l$ consecutive ratios from $l$ to $2l$ is the determinant of $`I+BB^*`$ for a similarity $B$ of multiplication by $\alpha^l$. By triangularization and summing squared minors this is at least the product of $1+|z|^{2l}$ over the conjugates. This product is at least $e^{2lH}$ and also at least $2^d$ by $1+y^2\ge2y$ and the unit product.

There is a functional taking the value $1/4$ at the endpoint and with sum of squared values $1/(16\lambda)$ on the interval. For $l\ge d$ use $`v_l^*G_{l+1}^{-1}/(4\lambda)`$ after shifting, and otherwise prescribe zero at all earlier sites. Transfer it by (7). At the endpoint the squared sine is at least $1/4$ for large $k$ and its sum over the entire interval is at most $C/\lambda$ by the triangle inequality on the circle and $`|\sin(\pi t)|\le\pi\|t\|_{\mathbb R/\mathbb Z}`$. Setting $\eta=0$ costs nothing on the right block and omitting the gap can only help. Consequently at every colliding test,

~~~math
             \min_{1\le t\le k}a_t
                 \ge c_1\max\{1-e^{-2H},d/w\}                       \tag{8}
~~~

in the natural order, with absolute $c_1>0$.

If uniform growth holds, the [all-prime equivalence](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) bounds $H$ below by a positive constant on nontorsion units. Thus (8) gives assertion 3 of the criterion, which implies assertion 2. If uniform growth fails, the [matching reduction](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) supplies tests with $b\to0$, hence collisions at width $w$. Bound (2) rules out assertion 2 for every fixed $u,\rho>0$. This proves the equivalences.

In particular for **every fixed** $K,\delta>0$ the block selection bound following (5) forces $o(k)$ independent choices on the same failure sequence, simultaneously over all block orders. Conversely, under growth, (7) and the endpoint construction supply a row of norm at least $1/2$ for each successive singleton block and a common fixed energy bound. The unresolved step is a positive lower bound on the number of selections for general tested multipliers. The rank term in (8) alone covers $d$ comparable to $w$.
