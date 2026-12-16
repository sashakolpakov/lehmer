# An ordinary endpoint whose multiplicative dilates separate fair words

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Let $S$ consist of the subset sums of the first $n$ powers of $x$, beginning with one. Put $Y=|S|$ and let $\mu$ be the law obtained by choosing the bits independently and fairly. On a density-one set of primes, every sufficiently small $S$ contains a nonzero element $b$ for which the multiplicative dilates $b^i\mu$ can be distinguished even after arbitrary translations. The integer dilation $b=2$ satisfies the same bounds.

Precisely, there is an absolute $C$ such that the following holds for every sufficiently large retained prime and every such $x$ with

~~~math
           Y\le p^{1/6}\exp(-C\ln p/\ln\ln p).
~~~

There are an integer $2\le d\le\log_2Y$ and a nonzero $b\in S$, using only the first $1+\lfloor3d/2\rfloor$ sites, with the following properties for both this $b$ and $b=2$. If $U,V$ have marginal law $\mu$ under any coupling and $a\in\mathbb F_p$ is arbitrary, then

~~~math
   \Pr[V=b^jU+a]\le
   \begin{cases}
       2^{-d},&j=1,\\
       (5/16)^d,&2\le j\le 2^d .
   \end{cases}                                                        \tag{1}
~~~

In particular $b$ has order greater than $2^d$. If $I$ is uniform on $0,\ldots,2^d-1$ independently of $U$, then for **any** prescribed $a_i\in\mathbb F_p$ one can recover $I$ from $Z=b^I U+a_I$ with error probability at most $\epsilon_d=2^{-d}+(5/8)^d$. It follows in nats that

~~~math
             H(Z)\ge H(U)+(1-\epsilon_d)d\ln2-\ln2.                    \tag{2}
~~~

In the choice $a_i=0$, all these outputs belong to the multiplicative dilates of the original set by powers of a single one of its own members.

There is also a test using a positive spectral measure on the unit circle. For a center $c$ let $T(z)=c+b(z-c)$, and let its permutation operator on $\ell^2(\mathbb F_p)$ act on the unit vector $v(z)=\sqrt{\mu(z)}$. Give each eigenvalue the squared norm of the projection of $v$ onto its eigenspace. The resulting probability measure $\nu_{b,c}$ satisfies, uniformly in $c$,

~~~math
           \sup_{J}\left|\nu_{b,c}(J)-\frac{|J|}{2\pi}\right|
                       \ll 2^{-d/2},                                    \tag{3}
~~~

where $J$ ranges over circle intervals and $|J|$ is angular length. A discrepancy of at least $\delta>0$ at **one** center for the known dilation two, or at some center for each nonzero endpoint dilation, bounds $d\ll1+\log(1/\delta)$. At the same mark this forces $Y\ge\exp(c_\delta n)$ for a positive constant depending only on $\delta$. In particular a search over the original endpoint slopes always has a candidate satisfying (3) at small rates.

## Finding the endpoint in an even residue class

Work first with a nontorsion algebraic unit $\alpha$, minimal polynomial $P$ of degree $d$, and $R=\mathbb Z[\alpha]$. Lift the coefficients of $P\bmod 2$ to $\{0,1\}$ to form a monic binary polynomial $C$. Its endpoint $C(\alpha)$ belongs to $2R$. This is nonzero unless $P=C$, by the degree and leading coefficient. If $P=C$, its support has at least three members: a two-term monic unit polynomial with binary coefficients has only roots of unity. Let $h$ be the smallest gap between consecutive occupied exponents; $1\le h\le\lfloor d/2\rfloor$. Take the binary polynomial whose support is the symmetric difference of the supports of $P$ and $X^hP$. Its value at $\alpha$ is $-2J(\alpha)$, where $J$ is the indicator polynomial of their nonempty intersection. The occupied exponents of $J$ lie in $[h,d]$, so after division by its initial monomial it has degree less than $d$ and cannot vanish at $\alpha$. Both constructions give a deterministic nonzero $\beta\in2R$ represented in the asserted number of sites.

For the native fair endpoint $W$, each coset of $2R$ has probability exactly $2^{-d}$ when $n\ge d$. The first $d$ bits are a power basis modulo two and the other bits preserve uniformity. Modulo four write $k=\lfloor n/d\rfloor$. On the additive group $R/4R$, the largest atom is at most

~~~math
          \left(\frac14\sum_{v=0}^3|\cos(\pi v/4)|^k\right)^d
             =\left(\tfrac14+2^{-1-k/2}\right)^d .                      \tag{4}
~~~

Indeed the $k$ consecutive blocks of $d$ sites are all integral bases since $\alpha$ is a unit. Average the absolute Fourier transform over the character group and apply Hölder to these $k$ blocks. In the coordinates of each block the character sum factors into the displayed one-dimensional averages. Any unused sites only decrease the Fourier magnitudes. When $k\ge6$ this proves the bound $(5/16)^d$. [Fourier estimate for consecutive power bases](a-fixed-integer-dilation-separates-the-ordinary-cyclic-subset-sums.md#a-smaller-integer-dilation-and-fair-words)

## Transferring all the translates at once

On a dyad $X<p<2X$, $X=2^{n-1}$, use the density-one endpoint sieve. Below $\sqrt X\exp(-C_0n/\ln n)$ it identifies the native endpoints at a root of a marked polynomial with the original modular endpoints bijectively, preserving every word and its probability. The marked polynomial can be chosen from a catalogue of size $\exp(O(n/\ln n))$ with degree at most $n$ and log measure at most one. On the retained eligible orders it is nontorsion, since every divisor $r\ge n$ of $p-1$ has $\varphi(r)>n$. Write $E$ for its native endpoint set. The first $d$ powers are linearly independent over the rationals, so $2^d\le |E|=Y$. [Endpoint sieve and catalogue](a-second-cycle-in-the-projective-graph-of-ordinary-subset-sums.md#lifting-all-the-vertices-and-edges-below-the-square-root-threshold) · [Excluding cyclotomic sources](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

Put $B=\lfloor X^{1/6}\exp(-A n/\ln n)\rfloor$ for a large absolute $A$. Consider only catalogue members with $|E|\le B$, so $d<n/6$, $k\ge6$, and the constructed $\beta$ belongs to $E$. For each such member, for $\gamma=\beta,2$ and $1\le j\le2^d$, sieve the nonzero integral norms of

~~~math
            (v-v_0)-\gamma^j(u-u_0),\qquad u,u_0,v,v_0\in E .
~~~

For any embedding $\sigma$ put $R_\sigma=\max(1,|\sigma\alpha|)$. Every endpoint and $\gamma$ have modulus at most $2n R_\sigma^{n}$ under this embedding. As $\prod R_\sigma\le e$, the logarithm of each absolute norm is $O((j+1)n\ln(2n))$. The number of its dyadic prime divisors is $O((j+1)\ln(2n))$. The full deletion costs at most $\exp(O(n/\ln n))B^4(2^d)^2\ln(2n)$ after maximizing $d$ among these members. This is $o(X/\ln X)$ since $2^d\le B$. Sum the dyads and enlarge the constant in the original cutoff to absorb their endpoints.

At a retained prime the nonzero native $\beta$ reduces to a nonzero $b$, by the endpoint bijection. For either tested slope, fix $j,a$. If any endpoint pair satisfies $v=b^ju+a$, choose one such pair $(u_0,v_0)$. The sieve shows that every other matched pair satisfies $v-v_0=\gamma^j(u-u_0)$ **in the native ring** after lifting. Hence the target values of all matches lie in a single native coset of $2R$ for $j=1$ and of $4R$ for $j\ge2$. Their total target marginal probability is bounded by (4) or the exact parity law. This proves (1), independently of the coupling. Taking $U=V$ and $a=0$ excludes $b^j=1$ at every tested $j$.

For (2) choose a most likely index for each output, breaking ties arbitrarily. The error is at most $2^{-d}$ times the sum over unordered pairs of indices of the common masses of their output laws, with common mass defined as the sum of the pointwise minima. Indeed at a point the sum of all probabilities other than the largest is at most the sum of these pairwise minima. For each pair with separation $j$, its common mass is at most the bound in (1), by subtracting the translates, dividing by the earlier dilation, and using the maximal-coupling characterization of common mass. Summing gives the asserted $\epsilon_d$. The binary error indicator bounds $H(I\mid Z)\le\ln2+\epsilon_d d\ln2$. Since $U$ is recovered exactly from $Z,I$, this proves (2).

The $j$th spectral moment is the Hellinger affinity between $\mu$ and $T^j_*\mu$. On their common support, the $\mu$ marginal lies in the single target coset from the transfer. Cauchy–Schwarz therefore bounds the moment by $2^{-d/2}$ at $j=1$ and $(5/16)^{d/2}$ for $2\le j\le2^d$. The Erdős–Turán inequality gives (3) since $2^{-d}+2^{-d/2}+d(5/16)^{d/2}\ll2^{-d/2}$. To deduce the positive rate at bounded $d$, use $n^{-1}\ln |E|\ge(1-e^{-2H})/2$ for $H=\ln M(\alpha)$. Bounded degree and $H\le1$ give a finite catalogue with strictly positive minimum $H$ by Kronecker's theorem. Above the initial support cutoff the rate is already bounded below. These tests give no fixed discrepancy lower bound that holds for all multipliers. [Finite-width native bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Erdős–Turán inequality for measures](https://math.hmc.edu/su/wp-content/uploads/sites/10/2019/06/Convergence-of-random-walks.pdf#page=5)

## At every sufficiently large scalar reduction of a fixed unit

Fix $\alpha$ as above with $H<\ln2$ and retain the same native $\beta$. At every sufficiently large prime with a scalar reduction of $\alpha$, and at every center, any subsequential weak limit of $\nu_{b,c}$ has a density $w$ relative to uniform angular measure satisfying

~~~math
                         \|w-1\|_\infty\le\frac{2}{2^{d/2}-1} .
~~~

This holds also for $b=2$. Indeed for any fixed $j$ and $\gamma=2,\beta$, the same norm test has log absolute norm at most $(n-1)H+O_{\alpha,j}(\ln n)<\ln p$, since $\gamma$ is now fixed at all embeddings. The endpoint bijection and all needed affine matches therefore lift at every large reduction. Modulo $2^j R$, the Fourier-block argument of (4) gives largest mass $\le(2^{-j}\sum_{v\bmod 2^j}|\cos(\pi v/2^j)|^k)^d$, tending to $2^{-jd}$ for each fixed $j$ as $k=\lfloor n/d\rfloor\to\infty$. Thus the $j$th Fourier coefficient of any limiting measure has magnitude at most $2^{-jd/2}$. Its absolutely convergent Fourier series gives the density and the displayed bound by summing over both signs of $j$.
