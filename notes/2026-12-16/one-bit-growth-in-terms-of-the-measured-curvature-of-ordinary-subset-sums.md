# One-bit growth in terms of the measured curvature of ordinary subset sums

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order $r\ge n$. For independent fair bits put $X_j=\sum_{i<j}\epsilon_i x^i$, let $h_j$ be its Shannon entropy in nats, and let $Y_j$ be its support size. Set

~~~math
       g_j=h_{j+1}-h_j,\qquad C_n=h_n-ng_n.
~~~

The quantity $C_n$ is measured from two consecutive distributions. Since the increments decrease, it is the nonnegative sum of the excesses of the first $n$ increments over the current one. Write $F(t)=(\ln t/\ln\ln t)^3$ for sufficiently large $t$, and let

~~~math
 \mathcal D=\liminf_{\deg\alpha\to\infty} F(\deg\alpha)\,\ln M(\alpha)
~~~

over nontorsion algebraic units. The Dobrowolski–Louboutin bound gives $\mathcal D\ge9/4$; the value can be infinite. [Louboutin's constant in Voutier's account](https://arxiv.org/pdf/1211.3110#page=2)

**Theorem.** Fix $0<\epsilon<1$. On every sequence of these marks with $p\to\infty$, $h_n\le(1-\epsilon)Q$, and $g_n\to0$, one has

~~~math
              C_n\longrightarrow\infty,\qquad
              \liminf F(C_n)g_n\ \ge\ \mathcal D.                      \tag{1}
~~~

If $\mathcal D=+\infty$, the product in (1) diverges. When $\mathcal D$ is finite, a sequence of eligible marks with $h_n=o(Q)$ attains equality. In particular, on every sequence with $\ln Y_n/n\to0$,

~~~math
       \liminf F(C_n)\frac{\ln Y_n}{n}\ \ge\ \mathcal D.                \tag{2}
~~~

The same examples attain (2) when $\mathcal D$ is finite. These statements replace the width inside $F$ by an observable which can be much smaller. An earlier sharp bound uses $F(n)g_n$ at orders above $2n^2$. A uniform bound up to an absolute factor was known at all original orders with a suitable entropy deficit. [Sharp large-order theorem](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md) · [All-order one-bit lower bound](../../research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md)

## A finite bound at an earlier width

The increment $g_j$ is the mutual information between the first bit and $X_{j+1}$. Conditioning on that bit leaves a translated, dilated copy of $X_j$. Adding another independent bit to the endpoint can only decrease this information. This holds in characteristic zero as well. Consequently, for $1\le m\le n$,

~~~math
         C_n=\sum_{i=0}^{n-1}(g_i-g_n)\ \ge\ m(g_m-g_n).               \tag{3}
~~~

For a nontorsion algebraic unit of log measure $H$ the corresponding native increment at every width is at least $I(H)$, where $I$ is increasing, positive for positive arguments and $I(H)/H\to1$ at zero. Indeed the decreasing native increments are at least their limiting Shannon entropy rate, which is at least the native peak entropy lower bound per site. Let $b_m$ be the smaller of $\ln2$ and the infimum of $I(\ln M(\alpha))$ over nontorsion units of degree at most $m$, taking the empty infimum as infinity. Then $b_m>0$ by bounded-degree finiteness, and for every fixed $0<D<\mathcal D$,

~~~math
                        b_m\ge D/F(m)\quad\text{for all large }m.        \tag{4}
~~~

In fact any sequence with $b_m\to0$ has approximating units of degrees $d\to\infty$, log measures tending to zero, and $F(d)\le F(m)$ eventually. Apply the definition of $\mathcal D$ and the small-$H$ asymptotic for $I$. [Native peak bound and its normalization](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Here is a comparison valid at any individual prime:

~~~math
 m<\varphi(r),\quad \tfrac32m\ln(m+1)<Q,\quad 1\le m\le n
                 \quad\Longrightarrow\quad g_n\ge b_m-C_n/m.           \tag{5}
~~~

If all binary words at width $m+1$ are distinct, then $g_m=\ln2$. Otherwise trim a nonzero signed return and choose a monic irreducible unit factor $P$ marking $x$. Its degree $d$ is at most $m$ and $M(P)\le\sqrt{m+1}$ by Parseval, Jensen and multiplicativity. A cyclotomic polynomial marking $x$ has degree at least $\varphi(r)$, since reduction removes only the $p$-part from its root order. Hence $P$ is nontorsion. If another signed return $W$ of degree at most $m$ were nonzero at a root $\alpha$ of $P$, then $p$ would divide its nonzero norm, whereas

~~~math
       |N(W(\alpha))|\le (m+1)^d M(P)^m\le(m+1)^{3m/2}<p.
~~~

Thus all return relations agree in both directions at $x$ and $\alpha$ through width $m+1$. The two labeled equality partitions determine the two entropy increments, so $g_m(x)=g_m(\alpha)\ge b_m$. Equation (3) now proves (5).

## The width-scale result at every eligible order

First fix $0<D<\mathcal D$. For the hypotheses of (1) we have $\liminf F(n)g_n\ge D$. It suffices to check sequences with bounded $F(n)g_n$, so $g_n\ln n\to0$. The one-bit inverse at fixed relative deficit then gives a marked irreducible unit factor of degree $d\ll_\epsilon ng_n$ and exact equality partitions through width $2n$. The construction up to obtaining this factor is independent of $r$. Its original order hypothesis was used to rule out a cyclotomic factor. [Rank and return estimates before the cyclotomic exclusion](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md#recovering-a-factor-from-one-bit)

For $r\ge n$ one has $\varphi(r)\gg n/\ln\ln n$: for $r\le2n^2$ use the totient bound $\varphi(r)\gg r/\ln\ln(3r)$, and for larger $r$ use $\varphi(r)\ge\sqrt{r/2}$. On the sequences under consideration $d=O_\epsilon(n/F(n))=o(n/\ln\ln n)$. Therefore the marked factor is nontorsion for every eligible order. Equality through width $n+1$ gives $g_n\ge b_n$, proving the width-scale assertion by (4). [Rosser and Schoenfeld, Theorem 15](https://doi.org/10.1215/ijm/1255631807)

## Passing from the width to the measured curvature

If $C_n$ were bounded by a constant $K$ along a subsequence, choose a fixed sufficiently large $m$ with $b_m>2K/m$, possible by (4). Both arithmetic conditions in (5) eventually hold, so $g_n\ge b_m/2$, contrary to $g_n\to0$. Thus $C_n\to\infty$.

When $C_n\ge n/(\ln n)^7$, the bound $C_n\le n\ln2$ implies $F(C_n)/F(n)\to1$. The width-scale assertion applies. On the remaining indices take $m=\lceil C_n(\ln(2+C_n))^4\rceil$. Then $m=O(n/(\ln n)^3)$, so $m\ln(m+1)=o(n)$ and $m<\varphi(r)$ for large $p$. Also $F(m)/F(C_n)\to1$ and $F(C_n)C_n/m\to0$. Applying (4) and (5) proves $\liminf F(C_n)g_n\ge D$ on these indices too. Let $D\uparrow\mathcal D$ for finite $\mathcal D$, or take arbitrary finite $D$ for $\mathcal D=+\infty$.

For (2) use $g_n\le h_n/n\le(\ln Y_n)/n$. If the last ratio tends to zero, the fixed deficit required by (1) holds automatically. Equivalently, choosing a positive increasing extension $F_*$ comparable to $F$ on large arguments, there is an absolute $c>0$ with $\ln Y_n\ge cn/F_*(C_n)$ for all sufficiently large primes and all eligible multipliers. Otherwise a sequence violating every such constant would have $\ln Y_n/n\to0$ and would contradict (2).

Finally, if $\mathcal D<\infty$, take the degree-scale reducing primes for units of degrees $d\to\infty$ with $F(d)\ln M(\alpha)\to\mathcal D$. These primes have $Q=d(\ln d)^4+O(1)$ and marks of order greater than $2n^2$. The native embedding estimate gives $\ln Y_n\le n\ln M(\alpha)+d\ln(2+4n)$. Here $F(n)\sim F(d)$ and $F(n)d\ln(2+4n)/n=O((\ln\ln d)^{-3})$. Hence $h_n=o(Q)$, $g_n\to0$ and $\limsup F(n)(\ln Y_n)/n\le\mathcal D$. Since $C_n\le n\ln2$, (1) and (2) give convergence to $\mathcal D$ of both $F(C_n)g_n$ and $F(C_n)(\ln Y_n)/n$ on this one sequence. The measured curvature can remain unbounded, leaving the uniform positive exponential rate open. [Construction and support bound for the realizing primes](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

## The alternative at every multiplicative order

Now allow any order $r\ge1$. At fixed $0<\epsilon<1$ and $h_n\le(1-\epsilon)Q$, the sharp conclusion (1) holds whenever $g_n\to0$ and $\varphi(r)/(ng_n)\to\infty$. Here $g_n>0$ for an odd prime: equality would require the finite word distribution to be invariant under translation by a nonzero step, hence uniform on $p$ residues despite its dyadic point masses.

To prove this extension it suffices, on any subsequence, to pass further so that either $g_n\ln n\to0$ or $g_n\ln n$ stays bounded below by a positive constant. In the first case the same inverse produces its marked unit factor with $d\ll_\epsilon ng_n<\varphi(r)$, so the factor is nontorsion. The equality partitions agree with that source through width $2n$. In particular $g_m\ge b_m$ at every $1\le m\le n$: either no signed return exists through $m+1$ or such a return is divisible by the marked factor and forces $d\le m$. Thus (3) supplies the conclusion of (5) on this entire range. The bounded-curvature contradiction and both choices of scale in the preceding section apply.

In the second case $\varphi(r)/(n/\ln n)\to\infty$. Both arithmetic conditions of (5) then hold for any fixed $m$ and for every $m=O(n/(\ln n)^3)$. The bounded-curvature contradiction and the small-curvature argument follow from (5) as before. For $C_n\ge n/(\ln n)^7$ we have $F(C_n)g_n\gg F(n)/\ln n\to\infty$. This proves the sharp conclusion throughout, including for infinite $\mathcal D$.

Consequently for all sufficiently large primes, uniformly in the order and at the stated relative entropy deficit,

~~~math
      g_n\gg_\epsilon
          \min\left\{\frac1{F_*(C_n)},\frac{\varphi(r)}n\right\}.         \tag{6}
~~~

Otherwise a sequence on which the ratio to the displayed minimum tends to zero would have $g_n\to0$, $\varphi(r)/(ng_n)\to\infty$, and $F_*(C_n)g_n\to0$ simultaneously, contradicting (1) and $C_n\to\infty$. The ordinary subset-sum bound at every order has no entropy-deficit hypothesis:

~~~math
               \ln Y_n\gg\min\{n/F_*(C_n),\ \varphi(r)\}.               \tag{7}
~~~

Indeed if $h_n\le Q/2$ apply (6) and $h_n\ge ng_n$. Otherwise $h_n>Q/2\gg n$ already. For (1) at the original eligible orders the direct proof above avoids any assumption comparing $\varphi(r)$ to the measured gain.
