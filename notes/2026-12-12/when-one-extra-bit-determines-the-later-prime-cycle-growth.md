# When one extra bit determines the later prime-cycle growth

Let $n=\lceil\log_2p\rceil$, $Q=\ln p$, and let $x$ have order greater than $2n^2$ in the prime field. Write $Y_t$ for the number of subset sums of the first $t$ powers starting with $1$, $\mu_t$ for the fair binary sum distribution, $h_t$ for its Shannon entropy in nats, and $g_t=h_{t+1}-h_t$. The number $g_t$ is the information about the first bit retained by the endpoint after $t$ more bits. It decreases with $t$ by data processing and is positive at odd primes. Equality to zero would make the conditional law invariant under translation by one, hence uniform, which is impossible with dyadic masses. Fix $0<\epsilon<1$.

Put $F(v)=(\ln v/\ln\ln v)^3$ at large arguments. The exact lower asymptotic value of $F(n)g_n$, over primes and multipliers with $h_n\le(1-\epsilon)Q$, is

```math
 \mathcal D=\liminf_{\deg\alpha\to\infty} F(\deg\alpha)\ln M(\alpha),
```

where $\alpha$ runs over nontorsion algebraic units. An empty set of eligible marks at a prime contributes $+\infty$ to the minimum. In particular every such mark has $g_n\ge (9/4-o(1))/F(n)$. The identity also holds if $\mathcal D=+\infty$. The constant concerns *one additional bit* at a prime, where knowing the average of the first $n$ entropy increments alone gives only an upper bound. [Louboutin's constant and the corresponding all-word estimate](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

If $\mathcal D$ is finite, then on every sequence with $F(n)g_n\to\mathcal D$ and the stated entropy deficit, the original measurement $g=g_n$ predicts the entire later growth curve.

```math
 \sup_{t\ge0,\ 0\le q\le\infty}
 \left|\frac{H_q(\mu_t)}{Q}-\min\left(\frac{tg}{Q},1\right)\right|\longrightarrow0 .
 \tag{1}
```

Here $H_0=\ln Y_t$ and $H_\infty$ is minus the log of the largest atom. For each fixed $0<\delta<1$, every bit from $n$ through $(1-\delta)Q/g$ adds $(1+o(1))g$ nats, and each bit after $(1+\delta)Q/g$ adds $o(g)$ nats. The finite gcd of all nonzero signed relations through width $n+1$ has exactly one noncyclotomic irreducible factor, of multiplicity one. That factor has $x$ as a root modulo $p$. The same assertion holds at every width from $n+1$ through $(1-\delta)Q/g$.

## Recovering a factor from one bit

We first treat any sequence with $g=g_n$ satisfying $g\ln n\to0$ and $Q-h_n\ge\epsilon Q$. Take the cutoff $w=c_\epsilon/g$ with a sufficiently small fixed $c_\epsilon>0$, and $b=\lfloor Q/w\rfloor$. The congruence lattice of integer words of length $t$ vanishing at $x$ has determinant $p$. In its stable filtration, write $k_t$ for the number of slopes above $w$, so $k_t\le b$. We apply the finite covering and larger-digit estimates at widths $2n\le t\le2n+b+1$. This shifts the comparison far enough beyond the measured bit to reconstruct the full block. [Lattice filtration and finite covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#from-an-unusually-small-increment-to-a-native-word)

If $k_t=0$, a digit cube with side $2^j$, $j\le C_\epsilon+Cw$, gives entropy at least $Q-(Q-h_n)/4$ at that width. Indeed the coset representatives have one-norm at most $C e^w t$, and the log of the largest atom in excess of $-Q$ is at most $2t\sqrt{2Ce^w/2^j}$. Here $t\le 3n$ eventually. On the other hand, entropy with these larger digits is at most $h_t+3(j-1)\Delta_t$, where $\Delta_t=H(X_t-X_t')-h_t$ for independent fair word sums. One has $\Delta_t\le2(h_{2t}-h_t)\le2tg$ and $h_t\le h_n+(t-n)g$. The resulting upper bound is $h_n+O(n g(C_\epsilon+1+w))$, strictly below the covering lower bound for sufficiently small $c_\epsilon$. Thus all these $k_t$ are positive. [Entropy bounds for the binary digit planes](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#a-test-using-larger-digits)

The ranks are nonincreasing on this interval, so two successive ones agree. At the first width of that pair the low space is spanned by consecutive shifts of a primitive polynomial of degree at most $b$ vanishing at $x$. Every nonzero vector in the complementary projected congruence lattice has length greater than $e^w$. Since $w/\ln n\to\infty$, every signed return through width $2n$ projects to zero after padding. It is therefore divisible by the primitive polynomial. There is a nonzero return since $2^{2n}>p$. Trimming a return at both ends, and discarding monomial factors of the primitive polynomial, gives a monic irreducible unit factor $P$ with $P(x)=0$, dividing every signed return through width $2n$. More explicitly the trimmed word is itself a return in the window, so the primitive polynomial has nonzero constant term. A marked cyclotomic factor would have degree at least $\varphi(\mathrm{ord}_p x)>n$. This is impossible since $\varphi(k)\ge\sqrt{k/2}$ and $b=o(n)$. Conversely every multiple of $P$ reduces to zero at $x$.

Let $H=\ln M(P)>0$ and $d=\deg P$. We have $d\le Qg/c_\epsilon$ and exact agreement of all word partitions through width $2n$. At any characteristic-zero unit the native increments decrease to the Shannon entropy rate, which is at least $I(H)$ by the finite maximal-atom inequality. Here $I$ is increasing and $I(H)/H\to1$ as $H\downarrow0$. Consequently $I(H)\le g$ and $H\le(1+o(1))g$. We can likewise use the monic gcd $G$ of every nonzero signed return through width $n+1$. A trimmed return has unit end coefficients, so $G$ is a unit polynomial. Since $P\mid G$, equality in the quotient by $G$ is equivalent to equality at $x$ throughout that window. The native maximal-atom inequality applies to reducible unit polynomials with multiplicities, giving $I(\ln M(G))\le g$ as well. [Maximal-atom bound for unit polynomials](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The lower asymptotic value and its extremizers

There is a version of the inverse that needs only $g_n\to0$ with the same fixed relative entropy deficit. The argument ruling out $k_t=0$ still works at $w=c_\epsilon/g_n$. At the equal pair use a marked irreducible factor $P$ of the primitive polynomial even when signed returns can project to nonzero lattice points. At each of $l=n,2n$ the projected conditional entropy estimate gives

```math
 0\le h_l(\alpha)-h_l(x)\le
 -k_t\ln(1-\exp[-e^{2w}/(4\pi e)])=o(ng_n).
```

The last bound uses $k_t\le Q/w$. A nonunit factor would give $h_{2n}(\alpha)=2n\ln2$, contrary to $h_{2n}(x)\le Q$. The order condition again excludes cyclotomic factors. Subtract the comparisons and use monotonicity of both the native and the modular increments to obtain $nI(H)\le h_{2n}(\alpha)-h_n(\alpha)\le ng_n+o(ng_n)$. Thus even at arbitrarily slowly decreasing gains a unit factor has $H\le(1+o(1))g_n$ and $d\ll_\epsilon ng_n$. [Conditional entropy estimate for fair words](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#decoding-the-native-value-of-an-ordinary-word)

It suffices for the lower bound to examine sequences with $F(n)g_n$ bounded, where $g_n\ln n\to0$. The recovered degree goes to infinity since $H\to0$ and measure is bounded away from one in bounded degree for nontorsion units. As $d\le n$ and $F$ is eventually increasing, $\liminf F(n)H\ge\mathcal D$. The bound $g_n\ge I(H)$ proves the asserted lower bound, including the infinite case.

For finite $\mathcal D$, take units with $d\to\infty$ and $F(d)H\to\mathcal D$. There are reducing primes with $Q=d(\ln d)^4+O(1)$ and eligible roots, by the effective degree-one prime estimate. The finite embedding bound at those roots gives $h_n\le\ln Y_n\le nH+d\ln(2+4n)=o(Q)$, and $g_n\le h_n/n$ by concavity. Since $F(n)\sim F(d)$ and $F(n)d\ln(2+4n)/n=o(1)$, these primes attain the coefficient. [Reducing primes and the uniform embedding bound](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

On any sequence attaining a finite $\mathcal D$ we therefore have $H/g_n\to1$. Every noncyclotomic irreducible factor of $G$ has degree at most $n$ and makes a contribution of at least $(\mathcal D-o(1))/F(n)$ to its log measure. This is uniform by the definition of the liminf and the bounded-degree gap. Since $I(\ln M(G))\le g_n$, the total log measure is at most $(\mathcal D+o(1))/F(n)$. The positive constant $\mathcal D\ge9/4$ excludes a second factor or a repeated copy of $P$.

## How the curve is read from the prime

We first use the recovered $H$ on any sequence satisfying $g_n\ln n\to0$. Dobrowolski gives $H\gg1/F(n)$, so $Q/H\ll nF(n)$. A nonzero native difference through width $t$ has absolute norm at most $t^d e^{(t-1)H}$. Thus all native partitions transfer through $t=(1-o(1))Q/H$, with a choice approaching from below since $d\ln(2+Q/H)=O_\epsilon(Qg_n\ln n)=o(Q)$. Before that cutoff, every Rényi entropy lies between $tI(H)$ and $tH+d\ln(2+4t)$. At the cutoff the lower bound is $Q-o(Q)$. After it all the entropies are still bounded below by the min-entropy at the cutoff, by convolution, and above by $Q$. This proves (1) with $H$ in place of $g$. On an extremizing sequence $H/g\to1$, so (1) follows as written. As long as the partitions at times $t,t+1$ agree with the native ones, $g_t\ge I(H)$. Also $g_t\le g_n$ for $t\ge n$. Beyond $(1+\delta)Q/g$ the decreasing increments are at most the mean over the preceding interval starting at $\lceil Q/g\rceil$, which is $o(g)$ by (1). The gcd at any larger width divides $G$, and $P$ still divides every return while the partition transfers. This proves the uniqueness assertion throughout the stated range. [Norm and Rényi comparisons](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md#following-the-same-source-to-later-widths)

There is an observation using only support sizes, with no assumption about $\mathcal D$ or extremizers. Set $u=n^{-1}\ln(Y_{2n}/Y_n)$, assume $Q-\ln Y_n\ge\epsilon Q$ and $u\ln n\to0$. The finite inverse for one doubling gives a marked nontorsion factor of degree $O(nu)$ and log measure $H=O(u)$. Its hypotheses hold because $nu\ln(2+nu)=o(Q)$. Its partitions agree through width $2n$. Put $\eta=\sqrt{u\ln n}$ and let $T$ be the first width with $Y_T\ge p^\eta$. Then

```math
 T=(1+o(1))\frac{\eta Q}{H},\qquad
 \sup_{t\ge0}\left|\frac{\ln Y_t}{Q}-\min\left(\frac{\eta t}{T},1\right)\right|\to0 .
 \tag{2}
```

Indeed $d\ln(2+4Q/H)=O_\epsilon(Q u\ln n)=o(\eta Q)$. The native bounds at the two widths $(1\pm\delta)\eta Q/H$ for any fixed $0<\delta<1$ therefore bracket the first crossing, with integer rounding absorbed since $\eta Q/H\gg n$. The preceding norm and monotonicity argument gives the entire curve and actually all Rényi orders in (2). Thus counting until a *vanishing* fraction $\eta$ of the log field size suffices to locate every fixed occupancy exponent later in the same cyclic group. A uniform exponential lower bound at width $n$ remains open. [Inverse from the gain at one supplied width](../2026-12-09/what-one-slow-doubling-determines-about-all-binary-collisions.md)

## Realizing the triangular product in one ordinary sum

With the observable $u,\eta,T$ from (2), use

```math
 r=\left\lfloor(1-\eta^{1/4})\sqrt{2/\eta}\right\rfloor,qquad
 W=T r(r+1)/2 .
```

Partition the **first $W$ original positions** into consecutive rows of lengths $T,2T,\ldots,rT$. In each row one can retain an alphabet $B_j$ of ordinary block sums such that all sums obtained by independently choosing one entry from each row are distinct in $\mathbb F_p$, and

```math
          \ln |B_j|=(1+O_\epsilon(\eta))\,j\eta Q
          \quad(1\le j\le r),\qquad
          \prod_{j=1}^r |B_j|=p^{1-o(1)} .
```

The rule uses only the prime and the original subset counts. For an exact algorithm, choose any positive rational $a=A/B$ within $\eta^2$ of $\eta$ by interval arithmetic. Positivity follows since adding a nonzero site strictly enlarges a proper nonempty subset in a prime cycle. Stop when $Y_t^B\ge p^A$, and use $a$ in the formula for $r$, whose floor is then decidable by algebraic comparison. This variant has the same estimates since $a/\eta=1+O(\eta)$. Among the finitely many row alphabets with joint injectivity, maximize $\min_j j^{-1}\ln |B_j|$, breaking ties using the standard residue representatives. The existence bound below applies to that maximizer, and every row is bounded above by its ordinary support. Only the proof of existence uses the recovered unit. At the crossing and at $T-1$ the additive error is $O_\epsilon(\eta^2 Q)$, and $I(H)/H=1-O(H)$ with $H=O_\epsilon(u)=o(\eta)$. This gives $TH=\eta Q(1+O_\epsilon(\eta))$ and hence

```math
 WH/Q=(1-\eta^{1/4})^2+O_\epsilon(\sqrt\eta),\qquad
 d\ln(2+6W)=O_\epsilon(\eta^2 Q).
```

The norm bound gives exact reduction for every word through $W$. For a row of length $b=jT$, start with one representative of each native block sum. Choose one and discard every remaining sum whose difference from it has absolute value at most $3W$ at every expanding embedding. At every other embedding any such signed difference has absolute value at most $b$. Distinct algebraic integers are at distance at least one in the normalized Euclidean embedding norm by AM–GM and the integer norm. Packing balls of radius $1/2$ therefore removes at most $(1+6W)^d$ points per choice. This leaves at least $\exp(b I(H)-d\ln(1+6W))$ choices. In the last differing row the unshifted difference exceeds $3W$ at some expanding embedding. After dividing by that row's initial power, all earlier terms together have modulus at most $W$ there. This proves simultaneous injectivity, which transfers to $x$. The native upper bound on $Y_b$ gives the other side of the row estimate. [Spacing argument at expanding embeddings](../../solved-conjectures/research/lehmer-mahler-measure/triangular-binary-products-at-individual-salem-prime-reductions.md#variable-row-lengths-for-all-reciprocal-signatures)

## If the Mahler minimum tends to zero at any speed

Let $L(D)$ be the minimum log Mahler measure of a nontorsion algebraic unit of degree at most $D$, for $D\ge2$. The minimum exists by finiteness at bounded degree and measure. Suppose $L(D)\to0$, which is exactly the failure of Lehmer. The following assertions apply even when $\mathcal D=+\infty$. For all sufficiently large primes, uniformly in the eligible multipliers, one has

```math
 \ln Y_n\ge(1-o(1))nL(n),\qquad
 g_n\ge(1-o(1))L(n)\quad\text{if }h_n\le(1-\epsilon)Q .
```

Let $r_p(x)$ be the first positive integer $r$ with $\prod_{j=1}^r Y_{jn}(x)\ge p$. Uniformly over the same order range,

```math
                 r_p(x)\sqrt{L(n)}\le\sqrt{2\ln2}+o(1).
```

All three bounds are simultaneously sharp. For every sufficiently large integer $J$, except for $O((\ln J)^3)$ integers $k$ in $[J,2J]$, the following holds **for every integer bit width** $2^k\le n<2^{k+1}$. There are $2^{n-o(n)}$ distinct primes of this bit width, each admitting an eligible $x$ for which all three estimates below hold simultaneously.

```math
   \frac{\ln Y_n(x)}{n L(n)}\longrightarrow1,\qquad
   \frac{g_n(x)}{L(n)}\longrightarrow1,\qquad
   r_p(x)\sqrt{L(n)}\longrightarrow\sqrt{2\ln2}.
   \tag{3}
```

The errors tend to zero uniformly over the indicated bit widths and chosen marks as $J\to\infty$. The same chosen marks satisfy (1), including its statement for the individual Shannon increments, even when $L(n)\ln n$ fails to tend to zero. The count in (3) can be a vanishing fraction of the primes of that bit width.

For the uniform lower bound on the individual increment, consider any sequence on which $g_n/L(n)$ stays bounded. Then $g_n\to0$ and the inverse proved above gives $L(n)\le H\le(1+o(1))g_n$. For the support and product estimates put $f=1/L(n)$, which tends to infinity and is $O(F(n))$ by Dobrowolski. At each width $m=jn$ with $1\le j\le C\sqrt f$ for fixed $C$, use the stable filtration with cutoff $w=f^{1/4}$ as in the long-word estimate. At a positive equal pair the compared width is $t=m-O(Q/w)=(1-o(1))m$ and the marked factor has degree at most $Q/w<n$. The native collision exponent per digit is at least $I(L(n))=(1-o(1))/f$, or $\ln2$ if the projection distinguishes all the words. The loss in the log collision estimate is $O((Q/w)\exp[-c e^{2w}])=o(n/f)$. If the whole lattice lies below the cutoff, bounded digits give

```math
   \ln Y_m\ge\frac{(1-o(1))(\ln2)Q}{w+\tfrac12\ln\ln f+O(1)}
        \gg \frac{Q}{f^{1/4}} .
```

This exceeds $m/f=O(Q/\sqrt f)$. Hence $\ln Y_{jn}\ge(1-o(1))jnL(n)$ uniformly in this range, including $j=1$. Sum in $j$ to prove the product bound. Only the lower estimate on the single marked factor has been replaced in the long-word argument. [Filtration, projected collision error and bounded-digit alternative](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#a-long-prefix-at-one-prime)

To prove sharpness put $B_i=-\ln L(2^i)$. These numbers are nondecreasing and $B_i\le3\ln i+O(1)$ by Dobrowolski. Set $s_k=\lceil5\log_2(k+2)\rceil$. Summing $B_{k+1}-B_{k-s_k}$ for $J\le k\le2J$ costs $O((\ln J)^2)$ because each nonnegative increment of $B_i$ occurs $O(\ln J)$ times. Thus at most $O((\ln J)^3)$ indices have a difference larger than $1/\ln J$. For every remaining $k$ and each bit width in its range, $D=\lfloor n/(\ln n)^4\rfloor$ satisfies

```math
                L(n)\le L(D)\le e^{1/\ln J}L(n).
```

Choose a minimizing unit at cutoff $D$, of actual degree $d\le D$ and log measure $H=L(D)$. The effective degree-one prime estimate gives $2^{n-o(n)}$ reducing rational primes in $(2^{n-1},2^n)$ after excluding roots of order at most $2n^2$. To apply the interval estimate, take an auxiliary prime between $0.90\cdot2^n$ and $0.95\cdot2^n$ by the prime number theorem, and take a fixed relative interval below it contained in the required dyad. The log discriminant and degree term are $O(D\ln D)=o(n)$. The product of the low-order norms removes at most polynomially many primes. [Degree-one primes for a moving unit](../../solved-conjectures/research/lehmer-mahler-measure/a-nearby-smaller-eligible-prime-field-for-a-marked-unit.md#counting-degree-one-primes-in-the-interval)

At those roots the embedding bound gives $\ln Y_t\le tH+d\ln(2+4t)$. For $n\le t\le 2Q/H$, the additive error is $O(n/(\ln n)^3)=o(n L(n))$. Here $1/L(n)=O(F(n))$ is essential for the relative error. This gives the matching upper bound for $\ln Y_n$ and $g_n\le h_n/n$, with $h_n=o(Q)$. It gives the matching lower bound for $r_p(x)$ by summing the same upper bound through $j\asymp 1/\sqrt{L(n)}$. Finally $d\ln(2+4Q/H)=o(Q)$ for this chosen source regardless of the speed at which $L(n)$ decreases. Its exact norm comparison and $g_n/H\to1$ prove the profile and the single-bit statements as above. This proves (3).

At these same primes the triangular construction already works with the originally prescribed row lengths $n,2n,\ldots,rn$. Take the last $r$ with $W=n r(r+1)/2$ satisfying $WH+2d\ln(2+6Q/H)\le Q$. Then $r\sqrt{L(n)}\to\sqrt{2\ln2}$, since the last possible row contributes $O(Q\sqrt H)=o(Q)$ to $WH$. The first row already has $nH\gg d\ln(2+6Q/H)$. Applying the spacing argument therefore gives $\ln|B_j|=(1+o(1))jnL(n)$ simultaneously in every row, with total log product $(1-o(1))Q$ and all endpoint tuples distinguishable from their one ordinary sum.
