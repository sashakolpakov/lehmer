# How many disjoint sparse readings retain the entropy of a random labeling?

Take $n$ consecutive powers of a single multiplier. Sample $t$ labeled, pairwise disjoint $k$-subsets of the positions uniformly, with $K=tk\le n$ and $K/n\ge\theta>0$. Read the ordinary subset sum on each labeled group and retain the tuple $X=(X_1,\ldots,X_t)$. Write $s=n/k$, so $\theta s\le t\le s$. As $t\to\infty$ the log number of possible *labeled assignments* is $K\ln s+O_\theta(K)$, from $(n)_K/(k!)^t$. Every coordinate belongs to the original binary sumset $S_n$. Write $H_a$ for Rényi entropy in nats, with orders $0,1,2,\infty$ denoting log support, Shannon entropy, collision entropy and negative log peak, respectively.

## Zero or full asymptotic collision rate in the finite cyclic group

At $n=\lceil\log_2p\rceil$ take $k=\lfloor n/t\rfloor$ and restrict to $x$ of order greater than $2n^2$. For each fixed integer $t\ge2$ put

```math
 R(t)=\liminf_{p\to\infty}\min_x\frac{H_2(X)}{K\ln t}.
```

If Lehmer holds then $1-C/\ln t\le R(t)\le1+O(1/\ln t)$, with $C$ independent of $t$. In fact the upper bound is one in the limit over $p$ for each fixed $t$, since only $O(t)$ sites are unassigned and there are at most $n^{O(t)}t^n$ assignments. If Lehmer fails then $R(t)=0$ for every fixed $t$. Thus a positive rate for even one fixed $t$ implies a rate tending to one as $t$ increases.

For the lower estimate let $b$ be the largest number of sites in the original power list with all their binary sums distinct. The single uniform $k$-subset has collision entropy at least $\ln\binom nk-k\ln(C'n/b)$ when $k\le n/2$. Sample $t$ independent such sets and condition on disjointness. The conditioning probability is $(n)_K/(n)_k^t\ge e^{-K}$, using $(n)_K\ge(n/e)^K$. The conditioned tuple law is therefore pointwise at most $e^K$ times the independent product law. In particular

```math
 H_2(X)\ge t\ln\binom nk-K\ln(C'n/b)-2K
        \ge K\ln s-K\ln(C'n/b)-2K.                                    \qquad (1)
```

Under Lehmer the measured-rank lift at every sufficiently large eligible prime gives $b\ge c n$, with $c>0$ independent of the multiplier and prime. Conversely $H_2(X)\le t\ln |S_n(x)|$. If the gap fails, fixed units of arbitrarily small log measure have eligible reductions at arbitrarily large primes where the native conjugate box bounds $\ln|S_n(x)|/n$ above by their log measure plus $o(1)$. This gives the zero assertion. Unconditionally $n/b\ll F(n)=(\ln n/\ln\ln n)^3$, so (1) already gives $(1-o(1))K\ln s$ whenever $\ln s/\ln F(n)\to\infty$. [Finite sparse-layer collision estimate (6)](how-the-sparser-symbol-in-each-prescribed-block-controls-ordinary-prime-sums.md#how-much-of-the-binomial-count-survives-for-sparse-choices) · [Measured-rank lift](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Eligible root primes for fixed units](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## A sharp transition on a possible small Salem sequence

Let an algebraic unit of degree $d$ have logarithmic Mahler measure $H\to0$. In particular the following is conditional on such a sequence when the units are Salem numbers. Suppose $s\to\infty$, $K/n\ge\theta>0$ and

```math
 \frac{\ln s}{\ln(1/H)}\longrightarrow A\in(1,\infty),\qquad
 d\ln(2n)=o(k\ln s).
```

If the unit has a positive real conjugate $z=e^h>1$ satisfying $\ln(1/h)/\ln(1/H)\to1$, then for every fixed $1<a\le\infty$,

```math
 \frac{H_a(X)}{K\ln s}\longrightarrow
 \min\left\{1,\frac{a}{a-1}\left(1-\frac1A\right)\right\}.              \qquad (2)
```

Use coefficient one at $a=\infty$. All orders from zero through one have limit one. A Salem number satisfies $h=H$. In particular at $s=H^{-2+o(1)}$, the collision entropy has limit one on this scale, and the min-entropy has limit one half. For **every** signature, the right-hand side of (2) is an upper bound for the limsup under the same scaling and degree assumptions. Thus even with mutually disjoint groups covering all the positions, rare labelings can affect the joint moments.

The native conclusions transfer to the actual tuple in $\mathbb F_p$ at any scalar reduction where $d\ln n+(n-1)H<\ln p$. A nonzero native difference of two binary endpoints has nonzero integral norm at most $n^d e^{(n-1)H}$. This condition follows at the natural width from the displayed degree hypothesis, since $k\ln s/n=(\ln s)/s\to0$. [Conjugate box and transfer for a prescribed weight](what-dispersing-the-same-number-of-random-hits-does-to-a-binary-sum.md)

## Concentrating all colors at once

For $1<a\le\infty$ set $\gamma_a=a/(a-1)$, with $\gamma_\infty=1$. For each integer $1\le g\le t$ partition the labels into $g$ cohorts of sizes $t_i$ differing by at most one. Split the original ordered sites into $g$ consecutive intervals of respective lengths $n_i$, obtained by rounding $n t_i/t$ with the total kept equal to $n$. Each has $n_i\ge kt_i$ since $n/k\ge t$, and $n_i\asymp n/g$ with absolute constants. Force the $t_i$ specified labels of each cohort into its own interval. Counting injections into slots shows that this event has probability

```math
        \frac{\prod_i(n_i)_{kt_i}}{(n)_K}\ge (c/g)^K .
```

Inside the event each component of $X$ has at most $|S_{n_i}|$ possibilities after a nonzero scalar rescaling. Hence at any multiplier, including directly in a finite field,

```math
 H_a(X)\le \gamma_a K\ln(g/c)+\sum_i t_i\ln|S_{n_i}|.                   \qquad (3)
```

Indeed mass at least $v$ carried by at most $N$ points forces $H_a\le\ln N+\gamma_a\ln(1/v)$. For an algebraic integer the conjugate box bound gives $\ln|S_b|\le bH+d\ln(2+4b)$. Take $g$ of order $\max(1,sH)$, capped at $t$; here $sH=o(t)$ as $H\to0$, and the cap is eventually immaterial. This gives

```math
 H_a(X)\le\gamma_a K\ln^+(sH)+O_a(K+t d\ln(2n)).
```

The number of assignments gives the other upper bound. These two bounds prove the limsup claim. They also give a zero limiting fraction for all fixed $a>1$ if $s=H^{-1+o(1)}$, under the same degree hypothesis. The cohort event accounts for the fact that two different labels cannot use the same site.

## Reading the largest remaining exponent

Work at the positive real conjugate $z=e^h$, $0<h<1/2$. Take one uniform $k$-subset, with endpoint law $\nu$, and put $N=\binom nk$ and $B=\lceil4\ln(2/h)/h\rceil$. Call an internal gap between consecutive selected exponents short if it is at most $B$. Given a positive remaining sum $y$ and its largest exponent $j$, we always have

```math
 e^{hj}\le y\le e^{hj}/(1-e^{-h}).
```

There are at most $B$ possible integers $j$ in this interval of logarithms. If the gap below $j$ exceeds $B$, the sum strictly below $j$ is at most $e^{hj}e^{-hB}/(1-e^{-h})<(e^h-1)e^{hj}$. Hence $j=\lfloor\ln(y)/h\rfloor$ is forced. The last singleton is also forced. Subtract the selected power and continue downwards. For any given endpoint, the number of words with exactly $l$ short gaps is therefore at most $\binom{k-1}{l}B^l$.

To bound the probability of at least $l$ short gaps, count the possible gap labels. Choose $l$ internal gap labels from the $k-1$ labels. Subtract one from the lengths of all internal gaps. These gaps and the two outer gaps form a uniform weak composition of $n-k$ into $k+1$ parts. Once the specified $l$ values are fixed, the number of completions is at most $\binom{n-l}{k-l}$. Each fixed value takes at most $B$ choices under the short-gap restriction, so the mass of the class with exactly $l$ short gaps is at most $\binom{k-1}{l}(B/s)^l$.

Write $\nu_l$ for the subprobability assigned to that class. Its largest atom is at most $\binom{k-1}{l}B^l/N$. By $`\|\nu_l\|_a\le\|\nu_l\|_1^{1/a}\|\nu_l\|_\infty^{1-1/a}`$ and the triangle inequality, including the limiting supremum norm,

```math
 \|\nu\|_a\le N^{-(1-1/a)}(1+B s^{-1/a})^{k-1}.
```

Conditioning independent copies on the disjointness event as in (1) yields the finite bound for the joint tuple

```math
 H_a(X)\ge t\ln\binom nk
       -\gamma_a t(k-1)\ln(1+B s^{-1/a})-\gamma_a K .                    \qquad (4)
```

This uses positivity at the expanding embedding. Under (2), $\ln B=\ln(1/H)+o(\ln(1/H))$ and $\ln\binom nk=k\ln s+O(k)$. Dividing (4) by $K\ln s$ gives the required lower limit. The degree hypothesis implies $k\to\infty$. For $a\le1$, use monotonicity and any fixed $a'$ strictly between one and $A$. This completes (2).

In the finite-group criterion above, a fixed number of groups with positive rate would establish exponential growth for the ordinary word. The distinction in (2) quantifies what increasing that number buys on a hypothetical sequence of small real units.

## Three ordinary readings per label at a complex expanding conjugate

The same transition holds in arbitrary argument when a complex expanding conjugate $z$ has $h=\ln|z|$ with $\ln(1/h)\sim\ln(1/H)$, if each label reports three ordinary sums. The three masks can be chosen from a fixed menu of $O(n)$ partitions that uses only the site indices. Thus the finite-prime observations can all be performed in the original additive group.

For example, try the phases $\omega=l/(24n)$ for $0\le l<24n$. Classify the exponent $j$ by which of three equal arcs contains $e^{2\pi i j\omega}$. There is a tested $\omega$ within $1/(48n)$ of $\arg(z)/(2\pi)$ modulo one. In a class at this $\omega$, the true arguments of $z^j$ all lie within angle $\pi/3+\pi/24<\pi/2$ of that class's center. Every partial sum of that class has modulus at least $c>0$ times the largest modulus of any of its summands, by projection onto the central ray. All three readings are of binary subsets.

Given the three remaining sums, write $M$ for the maximum of their moduli. Their largest remaining exponent satisfies $c e^{hj}\le M\le e^{hj}/(1-e^{-h})$. If the gap below it exceeds $B$, every other summand together has total absolute value $o(h)e^{hj}$ for $B=\lceil C\ln(2/h)/h\rceil$ with a sufficiently large absolute $C$. Its class has the largest modulus and rounding $\ln(M)/h$ to the nearest integer recovers $j$. At a short gap there are at most $B$ candidate exponents, each with a known class. This gives (4) for the joint three-reading law. For a single cohort interval and a single label, the three coordinate supports each lie in a translated binary support at that length, up to a scalar factor. The log support term in (3) therefore increases by at most a factor of three. At $g$ of order $sH$ this affects only the error $O_a(K+t d\ln(2n))$. The input entropy cap is unchanged, since the readings are deterministic functions of the labels. Both sides of (2) follow at this tested angle, including after exact reduction. Since all $3t$ outputs belong to the ordinary support, the log support of their tuple is always at most $3t\ln|S_n(x)|$. This covers, for example, sources with a bounded number of expanding conjugates, since $\max_\sigma\ln^+|\sigma\alpha|$ then differs from $H$ by at most a constant factor. A uniform guarantee for the original one-sum reading at every complex expanding direction is still open.
