# How dense a returning signed polynomial can be at a small unit

For an algebraic unit $\alpha$ with logarithmic Mahler measure $H>0$, choose a random width-$`m`$ mask $J$ with each position present independently with probability $v$. Write $s_J$ for the fraction of signings on $J$ whose sum of powers of $\alpha$ vanishes. The two-word argument for a lower bound at $v\le1/2$ extends to every $v<1$ by an analytic estimate on the Boolean noise operator. At every fixed $v\in(0,1)$ the width exponent of $\mathbb E_v s_J$ is $H+O_v(e^{-c_v/H})$ at every sufficiently small fixed source, uniformly in its degree in the leading estimate. Width goes to infinity first.

Consequently the asymptotic count of masks saving a given fraction of the signing cost is now sharp on **both sides** of the typical density. For each fixed $0<\epsilon<1/2$, at a source with sufficiently small $H$ one can choose masks with only $O(H\log(2/\epsilon))m$ missing positions while retaining at least $\exp[-(1+\epsilon)mH]$ of their signings at every sufficiently large width. The small-$`H`$ conclusions apply along any sequence of nontorsion units with $H\to0$, if one exists.

## A noise estimate for any coloring of the cube

Let $f$ be a finite coloring of the fair $m$-cube. If $U,V$ are fair words with independent coordinate pairs correlated by $t$, write $P(t)=\Pr(f(U)=f(V))$. Let $W_j$ be the sum of the squared Walsh coefficients of all fiber indicators on level $j$. Then $P(t)=\sum_{j=0}^m W_j t^j$, $W_j\ge0$, and $P(0)>0$. There is a second representation

```math
 P(t)=2^{-m}\sum_{J\subseteq[0,m)}a_J(1-t)^{|J|}(1+t)^{m-|J|},
 \qquad a_J=\Pr[f(U)=f(U\mathbin{\triangle}J)]\ge0.
```

For the additive endpoint map $a_J=s_J$ and $t=1-2v$.

Fix $0<w\le1/4$, $|t|\le1-2w$, $R=1-w/2$ and $L=\log(P(R)/P(0))$. For every $0<\ell\le w/4$,

```math
 \log\frac{P(0)}{P(t)}
     \le \frac{C}{w} L\log(e/\ell)+\frac{C m\ell}{w}.                  \qquad (1)
```

Indeed $|P(z)|\le P(R)$ on the complex disk $|z|\le R$ by the nonnegative Walsh coefficients. Choose $r$ between $1-5w/4$ and $1-w$ avoiding zeros on its boundary. Jensen's formula bounds the number of zeros inside $r$, with multiplicities, by $L/\log(R/r)\le C L/w$. Divide $P(z)/P(0)$ by the disk-$`r`$ Blaschke factors for those zeros. The quotient $g$ has modulus at most $e^L$ in the disk by the maximum principle; also $|g(0)|\ge1$. Harnack's inequality for $L-\log|g|$ gives $\log|g(x)|\ge-CL/w$ throughout the interval of length $\ell$ centered at $t$. A factor associated to a zero $a$ has modulus $r|x-a|/|r^2-\bar a x|\ge |x-a|/(2r)$. The mean of $\log|x-a|$ on that interval is at least $\log\ell-C$, obtained by moving the zero to the real midpoint for the minimum. Averaging the logarithm of the product therefore gives some $x$ in the interval with $\log(P(x)/P(0))\ge-(C/w)L\log(e/\ell)$. The positive Bernstein representation gives $|(\log P)'(x)|\le m/(1-|x|)\le Cm/w$ there. Moving back to $t$ proves (1). This argument also applies directly to the endpoint coloring at every single prime.

## Applying the bound near a unit

For $r$ nearest $1/(2H)$, the binomial truncation estimate gives, uniformly for $v\ge w/4$, $q=1,2$, and $w/H$ sufficiently large,

```math
 \mathbb E_v s_J^q\le\exp[-qmH+C mH e^{-c w/H}].                       \qquad (2)
```

To see the dependence on $w$, take the cutoff $l=\lfloor vr/2\rfloor$. The probability $\Pr(\mathrm{Bin}(r,v)<l)$ is at most $e^{-vr/8}$. The retained Gaussian ratio has logarithm $-rH+O(e^{-cvr})$ by Poisson summation. Since $q$ is bounded and $rH$ stays close to $1/2$, taking the log and dividing by $r$ gives (2). The absolute characteristic-function bound in the binomial argument holds also when $v>1/2$. [Binomial bound on arbitrary retained positions](the-moment-threshold-for-signs-returning-on-a-random-disagreement-mask.md#the-binomial-bound-at-every-width)

For the fair collision $P(0)$, Cauchy–Schwarz and the number of ordinary binary endpoints give $P(0)\ge e^{-mH-O_\alpha(\log(2m))}$. Take $P(R)$ in (1) at occupancy $w/4$. Then

```math
                 L\le C mH e^{-c w/H}+O_\alpha(\log(2m)).
```

For any $v\in[w,1-w]$ take $t=1-2v$ in (1). For example with $\ell=w H^2/8$, if $w=K H\log(1/H)$ and $K$ is a sufficiently large absolute constant, this yields for every fixed small source

```math
 \mathbb E_v s_J\ge \exp[-m(H+C H^2)-O_{\alpha,H}(\log(2m))] .        \qquad (3)
```

In fact $w^{-1}H e^{-cw/H}\log(e/\ell)=O(H^2)$ for this choice of $K$. Given a fixed compact interval of occupancies strictly inside $(0,1)$, use a fixed $w$ instead and take $\ell=e^{-c'w/H}$ for small enough $c'>0$. The leading error in (3) is then $O_w(e^{-c_w/H})$ in place of $O(H^2)$. The convolution lower bound from independently returning adjacent blocks proves existence of the width limit for $-m^{-1}\log\mathbb E_v s_J$. These estimates include every fixed occupancy above one half.

## Mask counts at high density

Fix $0<\delta<1$ and $0<\lambda<1-\delta$. Write $`E_m=\{J:s_J\ge e^{-(1-\delta)mH}\}`$. With $h$ the binary entropy in nats, the upper and lower iterated limits agree in

```math
 \lim_{a\downarrow0}\lim_{H\to0}\lim_{m\to\infty}
 \frac1m\log \#\{J\in E_m:\big||J|/m-\lambda\big|\le a\}
    =(1-\delta)h\!\left(\frac{\lambda}{1-\delta}\right).                \qquad (4)
```

The generating-function upper bound already holds on the full stated range. For the lower bound set $v=\lambda/(1-\delta)$, fix a small $\epsilon>0$ and use $n=\lfloor(1-\delta-\epsilon)m\rfloor$ biased sites followed by an empty suffix. Equations (2) and (3) with fixed $v$ and Paley–Zygmund show that $s_J\ge\tfrac12\mathbb E_v s_J$ with probability at least $e^{-O_v(n e^{-c_v/H})-O_{\alpha,v,H}(\log(2n))}$. A fixed-width density neighborhood $\big||J|/n-v\big|\le\eta$ can be imposed as its complement has probability $\le2e^{-2\eta^2 n}$. Every mask in this neighborhood has biased probability at most $e^{-n h(v)+O_v(n\eta)}$. For fixed $\epsilon,\eta$, all sufficiently small $H$ and then all sufficiently large widths, the slack $\epsilon mH$ absorbs the signing error from (3) and its polynomial factor. The masks counted this way meet the required threshold. Taking $\epsilon,\eta$ small in terms of the final window $a$, then $a\downarrow0$, proves (4), including the range $\lambda>(1-\delta)/2$. [Generating-function upper bound and the lower-density construction](how-many-positions-remain-when-returning-signs-are-abundant.md)

For a near-full version choose $w=K H\log(1/H)$ as in (3) and set $v=1-w$. Paley–Zygmund gives $s_J\ge\tfrac12\mathbb E_v s_J$ with probability at least $\exp[-C mH^2-O_{\alpha,H}(\log(2m))]$. A binomial tail bounds the probability of more than $2wm$ missing positions by $e^{-cwm}$, which is smaller at fixed small $H$ and large $m$. Thus both requirements hold simultaneously. On these masks at least $2^{|J|}\exp[-m(H+C H^2)-O_{\alpha,H}(\log(2m))]$ distinct signed polynomials vanish at $\alpha$. The argument allows missing positions; existence or multiplicity when every coefficient must be a sign requires an additional argument. For fixed $H<\log2$ all the signing counts transfer to a scalar root of the unit's minimal polynomial at any $m$-bit prime once $m$ is sufficiently large for that source, since the nonzero norms of signed differences are bounded by $m^{\deg\alpha}e^{(m-1)H}<2^{m-1}$.

## Propagation down to a linear density of missing positions

There are absolute $a,K>0$ such that for every sufficiently small $H$ and every prescribed hole probability $u$ with $KH\le u\le1/8$,

```math
  \lim_{m\to\infty} -\frac{1}{m}\log\mathbb E_{1-u}s_J
       \le H+H e^{-a u/H}.                                              \qquad (5)
```

Here the subscript $1-u$ is the occupancy. For the proof let $E(y)$ be the positive part of this width exponent at hole probability $y$ minus $H$. On $1/8\le y\le1/4$ the fixed-compact estimate proves $E(y)\le H e^{-a y/H}$ after decreasing $a$. Propagate the bound from $2u$ to $u$ in finitely many stages for each fixed source.

Put $s=u/H$, $z_0=-1+4u$. The supremum of $|P|$ in the disk of radius $3u$ around $z_0$ is at most $P(1-u)$ by the nonnegative Walsh coefficients. Equation (2) at occupancy $u/2$ gives $m^{-1}\log P(1-u)\le-H+C H e^{-cs}$. Relative to $P(z_0)$ the excess log supremum divided by $m$ is therefore at most $E(2u)+C H e^{-cs}+o_m(1)$. In coordinates scaled to this disk the target $-1+2u$ has modulus $2/3$. The Blaschke-factor averaging step of (1), now with fixed interior radii, gives a point of hole bias $u'=u(1+O(\eta))$ within a relative interval of length $\eta$, for which

```math
 -\frac1m\log P(-1+2u')\le H+E(2u)+
       C\big[E(2u)+H e^{-cs}+o_m(1)\big]\log(e/\eta)+o_m(1).
```

Set $\eta=e^{-2as}/s$ with $2a<c$. Under the induction hypothesis this is $H+C H(1+s)e^{-2as}+o_m(1)\lt2H$ for large absolute $K$ and sufficiently large $m$. The contribution of masks having more than $4um$ holes is at most their binomial probability $e^{-c' um}$, negligible compared with $e^{-2Hm}$ on increasing $K$. On all remaining masks the likelihood ratio on moving from bias $u'$ to $u$ is at least $e^{-C m u\eta}$ by comparing the two Bernoulli probabilities of each mask. The conditional signing probabilities on the mask are the same at either bias. As $u\eta=H e^{-2as}$, passage to the width limit gives $E(u)\le C H(1+s)e^{-2as}\le H e^{-as}$ for $s\ge K$. This proves (5).

On these dense masks the second moment still satisfies (2) with a fixed positive lower bound on occupancy, hence error $O(H e^{-c/H})$ per site. Using (5) and Paley–Zygmund, for fixed $s\ge K$ and small $H$, a set of masks of probability at least $\exp[-C mH e^{-a's}+o(m)]$ has $s_J\ge\exp[-m(H+C H e^{-a's})+o(m)]$ with some absolute $a'>0$. The estimates hold also for $s=u/H$ throughout the range in (5), after decreasing $a'$. The binomial probability of a hole count outside $[um/2,2um]$ is at most $2e^{-c um}$, so this interval can be imposed simultaneously. For a given $\epsilon$ take $s$ a sufficiently large absolute multiple of $\log(2/\epsilon)$ to obtain the stated fixed relative accuracy and linear hole density.

## An exact number of occupied positions

Write $v=1-u$, $k_m=2\lfloor v m/2\rfloor$, and let $a_m(v)$ be the mean of $s_J^2$ over $|J|=k_m$. With absolute constants, for $KH\le u\le1/8$ (enlarge $K$ if necessary),

```math
 2H-C H e^{-c/H} \le \liminf_m -m^{-1}\log a_m(v)
  \le \limsup_m -m^{-1}\log a_m(v) \le 2H+C H e^{-c u/H}.               \qquad (6)
```

For the left side, apply (2) at occupancy $v$ and condition on its central even weight, at polynomial cost for each fixed $v$. For the right side one must account for the entropy change under fixing the weight. Put $s=u/H$ and take $`\gamma=\sqrt{uH}\,e^{-b s}`$ for an absolute $b>0$ small enough below. Use occupancies $v_-=v-2\gamma$ and $v_+=v+2\gamma$. Their hole probabilities are comparable to $u$ and at least $KH/2$. Use (5) on that slightly larger range (and the compact bound if one bias is just outside it). By (2), (5) and Paley–Zygmund, at either bias there is probability at least $\exp[-C n H e^{-a''s}+o(n)]$ of $s_J\ge\exp[-n(H+C H e^{-a''s})]$ at width $n$, with absolute $a''>0$. At these biases the chance that $||J|/n-v_\pm|>\gamma$ is at most $2e^{-c n\gamma^2/u}$. Choose $2b<a''$ and increase $K$ so that this can be discarded. Pigeonholing a weight within each interval, for all sufficiently large $n$ we get two weights $k_\pm=n w_\pm$ and two families of masks of sizes at least

```math
            \exp[n(h(w_\pm)-C H e^{-a''s})+o(n)] .
```

Indeed the biased probability of a single mask on that exact layer is $\exp[-n(h(w_\pm)+D(w_\pm\Vert v_\pm))]$, where the binary relative entropy $D$ is nonnegative. This exact-layer count avoids any first-order loss from the tilt.

Fix such an $n$, with $w_-<v<w_+$. Concatenate an ordered list of the two kinds of rich blocks, with rational proportions chosen so the combined density $v'$ approaches $v$ from above. Each resulting long block has the same length $N$ and weight $k_0=Nv'$, and its signing fraction is at least the product of the individual bounds. With $t$ the proportion of minus blocks, its log number of choices per site is at least $t h(w_-)+(1-t)h(w_+)-C H e^{-a''s}+o_n(1)$. On this interval $|h''|\le C/u$, so this is at least $h(v')-C\gamma^2/u-C H e^{-a''s}+o_n(1)$.

For each fixed uniform block length $N$ and weight $k_0$, the attainable weights of signed relations modulo $k_0$ include the residue of every even integer. Indeed the weights form an additive semigroup and their gcd divides two by the endpoint-overlap construction. Fix one auxiliary returning block for each such residue. For all sufficiently large $m$ concatenate enough independent rich blocks to attain $k_m$ minus the auxiliary weight, append the auxiliary block, then pad with zeros. This fits since $v'>v$; the rich part occupies a fraction tending to $v/v'$ and the auxiliary part has bounded length. Divide by $\binom m{k_m}$ and square the product of signing fractions. After the width limit let $v'\downarrow v$ and take $n$ arbitrarily large. The two entropy terms $h(v')v/v'$ and $h(v)$ cancel in the limit. The residual error is $O(H e^{-a''s}+\gamma^2/u)=O(H e^{-c s})$, proving (6). [Residue calculation for even target weights](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md#which-exact-weights-can-be-joined)

In fact the exact even-weight exponent in (6) has a limit even for irrational $v$. Fix a single returning block of length $l$ and weight $w>vl$ from the construction. For arbitrary large $N$, start with the entire weight $k_N$ family, keeping its unnormalized sum of squared signing fractions, and append the same fixed number $t$ of copies of this denser block to each mask. Choose $t(w-vl)>2$ to absorb the downward rounding of $k_N$. This costs a fixed multiplicative factor in the sum, and the resulting block density exceeds $v$ by $O(1/N)$. Tiling with these blocks and the finitely many residue corrections for this fixed $N$, as above, gives a lower bound on the normalized log sum at all large widths. Taking $N\to\infty$ along its limsup shows the liminf is at least the limsup, since the tiled proportion tends to one. The binomial layer normalization contributes $h(v)+o(1)$. This proves existence of the asserted limit.
