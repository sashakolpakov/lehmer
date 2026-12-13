# When low cosine energy returns at many shifts of one orbit

Let $n=\lceil\log_2p\rceil$, let $`\mathop{\mathrm{ord}}_p(x)>2n^2`$ and write $Y_m(x)$ for the number of ordinary binary sums on $1,x,\ldots,x^{m-1}$. For a set of positions $U$ put

```math
 E_U(s)=\sum_{j\in U}\sin^2(\pi s x^j/p),\qquad
 B=\{s\in\mathbb F_p:E_{[0,n)}(s)\le an\}.
```

Use a positive per-site rate $h=A/f\to0$ from either of the following degree bounds. Take $f=(\ln n/\ln\ln n)^3$ and any fixed finite $0<A\le\mathcal D$, where $\mathcal D=\liminf_{d\to\infty} f(d)\ln M(\alpha)$ over nontorsion algebraic units of degree $d$. In particular $A=9/4$ works. Alternatively take $A=1$, $f=1/L(n)$ when the minimum $L(n)$ of the positive logarithmic Mahler measures of algebraic units of degree at most $n$ tends to zero. Write $o(nh)$ for errors on the scale of the original word.

For every $a\to0$ one has $|B|/p\le\exp[-(1-o(1))nh]$ at every eligible mark. Assume in addition that $h/a\to0$ and that the actual mark satisfies $\ln Y_n(x)=(1+o(1))nh$. Then

```math
             |B|/p=\exp[-(1+o(1))nh].                              \tag{1}
```

Two kinds of correlations can be measured on this same set.

- Fix $C$. Take any collection of starting positions in an interval of length $Cn$, and let $U$ be the union of their length-$`n`$ windows. For a nonempty collection the proportion of frequencies passing the test $E\le an$ at **every** start is $\exp[-|U|h+o(nh)]$, uniformly in the collection. In particular for $0\le j\le n$ the conditional log probability, given $s\in B$, that $x^js\in B$ is $-jh+o(nh)$. Requiring $x^i s\in B$ at every intermediate $0\le i\le j$ gives the same exponent.
- Take $r\ge2$ with $rh/a\to0$ and integers $0\le j_1<\cdots<j_r$. Write $D=j_r-j_1$. For each $g\in\mathbb F_p^\times$ put $P(g)=p^{-1}|\bigcap_i g^{-j_i} B|$. **Every** $g$ satisfies $P(g)\ge\exp[-(1+o(1))rnh]$. For any fixed $0<\epsilon<1$, the number with $P(g)\ge\exp[-(1-\epsilon)rnh]$ is at most $D\exp[(1-\epsilon+o(1))rnh]$. Thus the largest exceptional set permitted by this estimate occupies a vanishing fraction of each sufficiently long interval of distinct powers $g=x^t$ when its length dominates that bound. The estimate applies to a single common lag $t$ with the successive tests at $0,t,\ldots,(r-1)t$ by taking $j_i=i-1$. The order threshold alone need not supply an interval of that length.

Earlier full-orbit estimates give exact factorization of binary collision probabilities outside a quotient of difference sets. Earlier short-window alignment estimates apply at selected prime reductions with a controlled degree. Here the events are hard energy thresholds, the sources can move with the observed prime, and the location of the windows can range from complete overlap to synchronized distant shifts. [Binary collision correlations under scalar shifts](../2026-12-12/common-fourier-frequencies-and-synchronized-shifts-of-slow-multipliers.md) · [Earlier short-window alignment and survival bound](../2026-12-12/how-many-fourier-frequencies-align-at-the-selected-prime-multiplier.md)

## A positive Fourier majorant on the union of the sites

For $0<u<1$ define $K_U(s)=\prod_{j\in U}(1-u\sin^2(\pi sx^j/p))$ and $\kappa_U=p^{-1}\sum_s K_U(s)$. It averages the fair binary collision probability over the mask obtained by independently retaining each site of $U$ with probability $u$. Let $N=\lceil C'\ln p\rceil$ for a fixed $C'$ such that $[0,N)$ contains the windows after a common translation. This translation is an invertible dilation of the frequency. Suppose $|U|\ge n$ and $N=O_C(n)$.

If the dissociated rank $b$ of the $N$ positions is at most $K_Cnh$ for a fixed constant $K_C$, the small-rank inverse produces a marked nontorsion algebraic unit $\alpha$ of degree $O_C(nh)<n$ and log Mahler measure $H=O_C(h)$ with $H\ge(1-o(1))h$. Every modular fiber on any mask of $l$ sites contains at most $\exp(l\eta)$ native endpoints, with $\eta=O_C(h^{-1}e^{-c_C/h})$. Cauchy–Schwarz on the native masses inside each modular fiber bounds the modular collision by $e^{l\eta}$ times its native counterpart. The degree bound defining $h$ gives the lower bound on $H$. [Inverse at measured rank, including the all-mask and order estimates](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

The native random-mask estimate gives

```math
       \kappa_U\le\exp[|U|\eta-|U|H(1-C_0 e^{-c_0u/H})],
       \qquad H\le u\le1 .                                            \tag{2}
```

It permits arbitrary positions. Its proof groups their exponents into progressions, bounds a Gaussian sum over each progression's relation lattice by a factor per retained site, and sums the group sizes. Empty positions can be left out of each progression using the same lattice bound on a subset of powers. [Random-mask theta estimate, equation (3)](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites) · [Gaussian bound on arbitrary exponent sets](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

Choose $u=h/\sqrt{\max(a,h)}$. Then $u/h\to\infty$, $u\to0$ and $ua=o(h)$. Concavity gives $K_U(s)\ge\exp[\ln(1-u)E_U(s)]$. Thus the uniform probability of $E_U\le 2a|U|$ is at most $\exp[-(1-o(1))|U|h]$.

For completeness the same probability bound holds when $b>K_Cnh$ with $K_C$ sufficiently large. Take a dissociated set of $b$ sites and intersect each of its fewer than $2N$ relevant shifts with $U$. Every site of $U$ appears $b$ times. On the tested event the full cosine sum on $U$ is at least $(1-4a)|U|$. One shifted intersection therefore has cosine sum at least $c_Cb$ for some fixed $c_C>0$. The product of $1+t\cos(2\pi sx^j/p)$ over that intersection averages to one by dissociation. Since $\ln(1+tv)\ge tv-t^2$ for $0<t\le1/2$ and $|v|\le1$, a suitable fixed $t=t_C$ makes the probability of this event at most $2N\exp(-c_C' b)$. With $K_C$ large this is at most $\exp(-2|U|h)$ since $nh\gg\ln n$. Taking $U=[0,n)$ proves the claimed every-mark upper bound on $|B|$.

## What overlap costs

At a mark attaining $\ln Y_n(x)=(1+o(1))nh$, the rank on the fixed longer interval used above is $O_C(nh)$ by splitting it into boundedly many $n$-site intervals and using the product of their support sizes. Thus (2) applies at every such mark after increasing $K_C$ if needed. For its original prefixes one has $\ln Y_m(x)=mh+o(nh)$ uniformly over $0\le m\le n$. [All-prefix estimate at every extremal mark](../2026-12-12/how-one-short-block-excess-raises-the-original-prime-support.md)

An irredundant covering of $U$ by the tested windows has multiplicity at most two. If three equal-length intervals contain a common site, the middle one in start order lies in the union of the other two. Thus the number of windows in this subcover times $n$ is at most $2|U|$. Passing every test implies $E_U\le2a|U|$, giving the upper bound from (2).

In the opposite direction, $U$ splits into $O_C(1)$ consecutive pieces of lengths at most $n$, since each component contains an $n$-site interval. The support on $U$ has size at most $\exp[|U|h+o(nh)]$ by the prefix estimates and submultiplicativity. The mean of $F_U(s)=\prod_{j\in U}\cos^2(\pi s x^j/p)$ is the fair collision probability $J_U$, at least the reciprocal support. Outside the simultaneous event some window has energy above $an$, whence $F_U(s)\le e^{-E_U(s)}\le e^{-an}$. The event has probability at least $J_U-e^{-an}=\exp[-|U|h+o(nh)]$ in the sense of a lower bound, since $a/h\to\infty$. This proves the overlap assertion and (1).

## A common lag in many dilations

Write $K=K_{[0,n)}$, $\kappa=\kappa_{[0,n)}$. From (2), $\kappa\le\exp[-(1-o(1))nh]$. On $B$, $K\ge\exp[-o(nh)]$. The Fourier coefficients of $K$ give a probability law $\nu$ because each factor has nonnegative coefficients and $K(0)=1$. Its zero mass is $\kappa$. For $J(g)=\mathbb E_s\prod_i K(g^{j_i}s)$, Fourier inversion gives

```math
        J(g)\ge \kappa^r,\qquad
        \sum_{g\ne0}\big(J(g)-\kappa^r\big)\le D(1-\kappa^r).
                                                                    \tag{3}
```

Indeed the independent Fourier coefficients $v_i$ sampled from $\nu$ contribute if $\sum_i v_i g^{j_i}=0$. The all-zero tuple contributes everywhere. Every other tuple gives a nonzero polynomial after dividing out the smallest specified power of $g$, and its degree is at most $D$. The count of nonzero roots is at most $D$, also when this exceeds the size of the field. On the hard intersection the product is at least $\exp[-o(rnh)]$. The stated exceptional count follows from (3), since $\kappa^r$ is exponentially smaller than the indicated enhanced intersection for fixed $\epsilon$.

For the universal lower bound use the full fair products instead. Their joint mean is at least $J_{[0,n)}^r$ by positivity and the all-zero Fourier tuple. Off the intersection the product is at most $e^{-an}$, because at least one window exceeds its threshold. At a minimizing mark $J_{[0,n)}\ge Y_n^{-1}=\exp[-(1+o(1))nh]$. This proves the lower bound under $rh=o(a)$, with no restriction on the dilations.

There is an independent-dilations version. For uniform independent $g_i\in\mathbb F_p^\times$ the average of $\mathbb E_s\prod_i K(g_i s)$ is exactly $p^{-1}+(1-p^{-1})[(p\kappa-1)/(p-1)]^r\le p^{-1}+\kappa^r$. The nonnegative excess over $\kappa^r$ therefore has mean at most $p^{-1}$. An enhancement by a fixed relative fraction of the exponent $rnh$ occurs for at most a proportion $p^{-1}\exp[(1-\epsilon+o(1))rnh]=p^{-1+o(1)}$ of tuples. Drawing the dilations independently from any prescribed sets each of size at least $L$ gives mean excess at most $1/L$ by conditioning on all but one multiplier attached to a nonzero Fourier coefficient.

## An explicit every-prime bound for a small positive cosine bias

For $0<\delta<1$ define $R(\delta)$ as the lower limit, over eligible prime–multiplier pairs with $p\to\infty$, of $-(nh)^{-1}\ln\Pr(E_{[0,n)}\le(1-\delta)n/2)$. This event is a mean cosine of at least $\delta$. Write $\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}$. For all fixed $c,t>0$,

```math
 R(\delta)\ge
 \frac{\delta t/2-\ln\cosh(t/2)
  -\ln\Theta\!\left(e^{2c}\ln(2\coth(t/2))\right)}{c}.
                                                                    \tag{5}
```

In particular

```math
              \liminf_{\delta\downarrow0}\frac{R(\delta)}{\delta^2}
                         \ \ge\ \frac{1}{\ln2}.                       \tag{6}
```

The order of limits first fixes the bias and takes the all-prime lower limit. The constant is a lower bound. For one fixed threshold, (5) gives $R(1/2)>1/5$ with $c=1/2$ and $t=3/4$. Indeed $e\ln(2\coth(3/8))>4.67$, $\ln\cosh(3/8)<0.06873$, and $\Theta(s)\le1+2e^{-s}/(1-e^{-3s})$ gives $\ln\Theta(4.67)<0.01858$.

For the proof use the same rank dichotomy at the original width. If the rank is larger than $Knh$, the translated dissociated-set proof gives a cosine sum at least $\delta b/2$ on one shift. Taking its Riesz-product parameter to be $\delta/4$ costs probability at most $2n e^{-\delta^2b/16}$. Take fixed $K$ large enough in terms of $c,t,\delta$ to cover the right side of (5).

In the remaining ranks use the marked unit from (2). In the native character integral defining $\kappa$, take the thinning parameter $u=th/c$ and the grouping integer $l=\lceil c/h\rceil$. As in the proof of (2), choose $k=le$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$ and group the exponents into $l$ collections. Hölder raises the site factors to the power $l$. Within a collection the $e$ residue classes in use are independent native character tori of the power $\beta=\alpha^k$, with $\ln M(\beta)=lH$. This applies even to an incomplete final period.

Set $v=1-(1-u)^l$. By convexity $(1-u z)^l\le1-vz$ for $0\le z\le1$. At a site with phase $\theta$ in radians the resulting majorant is

```math
      1-v\sin^2(\theta/2)
       =(1-v/2)\left[1+\frac{v}{4-2v}
                                    (e^{i\theta}+e^{-i\theta})\right].
```

In a progression of length $b'$ at $\beta$, integrate the product. After removing the factor $(1-v/2)^{b'}$, only signed returns survive, each with weight $(v/(4-2v))^{|\mathrm{supp}|}$. A signed word has squared Euclidean norm equal to its support size. The Gaussian bound for the integral relation lattice bounds the remaining sum by $\Theta(M(\beta)^2\ln((4-2v)/v))^{b'}$. Summing the progression lengths and taking the Hölder roots divides the total log bound by $l$. For the modular integral there is again the multiplicative ambiguity factor at most $e^{n\eta}$. [Triangular Gaussian bound, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

In the prime limit $lh\to c$, $lH\ge c-o(1)$ and $v\to1-e^{-t}$. On the event being measured, $K\ge(1-u)^{(1-\delta)n/2}$. Markov's inequality with the preceding upper bound on $\kappa$ gives (5). For (6) take $t=2\delta$ and any fixed $c>(\ln2)/2$. The theta correction is $O_c(\delta^{e^{2c}})=o(\delta^2)$ and the rest of the numerator is $\delta^2/2+O(\delta^4)$. Send $c$ down to $(\ln2)/2$ after taking the limits.

## A fixed threshold at the same moving marks

For any $0<t<1/2$ and any set of sites $I\subset[0,n)$ the finite lower bound is

```math
  \Pr(E_{[0,n)}\le tn)
    \ge J_I\left(1-\frac{(n-|I|)/2-\ln J_I}{tn}\right)_+ .           \tag{4}
```

Tilt the frequency by $F_I/J_I$. Its Fourier coefficients are nonnegative, so the tilted mean of every omitted cosine is nonnegative, and its mean sine square is at most $1/2$. On the chosen sites $E_I\le-\ln F_I$. Nonnegativity of the tilted law's relative entropy to uniform gives $\mathbb E_{\mathrm{tilt}}[-\ln F_I]\le-\ln J_I$. Apply Markov and use $F_I\le1$ to return to uniform measure.

At a minimizing mark, take $I$ to be the initial $\lceil(1-2t+\delta)n\rceil$ sites for any fixed $0<\delta<2t$. The prefix support gives $-\ln J_I\le(1-2t+\delta)nh+o(nh)$. The bracket in (4) stays bounded below, and sending $\delta\downarrow0$ gives a limiting upper bound $1-2t$ for $-(nh)^{-1}\ln\Pr(E_{[0,n)}\le tn)$. For a fixed algebraic unit the corresponding upper bound for the cosine rate also follows by mixing Haar measure with the fixed point on its torus. Formula (4) uses the actual prime and allows the source and degree to vary. None of the estimates establishes a fixed positive lower bound for $h$. [Fixed-source variational rate](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)
