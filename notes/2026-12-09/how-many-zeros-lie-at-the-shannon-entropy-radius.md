# How many zeros lie at the Shannon entropy radius?

Let $n\ge1$, $p$ be prime, and $y\in\mathbb F_p^\times$ satisfy $y^n\ne1$. Give the sums of subsets of the first $n$ powers of $y$ their fair binary law of Shannon entropy $h$, in nats. In each of $n$ layers choose the arrow $v\mapsto yv+B_{j,v}$ independently at every vertex by fair bits. Let $X$ be the number of fixed points of the composite map and $P(t)=\mathbb E(1-t)^X$. We count its zeros with multiplicity.

For any fixed $B>0$, take $u=C_B(\sqrt{h\ln(2n)}+\ln(2n))$ with a sufficiently large constant. Put

$$
 R_- = \frac{e^{h-u}}{8en},\qquad R_+=e^{h+2u}.
$$

The reciprocal mass **in absolute value** outside this annulus satisfies

$$
 \sum_{|z|\le R_-\ \text{or}\ |z|>R_+}\frac1{|z|}=O_B((2n)^{-B}).
 \tag{1}
$$

In particular the right half of the annulus contains at least $(1-O_B((2n)^{-B}))R_-$ zeros, since the signed sum of all reciprocals equals one. Some portion of a dyadic shell in that right half-annulus has lower radius $L$ and at least $cL/(1+\ln(R_+/R_-))$ zeros for all sufficiently large $n$. One can use shells starting at $R_-$ and truncate the last at $R_+$. At $n=\lfloor\log_2p\rfloor$, every multiplier of order greater than $p^{1/3}$ has $h\gg n(\ln\ln n/\ln n)^3$. Consequently the shell lies at radius $\exp(h+o(h))$ and carries $\exp(h+o(h))$ zeros in its right half, uniformly. The earlier first-moment count used the largest atom for the inner radius and the full support for the outer radius. [Fixed-point polynomial and reciprocal moments](which-zeros-of-the-random-map-polynomial-count-ordinary-subset-sums.md) · [Original-width lower bound](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

## Removing walks that pass through a heavy vertex

Put $I(t)=P(-t)$. Each binary tape $i$ has weight $w_i=2^{-n}$ and exactly one closed trajectory. Join distinct tapes that occupy the same vertex at the same stage. From the independent choices of arrows,
$I(t)=\sum_{J\ {\rm independent}} t^{|J|}\prod_{i\in J}w_i$. For a uniform tape the occupied vertex at any specified stage has the same law $\nu$, by cyclic rotation. The start is the ordinary endpoint scaled by $(1-y^n)^{-1}$. Thus $F=-\ln\nu(V)$ for $V\sim\nu$ has mean $h$ and satisfies

$$
 \Pr(|F-h|>u)\le (2n)^{-B-5}.
$$

This follows from the concentration bound for the information content of a fair binary sum. It requires no independence between different stages of a closed trajectory. [Information concentration, equation (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

Retain the good tapes, those whose visited vertices all have mass at most $e^{-h+u}$. The discarded mass $\eta$ is at most $n(2n)^{-B-5}$. For **every** tape its closed neighborhood among good tapes has total weight at most $\Delta=ne^{-h+u}$. At a heavy stage vertex it has no good neighbors through that vertex. At any other stage vertex their weight is at most the vertex mass. Sum over stages.

Write $I_U$ for the independence polynomial on a subset $U$ of labels, with the original weights. For induced subsets of the good labels and $|t|\Delta\le1/8$, these polynomials are nonzero and
$|I_{U\setminus i}/I_U|\le e^{4|t|w_i}$. Induct on $|U|$. In the identity

$$
 I_U=I_{U\setminus i}+tw_i I_{U\setminus N[i]},
$$

successively delete the neighbors of $i$ from $U\setminus i$. Their weights sum to at most $\Delta$, so the ratio of the second smaller polynomial to the first is at most $e^{4|t|\Delta}\le e^{1/2}$. Since $|t|w_i\le1/8$, the reciprocal of $1-e^{1/2}|t|w_i$ is at most $e^{4|t|w_i}$. This proves the induction. On all labels the same argument with $\Delta=1$ gives a zero-free disk of radius $1/8$.

Expand $I$ by first specifying the independent subset $J$ of discarded labels. Its contribution relative to the good polynomial has modulus at most $|t|^{|J|}\prod_{i\in J}w_i\,e^{4|t|\Delta|J|}$, since the deleted good neighborhoods have total weight at most $\Delta|J|$. Hence
$|I(t)/I_{\rm good}(t)|\le\exp(e^{1/2}\eta |t|)$ throughout the indicated disk. The quotient is analytic there and equals one at zero. Jensen's formula on radius $eR$ yields $N(R)\le e^{3/2}\eta R$ for $R\le R_-$, where $N$ counts zeros of $P$ by modulus. Integrating $N(r)/r^2$ from $1/8$ to $R_-$ and adding the boundary term $N(R_-)/R_-$ bounds the small-root absolute reciprocal mass by $O(\eta(1+\ln^+(8R_-)))$. An empty interval has zero mass.

## The large roots

Independent families contain at most one tape with any given start. Therefore $I(T)\le\prod_v(1+T\nu(v))$ for real $T>0$. All its coefficients are nonnegative, so Jensen also gives $N(T)\le\ln I(eT)$. At $R=R_+$, integration gives

$$
 \sum_{|z|>R}|z|^{-1}
 \le\int_R^\infty N(T)\frac{dT}{T^2}
 \le\sum_{v:\nu(v)>0}\left[
 \frac{\ln(1+eR\nu(v))}{R}+e\nu(v)\ln\!\left(1+\frac1{eR\nu(v)}\right)\right].
$$

With $F\le h+u$, $eR\nu(v)\ge e^{1+u}$ and the bracket divided by $\nu(v)$ is $O((1+u)e^{-u})$. On the complement it is $O(1+n)$ since an occupied vertex has mass at least $2^{-n}$. Concentration gives (1). The positive real contributions to the first reciprocal moment in the annulus total at least $1-O_B((2n)^{-B})$. Splitting that weight between dyadic shells proves the shell lower bound. Its matching upper bound on the logarithmic scale follows from $N(T)\le eT$, since $I(eT)\le\exp(eT)$.

For the injective multiplier $y=2$ at the original width, the only zero location is $2^n=e^h$, with multiplicity $2^n$. For general eligible multipliers (1) localizes the entire first reciprocal moment at the ordinary entropy scale. Establishing $h\ge c n$ with a uniform $c>0$ and the density-one prime quantifier remains open.

## A thinner annulus inside a fixed angular sector

Fix $0<a_0<a_1\le1/2$. At each eligible multiplier one can choose an order $1+a$, $a\in[a_0,a_1]$, with the following property. Tilt the endpoint law by setting $C_{1+a}=\sum\nu(v)^{1+a}$ and $\pi_a(v)=\nu(v)^{1+a}/C_{1+a}$. Write $f_a=\mathbb E_{\pi_a}F$ and $h_a=H(\pi_a)=(1+a)f_a+\ln C_{1+a}$. For $W=C_{a_0,a_1,B}\sqrt{h\ln(2n)}$ and all sufficiently large eligible primes, set $T_\pm=e^{f_a\pm2W}/(8en)$. Then
$$
 \sum_{|z|\le T_-\ \text{or}\ |z|>T_+}|z|^{-(1+a)}
     \ll (2n)^{-B} C_{1+a}.
$$
The **fixed** sector $|\arg z|<\pi/[2(1+a_0)]$ in this annulus has $\exp(h_a+O_{a_0,a_1,B}(\sqrt{h\ln(2n)}))$ zeros. Some dyadic shell has the same logarithmic count within the stated error. Moreover $h_a\ge (1-a)h/2\ge h/4$. The sector can thus be prescribed arbitrarily close to opening $120$ degrees from above. The selected order and the center of the annulus may vary with the multiplier.

For the proof, make the heavy-vertex cutoff depend on the radius $T$ and set it to $1/(KT)$, where $K=8en$. The good-neighborhood argument proves for every $T>0$ the pointwise bound
$$
 N(T)\le CnT\Pr_\nu(F\le\ln(KT)).
$$
Put $s=1+a$. Integrate this bound against $sT^{-s-1}$. Keeping the upper boundary term for the inner tail gives
$$
 \begin{aligned}
 C_s^{-1}\sum_{|z|\le T}|z|^{-s}
   &\le C_{a_0} nK^a\Pr_{\pi_a}(F\le\ln(KT)),\\
 C_s^{-1}\sum_{|z|>T}|z|^{-s}
   &\le C_{a_0} nK^a\mathbb E_{\pi_a}\min\{1,(e^F/(KT))^a\}.
 \end{aligned}
$$
These follow by integrating for each value of $F$, with the threshold $T=e^F/K$.

The function $f_a=-(\ln C_{1+a})'$ decreases from $h$ and is nonnegative. Take $\delta=\sqrt{\ln(2n)/h}$, which tends to zero uniformly in the stated range of multipliers. The integral of $f_{a-\delta}-f_{a+\delta}$ over $[a_0,a_1]$ is at most $2\delta h$, so there is an $a$ with this difference at most $2\delta h/(a_1-a_0)$. Integrating the logarithmic derivative of $C_{1+a}$ shows that both $\ln\mathbb E_{\pi_a}\exp(\pm\delta(F-f_a))$ are at most $2\delta^2 h/(a_1-a_0)$. Increasing the constant in $W$ makes both tilted tails beyond $f_a\pm W$ smaller than $(2n)^{-B-5}$. In the outer bound split at $f_a+W$ and use $e^{-aW}$ below that point. This proves the absolute-tail estimates.

The positive-axis integral gives $\sum_z\Re(z^{-s})\ge C_s$. For $1<s\le3/2$ positive contributions occur only inside $|\arg z|<\pi/(2s)$. Therefore the prescribed sector contains at least $(1-o(1))C_s T_-^s$ zeros. Conversely the pointwise bound and $\Pr_\nu(F\le\ln(KT))\le (KT)^a C_s$ give $N(T_+)\le CnK^a T_+^s C_s$. Taking logarithms proves the claimed count. Finally $f_a\ge-\ln\max\nu\ge h/2$ by the largest-fiber entropy inequality for fair binary sums, and Jensen gives $\ln C_s\ge-ah$. [Fractional integral, equation (3)](which-zeros-of-the-random-map-polynomial-count-ordinary-subset-sums.md#a-convergent-integral-selects-a-single-angular-sector) · [Largest-fiber coupling, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-predictable-linear-statistic-forces-at-the-original-binary-multiplier.md#what-can-be-predicted-from-several-readings)

Direct enumeration on 110 finite configurations at primes through 17 and widths two through four produced 36 heavy-vertex cutoffs with both a retained and a discarded tape. The good-neighborhood weight bound held at every such cutoff. Exact independence-polynomial coefficients were used in 864 numerical tests of the complex partition-function ratio bound on two circles within the deletion disk.
