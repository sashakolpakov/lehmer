# The rate at one late power and the Abel deficit

At an odd prime $p$ take $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$. Put

~~~math
 \begin{aligned}
   S_q&=\ln\#\left\{\sum_{i=0}^{n-1} b_i x^{qi}: b_i\in\{0,1\}\right\},
     & a&=S_1/n,\qquad L=\ln 2,
   \\ m&=\sqrt{2L/a}, & W&=a^{-1/2}2^{-m},\qquad
   N=\lceil m+10\ln m\rceil .
 \end{aligned}
~~~

Let $H_n$ be the least positive log Mahler measure among units of degree at most $n$. Throughout, assume $a\le5H_n/4$ and $a$ sufficiently small. Use **one** integer $b$ with

~~~math
       m/64\le b\le m/16,\qquad S_b>3bS_1/4.
~~~

If no such integer exists, every power in this interval already loses at least a quarter of the elementary log support bound. For any available choice write

~~~math
            \gamma=\frac{S_b}{bn},\qquad
            \lambda=1-\frac{\gamma}{a},\qquad
            \mathcal E=\frac{\lambda+W}{\ln m}.
~~~

### An estimate entirely in ordinary counts

Uniformly for **every** other integer $j$ meeting the same two conditions as $b$,

~~~math
 \boxed{\displaystyle
     \left|\frac{S_j}{jS_1}-\frac{S_b}{bS_1}\right|
             \ll\frac{\lambda+W^2}{\ln m}.}                            \tag{1}
~~~

In particular if the loss at one such power is at least $W^2$, the losses at all of them agree to relative error $O(1/\ln m)$. This compares the losses themselves even when they are exponentially small in $m$.

### Predicting the first-bit experiment

Compute integers $t_q$ from ordinary counts through $N$. Start at $t_1=1$. For $q>1$ write $q=rv$ with $r$ its smallest prime divisor. Put

~~~math
       t_q=\begin{cases}
         t_v & 2S_q\le3S_v,
         \\ r t_v & 2S_q>3S_v .
       \end{cases}
       \qquad A_M=\sum_{q=1}^M t_q,\qquad
       P(u)=1-\frac{1}{8a}\sum_{M=1}^N 2^{1-M}\min(L,u A_M).
~~~

For a fair binary word of width $w$ read the first $M$ powers with independent uniform public signs on the individual coefficients, using the same bits in every coordinate. Set

~~~math
 J_M(w)=\mathsf I\left(B_0;\left(\sum_{i=0}^{w-1}
       \epsilon_{iq}B_i x^{qi}\right)_{q=1}^M\,\middle|\,\epsilon\right),
 \qquad D(w)=1-\frac1{8a}\sum_{M=1}^n 2^{1-M}J_M(w).
~~~

Keep the normalization and upper summation index fixed as the width changes. At $w=n$ this is the [original sign average](the-first-bit-at-the-cap-with-public-signs.md). At $w_+=\lceil n\sqrt m\rceil$ we obtain a prediction using **only ordinary counts at width $n$**.

**Theorem.** With absolute implied constants,

~~~math
 \boxed{\begin{aligned}
           P(a)-O(\mathcal E)&\le D(n)\le D(w_+),
                 \\ D(w_+)&=P(\gamma)+O(\mathcal E).
 \end{aligned}}                                                       \tag{2}
~~~

The second error is relative $O(1/\ln m)$, since $P(\gamma)\gg W+\lambda$ by the one-bit bound and the first term. Also $0\le P(\gamma)-P(a)\le\lambda$ by $A_M\le T_M=M(M+1)/2$ and $\sum_{M\ge1}2^{1-M}T_M=8$.

For example suppose that $S_q>3qS_1/4$ for every $q$ from $2$ through $\lceil m\rceil$, and that $\lambda\le W/\ln m$ at just one $b$ in the specified interval. Then already at the original width

~~~math
       0\le D(n)-D_{\rm cap}(a)\ll W/\ln m,\qquad
       D_{\rm cap}(a)=\frac18\sum_{M\ge1}2^{1-M}(T_M-L/a)_+ .         \tag{3}
~~~

Indeed all these $t_q$ equal $q$ as seen below. From $\lceil m\rceil$ onwards $aA_M\ge L$, so $P(a)$ is the cap up to the omitted geometric tail. This certifies agreement to vanishing relative error using ordinary counts. The problem of forcing an additional loss remains open.

## Reading the degrees at the original multiplier

The [exact mask comparison](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) gives a nontorsion unit $\alpha$ reducing to $x$ with degree $d<n$ and log measure $H$ satisfying $4a/5\le H\le(1+o(1))a$. On any mask $I$ in $[0,c_0 n/a)$ the lift to $\alpha$ splits each modular binary fiber into at most $\exp(|I|\epsilon)$ fibers, with $\epsilon=C\exp(-c\ln(1/a)/a)$. At the threshold $u=\ln\sqrt 2$ the minimizing lattices also agree.

Write $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. The [integer ratio theorem](a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives $e_q\mid q$ for every $q$, including when the minimal polynomial has a common exponent factor. Write $t'_q=q/e_q$, so the log measure at $\alpha^q$ is $t'_q H$. For $q\le N$,

~~~math
 t'_q H\left(1-C\exp(-c_1/(t'_qH))\right)-\epsilon
       \le S_q/n\le t'_q(a+\epsilon),\qquad c_1=\pi^2/(4\mathrm e).    \tag{4}
~~~

The lower bound is the [native estimate](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) followed by transfer. For the upper bound, $e_q$ copies on consecutive residue classes add directly over $\mathbb Q(\alpha^q)$, since $1,\ldots,\alpha^{e_q-1}$ are independent over that field. The full native word of length $qn$ has log support at most $qn(a+\epsilon)$ by cutting into blocks.

When $q=rv$ as above, $e_q/e_v\le r$ by the binomial equation, and this integer divides $q$. Thus $t'_q/t'_v$ is either $1$ or $r$. By (4), $0.78a t'_q\le S_q/n\le1.01a t'_q$. The comparison with $3S_v/2$ recovers the branch exactly, so $t_q=t'_q$ and the test $S_q>3qS_1/4$ detects $e_q=1$. In particular $e_b=1$. Equation (4) at one and at $b$ gives

~~~math
       H\le a(1+Ce^{-c/a}),\qquad H\le\gamma+O(a e^{-4m}),          \tag{5}
~~~

since $`bH\le(1+o(1))\,2L/(16m)`$.

## Recovering the rate to smaller error than the loss

Put $\Lambda=\max(\lambda,W^2)$, $\delta=\Lambda S_1$, $T=\ln(1/\Lambda)$ and $R=1-H/a$. Thus $T\le 2Lm+O(1)$. We will show

~~~math
              |R-\lambda|\ll\Lambda/\ln m .                           \tag{6}
~~~

It suffices to prove the upper bound on $R$ by (5).

For the lattice of relations at $x$ on the first $j$ positions let $B(j)$ minimize $`\ln\det U+u(j-\mathop{\mathrm{rank}}U)`$ over its sublattices $U$, with determinant denoting Euclidean covolume. Use the minimizer of greatest rank and denote its codimension by $k(j)$. We need the following estimates at this **fixed** threshold on $n/2\le j\le n$,

~~~math
       k(j)\ll\delta/\ln m,\qquad
       B(j)\le aj+O(\delta(1+\ln T)).                                \tag{7}
~~~

Let $F_j$ be the ordinary binary support of length $j$ at $x$, and $F_j^{(b)}$ the support at $x^b$. The [two-block estimate (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) gives $\ln|F_j|\le aj+11\delta$ for $j\le n$, so $\delta\gg1$ by $j=1$. At length $\lceil\delta/a\rceil$ the [codimension estimate (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives $k\ll\delta/\ln m$. The [padding inclusions](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) propagate this estimate upward since the minimizer is nonzero.

For $j\ge n/2$ cut the $n$ readings at $x^b$ into a block of $j$ and a remainder of $n-j$. The latter fits in $b(n-j)$ consecutive sites at $x$. Those sites cost at most $ab(n-j)+11\delta$ in log support by full blocks of size $n$ and one remainder. Hence

~~~math
       \ln|F_j|-\frac1b\ln|F_j^{(b)}|\le (12+11/b)\delta .
~~~

For an integer $l=\lceil C_0(1+T)\rceil$, the [sum of copies estimate (6)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support) gives $\ln|l F_j|\le aj+O(\delta(1+\ln T))$. The [Gaussian estimate used in (5)](the-index-of-the-square-order-from-two-ordinary-binary-counts.md#a-short-window-at-a-large-threshold) gives $\ln|l F_j|\ge(1-O(e^{-T}))B(j)$ for large enough absolute $C_0$. Here $B(j)\le48\ln|F_j|\ll S_1$, proving (7).

As in the [consecutive widths argument](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#getting-a-polynomial-from-the-original-binary-count), some $w$ in $[n/2,n)$ has $k(w)=k(w+1)=D$. The costs are below $\ln p$ by (7), the minimizers are saturated, and at $w$ the minimizer consists of all fitting multiples of a primitive polynomial $Q$ of degree $D$ vanishing at $x$. It also vanishes at $\alpha$ by the fixed-threshold comparison. Write $H_Q=\ln M(Q)$ and $E(i)=\ln T_Q(i)-iH_Q$, where $T_Q(i)$ is the volume of the first $i$ coefficient shifts. Jensen and Parseval give $E(i)\ge0$. We have

~~~math
   wH_Q+(u-H_Q)D+E(w-D)=B(w)\le aw+O(\delta(1+\ln T)).
~~~

Choose the last such $w$. Then $n-w\le 1+k(\lceil n/2\rceil)=o(n)$ by monotonicity. Since $\ln|F_w|\le S_1$, the [peak comparison (3)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives $B(w)\le(1+o(1))aw$. Thus $H_Q\le(1+o(1))a$, so both end coefficients are units. Since $H_Q<2H_n$ and $Q(\alpha)=0$, the only nontorsion factor is the minimal polynomial of $\alpha$, with multiplicity one. Thus $H_Q=H$.

Using the [Gram increment estimate after (2)](the-gram-increments-of-every-factor-from-one-short-block.md) with $w-D\ge4D$, for $v\ge n$ we get

~~~math
     E(v-D)\ll \big(S_1 R_++\delta(1+\ln T)\big)(1+\ln(v/n)),          \tag{8}
~~~

where $R_+=\max(R,0)$. At width $bn$ the [projected cube inequality (5)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives

~~~math
   b S_1(1-\lambda)=S_b\le (bn-D)H+E(bn-D)+D\ln2+\tfrac12\ln\binom{bn}D.
~~~

Since $D\ll\delta/\ln m$,

~~~math
 D\ln(\mathrm e bn/D)
   =D\big(1+\ln(b/a)+T\big)+D\ln(\delta/D)
           \ll\delta(1+T/\ln m).
~~~

Here the full $T$ enters only the binomial term. It does not multiply the logarithm in (8). Collecting estimates,

~~~math
 bR\le b\lambda+
       O\left((R_++\Lambda(1+\ln T))\ln m+\Lambda(1+T/\ln m)\right).
~~~

Absorb the $R_+$ term when $R>0$. Since $b\asymp m$ and $T\ll m$, this proves (6). Applying (6) at $j$ as well and absorbing the resulting difference proves (1).

## Entropy at the longer width

For $M\le N$ put $h_M=HA_M$ and let $s_w(M)$ be the joint Shannon entropy of the $M$ readings at width $w$ conditional on the signs. For $w=w_+$ we claim

~~~math
   \frac{s_w(M)}{w}\le
          \min(L,h_M)+O\left(Ma\Lambda\frac{(\ln m)^2}{\sqrt m}\right).
                                                                         \tag{9}
~~~

For a fair binary polynomial at $\alpha$ of length $v\ge n$, the entropy of its value is at most

~~~math
                (v-D)H+E(v-D)+O(D).                                 \tag{10}
~~~

Indeed take its coefficient remainder modulo $Q$, an integer vector with matrix $C$ of size $D$ by $v$. The first $D$ columns form the identity. Its integer kernel has the fitting shifts of $Q$ as a basis, so $\sqrt{\det(CC^{\mathsf T})}=T_Q(v-D)$. To verify this, write $C=[I,B]$ and use the kernel basis with blocks $-B,I$, then take determinants. Add independent uniform noise on the centered unit cube. The differential entropy equals the original discrete entropy since translates by distinct integer vectors have disjoint interiors. The covariance is $CC^{\mathsf T}/4+I/12\le CC^{\mathsf T}/3$. The Gaussian maximum entropy inequality proves (10), since evaluating at $\alpha$ is a function of the remainder.

For the $`q`$th reading, translating away the signs preserves entropy, and reduction modulo the prime can only decrease it. At the native point $\alpha^q$ take $e_q$ independent copies on consecutive residues, as in (4). Their entropies add. Filling out the rest of the length $qw$ word can only increase entropy. Thus the individual entropy is at most

~~~math
          wt_q H+O((E(qw-D)+D)/e_q).
~~~

Use (8), (6) and $q\le N$ and sum. The bound by $wL$ is automatic. This proves (9).

## A common stride in the transition window

For the native readings at $\alpha$ write $s_w^{\rm alg}(M)$ for the conditional entropy. We show that there are nonnegative numbers $E_M$ with

~~~math
    \frac{s_w^{\rm alg}(M)}w\ge\min(L,h_M)-E_M
       \quad\text{at every width},\qquad
      \sum_{M\le N}\frac{2^{-M} E_M}a\ll W/\ln m .                    \tag{11}
~~~

For $M<m-10\ln m$ use the [repeated-coordinate bound (7)](controlling-the-public-sign-deficit-by-ordinary-counts.md#uniform-error-through-the-transition). Indeed $m_H=\sqrt{2L/H}\ge m-o(1)$ by (5), $m_H\ll m$, and $HT_M\le L$ here. The tangent estimate there gives total error $O(Wm^{-10(3/4-L)})$ from the first term, and the other two terms save an exponential factor relative to $W$.

Now take $m-10\ln m\le M\le N$. Set $K=m\ln m/100$. We will use a single prime $k$ with $cK\le k\le K$ at every such $M$. Let $l$ be the exponent gcd of the minimal polynomial of $\alpha$, and $\beta=\alpha^l$. The minimal polynomial of $\beta$ has exponent gcd one and $H(\beta)=H<2H_n$. Write $f_j=[\mathbb Q(\beta):\mathbb Q(\beta^j)]$. By [the common stride estimate (7)](a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) one can take $k$ with

~~~math
                   f_{jk}=f_j\qquad(1\le j\le N).
~~~

In fact the number of exceptions is $O(N/K)=o(1)$. We have $k>N$ for large $m$.

For all $j$, with $g=\gcd(j,l)$,

~~~math
                         e_j=g f_{j/g}.
~~~

To see this, each conjugate of $\beta$ lifts to all its $`l`$th roots among conjugates of $\alpha$, by the form of the minimal polynomial. A ratio $\eta$ of such a conjugate of $\beta$ to $\beta$ has $g$ lifts in the group of $`j`$th roots of unity if $\eta^{j/g}=1$, and none otherwise. Counting the conjugates with equal $`j`$th power gives the formula.

Put $u_0=k^{v_k(l)}$ and $B=ku_0$. Since $k>q$ for every $q\le N$, we have

~~~math
       e_{qB}=u_0 e_q,\qquad
       [\mathbb Q(\alpha^q):\mathbb Q(\alpha^{qB})]=u_0,\qquad
       H(\alpha^{qB})=k t_q H .
~~~

This permits even a large common exponent factor in the original polynomial.

Write $D_z=\sum_{j\in\mathbb Z}\exp(-j^2/(2z^2))$, $l_q=kt_qH$ and

~~~math
       U=1+\sum_{r=1}^k\binom{k}{r}
              \prod_{q=1}^M\frac{D_{\sqrt r e^{-l_q}/2}}{D_{\sqrt r/2}}.
~~~

The [Gaussian comparison and disagreement bound (2)–(3)](the-exact-cap-at-a-fixed-abel-value-with-public-signs.md#a-polynomial-counting-disagreements) give

~~~math
                    s_w^{\rm alg}(M)/w\ge L-k^{-1}\ln U .
~~~

For clarity, the averaged collision integral has one factor $(1+\prod_q\cos(2\pi y_{iq}))/2$ per site, with $y_{iq}$ the phase in turns at $\alpha^{iq}$ in coordinate $q$. Apply Hölder with exponent $k$ to the $k$ groups of $u_0$ consecutive residues modulo $B$. Within a group expand the $`k`$th powers after taking absolute cosines and apply the Gaussian majorant at doubled phase. In each coordinate the zero equation splits into separate equations in the $u_0$ residues, by independence of the consecutive directions over $\mathbb Q(\alpha^{qB})$. Thus the Gaussian comparison applies in each residue at log measure $l_q$. Summing over the expansion gives the collision bound $2^{-w}U^{w/k}$, also for incomplete groups. Use the negative log collision bound and Jensen over sign tables.

For $r\ge m^{2/5}$, each ratio in $U$ is at most $\exp(-l_q+m^{-100})$. In fact $l_q\le(\ln m)/40$ for large $m$ by (5), so the reflected theta argument $(\pi^2/2)r e^{-2l_q}$ exceeds $m^{1/3}$. These terms cost at most $\exp(k(L-h_M)+Mm^{-100})$ in total.

When $h_M\ge L/2$, at least $c' m$ of the $t_q$ are at least $m/10$. Otherwise $\sum t_q<L/(2H)$ by $t_q\le N$, taking $c'$ sufficiently small. At such indices $l_q$ tends uniformly to infinity and the [reflected theta estimate](the-exact-cap-at-a-fixed-abel-value-with-public-signs.md#at-the-transition) bounds each ratio by $e^{-1/5}$ for every $r\ge1$. The other ratios are at most one. The terms $1\le r<m^{2/5}$ therefore cost at most $\exp(-c''m)$ since their binomial sum is $\exp(o(m))$. When $h_M<L/2$ that binomial sum alone is exponentially small compared with $\exp(k(L-h_M))$. In both cases we may take

~~~math
 E_M=\frac{\ln(1+\exp(-k|L-h_M|))+O(m^{-90})}{k}.
~~~

For $M<m-1$ in the window, $h_M\le HT_M$ and (5) give $k(L-h_M)\gg(m-M)\ln m$. Hence the weighted sum of logarithms with weights $2^{m-M}$ is bounded there by a geometric series. For $M\ge m-1$ the weights alone sum to $O(1)$. Since $1/(ka)\ll m/\ln m$ and $2^{m-M}\le m^{10L}$ in the window, this proves (11).

## From entropy to the initial bit

At widths through $2w_+$ and $q\le N$ every used position is less than $c_0n/a$, since $2w_+ N=O(nm^{3/2})$. For each fixed sign table we can complement the negative positions separately within each coordinate before applying the mask comparison. A modular joint fiber thus splits into at most $\exp(2w_+ M\epsilon)$ algebraic fibers. In particular

~~~math
       \frac{s_{2w_+}(M)}{2w_+}\ge\min(L,h_M)-E_M-M\epsilon.
~~~

The [decreasing entropy increments](the-first-bit-at-the-cap-with-public-signs.md#first-bit-information-and-the-cap) give

~~~math
  2\frac{s_{2w_+}(M)}{2w_+}-\frac{s_{w_+}(M)}{w_+}
         \le J_M(w_+)\le\frac{s_{w_+}(M)}{w_+}.
~~~

Combining (9) and (11) proves $D(w_+)=P(H)+O(\mathcal E)$, since $\Lambda(\ln m)^2/\sqrt m\ll\mathcal E$ and the tail past $N$ costs $O(2^{-N}/a)=o(W/\ln m)$. Here $N<n$ since $na\ge\ln(n+1)$ by successive addition of nonzero steps at a prime. The change from $H$ to $\gamma$ costs at most $|H-\gamma|/a$ by $A_M\le T_M$, so (6) gives the second part of (2).

Finally $J_M(n)\ge J_M(w_+)$ by monotonicity. On the other side $J_M(n)\le\min(L,\sum_{q\le M} S_q/n)$ by the entropy average and the individual support bound. Use (4) and the same tail estimate to obtain $D(n)\ge P(a)-O(\mathcal E)$. This completes (2).
