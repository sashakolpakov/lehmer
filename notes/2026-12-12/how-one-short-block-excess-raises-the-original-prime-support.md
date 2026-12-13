# How one short block excess raises the original prime support

Let $n=\lceil\log_2p\rceil$ and let $Y_m(x)$ be the number of endpoints of binary words on $1,x,\ldots,x^{m-1}$ in the prime field. Put $Y_0=1$. Write $H_q(m,x)$ for the Rényi entropy in nats of the endpoint of a fair word, including the Shannon value at one, log support at zero and minus log largest atom at infinity. Use either of the following scales.

- Set $f=(\ln n/\ln\ln n)^3$. Take $A>0$ at most the lower limit $\mathcal D$ of $(\ln d/\ln\ln d)^3\ln M(\alpha)$ over nontorsion algebraic units of degree $d\to\infty$. Only finite $A$ is used. In particular $A=9/4$ is available.
- If the minimum $L(n)$ of $\ln M(\alpha)$ over nontorsion algebraic units of degree at most $n$ tends to zero, set $f=1/L(n)$ and $A=1$.

Put $j=A/f$. Assume $`\mathop{\mathrm{ord}}_p(x)>2n^2`$. At every mark with $\ln Y_n(x)\le Cn/f$, where $C$ is fixed, uniformly for $0\le m\le n$,

```math
     \ln Y_n(x)-nj
       \ \ge\ \frac45\big(\ln Y_m(x)-mj\big)_+-o(n/f).
                                                          \tag{1}
```

Here $v_+=\max(v,0)$. Thus a short block exceeding the per-site floor by a measured total amount forces at least four-fifths of that excess at the original width, up to the indicated error. On **every** sequence with $\ln Y_n(x)=(A+o(1))n/f$,

```math
  \max_{0\le m\le n}\ \sup_{0\le q\le\infty}
        |H_q(m,x)-mj|=o(n/f).                            \tag{2}
```

This gives the per-site rate $(A+o(1))/f$ at every fixed positive fraction of $n$, simultaneously over the widths and entropy orders. The earlier cancellation inequality gave the upper bound $2mj+o(n/f)$ at widths up to $n/2$. The scale here is the entropy of the original word, which can be a vanishing fraction of $\ln p$. [Cancellation and the degree correction](what-cancelling-shared-binary-blocks-forces-at-the-original-width.md) · [Louboutin's constant and existence of calibrated reductions in the two extremal regimes](the-sharp-common-rate-of-prescribed-binary-rows-at-every-prime.md#the-upper-bound-along-reducing-primes)

## A prefix with an arbitrary distribution and a fair suffix

Work first at a nontorsion algebraic unit $\alpha$. Let $H=\ln M(\alpha)$, and count its $r$ expanding conjugates with both members of a complex pair included. On the native width-$`m`$ endpoints take any distribution of maximum atom $a$. Choose an independent fair word on the succeeding $t$ sites. The largest atom of the combined endpoint is at most

```math
 a\exp\!\left[-tI(H)+C_r(m)\right],\qquad
 C_r(m)=\frac r2\psi(m/r),\qquad
 \psi(v)=
 \begin{cases}v&0\le v\le1,\\1+\ln v&v\ge1.\end{cases}                \tag{3}
```

Here $`I(H)=u\,\mathop{\mathrm{arctanh}}(u)-H`$ for $u=\sqrt{1-e^{-2H}}$, and $I(H)=H+O(H^2)$ as $H\downarrow0$. In particular one may sample uniformly from any list of distinct prefix endpoints with one word chosen per endpoint.

For the proof normalize the expanding readings as in the Gaussian small-ball estimate. In these coordinates $A_0$ is the conjugated matrix of inverse multiplication by $\alpha$ and the signed digit is $\gamma w$, with $0<\gamma\le1$ and $\sum_{i\ge0} A_0^iww^{\mathsf T}(A_0^{\mathsf T})^i=I_r$. Index the original powers downwards from the highest exponent after normalization. Subtracting the deterministic midpoint and scaling turns each bit into a sign. The normalized prefix lies in the ball of radius $\sqrt m$ before application of $A_0^t$. Indeed the matrix of its first $m$ digit columns has operator norm at most one and its sign vector has norm $\sqrt m$. For any fixed combined target, the normalized suffix $Z_t$ must therefore land in a translate of $A_0^t$ times that ball. Given the suffix, at most one native prefix endpoint can give the target. Its probability is at most $a$ by independence.

For every $s\ge1$ the probability of the indicated suffix event is at most $e^{-tI(H)}s^{r/2}\exp(m/(2s))$. Taking $s=\max(1,m/r)$ gives (3). The same proof for a prefix using only $l$ permitted sites in its $m$-site span replaces $C_r(m)$ by $C_r(l)$, since the selected columns still have operator norm at most one. Earlier separation estimates used the same ball to retain distinct labels from a later block. Here conditioning on that block bounds the atom for the chosen prefix law. [Gramian and bound for all earlier words](../../solved-conjectures/research/lehmer-mahler-measure/independent-ordinary-blocks-from-conjugates-outside-the-unit-circle.md#a-small-ball-estimate-for-one-later-block) · [Gaussian ball bound for every smoothing variance](independent-choices-at-the-original-prime-cycle-width.md#keeping-the-influence-of-earlier-choices-small)

## The degree cost at a slow prime

Write $s_m=\ln Y_m(x)$ and suppose $s_n\le Cn/f$. The maximum dissociated rank $b$ of the first $n$ positions is at most $s_n/\ln2=O_C(n/f)$. The small-rank inverse theorem supplies a marked nontorsion algebraic unit $\alpha$ of degree $d=O_C(n/f)$ with $H=O_C(1/f)$. For some fixed $c_C>0$ and $\eta=O_C(f e^{-c_C f})$, every width-$`m`$ modular fiber contains at most $\exp(m\eta)$ distinct native endpoints. A reduction sends each native endpoint to its modular endpoint. This comparison applies to all masks and every probability law on the original words. In particular, writing $S_m=\ln Y_m(\alpha)$,

```math
         s_m\le S_m\le s_m+m\eta,\qquad
         H_\infty(m,x)\ge m I(H)-m\eta .
                                                           \tag{4}
```

One can also apply (3) at the prime with an additional factor $e^{n\eta}$ by choosing one representative for each member of the prefix list. Distinct modular list entries lift to distinct native entries. [Rank inverse, cutoff and ambiguity on arbitrary masks](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

The degree bounds defining the two normalizations give $I(H)\ge j-o(1/f)$. For the first normalization use $d\le n$, eventual monotonicity of $F(d)=(\ln d/\ln\ln d)^3$, and $d\to\infty$ because $H\to0$ for nontorsion units. For the second, $H\ge L(n)$. In both cases $I(H)=H+O(H^2)$ gives the claim. The native asymptotic support rate $h=\inf_{t\ge1}S_t/t$ lies between $I(H)$ and $S_n/n=O_C(1/f)$ by (4) and subadditivity. The native degree correction gives

```math
  S_n\ge nh+d\ln\min(n/d,1/h)-O(d)
      \ge nh+d\ln f-O_C(d).
                                                           \tag{5}
```

In particular $d=O_C(n/(f\ln f))$ and $d\ln f\le s_n-nj+o(n/f)$. Smyth's lower bound for nonreciprocal units makes the marked polynomial reciprocal for all sufficiently large $n$, so $r\le d/2$. Uniformly for $m\le n$,

```math
   C_r(m)\le \tfrac12r\ln f+o(n/f)
           \le\tfrac14(s_n-nj)+o(n/f).                   \tag{6}
```

Indeed $\psi(m/r)\le1+\ln(n/r)$ eventually since $r\le n$. The remainder beyond $r\ln f$, after division by $n/f$, is at most $v(1+\ln(1/v))$ with $v=rf/n=O_C(1/\ln f)$, which tends uniformly to zero. [Degree correction, equation (2)](what-cancelling-shared-binary-blocks-forces-at-the-original-width.md) · [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

Choose the uniform native prefix law in (3) and $t=n-m$. Since its output is supported on all native width-$`n`$ endpoints,

```math
     s_m\le S_m\le S_n-(n-m)I(H)+C_r(m).
                                                           \tag{7}
```

Substitute (4) and (6) in (7) to obtain (1), including the positive part since $s_n\ge nj-o(n/f)$ by (4). At an extremizer (7) gives $s_m\le mj+o(n/f)$ and (4) gives the reverse lower bound for the min-entropy. Every Rényi entropy lies between the two. This proves (2) without any speed assumption on $L(n)\to0$.

## How many block endpoints the scalar value determines

There is a finite bound that tracks the number of cuts. Put $\Delta=S_n-nI(H)\ge0$. At any partition into $k$ consecutive blocks of arbitrary positive lengths $m_1,\ldots,m_k$, let $V_i$ be their fair endpoints and $X$ the full modular sum. Independence and the fact that the tuple determines $X$ give

```math
    H(V_1,\ldots,V_k\mid X)
       \le k\Delta+k C_r(n/k)+n\eta.                       \tag{8}
```

Indeed $H(V_i)\le S_{m_i}\le m_i I(H)+\Delta+C_r(m_i)$ by (7)'s native inequality. Use $H(X)\ge nI(H)-n\eta$ and the concavity of $C_r$. The same right side bounds $\sum_i\ln Y_{m_i}(x)-\ln Y_n(x)$, with the same proof using support in both places. At every extremizer $\Delta=o(n/f)$, and (5) gives $\Delta\ge d(\ln f-O_C(1))$. Consequently (8) is $o(n/f)$ uniformly in the partition whenever $k\Delta=o(n/f)$, including every fixed $k$. For the dimension term set $u=krf/n=o(1/\ln f)$ and bound $k C_r(n/k)/(n/f)$ by $u(1+\ln f+\ln(1/u))/2=o(1)$. This allows a growing number of boundaries determined by the measured native excess. It bounds uncertainty in nats and does not assert unique decoding of the individual block endpoints.

For an individual width the sufficient threshold is $mI(H)\gg\Delta$ in the sense $\Delta/(mI(H))\to0$ along the slow marks under consideration. Indeed (5) then gives $d\ln f=o(mI(H))$. Writing $v'=r/(m I(H))$, one has $C_r(m)/(mI(H))\le v'(1+\ln(1/I(H))+\ln(1/v'))/2=o(1)$. Equations (4) and (7) give all the modular Rényi entropies at that width equal to $(1+o(1))mI(H)$. The bounds describe the scales at a near-minimum mark. The existence of a fixed positive rate for all eligible marks remains open.
