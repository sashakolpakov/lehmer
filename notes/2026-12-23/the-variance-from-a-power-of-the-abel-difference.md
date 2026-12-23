# The variance from a power of the Abel difference

## A finite statistic at one measured rate

Let $p$ be prime, $P=\ln p$, $`N=\lceil\log_2 p\rceil`$, and take $x$ of order at least $N$ modulo $p$. Write $`L_j`$ for the Shannon entropy in nats of the sum of independent fair bits times $1,x,\ldots,x^{j-1}$ and put $`L_0=0`$. Define

~~~math
 c_j=2L_j-L_{j-1}-L_{j+1},\qquad
 G(z)=\sum_{j\ge1}\frac{jc_j}P z^j,\qquad
 a=L_N/N,\qquad z=2^{-a/P}.
~~~

The [endpoint identity](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-information-identity-and-the-elementary-bounds) makes $`jc_j/P`$ a probability distribution. Denote the random index by $J$. For a positive integer $M$ set

~~~math
 \begin{aligned}
   B_M&=\mathbb E\!\left[\big(4z^J(1-z^J)\big)^M\right]
      =4^M\sum_{k=0}^M(-1)^k\binom Mk G(z^{M+k}),
   \\ D_M&=\frac P M(1-B_M).
 \end{aligned}                                                        \tag{1}
~~~

Here the power is taken **inside** the expectation. For $M=1$ the statistic $`D_1`$ is four times $P$ times the [ordinary Abel defect](exponential-precision-at-the-abel-maximum.md#a-test-at-a-measured-rate). A large $M$ keeps the quadratic response near $J=P/a$ and caps the contribution of each distant index at $P/M$ per unit probability.

One can use just the nonnegative finite sum

~~~math
        \widehat B_M=
           \sum_{P/(2a)\le j\le 2P/a}
                 \frac{jc_j}{P}\big[4z^j(1-z^j)\big]^M,\qquad
        \widehat D_M=\frac P M(1-\widehat B_M).
~~~

Indeed $`0\le\widehat D_M-D_M\le(P/M)(5/6)^M`$ by the maximum of $4y(1-y)$ outside $1/4\le y\le1/\sqrt2$.

**Finite criterion.** Take $M=\lceil(\ln P)^4\rceil$. For any fixed $\lambda$ with

~~~math
                    0<\lambda<\frac{\pi^2}{2\mathrm e},
~~~

uniform exponential growth of ordinary subset sums is equivalent to the following assertion. For arbitrarily small fixed $b>0$, on a density-one set of primes, every sufficiently large eligible input with $b\le a\le 2b$ satisfies

~~~math
                      \boxed{\widehat D_M\ge e^{-\lambda/a}.}         \tag{2}
~~~

The prime set can depend on $b$. In particular $\lambda=1$ works in the equivalence. Thus a polynomial lower bound in the small rate would more than suffice. The lower bound (2) remains open.

## The exact limit at a fixed unit

Fix any nontorsion algebraic unit $\alpha$ of sufficiently small positive log Mahler measure $H$. Write $`Y_j=\sum_{0\le i<j} \epsilon_i\alpha^i`$ for the native sum with independent fair bits and $`\mu_j`$ for its law. Its random information is $`I_j=-\ln\mu_j(Y_j)`$. Put

~~~math
          h=\lim_j\mathbb E I_j/j,\qquad
          v=\lim_j\mathrm{Var}(I_j)/j.
~~~

At every reducing root $x$ outside $`O_\alpha(2^N/N^3)`$ exceptional $N$-bit primes, for $(\ln P)^4\le M=o(P)$,

~~~math
 \boxed{\displaystyle
       D_M=(\ln2)^2\,\frac vh+
        O_\alpha\!\left(\frac{\ln P}{\sqrt M}
           +\frac{(\ln P)^2}{P^{1/4}}+\frac M P\right).}              \tag{3}
~~~

The formula includes the case $v=0$. A normal approximation on bounded intervals by itself would leave open the contribution of more distant indices to this rescaled expectation. We give the error estimate using clipped information and an integral kernel.

Here are the inputs from the [native block estimates (8)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word) and [clipping estimate (6)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#reduction-clips-the-information-at-the-log-prime). For $`1\le j\le C_\alpha P`$,

~~~math
 \begin{aligned}
      \mathbb E I_j&=jh+O_\alpha(\ln(2j)),
      \\ \sqrt{\mathrm{Var}(I_j)}&=\sqrt{jv}+O_\alpha(\ln(2j)),
      \\ L_j&=\mathbb E\min(I_j,P)+O_\alpha(\ln P).
 \end{aligned}                                                        \tag{4}
~~~

The last line holds off the stated exceptional set, simultaneously at all roots. Indeed for each pair of distinct native totals at a given length, the nonzero norm of their difference has log at most $jH+d\ln(2j)$ with $d=\deg\alpha$. Summing the resulting $`O_\alpha(1)`$ possible reducing primes with the weights of each pair gives total expected additional collision probability $`O_\alpha(P)`$ over lengths and primes, even maximizing over roots at each length. Discard primes where at some length this additional probability exceeds $N^6/p$. This costs $`O_\alpha(2^N/N^5)`$ primes and gives the clipping estimate by the cited argument. At $j=N$ no new pair merges for sufficiently large $p$ by the same norm bound. Thus $`a=h+O_\alpha(\ln P/P)`$ and every root has order at least $N$ by applying the norm bound to $\alpha^i-1$ for $`1\le i<N`$.

## The integral kernel

Define for real $u\ge0$

~~~math
 F(u)=4\,2^{-u}(1-2^{-u}),\qquad
 g(u)=\frac{1-F(u)^M}{M},\qquad K(u)=2g'(u)+ug''(u),\qquad
 T=P/a .
~~~

Take $M\ge4$. The function $\Psi(u)=\mathbb E\min(1,uT/J)$ interpolates $`L_j/P`$ at $u=j/T$. The [two integrations in the Abel identity](exponential-precision-at-the-abel-maximum.md#integrating-the-entropy-profile) give

~~~math
              D_M=P\int_0^\infty K(u)(\min(u,1)-\Psi(u))\,du .        \tag{5}
~~~

For use below, $g(1)=0$ and $g(0)=1/M$. There is an absolute $c>0$ with

~~~math
 \begin{aligned}
      |K(u)|&\ll e^{-cM(u-1)^2} &&(1/2\le u\le2),
      \\ |K(u)|&\ll (1+u)2^{-u}e^{-cM} &&(u\notin[1/2,2]).
 \end{aligned}                                                        \tag{6}
~~~

Indeed $K=-(2F'+uF'')F^{M-1}-u(M-1)(F')^2F^{M-2}$. On the compact interval $`1-F(u)=(2\,2^{-u}-1)^2\gg(u-1)^2`$ and $`|F'|\ll|u-1|`$. Outside use $F\le5/6$. In particular $`\int|K|=O(M^{-1/2})`$.

## Using one information random variable at all lengths

Let $m=\lfloor P/h\rfloor$, $`W=I_m-\mathbb E I_m`$ and take all native words on one infinite bit sequence. In (5) we can replace $P\Psi(u)$ by

~~~math
                    R(u)=\mathbb E\min(uP+W,P)
~~~

at total absolute cost against $`|K|`$ of

~~~math
       O_\alpha\left(\frac{\ln P}{\sqrt M}
                            +P^{-1/4}(\ln P)^2\right).                \tag{7}
~~~

To see this, the region outside $[1/2,2]$ costs $O(Pe^{-cM})$ by (6), since $`\mathbb E|W|=O_\alpha(\sqrt P)`$. Inside take $j=\lfloor uT\rfloor$ and choose $`C_\alpha>4/h`$ in (4). Interpolation costs at most $\ln 2$, and the last line of (4) costs $`O_\alpha(\ln P)`$ pointwise. Center $`W_j=I_j-\mathbb E I_j`$. Changing $`\mathbb E I_j`$ to $uP$ inside the minimum also costs $`O_\alpha(\ln P)`$ by (4) and the estimate for $a$. These errors give the first term in (7).

On $`|u-1|\le (\ln P)/\sqrt P`$, the two-block estimate used in (4) gives

~~~math
        \mathbb E|W_j-W|\ll_\alpha \sqrt{|j-m|}+\ln P
                      \ll_\alpha P^{1/4}\sqrt{\ln P}.
~~~

Indeed joining the shorter prefix and the added independent block subtracts the nonnegative conditional information of the two totals given the combined total. Its mean is $`O_\alpha(\ln P)`$ by (4), and the added block has standard deviation $`O_\alpha(\sqrt{|j-m|})`$ when nonempty. Integrating over this short interval gives the second term in (7).

On the rest of $[1/2,2]$, both centered variables cross the clipping point from their mean only at deviations of at least $\sqrt P\ln P$. For either $`X=W_j`$ or $W$,

~~~math
  \big|\mathbb E\min(uP+X,P)-\min(uP,P)\big|
     \le \mathbb E(|X|-P|1-u|)_+
     \ll_\alpha P\exp(-c_\alpha(\ln P)^2)
~~~

by the [exponential tails for fair binary sums](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md). Here $`|X|\le O_\alpha(P)`$ from counting the bits. This proves (7).

## Evaluating the remaining integral

Put $`Y=(1-W/P)_+`$. Then $`R(u)/P=1-\mathbb E(Y-u)_+`$ for $u\ge0$. Since $K=(ug)''$,

~~~math
        \int_0^\infty K(u)(y-u)_+\,du=y(g(y)-g(0))\qquad(y\ge0).
~~~

Consequently (5) after replacement is $`P\,\mathbb E[Yg(Y)]+Pg(0)(1-\mathbb E Y)`$. The second term is $`O_\alpha(Pe^{-c_\alpha P})`$ by centering and the tail bound for $W>P$.

For $`|r|\le1/2`$, writing $q=1-F(1+r)$ gives

~~~math
       (1+r)g(1+r)=(\ln2)^2 r^2+O(|r|^3+Mr^4).
~~~

In fact $`q=(2^{-r}-1)^2=(\ln2)^2r^2+O(|r|^3)`$ and $0\le q-(1-(1-q)^M)/M\le Mq^2/2$. Apply this with $r=-W/P$. The tail $`|W|>P/2`$ is exponentially small. Also $`\mathbb E|W|^k\ll_\alpha P^{k/2}`$ for $k=3,4$ by integrating the same tails. We obtain

~~~math
       P\,\mathbb E[Yg(Y)]=(\ln2)^2\frac{\mathrm{Var}(I_m)}P
                         +O_\alpha(P^{-1/2}+M/P).
~~~

Now $`\mathrm{Var}(I_m)/P=v/h+O_\alpha((\ln P)/\sqrt P)`$ by (4). This proves (3).

## A sharp interval and a comparison using only the prime cycle

For a finite law $\mu$ write $`V(\mu)=\mathrm{Var}_{Y\sim\mu}(-\ln\mu(Y))`$. In particular let $`V_N`$ be the variance of the information in the **modular** word of the original $N$ bits. It is the variance of the log fiber size when a word is picked uniformly. Put $r=(\ln P)/\sqrt P$ and define the finite sum

~~~math
 \begin{aligned}
    C&=(\ln P)^2-
         \sum_{|aj-P|\le\sqrt P\ln P}
            j c_j\left(r^2-(aj/P-1)^2\right)
     \\ &=P\,\mathbb E\min((aJ/P-1)^2,r^2).
 \end{aligned}                                                        \tag{8}
~~~

At the same inputs and with the same exceptional primes as (3),

~~~math
        \boxed{\displaystyle
          C=\frac{V_N}{L_N}+O_\alpha\!\left(\frac{(\ln P)^2}{\sqrt P}\right)
           =\frac vh+O_\alpha\!\left(\frac{(\ln P)^2}{\sqrt P}\right).} \tag{9}
~~~

Thus the second differences in just one interval predict the normalized variance of the original word. Both sides of the first comparison use only the finite group. In (2) one can replace $`\widehat D_M`$ by $C$, by $`V_N/L_N`$, or by their maximum.

To prove this, use $g(u)=\min((u-1)^2,r^2)$ in (5), with $C$ on the left. The kernel $K=(ug)''$ is now a signed measure supported on $[1-r,1+r]$. Its density inside is $6u-4$ and it has atoms $-2r(1-r)$ and $-2r(1+r)$ at the respective endpoints. Integration by parts on the three intervals proves the same identities including these derivative jumps. The total variation is $O(r)$.

Use the common shorter prefix $l=\lfloor(1-r)T\rfloor$ and set $`W=I_l-\mathbb E I_l`$. We claim that replacing $P\Psi(u)$ by $\mathbb E\min(uP+W,P)$ against this kernel costs $`O_\alpha(r\ln P)`$. At both endpoints, (4) and the exponential tails used in (7) show that both expressions differ from $\min(uP,P)$ by $`O_\alpha(\ln P)`$ since $`|uP-P|=\sqrt P\ln P`$. This handles the atoms.

Inside put $j=\lfloor uT\rfloor$ and write $`X_{j-l}`$ for the centered information of the independent block from $l$ to $j-1$, with $`X_0=0`$ in this paragraph. Dropping the conditional information in the join costs $`O_\alpha(\ln P)`$ in mean by (4), and the sum of the block means is $`uP+O_\alpha(\ln P)`$. Since clipping is 1-Lipschitz, it suffices to compare

~~~math
    \mathbb E\min(uP+W+X_{j-l},P)
                        \quad\text{and}\quad \mathbb E\min(uP+W,P).
~~~

This time we integrate the effect of the added independent noise **before** bounding it. Put $B=P^{1/4}\sqrt{\ln P}$. As $`0\le j-l\ll_\alpha B^2`$, the [exponential moment estimate](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) gives $`\mathbb E\exp(|X_{j-l}|/B)\ll_\alpha1`$. At fixed $W$ the Jensen loss from the independent centered block is at most

~~~math
    \mathbb E\big[(|X_{j-l}|-|uP+W-P|)_+\mid W\big]
              \ll_\alpha B\exp(-|uP+W-P|/B).
~~~

The integral in $u$ is $`O_\alpha(B^2/P)=O_\alpha(r)`$ uniformly in $W$. The density of the kernel is bounded, so this proves the claimed cost.

Finally use $`Y=(1-W/P)_+`$ as before. With this $g$, the main term $`P\,\mathbb E[Yg(Y)]`$ is $`\mathrm{Var}(I_l)/P+O_\alpha(P^{-1/2})`$, by the third moment and the exponentially small tails beyond $\sqrt P\ln P$. The term with $1-\mathbb E Y$ is again negligible. Since $`l=P/h+O_\alpha(\sqrt P\ln P)`$, (4) gives the last equality of (9). At $N$ the partition agrees exactly with the native one, so (4) gives $`V_N/L_N=v/h+O_\alpha((\ln P)/\sqrt P)`$. This proves the first equality too.

## Why a lower bound would suffice

If uniform growth holds, the [representative count](a-strict-abel-inequality-for-the-information-between-two-bits.md#how-positive-growth-would-improve-the-bounds) keeps $a$ bounded away from zero, so (2) holds for all sufficiently small bands.

Conversely, if growth fails, for each sufficiently small fixed $b$ choose a unit with $4b/3\le H\le3b/2$ by the [power construction](exponential-precision-at-the-abel-maximum.md#obtaining-every-small-band). Put $\kappa=\pi^2/(2\mathrm e)$. The [erasure estimates (3) and (6)](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group) give with absolute constants

~~~math
            0\le H-h\ll H e^{-\kappa/H},\qquad
            0\le v\ll e^{-\kappa/H}.
~~~

Thus $`(\ln2)^2v/h\ll h^{-1}e^{-\kappa/h}<\tfrac12 e^{-\lambda/h}`$ for small enough $b$. Now keep this unit fixed as $N\to\infty$. A positive proportion of primes in each sufficiently large dyad admit a root, by the degree-one prime count in the same power construction. The exceptional set in (3) has relative size tending to zero there. At all remaining roots $a\to h$ in the prescribed band and $`\widehat D_M\to(\ln2)^2v/h`$. The two quantities in (9) converge to $v/h$, which also satisfies $`v/h<\tfrac12 e^{-\lambda/h}`$ by reducing the cutoff on $b$ if necessary. These violate the indicated bounds on a positive proportion of primes.

This separates the Abelian calculation from the missing lower bound. The calculation gives the variance per nat as an actual limit of finite sums. It gives no positive lower estimate on that limit for units of arbitrarily small log measure.
