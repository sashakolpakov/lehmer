# The Fricke threshold from ordinary subset counts at the same width

Let $`b_n`$ be the minimum number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in a prime field, over $`p>n^{n-1}`$ and $`\mathrm{ord}_p(x)>2n^2`$. Put $`u_n=(\ln b_n)/n`$. At each width $`n\ge2`$ this is also the minimum over nontorsion algebraic units. Put $`b_1=2`$ and write $`h_*=\lim u_n`$. Positivity of this limit is the uniform exponential-growth question. [Exact finite-field minimum and existence of the limit](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md) · [Recovery from near-full-width prime-field counts](exact-finite-binary-minima-at-nearly-full-width.md)

For a log threshold $`t\in[0,\ln2]`$ retain the positive odd indices $`m`$ with $`G_m\ge e^{mt}`$, where $`G_m`$ is the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion units. The powered polynomial raises every root to its $`m`$th power with multiplicity. At $`w=2\pi/\sqrt2`$, put

~~~math
 V_t(q)=q^{-1}\prod_{m\ {\rm retained}}(1-q^m)^{24},\qquad
 A_r(t)=\frac1{r-1}\sum_{a=1}^{r-1}\ln|V_t(e^{(2\pi i a-w)/r})|
~~~

for odd primes $`r`$. The full level-two modular unit gives $`A_r(0)=6\ln2`$. Define the threshold at half this modular value by

~~~math
                     t_r=\sup\{0\le t\le\ln2:A_r(t)\ge3\ln2\}.
~~~

This definition permits the average to be nonmonotone in $`t`$. [Modular identity and individual factor contributions](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md)

**Theorem.** Fix $`A\ge1`$. Apart from $`O_A((\ln(2J))^3)`$ exceptional integers $`j\le J`$, the following holds simultaneously for every odd prime $`2^j\le r<2^{j+1}`$, for sufficiently large $`j`$. Set $`\delta_j=1/\ln(j+2)`$ and

~~~math
 t_-=(1-5\delta_j)u_r,\qquad
 t_+=I^{-1}((1+5\delta_j)u_r)+5\delta_j u_r .
~~~

Here $`I(s)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)]`$ with $`v=\sqrt{1-e^{-2s}}`$. Uniformly on the indicated threshold intervals,

~~~math
 \begin{aligned}
  A_r(t)&=6\ln2+O_A\!\left(e^{-(\ln r)^A}\right)
                         &&(0\le t\le t_-),\\ 0\lt A_r(t)&\ll_A(\ln r)^{-A} &&(t_+\le t\le\ln2).
 \end{aligned}                                                        \tag{1}
~~~

In particular $`t_-\le t_r\le t_+`$. If $`h_*=0`$, then $`t_r/u_r\to1`$ outside this sparse set of scales. The two sides of (1) use the original score product and ordinary sums at the **same** width as the prime denominator. The prime defining an ordinary minimum need not be $`r`$. Counting the exceptional dyadic scales does not give natural density zero for their union among primes.

## The variation between nearby widths

Write $`a_j=u_{2^j}`$. Cutting a binary word into blocks for a unit attaining $`b_s`$ gives $`b_n\le b_s^{\lceil n/s\rceil}`$. In particular $`a_j`$ decreases. It satisfies $`a_j\gg(j+1)^{-3}`$. Indeed if $`d\ge n`$, the first $`n`$ powers of a degree-$`d`$ unit are independent and $`Y_n=2^n`$. Otherwise its log measure $`H`$ is $`\gg(1+\ln n)^{-3}`$ by Voutier. The largest word atom at this unit is at most $`e^{-nI(H)}`$, so its log support per bit is at least $`I(H)`$. This increasing function satisfies $`I(H)=H+O(H^2)`$ at zero. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95) · [Finite-word atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Take $`k=k_j=\lceil(A+10)\log_2(j+2)\rceil`$. Discard the finitely many initial scales where $`j<2k`$, and the scales where $`\ln(a_{j-2k}/a_{j+2k})>\delta_j`$. Let $`K=k_J`$. Each consecutive nonnegative log decrement occurs in at most $`4K+1`$ of the intervals tested up to $`J`$. Their sum with these multiplicities is bounded by

~~~math
             (4K+1)\ln(a_0/a_{J+2K})=O_A((\ln(2J))^2).
~~~

Each rejected interval costs at least $`1/\ln(J+2)`$. This proves the exceptional-set bound. More generally a tolerance $`\delta_j=j^{-\gamma}`$ with any fixed $`0<\gamma<1`$ costs $`O_A(J^\gamma(\ln(2J))^2)`$ scales, and the proof of (1) works with that tolerance as well.

On every remaining scale put $`s=2^{j-k}`$ and $`L=2^{j+k}`$. The block inequality gives $`u_r\le(1+s/r)a_{j-k}`$ and $`a_{j+k}\le(1+r/L)u_r`$. The two dyadic rates differ by at most the factor $`e^{\delta_j}`$. Consequently for sufficiently large $`j`$,

~~~math
            u_L\ge(1-3\delta_j)u_r,\qquad
            u_s\le(1+3\delta_j)u_r.                                  \tag{2}
~~~

## The two threshold bounds

Take $`U=\lceil r(\ln r)^{A+1}\rceil`$ and $`D=\lfloor r/(\ln r)^{A+2}\rfloor`$. At the long width $`L`$, the ordinary-support bound gives $`\ln G_m/m\ge u_L`$ whenever $`m\le L/\log_2(8L)`$. This includes all $`m\le U`$ by the choice of $`k`$. Thus every odd index through $`U`$ is retained at every $`t\le t_-`$. Omitting any subset of the remaining factors changes the normalized Fricke sum by at most $`O(e^{-wU/r})`$. Indeed each term prime to $`r`$ has unsigned weight before normalization at most $`24h(wm/r)`$, where $`h(v)=-\ln(1-e^{-v})`$. Each multiple of $`r`$ has weight $`24(r-1)h(wm/r)`$. Summing the two geometric tails separately after division by $`r-1`$ gives the bound since $`U/r\to\infty`$. This gives the first part of (1). [Long-width support bound](all-prime-fricke-lower-bounds-from-ordinary-binary-subset-counts.md#one-ordinary-binary-count-gives-a-score-prefix)

At the short width $`s`$, take a unit attaining $`b_s`$. Its degree $`d`$ satisfies $`d\ln2\le su_s`$ once $`u_s<\ln2`$, by independence of the first $`\min(d,s)`$ powers. This condition holds eventually. For instance, the real root of $`T^3-T-1`$ is less than $`4/3`$, the other two roots have modulus less than one, and the embedding-box bound gives $`\limsup u_n\le\ln(4/3)`$. Also $`I(\ln2)\ge3/8>\ln(4/3)`$ by the nonnegative power series in $`v^2`$ for $`I`$. Hence for all sufficiently large $`j`$ the inverse in $`t_+`$ is defined and $`t_+<\ln2`$.

The native atom bound yields $`H\le I^{-1}(u_s)`$. The coefficient one-norm of the powered polynomial is at most $`2^d e^{mH}`$, by multiplying the bounds for its linear factors. Therefore

~~~math
           \frac{\ln G_m}{m}\le I^{-1}(u_s)+\frac{2s}{m}u_s.
~~~

By (2) and $`s/D=O_A(j^{-8})`$, this is strictly below $`t_+`$ for **every** $`m\ge D`$. At $`t\ge t_+`$ every retained index is below $`D<r`$ and has positive weight. Its contribution before normalization is at most $`24\ln(1+r/(wm))`$, by the finite geometric-sum identity. Summing this bound using $`\ln(D!)\ge D\ln D-D`$, and adding the polar contribution $`O(1/r)`$ after normalization, gives $`A_r(t)\ll(D/r)(1+\ln(r/D))+1/r`$. This is the second estimate in (1).

Finally $`I^{-1}(u)=u+\tfrac23u^2+O(u^3)`$ at zero. Thus, if the ordinary minimum has zero limiting exponent, (1) determines the half-value threshold to relative error $`O(u_r+\delta_j)`$ on the asserted scales. A uniform positive lower bound for this threshold on arbitrarily late scales would give a positive gap. Indeed, if a fixed unit has log measure strictly below a proposed threshold, that one unit forces a uniformly bounded list of retained factors at every threshold above it. The corresponding normalized prime sums then tend to zero. A fixed positive lower bound for the unrestricted thresholds remains open.
