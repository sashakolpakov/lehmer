# Counting positive power representations to second order

For a real number $\lambda=e^h>1$, let $R_k(y)$ count the $k$-element sets of integer exponents $I$ with $\sum_{j\in I}\lambda^j=y$. Put $C(\lambda)=\sup_{k\ge1,y>0}R_k(y)^{1/k}$. Arbitrary integer exponents allow any finite interval of the original powers, since a shift rescales the target.

The following upper bound is uniform over real radices as $h\downarrow0$.

```math
              C(e^h)\le \frac{1}{e^h-1}+o(1).                         \tag{1}
```

For a Salem number the reverse inequality $C(e^h)\ge1/(e^h-1)$ holds, so the additive error tends to zero. The previous upper bound exceeded this lower bound by one. In particular, if $`q_*`$ is the largest independent digit probability for which the empty sum is a heaviest endpoint at every width, then at any Salem source tending to one

```math
                 q_*=1-e^{-h}+o(h^2)=h-\tfrac12h^2+o(h^2).
```

Indeed $`q_*=1/(1+C)`$. At digit odds $z$, each endpoint probability divided by the empty word's probability is its sum of weights $z^{|I|}$. A finite family at one endpoint with weight greater than one can be repeated on disjoint shifted intervals, multiplying its weight. This gives the stated identity including the threshold. For the lower bound on $C$, the total weight of all words at odds $z$ on $a$ sites is $(1+z)^a$, while the Salem embedding box has at most $\lambda^a a^{O_\lambda(1)}$ endpoints. Any $z>\lambda-1$ eventually gives an endpoint of weight greater than one. These arguments also transfer finite-width conclusions to any prime mark preserving the ordinary binary equality partition. [Threshold, embedding bound and prime transfer](../2026-12-09/the-digit-probability-at-which-the-empty-sum-stops-being-heaviest.md)

## Removing distinct digits in blocks

At a positive residual target $Y$, give each power $w\le Y$ weight $w/Y$. The weights sum to one over the digits of each representation. Removing digits successively in all possible orders counts each representation with total weight one. Over the entire geometric list the sum of the weights is

```math
             D e^{-h s(Y)},\qquad D=(1-e^{-h})^{-1},\qquad
             s(Y)=\{\ln(Y)/h\}.
```

For $m\ge1$ let $A_m(Y)$ be the total product weight of ordered lists of $m$ distinct powers drawn this way. Require each intermediate residual to be positive and the last to be nonnegative. Write $`A_m^*=\sup_Y A_m(Y)`$. Counting the removals in blocks of $m$ gives $`R_k(y)\le(A_m^*)^{\lfloor k/m\rfloor} D^{k\bmod m}`$, because ignoring the digits used in earlier blocks enlarges the list of choices. Hence $`C\le(A_m^*)^{1/m}`$. To see this for each individual $k$, repeat a finite family of $k$-representations on disjoint translates of its entire exponent interval. The product family at the sum of the translated targets has size $R^b$ and weight $bk$ if $R$ words were used in each of $b$ intervals. Apply the block bound and let $b\to\infty$.

This already gives an explicit improvement at every $h>0$.

```math
                C(\lambda)^2\le D^2-\frac{1}{4(\lambda^2-1)}.         \tag{2}
```

In two draws, a first fractional digit $u=w/Y\le1/2$ excludes precisely that digit as a second choice, at product weight $u^2/(1-u)$. Bounding the unrestricted total by $D^2$ and keeping only these losses suffices. The largest geometric $u\le1/2$ exceeds $1/(2\lambda)$, and all its successive divisions by $\lambda$ are allowed first draws. Their squared sum exceeds $1/[4(\lambda^2-1)]$.

For example, let $\lambda$ be the exterior root of $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. At every width the empty sum is a heaviest endpoint at digit probability **$`3/23`$**. To check the certificate, put $l=11762/10000$ and $u=11763/10000$. Substitution gives $P(l)<0<P(u)$, and this Salem polynomial has a unique root larger than one. Direct rational comparisons give

```math
    \left(\frac{l}{l-1}\right)^2-\frac{1}{4(u^2-1)}
                       <(20/3)^2<\left(\frac{u}{u-1}\right)^2.
```

Consequently (2) certifies $C<20/3$ at these odds, while the single-draw bound $C\le D$ alone gives a higher upper bound. [The Salem polynomial and its real root](https://mathworld.wolfram.com/LehmersMahlerMeasureProblem.html)

## The fractional part after one draw

Normalize each draw to a probability, initially permitting repeats. At state $Y$ draw the fraction $U=e^{-h(s(Y)+J)}$ with $\Pr(J=j)=D^{-1}e^{-hj}$ for $j\ge0$, then replace $Y$ by $Y(1-U)$. If $U=1$, restart at any positive state to define the subsequent draws. The chance of such a restart at each step is at most $D^{-1}$. Restarted paths may be included for an upper bound on the admissible block weight.

Uniformly in the input, the fractional part $s(Y(1-U))$ becomes equidistributed on $[0,1)$ as $h\downarrow0$, assigning the restart its chosen new fractional part. For a fixed nonzero integer Fourier mode $b$, the phase modulo one, up to an additive constant, is

```math
                 F(j)=\frac{b}{h}\ln(1-e^{-h(j+s(Y))}).
```

Restrict $v=h(j+s(Y))$ to $[\epsilon,T]$ with $0<\epsilon<T$ fixed. The magnitude of $F''(j)$ is $|b|h e^v/(e^v-1)^2$, bounded above and below by positive multiples of $h$. The second derivative estimate gives $O_{b,\epsilon,T}(h^{-1/2})$ for every partial exponential sum on the interval. Partial summation with the geometric probabilities makes its contribution $O_{b,\epsilon,T}(\sqrt h)$. The omitted mass is $O(\epsilon+e^{-T}+h)$. Taking the limits proves the assertion by the Fourier criterion, also for the mean of the fractional part by approximating its single jump. Thus for each draw after the first, the expected fractional part before that draw is $1/2+o(1)$, uniformly in the original state. [Graham and Kolesnik, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

## The probability of repeating a digit

Fix the block length $m$. The normalized fractions $U_1,\ldots,U_m$ converge jointly to independent uniform variables on $(0,1)$, uniformly in the initial state. Indeed draw independent mean-one exponential variables $E_i$ and use $J_i=\lfloor E_i/h\rfloor$. Then $U_i/e^{-E_i}=e^{O(h)}$ for every history.

For two draws $i<j$ at distance $d=j-i$, the probability of selecting the same power at both is $h b_d+o_m(h)$, where

```math
 b_d=\mathbb E f(V),\qquad
 f(v)=\frac{\ln(1+v)-v/(1+v)}{v}.
```

Here $V$ is the product of $d-1$ independent uniform variables, with empty product one. Given the history up to draw $j$, let $r$ be the power drawn at $i$ divided by the current residual. The conditional probability of repeating it is $`D^{-1}e^{h s(Y)}r\,\mathbf1_{r\le1}`$. Before any restart $r=U_i/[(1-U_i)\prod_{i<t<j}(1-U_t)]$. A restart in the preceding draws has probability $O_m(h)$ and the truncated ratio is bounded by one. The joint uniform limit therefore gives the claimed coefficient, as the discontinuity at $r=1$ has limiting probability zero. Conditional on $V=v$, the integral over $U_i$ is $`\int_0^{v/(1+v)}u/[(1-u)v]\,du=f(v)`$.

Any two different repeat events have joint probability $O_m(h^2)$. Each prescribed repeat draw has conditional probability at most $e^h/D$. If two events prescribe the same last draw, their two earlier values must already have agreed, requiring a repeat at an earlier time as well. Inclusion and exclusion now counts paths with any repeat to first order.

The unnormalized path weight divided by $D^m$ is its probability weight times $\exp[-h\sum s(Y)]$. Deleting paths with repeats reduces its expectation by their probability up to $O_m(h^2)$, since the exponential differs from one by $O_m(h)$. The initial fractional part is nonnegative. The preceding two estimates give

```math
 \frac{A_m^*}{D^m}\le 1-h\left[\frac{m-1}{2}
                  +\sum_{d=1}^{m-1}(m-d)b_d\right]+o_m(h).
```

The sum of all the repeat coefficients is exactly $1/2$. Indeed minus the logarithm of the product of $j\ge1$ uniform variables has the density $e^{-x}x^{j-1}/(j-1)!$ on $x>0$. These densities sum to one, so

```math
 \sum_{d\ge1}b_d=f(1)+\int_0^1 f(v)\frac{dv}{v}
              =\int_0^1\frac{dv}{(1+v)^2}=\frac12 .
```

The second equality is integration by parts. With $m$ fixed take the $`m`$th root of the block bound and let $h\downarrow0$, using $hD\to1$. Then let $m\to\infty$. The fractional-part contribution per draw tends to $1/2$, as does the repeat contribution, giving $\limsup_{h\downarrow0}(C(e^h)-D)\le-1$. Since $D-1=1/(e^h-1)$ this proves (1). The compact conjugates are needed only for the Salem lower bound on $C$ via the embedding box. The resulting threshold still tends to zero along any hypothetical Salem sequence tending to one, and the existence of an absolute positive fraction on all original lists remains open.

## The heaviest endpoint on a sparse cardinality layer

Fix $c>0$. At each Salem source $e^h$ with $ch<1/2$, use $n$ consecutive original sites and sample a uniform $k$-subset, where $k=\lfloor chn\rfloor$. Let $K_{n,k}$ be minus the logarithm of its largest endpoint probability and $B(s)=-s\ln s-(1-s)\ln(1-s)$. Let $L_c(h)$ denote either the lower or the upper limit of $K_{n,k}/n$ as $n\to\infty$. Both obey

```math
 L_c(h)=
  \begin{cases}
     B(ch)+ch\ln(e^h-1)+o_c(h^2),&0\lt c<1,
     \\ h+o_c(h^2),&c\ge1 .
  \end{cases}                                                       \tag{3}
```

Here $n$ grows first at each fixed source. The errors divided by $h^2$ tend to zero along any sequence of Salem sources with $h\downarrow0$. Thus the bound concerns an actual maximally occupied fiber on the entire layer. The earlier bounds for this profile had an $O(h^2)$ error. [Earlier cardinality profile and finite-field transfer](../2026-12-09/the-digit-probability-at-which-the-empty-sum-stops-being-heaviest.md#the-entire-range-of-prescribed-subset-sizes)

For $c<1$, (1) bounds each multiplicity by $C^k$. For the reverse bound put $r=1-e^{-h}$ and take the prefix of length $N=\lfloor k/r\rfloor$, which fits in $n$ sites for small $h$ at fixed $c<1$. Its $k$-subsets give at least $\binom Nk/[e^{Nh}N^{O_\lambda(1)}]$ representations at one endpoint. As $k$ is a binomial mode at $(N,r)$, $\binom Nk\ge e^{Nh}(e^h-1)^{-k}/(N+1)$. Taking logs and using Stirling gives the first line of (3). For $c\ge1$, the full embedding box gives $K_{n,k}\le nh+O_\lambda(\ln(n+1))$. At $c=1$ the bound $C^k$ and expansion of binary entropy already give the matching lower bound $h+o(h^2)$ per site.

For $c>1$ give the fractional choice $u=w/Y$ weight $u(1-u)^{c-1}$. Let $`A_{m,c}^*`$ be the supremum of the total weighted $m$-draw prefix over all initial targets with distinct draws. Then

```math
      G_c(h):=\inf_{m\ge1}(A_{m,c}^*)^{1/m}
                      \le \frac{1}{ch}-\frac12+o_c(1).               \tag{4}
```

To prove this, the unrestricted one-step total is $1/(ch)+o_c(1)$ uniformly in the fractional part. Indeed it is the shifted mesh sum of $F(v)=e^{-v}(1-e^{-v})^{c-1}$ on $v>0$, extended by zero elsewhere. Its integral is $1/c$, its two endpoint values vanish, and $F'$ is integrable. For a smooth compactly supported function the mesh sum minus the integral divided by $h$ is $O(h)$ uniformly in the shift, by the trapezoidal estimate. Approximating $F$ in $W^{1,1}$ gives $o(1)$ for $F$ itself, since the mesh error of a remainder is bounded by the integral of the absolute derivative on summing the individual mesh cells.

The normalized fractional draws now converge jointly to independent variables of density $c(1-u)^{c-1}$ on $(0,1)$. One-step weak convergence follows by taking the shifted Riemann sums against bounded continuous test functions, uniformly in the state, and iterates at fixed $m$. The analog of $b_d$ is $\mathbb E f_c(V)$ with $V$ the product of $d-1$ independent complements of these variables. Indeed the conditional probability of a repeat at residual ratio $r\le1$ is $(ch+o(h))r(1-r)^{c-1}$. Integrating over the first draw and substituting $u=rv/(1+rv)$ gives

```math
       f_c(v)=c^2v\int_0^1\frac{r(1-r)^{c-1}}{(1+vr)^{c+1}}\,dr.
```

The negative log of each complement has exponential law of rate $c$, so the sum of the densities of its positive-length convolution powers is $c$. The sum of the repeat coefficients becomes

```math
 \begin{aligned}
 f_c(1)+c\int_0^1f_c(v)\frac{dv}{v}
 &=c^2\int_0^1 (1-r)^{c-1}\big[1-(1+r)^{-(c+1)}\big]\,dr
 \\ &=c/2 .
 \end{aligned}
```

The last integral uses the derivative of $((1-r)/(1+r))^c$. Intersections of two repeat events still cost $O_c(h^2)$ at fixed $m$, by conditioning on the later choices. The product of unrestricted one-step totals divided by $(ch)^{-m}$ is $1+o_{c,m}(h)$ uniformly over paths. Thus the same block argument first with fixed $m$ and then with $m\to\infty$ subtracts $(c/2)/c=1/2$ from $(ch)^{-1}$, proving (4).

For a representation with target $y$ and reciprocal target $y'$, the product of the new factors $(1-u)^{c-1}$ up to the penultimate draw telescopes to $(w_{\rm last}/y)^{c-1}\ge(yy')^{1-c}$. This holds for every ordering, whose original size-biased weights sum to one. For every fixed $m$, partitioning the first $k-1$ draws into blocks therefore bounds the multiplicity by $`(yy')^{c-1}(A_{m,c}^*)^{\lfloor(k-1)/m\rfloor}`$ times a constant depending on $h,c,m$ for the leftover draws. At $n$ consecutive sites $yy'\le e^{nh}D^2$. Taking first the width limit and then the infimum over $m$ gives

```math
       \liminf_{n\to\infty}\frac{K_{n,k}}n
             \ge B(ch)-(c-1)h-ch\ln G_c(h).
```

By (4), $\ln G_c(h)\le-\ln(ch)-ch/2+o_c(h)$. Substitution cancels the quadratic term in $B(ch)=ch[1-\ln(ch)]-c^2h^2/2+O_c(h^3)$, proving the matching side of (3).
