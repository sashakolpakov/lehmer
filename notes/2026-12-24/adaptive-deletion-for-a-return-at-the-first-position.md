# Adaptive deletion for a return at the first position

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)\to0$. Use the [cosine exponential integral and pressure](a-power-saving-below-the-transition-from-random-blocks.md#one-expanding-root-carrying-a-positive-share). Fix $`0<\lambda<\lambda_*<1`$. Put

~~~math
 m=P'_+(\lambda_*H),\qquad R=\ln(1/m),\qquad
 c=\frac{\ln(\lambda_*/\lambda)}{2\ln 8}>0 .
~~~

Then $m=o(1)$ by convexity and the [full pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md) at any fixed larger parameter below one. Also $`m\gg_{\lambda_*}H`$ by convexity from zero and the one-circle lower bound $`P(t)\ge\ln D_0(t)`$.

For any finite set $J$ of **positive** indices, let $`Q_J(\xi;t)`$ be the mean of $\Re\chi(\xi)$ under the cosine exponential tilt of strength $t$ on $J$. Uniformly in $J$ and in the root distribution,

~~~math
 \boxed{\begin{aligned}
      Q_J(1;\lambda H)&\ll_{\lambda,\lambda_*} m R^{-c},
     \\ 0\le P(\lambda H)-\ln D_0(\lambda H)
                  &\ll_{\lambda,\lambda_*} H m R^{-c}.
 \end{aligned}}                                                       \tag{1}
~~~

The second bound also applies per position to any finite mask. The loss compared to an $O(H^5)$ remainder is substantial. The point here is the additional factor $R^{-c}$ compared to the derivative bound without any assumption on the angular distribution.

## Counting visits near any vector

Use the [contracting projection (3)](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites). There is a real additive map $U$ and a linear contraction $A$ with

~~~math
 u_j=U(\beta^j)=A^ju_0,\qquad \|u_0\|=1,\qquad
      \sum_{j\ge0}|\langle u_j,w\rangle|^2
                   =\frac{\|w\|^2}{1-e^{-2H}} .
~~~

If $`\|w\|=r>0`$ and $`0<\tau\le r/8`$, then

~~~math
 H\#\{j\ge0:\|u_j-w\|\le\tau\}\ll H+\tau/r^3.                           \tag{2}
~~~

Indeed the indicated set $S$ is finite by the frame identity. Suppose it is nonempty. For $d\in D=S-\min S$ we have $`\|A^dw-w\|\le2\tau`$ by contraction. For $p=\lfloor r/(8\tau)\rfloor$ every sum of $p$ elements of $D$ has $`\|A^dw-w\|\le2p\tau`$, with $d$ now denoting the sum. Adding $\min S$ to each of these sums therefore gives indices $j$ with $`\|u_j-w\|\le r/2`$. By the frame identity there are $O(1/(Hr^2))$ such indices. Since $`|pD|\ge1+p(|D|-1)`$ by successively adding sets of integers, (2) follows.

## A recursion at two couplings

Use coupling multipliers $`a_j\in[0,1]`$ on $J$, and write $`Q_z(\xi;a)`$ for the mean at couplings $`zH a_j`$, for $`z=\lambda,\lambda_*`$. All means at nonzero labels are between zero and $m$ by [monotonicity and the single-label estimate](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character).

Start with $\xi=1$, all multipliers one. At any node with $w=U(\xi)$ and $`r=\|w\|>0`$, set

~~~math
 S=\{j\in J:|\langle w,u_j\rangle|>\epsilon r^2/R\},
                  \qquad H|S|\ll_\epsilon R^2/r^2 .
~~~

Take $\epsilon>0$ sufficiently small that $`\lambda\cosh(4\epsilon)\le\lambda_*`$. Let $a(s)$ multiply the entries of $a$ on $S$ by $s\in[0,1]$, leaving the others unchanged. With the notation

~~~math
 (TQ_z)(\xi;a)=\frac H2\sum_{j\in S}\sum_{\sigma=\pm1}
                  a_j\int_0^1 Q_z(\xi+\sigma\beta^j;a(s))\,ds ,
~~~

we have

~~~math
 \begin{aligned}
 Q_\lambda(\xi;a)&\le e^{-3R}+\lambda TQ_\lambda(\xi;a),
 \\ \lambda_* TQ_{\lambda_*}(\xi;a)&\le Q_{\lambda_*}(\xi;a)
                                      +H|S|m^2 .
 \end{aligned}                                                       \tag{3}
~~~

The first inequality holds when $R^2m/r^2=o(1)$, as will always be the case below. In fact the derivative of the mean as $s$ varies is the sum of the indicated neighboring terms with factor $z$ minus $`zH\sum_{j\in S}a_j Q_z(\xi;a(s)) Q_z(\beta^j;a(s))`$. The subtracted term lies between zero and $`H|S|m^2`$. Integrate and use positivity for the second inequality.

To bound $`Q_\lambda(\xi;a(0))`$, shift the contour along the functional $f(x)=\langle w,U(x)\rangle/r^2$ by imaginary distance $4R$, as in [the contour estimate (4)](deleting-exceptional-coefficients-before-the-contour-shift.md#the-cost-of-restoring-a-deleted-site). The character at $\xi$ gains $e^{-4R}$. The nonzero couplings increase after taking absolute values by factors $\cosh(4R f(\beta^j))\le\cosh(4\epsilon)$. The sum of their increases is $O(R^2/r^2)$ by the frame identity, and each intermediate log derivative is at most $m$. This proves the first bound in (3).

## How long a path can be followed

Use $k=\lfloor(\ln R)/(2\ln 8)\rfloor$, $`q_0=0`$ and $`q_{i+1}=8(1+c+q_i)`$. Continue a path from depth $i$ only when its residual norm is at least $`R^{-q_i}`$. Stop all paths at depth $k$. Since $`q_k=O_c(\sqrt R)`$, the condition in (3) holds uniformly at every continuing node. The mass of all paths to depth $i$ under the successive positive operators $T$, restricted to continuing parents, is at most

~~~math
        \prod_{j\lt i} C_\epsilon R^{2+2q_j}
                          \le R^{q_i/2}=\exp(o(R)) .                   \tag{4}
~~~

Here each factor is at most $`R^{3+2q_j}`$ eventually, and the bound follows by induction. Consequently the errors $e^{-3R}$ and $`H|S|m^2`$ in (3), summed over all continuing nodes with their path weights, cost at most $\exp(-2R+o(R))$. This also holds if one includes the coupling factors $\lambda$ or $`\lambda_*`$ in the path weights.

For paths stopped by the norm test after a step from depth $i$, first suppose the new label is nonzero. Its mean is at most $m$. Apply (2) to $w$ and $-w$ with $`\tau=R^{-q_{i+1}}`$. By (4) the total contribution at this step is at most

~~~math
       C m R^{q_i/2}\left(H+R^{-q_{i+1}+3q_i}\right).
~~~

Summed over $`i<k`$ this is $o(m R^{-c})$.

At label zero the mean equals one. In this case the starting term $1$ belongs to a primitive zero subsum among it and the steps so far. It requires at least two other terms since the indices are positive and the unit is nontorsion. The [rank-one estimate (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) gives at most $(Ck)^{Ck}$ choices of the step slots in this subsum and their signs and indices, since the first exponent is fixed at zero. For each choice the prescribed slots have path weight at most $H$ each. The other slots cost at most the product bound (4), keeping each factor there at least one. This bounds the total over zero labels by $H^2\exp(o(R))$, which is $\exp(-2R+o(R))$ or smaller.

Finally take the paths reaching depth $k$ without failing the norm test. At their ends replace $`Q_\lambda`$ by $`Q_{\lambda_*}`$ by monotonicity. Their total contribution with the factors $\lambda$ is $`(\lambda/\lambda_*)^k`$ times the corresponding sum with factors $`\lambda_*`$. Use the second line of (3) backwards, discarding any other children by positivity. The sum with the higher factors is bounded by $m+\exp(-2R+o(R))$. This proves the first line of (1).

For the second line insert each new site to the left of all preceding sites and translate it to zero. Divide its exponential by $`D_0(\lambda H)`$. The log increment is at most $`O(H)Q_J(1;\lambda H)+O(H^2)m`$, using the total weight of the harmonics of order at least two and the bound at every nonzero label. Sum over the sites, and pass to the pressure limit for intervals. This proves (1). The logarithmic gain after comparison with a larger coupling still leaves the unconditional sharp subcritical pressure estimate open.
