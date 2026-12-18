# Local doubling from zonotope containment at a marked unit

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. For a mask $`I\subseteq\{0,\ldots,n-1\}`$ let $`Y_I`$ count its binary subset sums at $`x`$. Write $`Y_n`$ for the full support size and $`g=(\ln Y_n)/n`$. Take disjoint nonempty masks $`I,J`$, put $`s=|I|+|J|`$, and define the signed polynomial

~~~math
                A(T)=\sum_{i\in I}T^i-\sum_{j\in J}T^j .
~~~

If $`s\le e^{24}`$ and $`A(r)<0`$ for every real $`r>1`$, then at every eligible prime

~~~math
                Y_{I\cup J}<2Y_I \quad\Longrightarrow\quad
                                   Y_n>e^{n/55}.                  \tag{1}
~~~

For example, (1) applies if distinct members of $`J`$ can be paired with all members of $`I`$ at equal or larger indices, with a strict increase in at least one pair. It also applies to wider classes of masks as described below. The same conclusion holds with both masks reflected about $`n-1`$ in the polynomial test. The support ratio in (1) always uses the original masks.

More precisely, consider an algebraic unit $`\alpha`$, nontorsion, at which every signed polynomial supported on $`I\cup J`$ vanishing at $`x`$ also vanishes. We call this the lifting hypothesis for the two masks. It only concerns differences of two binary words. At *every* conjugate $`z=\rho e^{i\theta}`$, the following implications hold simultaneously:

~~~math
 Y_{I\cup J}<2Y_I \quad\Longrightarrow\quad
 A(\rho)\ge0,\qquad
 \big|A(\rho e^{2im\theta})\big|\le (4m^2-1)A(\rho)
                     \quad (m=1,2,\ldots).                        \tag{2}
~~~

If $`\alpha`$ has any conjugate on the unit circle, then

~~~math
           |J|\ge |I|\quad\Longrightarrow\quad Y_{I\cup J}\ge2Y_I. \tag{3}
~~~

This includes every Salem unit under the lifting hypothesis. No ordering of the sites is required in (3).

## Directional widths of the two masks

Let $`S_I`$ be the support at $`x`$. When the union of its translates by all the $`J`$-word values has size below $`2|S_I|`$, every pair of the translates intersects. Every signed $`J`$-word is the difference of two $`J`$-words. The intersections therefore represent each such difference as a signed $`I`$-word. Lifting sends these identities to each $`z`$.

Taking convex hulls in the complex plane shows that the zonotope $`\sum_{j\in J}[-z^j,z^j]`$ is contained in $`\sum_{i\in I}[-z^i,z^i]`$. Equivalently, at each direction $`u`$ we have

~~~math
    W_J(u)\le W_I(u),\qquad
    W_D(u)=\sum_{i\in D}\rho^i|\cos(i\theta-u)| .
~~~

These quantities are also the widths of the projections of the original binary supports at $`z`$. Integration in $`u`$ gives $`A(\rho)\ge0`$. The nonnegative periodic function $`W_I-W_J`$ has Fourier coefficients bounded in absolute value by its constant coefficient. The constant coefficient of $`|\cos u|`$ is $`2/\pi`$ and the absolute value of its coefficient at frequency $`2m`$ is $`2/(\pi(4m^2-1))`$, by integrating against cosine. This proves (2). For $`\rho=1`$ and $`|J|>|I|`$, the first inequality already fails. For equal sizes it gives $`A(1)=0`$, hence $`A(z^{2m})=0`$ for all $`m\ge1`$ by (2). The roots are distinct since $`z`$ is nontorsion. But $`A`$ is nonzero, proving (3).

The lifting hypothesis holds when $`g\le1/55`$ and $`s\le e^{24}`$, with a unit of degree $`d<n/316`$ and log Mahler measure $`H<3/160`$, since the two-norm of a signed row is at most $`\sqrt{s}`$. Every nontorsion unit has a conjugate outside and a conjugate inside the unit circle. Applying (2) at the former proves (1). Applying it at the latter gives the reflected version since the reflected polynomial is $`T^{n-1}A(1/T)`$. [Fixed-scale lifting theorem](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)

## A bound for several disjoint translates

Continue under the lifting hypothesis. Suppose that $`Y_{I\cup J}<kY_I`$ for an integer $`k\ge2`$. Fix a conjugate and a direction $`u`$. Project the binary $`J`$-support on that line, writing its distinct real coordinates in increasing order. For a singleton projection put $`\delta_J(u)=0`$; otherwise let $`\delta_J(u)`$ be the largest gap between successive coordinates. Then

~~~math
              W_J(u)\le(k-1)W_I(u)+(k-2)\delta_J(u).              \tag{4}
~~~

Indeed, beginning at the minimum projection, choose each successive projection as the first point more than $`W_I(u)`$ above the last chosen one. Its gap from the last chosen value is at most $`W_I(u)+\delta_J(u)`$. The final untraversed segment has length at most $`W_I(u)`$. Any two chosen translates of the $`I`$-support are disjoint at $`x`$ since an overlap would lift and contradict separation of the projections. There are at most $`k-1`$ chosen translates; (4) follows, including the case of a singleton.

For given $`u`$ the gap is at most the largest projected generator magnitude. Indeed one can change bits one at a time to pass monotonically from the minimum to the maximum projection, taking steps of size at most that magnitude. Thus (4) implies the radial bound

~~~math
  \sum_{j\in J}\rho^j\le (k-1)\sum_{i\in I}\rho^i+
                   \frac{\pi}{2}(k-2)\max_{j\in J}\rho^j .       \tag{5}
~~~

For a conjugate on the unit circle, any strict violation of $`|J|\le(k-1)|I|+\pi(k-2)/2`$ therefore gives $`Y_{I\cup J}\ge kY_I`$. The equal-size assertion in (3) is stronger at the endpoint $`k=2`$.

## Sharper local doubling for separated layers

Say that $`I`$ consists of lower layers of $`J`$ at distance $`B>0`$ if it has a partition $`I_1,I_2,\ldots`$ and injections $`f_h:I_h\longrightarrow J`$ with $`i\le f_h(i)-hB`$. Parts may be empty. Their order in the original word can vary.

For $`\rho>1`$ the layer condition implies

~~~math
             \sum_{i\in I}\rho^i
                  <\frac1{\rho^B-1}\sum_{j\in J}\rho^j.
~~~

The strictness follows by extending the finite nonempty layer sum to an infinite geometric series. Under a local doubling failure $`Y_{I\cup J}<2Y_I`$, (2) at a conjugate of largest modulus gives $`B\ln\rho<\ln2`$. The capacity estimate $`(6+10d\ln\rho)H\ge1`$ now implies

~~~math
          B<\frac{10dH}{1-6H}\ln2 \qquad (H<1/6).                 \tag{6}
~~~

In particular $`g\le1/55`$, $`s\le e^{24}`$ and a local doubling failure force $`B/n<(15/22436)\ln2<1/2157`$. For the earlier two-leading-site condition the layers consist of successive pairs, and $`B\ge n/2157`$ allows at most $`2\lceil n/B\rceil\le4314`$ sites in total. Thus local doubling failure with this spacing gives $`Y_n>e^{n/55}`$ at every prime. [Capacity estimate](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Two-leading-site spacing criterion](incompatible-leading-pairs-and-local-doubling-in-the-prime-cycle.md)

## Quantitative angular proximity at an almost neutral conjugate

For the same conjugate let $`D_j`$ be the distance on $`\mathbb R/\pi\mathbb Z`$ from $`j\theta`$ to the nearest $`i\theta`$ with $`i\in I`$. Local doubling failure implies

~~~math
                  \sum_{j\in J}\rho^jD_j^2\le2A(\rho).             \tag{7}
~~~

Indeed use $`h(u)=\sum_{i\in I}\rho^i|\sin(u-i\theta)|-\sum_{j\in J}\rho^j|\sin(u-j\theta)|\ge0`$ by the directional width inequality. On a gap between successive distinct $`I`$ directions of length $`L`$, use the coordinate $`0<t<L`$. In the interior, in the sense of distributions,

~~~math
                -h''=h+2\sum_{j\ {\rm in\ gap}}\rho^j\delta_{t_j}.
~~~

The function $`h`$ consequently dominates twice the sum of the Dirichlet Green functions of $`-d^2/dt^2`$ with these masses. This follows by subtracting the Green functions; the remainder is concave with nonnegative values at the endpoints. The Green function with pole $`s`$ is $`\min(t,s)(L-\max(t,s))/L`$ and its integral is $`s(L-s)/2`$. Thus the integral of $`h`$ over the gap bounds the sum of $`\rho^j t_j(L-t_j)`$. This reasoning includes a single $`I`$ direction by using the interval of length $`\pi`$ with both endpoints identified. Points lying at an $`I`$ direction have $`D_j=0`$. Summing over gaps, using $`t_j(L-t_j)\ge D_j^2`$ and $`\int_0^\pi h(u)\,du=2A(\rho)`$, proves (7).

For example, shift both masks to make their smallest index zero and let $`E`$ be their total span. When $`|I|=|J|`$ and $`v=E|\ln\rho|`$, (7) implies

~~~math
        \frac1{|J|}\sum_{j\in J}D_j^2\le2e^v(e^v-1).
~~~

For $`\rho\ge1`$ use $`A(\rho)\le |J|(e^v-1)`$ and $`\rho^j\ge1`$. For $`\rho\le1`$ use $`A(\rho)\le |J|(1-e^{-v})`$ and $`\rho^j\ge e^{-v}`$. Thus any conjugate with $`v\to0`$ must put all but a vanishing fraction of the new directions arbitrarily close to the old ones. A strictly positive average squared angular separation excludes such local doubling failures uniformly in the number of sites.

## How many sites may enter the test

The local inequalities also apply to large masks along every sequence with $`g\to0`$. Set $`v=\ln(1/g)`$. For each fixed $`0<\eta<\ln2`$, they hold simultaneously for all masks with

~~~math
                       \ln s\le(\ln2-\eta)v/g.                    \tag{8}
~~~

The moving lift gives a single marked minimal polynomial $`P`$ of degree $`d`$ and log measure $`H`$ with $`P(x)=0\bmod p`$, $`H\le g+O(e^{-c/g})`$, and $`d/n\le(g-H+O(g^3))/(v-\ln v-C)`$. For any tested equality with signed difference $`F`$, its integer resultant with $`P`$ is divisible by $`p`$. The product over roots bounds its absolute value by $`s^d e^{(n-1)H}`$, whose log divided by $`n`$ is at most $`\ln2-\eta+o(1)`$ under (8). Since $`(\ln p)/n\to\ln2`$, the resultant vanishes. This proves the simultaneous lifting hypothesis, with a common unit for all the masks in (8). Also $`dH/n\le(1/4+o(1))g^2/v`$ by optimizing $`H(g-H)`$. For separated layers (6) yields

~~~math
      B/n < \big((5/2)\ln2+o(1)\big)\,g^2/\ln(1/g)
                   \quad\text{when }Y_{I\cup J}<2Y_I .
~~~

The $`o(1)`$ is uniform over the tested masks. [Moving degree and measure bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

If $`b=b(p)\to\infty`$, $`b^2=o(n)`$ and the binary support on the first $`b`$ positions has size at most $`e^{b/4}`$, the early-width theorem gives faithfulness for all binary differences of the full word. All mask sizes then qualify without (8), including when the marked unit has a neutral conjugate as in (3). These local growth inequalities leave open the uniform exponential bound on the full support. [Full-width faithfulness from early collapse](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#faithfulness-of-the-cyclic-counts)
