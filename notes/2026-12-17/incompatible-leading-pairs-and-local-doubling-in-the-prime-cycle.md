# Incompatible leading pairs and local doubling in the prime cycle

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. For positions $`I\subseteq\{0,\ldots,n-1\}`$ write $`Y_I`$ for the number of ordinary subset sums of their powers of $`x`$. For the full interval write $`Y_n(x)`$ and put $`g=n^{-1}\ln Y_n(x)`$.

Take two new positions above $`I`$, and list them and $`I`$ in decreasing order as $`a_0>a_1>a_2>\cdots`$. Suppose that for every available subscript and every $`j\ge1`$,

~~~math
             a_{2j}\le a_0-jB,\qquad a_{2j+1}\le a_1-jB .             \tag{1}
~~~

This counts positions downwards from the two leading terms. The lower positions may cluster arbitrarily closely after an initial gap. At every eligible prime one has

~~~math
 B\ge n/1690,\qquad Y_{I\cup\{a_0,a_1\}}<2Y_I
                  \quad\Longrightarrow\quad Y_n(x)>\exp(n/55).
 \tag{2}
~~~

More generally a collection of collisions gives a test at scales depending on $`g`$. For every signed difference of two equal subset sums list only its differing sites as in (1), define $`u=a_0-a_1`$ and $`\lambda=-c_{a_0}c_{a_1}`$, where $`c_i`$ is its sign at $`i`$. One can also read a row from the other end by reversing its polynomial; (1) then uses the reflected positions. For any nonempty collection of such rows having a common $`B>0`$ put

~~~math
       \Delta=\min_{\theta\in\mathbb R}\max_{\rm rows}|e^{iu\theta}-\lambda| .
~~~

If the original rows have Euclidean coefficient norm at most $`e^{12}`$ and $`\Delta>0`$, then at every eligible prime,

~~~math
 g\le1/55\quad\Longrightarrow\quad
 \frac Bn < \frac{15}{22436}\ln(1+2/\Delta).                        \tag{3}
~~~

A two-site relation by itself contradicts $`g\le1/55`$, so the implication allows such a row even when (1) imposes no constraints on its spacing. In particular for a reciprocal lift a single row can yield both readings and two different signs.

## One conjugate tests every row

Suppose all the chosen relations vanish at a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and log measure $`H`$. Choose one conjugate $`z=\rho e^{i\theta}`$ of largest modulus $`\rho>1`$. For each row, dividing by its second-highest power and bounding the pairs below it by a geometric series gives

~~~math
 (\rho^B-1)|z^u-\lambda|\le1+\rho^u .
~~~

For $`t\ge1`$ and $`|\omega|=1`$ we have $`|t\omega-1|/(1+t)\ge|\omega-1|/2`$ by squaring. The *same* angle $`\theta`$ consequently satisfies $`(\rho^B-1)|e^{iu\theta}-\lambda|\le2`$ for every row. Thus $`B\ln\rho\le\ln(1+2/\Delta)`$. The one-sided degree and house inequality $`(6+10d\ln\rho)H\ge1`$ gives, when $`6H<1`$,

~~~math
                        B\le\frac{10dH}{1-6H}\ln(1+2/\Delta).        \tag{4}
~~~

This step uses the entire family but is independent of its size. The earlier simultaneous-block estimate used separation at the first block and a uniform bound for the coefficient tails. Here (1) allows large tails with a geometric bound at the tested conjugate. [House and measure inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Simultaneous separated blocks](ordinary-subset-growth-from-separated-blocks-in-simultaneous-relations.md)

Under $`g\le1/55`$ the fixed-scale lift gives one unit of degree $`d<n/316`$ and log measure $`H<3/160`$ at which every signed row of the stated norm vanishes. Its minimal polynomial is reciprocal by Smyth's bound. Thus every reversed row vanishes at the same unit, whether or not it is a collision at $`x`$ after reversal. Inserting these bounds into (4) proves (3). [Marked lift](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

To prove (2), put $`A=\{\sum_{i\in I}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$. If the four translates by the new bits have union of size below $`2|A|`$, then $`A`$ intersects $`A+x^{a_0}+x^{a_1}`$, and $`A+x^{a_0}`$ intersects $`A+x^{a_1}`$. The signed differences from the two intersections keep both leading sites, with opposite sign products. Deleting unused lower sites preserves (1). For these two rows $`\Delta=\sqrt2`$ since their targets at the same frequency are $`1,-1`$. Each has at most $`2\lceil n/B\rceil\le3380`$ sites, so its norm qualifies. Finally $`1+\sqrt2<29/12<e^{53/60}`$ (use the first six exponential terms) and $`15(53/60)/22436<1/1690`$. This contradicts (3).


## Detecting sign inconsistency with a graph

An edge for a row may join any two integer labels at difference $`u`$, carrying sign $`\lambda`$. One may use parallel edges, identify labels across rows, and give each edge a positive weight $`w_e`$. Omit isolated vertices. Let $`d_j`$ be the sum of incident weights and let $`\gamma`$ be the least eigenvalue of the normalized signed Laplacian, equivalently

~~~math
 \gamma=\min_{f\ne0}\frac{\sum_{e=ij}w_e|f_j-\lambda_e f_i|^2}
                              {\sum_j d_j|f_j|^2}.
~~~

Testing $`f_j=e^{ij\theta}`$ gives $`\Delta\ge\sqrt{2\gamma}`$ since $`\sum_jd_j=2\sum_e w_e`$. Thus a uniform lower eigenvalue bound for any such graph certifies (3) with $`\sqrt{2\gamma}`$ substituted for $`\Delta`$. For two edges of equal weight on the same two vertices with opposite signs, $`\gamma=1`$.

There is a direct criterion allowing different gaps. Suppose some integers $`q_i`$ satisfy $`\sum_i q_i u_i=0`$ and $`\prod_i\lambda_i^{q_i}=-1`$. Then, with $`L=\sum_i|q_i|`$,

~~~math
                       \Delta\ge2\sin\!\left(\frac{\pi}{2L}\right).   \tag{5}
~~~

For every $`\theta`$ the signed product of the phases $`(e^{iu_i\theta}/\lambda_i)^{q_i}`$ is $`-1`$. Their angular distances to $`1`$, counted with weights $`|q_i|`$, must total at least $`\pi`$ by the circle triangle inequality. This proves (5). For example either a single row with opposite sign products at equally spaced pairs at its ends, or two different rows with those respective pairs at their leading ends, gives $`\Delta=\sqrt2`$ for the two readings, provided both satisfy (1).

## The scale along sequences of slow multipliers

Fix $`0<\Delta_0\le2`$ and put $`K=\ln(1+2/\Delta_0)`$. At every sequence of eligible inputs with $`g\to0`$, any family satisfying (1) and $`\Delta\ge\Delta_0`$ obeys

~~~math
      \frac Bn\le\left(\frac52+o(1)\right)K
                                      \frac{g^2}{\ln(1/g)} .         \tag{6}
~~~

There is no hypothesis on row norms in (6). Write $`v=\ln(1/g)`$. If $`B/n<g^2/v^2`$ the conclusion follows directly. Otherwise (1) permits at most $`2\lceil n/B\rceil=O(v^2/g^2)`$ sites per row. The moving lift then captures every row at one reciprocal unit, since its weight cutoff is $`\exp(c/g)`$ for an absolute $`c>0`$. It gives $`H\le g+O(e^{-c/g})`$ and $`dH\le(1/4+o(1))ng^2/v`$. Applying (4) proves (6). In particular, along any sequence of such families with $`h=B/n\to0`$,

~~~math
          g\ge\left(\frac{1}{\sqrt{5K}}-o(1)\right)
                                       \sqrt{h\ln(1/h)} .
~~~

Indeed, it suffices to restrict to a subsequence with $`g/\sqrt{h\ln(1/h)}`$ bounded. Then $`\ln(1/g)\ge(1/2-o(1))\ln(1/h)`$. [Moving degree, measure and weight estimates](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

There is also a statement entirely in terms of the shape of the positions in the original prime field. If every row is contained in an interval of span $`WB`$, with $`W`$ fixed, a positive lower bound for $`g`$ depends only on $`W,\Delta_0`$, even when $`B/n\to0`$. More precisely, for any such sequence with $`W\to\infty`$,

~~~math
             \liminf W^{3/2}g\ge\frac{1}{\sqrt{80K}} .                \tag{7}
~~~

To see this first consider $`g\to0`$ with fixed $`W`$, or with $`W\to\infty`$ and $`W^{3/2}g`$ bounded. Every row has at most $`s=2(1+W)`$ terms by (1) after shifting its lowest position to zero. These rows are within the moving weight cutoff. For any of them, write $`E`$ for its span and set $`T=EH/d`$. By (4), $`T\le (10+o(1))WKH^2`$, which tends to zero in both cases. The coefficient estimate for a multiple of the lifted polynomial gives $`1/s\le(\sqrt2+o(1))\sqrt T`$ as $`T\to0`$. Combining the inequalities rules out $`g\to0`$ for fixed $`W`$. For $`W\to\infty`$ it gives $`W^3H^2\ge(1-o(1))/(80K)`$, hence (7). This applies, in particular, to the two new positions and the local doubling test in (2) using $`\Delta_0=\sqrt2`$. A proof that suitably spaced masks always have this local doubling failure would be needed to infer a uniform positive full-word rate by that test. [Coefficient correlation estimate](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#one-angular-coefficient-at-the-degree-of-the-actual-power)
