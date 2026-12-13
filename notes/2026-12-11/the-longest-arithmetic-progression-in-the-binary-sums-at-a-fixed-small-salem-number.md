# The longest arithmetic progression in the binary sums at a fixed small Salem number

Fix a Salem number $`1<\beta<\sqrt2`$, of degree $`d`$, and put $`u=d-2`$. Let $`S_n(\beta)`$ consist of the sums of subsets of $`1,\beta,\ldots,\beta^{n-1}`$. Write $`L_n(\beta)`$ for the largest number of distinct terms in an arithmetic progression in this set. Then

```math
      L_n(\beta)\asymp_\beta (\beta^n n^{d-2})^{1/d}
                         \asymp_\beta |S_n(\beta)|^{1/d}.
```

At every sufficiently large prime $`p`$ admitting a root $`y`$ of the minimal polynomial of $`\beta`$, the same maximum holds **exactly** at the original width $`n=\lfloor\log_2p\rfloor`$. In symbols, $`L_n(y)=L_n(\beta)`$. In particular at a fixed source the length has a positive exponential rate $`(\ln\beta)/d`$. Both the constants and the prime threshold may depend on the source.

## The full lattice box gives a progression

Use the Minkowski embedding of the order $`O=\mathbb Z[\beta]`$ in $`\mathbb R^2\times\mathbb C^{u/2}`$. It is a full lattice $`\Lambda`$ of real dimension $`d`$. The two real coordinates evaluate at $`\beta,\beta^{-1}`$. For an exponent interval $`I`$ write $`S_I`$ for its binary sums. Integer powers of either sign belong to $`O`$ since $`\beta`$ is a unit.

The required native input is the completed box in (5) of the covering theorem for $`1<\beta<\sqrt2`$. It gives constants $`C,b,c>0`$ such that for all sufficiently large $`m`$ **every** order point satisfying

```math
   |r-C\beta^{m+1}|,\ |r'-C\beta^{m+1}|\le b\beta^{m+1},
   \qquad \|v\|\le cm
```

belongs to $`S_{[-m,m]}`$. Here $`v`$ is the vector of neutral embeddings with its Euclidean norm. In that theorem the near-density-one statement (4) is applied to a fixed inner window. For each individual order point of (5), the two outer windows produce at least a fixed positive fraction of the candidate remainders in that inner window, more than the missing fraction. This yields the asserted inclusion for the whole box. In particular the neutral radius grows linearly with $`m`$. [Native covering theorem and completion of (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Write the displayed box as $`z_m+B_m`$, with $`B_m`$ a convex, origin-symmetric body. Its volume is $`V_m\asymp_\beta\beta^{2m}m^u`$. Both real radii and the neutral radius tend to infinity. Rounding the center modulo a fixed fundamental parallelepiped of $`\Lambda`$ gives an order point $`w_m`$ at bounded Euclidean distance from $`z_m`$. Thus $`w_m-z_m\in B_m/2`$ for large $`m`$.

Choose $`t_m=\lfloor c_1V_m^{1/d}\rfloor`$ with $`c_1>0`$ sufficiently small in terms of the lattice covolume. The body $`(2t_m)^{-1}B_m`$ has volume greater than $`2^d\det\Lambda`$. By Minkowski's convex-body theorem it contains a nonzero order point $`v_m`$. Now $`w_m+jv_m\in z_m+B_m`$ for every integer $`|j|\le t_m`$. All are distinct and represented by binary sums in the centered window. [Minkowski's first theorem, MIT lecture notes](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec22-25.pdf#page=21)

Multiplication by $`\beta^m`$ converts this progression into one on the ordinary width $`2m+1`$. At a general width take $`m=\lfloor(n-1)/2\rfloor`$, so at most one site is unused. This proves the lower bound. Moreover the translated native box itself contains $`\gg_\beta V_m`$ order points, by a fundamental-cell comparison using the fact that its smallest radius grows. The outer centered embedding box contains $`O_\beta(V_m)`$ order points by the same comparison. For an even width one may enclose it in the next centered odd width after a unit shift. This gives the cardinality comparison in the statement.

## The norm bounds every progression

Let $`w,w+v,\ldots,w+(L-1)v`$ be a progression in $`S_n(\beta)`$ with $`v\ne0`$ and $`L\ge2`$. The difference $`(L-1)v`$ has a polynomial representation of degree below $`n`$ with coefficients of absolute value at most one, by subtracting words for the first and last terms. Its expanding coordinate is at most $`\beta^n/(\beta-1)`$ in magnitude, its contracting coordinate at most $`(1-\beta^{-1})^{-1}`$, and each neutral conjugate at most $`n`$. Consequently

```math
     (L-1)^d \le (L-1)^d |N_{\mathbb Q(\beta)/\mathbb Q}(v)|
          \le \frac{\beta^n n^{d-2}}{(\beta-1)(1-\beta^{-1})}.
```

The first inequality uses that $`v`$ is a nonzero algebraic integer. This gives the matching upper bound without any assumption on how the progression is represented inside the set of binary words.

## Exact preservation at prime width

Reduce $`O`$ at the degree-one prime given by $`\beta\mapsto y`$. Let $`x_0,x_1,x_2`$ be native binary endpoints. Their second difference $`x_0+x_2-2x_1`$ is represented on the original width by coefficients of absolute value at most two. If nonzero, its absolute norm is at most $`(2n)^d\beta^{n-1}`$, by separately bounding each conjugate. At the fixed source this is less than $`2^n\le p`$ for sufficiently large $`n`$, so such a difference cannot vanish after reduction. Taking two endpoints equal gives ordinary injectivity on $`S_n(\beta)`$ as well. Every native progression therefore reduces with the same length. Conversely the unique lifts of successive terms of a modular progression have zero second differences in the number field, so themselves form an arithmetic progression of the same length. This proves the exact equality of maxima.

The degree dependence is visible in a full-degree radical $`\alpha^s=\beta`$, where $`[\mathbb Q(\alpha):\mathbb Q(\beta)]=s`$. Its binary support is a direct product of the $`\beta`$-supports in the $`s`$ exponent classes, with lengths differing by at most one. Any nonconstant progression projects to a nonconstant progression of the same length in at least one field coordinate. A progression in the longest coordinate also embeds by fixing the other coordinates. Hence $`L_n(\alpha)=L_{\lceil n/s\rceil}(\beta)`$ exactly. If $`s`$ grows proportionally to $`n`$, this number stays bounded. The exact estimate above concerns a source fixed before the width grows. [Independent coordinates for a full-degree radical](splitting-one-prime-power-list-without-losing-a-fixed-fraction-of-its-sums.md#a-radical-amplifies-the-loss-for-every-division)

## The maximizing difference leaves the original power list

For each original direction $`\pm\beta^j`$, $`0\le j<n`$, any native progression has at most $`n+1`$ terms. In a neutral embedding its step has complex modulus one and the difference of its endpoints, as a signed binary sum, has modulus at most $`n`$. The conclusion transfers simultaneously to these directions at every sufficiently large reducing prime. For adjacent endpoints the extra condition that their difference is $`\pm\beta^j`$ is tested by a polynomial of degree below $`n`$ with coefficients of magnitude at most two. The norm bound in the preceding section applies.

For example, at the degree-ten Lehmer Salem number $`\lambda`$ the unrestricted maximum has order $`\lambda^{n/10}n^{4/5}`$, while each of the original directions has maximum at most $`n+1`$. Thus for all large widths a longest progression uses a difference outside the original list and its negative, both natively and at every sufficiently large reducing prime.
