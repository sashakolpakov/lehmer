# The cost of each gap in colored binary sums and their derivatives

## The finite prediction

Use the [first prefix experiment](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#a-prediction-from-two-ordinary-counts). At bit length $n=2^j$ choose any prime $p$ and multiplier $x$ of order at least $n$ minimizing the number of binary sums on the first $n$ powers. With $F_t$ the log of the binary count through position $t-1$, including position zero, use

~~~math
    w=\min\{1\le t\le n:2nF_t\le3tF_n\},
        \qquad r=\lfloor w/2\rfloor,\qquad Z=rF_n/n .
~~~

For $f(T)=\sum_i c_iT^i$ record $l$ residues modulo $p$,

~~~math
       D_l(f)=\left(\sum_{i\ge a}\binom ia c_i x^{i-a}\right)_{0\le a\lt l}.
~~~

These are the coefficients of $f(x+u)$ through $u^{l-1}$. For $l=1$ this is ordinary evaluation. Fix $l,q\ge1$ and a constant $K>0$. Color the positions $[0,\lfloor Kr\rfloor)$ independently and uniformly with $q$ colors. All intervals are half-open intervals of integer positions. Let $Y_l(A)$ count distinct vectors $D_l(f)$ for binary coefficients supported on $A$. We also write $Y_l(A;c)$ for the count restricted to color $c$.

**Theorem.** Suppose uniform exponential growth for ordinary subset sums fails. Outside a set of indices $j$ with finite sum of $1/j$, for every choice of the minimizing pair, the conclusions below hold with probability tending to one, simultaneously in all indicated intervals and colors. The conclusions for uncolored counts are deterministic.

Let $A$ be the union of consecutive disjoint blocks listed from left to right, each of length at least $l^2 r$, all within the colored range. Write $g_i$ for the number of omitted sites between neighboring blocks. Use at least one block. Define

~~~math
        L_l(t)=\sum_{a=1}^l(2a-1-t)_+,\qquad
        B_l(t)=l^2-L_l(t)=\sum_{a=1}^l\min(t,2a-1)
                         \quad(t\ge0),
~~~

with $L_0=B_0=0$. Then

~~~math
     \boxed{\displaystyle
        \frac{\ln Y_l(A)}{Z}
              =l\,\frac{|A|}{r}+l^2+\sum_i B_l(g_i/r)+o(1).}          \tag{1}
~~~

The same formula holds for $Y_l(A;c)$, even with a different color chosen in each block. Each gap contributes independently of all the others.

For two such blocks at gap $g$, let $I_{l,b}$ count vectors having first $b$ coordinates zero and a separate signed representation **in each color of each block**. The signed coefficients are in $`\{-1,0,1\}`$. For $0\le b\le l$ we have

~~~math
       \boxed{\displaystyle
       \frac{\ln I_{l,b}}{Z}
           = L_l(g/r)-L_b(g/r)+o(1).}                                \tag{2}
~~~

In particular the common ordinary count has normalized log $`(1-g/r)_++o(1)`$. Requiring value zero and retaining the first derivative gives $`(3-g/r)_++o(1)`$. Both statements apply on the very same two blocks when their lengths are at least $4r$. At gap $2r$ only the latter has a positive leading term. A zero leading term allows a subexponential number of values.

For $l=1$ the right side of (1) is the length in units of $r$ after extending each block to the right by $r$ and taking the union. For example, arbitrarily many fixed gaps each of length at most $r$ can be filled at a total log cost $o(Z)$, even when the sum of their lengths is much larger than $r$.

## All the derivative equalities lift at the selected prime

The [regular indices](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices) have $s=F_n/n\sim h_n\to0$ under failure, where $h_n$ is the minimum positive log Mahler measure of algebraic units through degree $n$. The proof there excludes $O(\sqrt J(\ln J)^2)$ indices through $J$, giving a finite reciprocal sum by dyadic summation. Let $\alpha$ be the unit with minimal polynomial $P$ from the profile lift there, $d=\deg P$, $H=\ln M(P)$. We have

~~~math
          H\sim s,\qquad Z\sim rH,\qquad r=o(n),\qquad
                  dH^{-1/3}\ln(1/H)=O(Z).
~~~

We will also use $d\ln n=o(n)$. Here are the details for the original bit length, which matters for the derivative conditions. In the [comparison at the original prime width (1)–(2)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) let $s_j$ denote the native minimum rate at $2^j$, $T_j=\ln(1/s_j)$, and $\Delta_j=s_j-s_{j+A}$ with the fixed integer $A$ there. Outside a further exception of finite reciprocal sum the two minima agree. The [codimension bound (10)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) on any minimizing modular input therefore gives

~~~math
                           D T_j\ll n\Delta_j
~~~

for its greatest-rank minimizing lattice at threshold $\ln\sqrt2$. This lattice is identical at our unit by the [common profile (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), so its codimension $D$ is at least $d$. Remove the indices with $j\Delta_j>\sqrt{T_j}$. Their reciprocal sum is finite by telescoping the eventually decreasing $s_j$. On the remaining indices $dj/n\ll1/\sqrt{T_j}\to0$, as required.

Let $f$ have degree $O(n)$ and integer coefficients bounded by any fixed power of $n$. If $f(\alpha)\ne0$, its absolute norm is bounded by

~~~math
                   \exp(O(d\ln n+nH))\lt p
~~~

eventually, by bounding the sum at each conjugate. Thus $f(x)=0$ exactly when $f(\alpha)=0$. This works simultaneously for the finitely many derivative orders in every difference of words here since their coefficients grow at most polynomially. In characteristic zero simultaneous vanishing through order $l-1$ is equivalent to divisibility by $P^l$, by separability and monic division. Consequently the entire experiment, including all intersections and all lower-coordinate restrictions, can be counted in

~~~math
                  R_l=\mathbb Z[T]/(P^l),\qquad R_0=\{0\}.
~~~

In particular the test needs no polynomial as input.

## Bounds for a single block and a single layer

For $0\le a\le l$ put

~~~math
            U_a(t)=atH+a^2 Z,\qquad
            V_a(t)=U_a(t)-U_{a-1}(t)=tH+(2a-1)Z\quad(a\ge1).
~~~

On one block of length $l^2r\le t\le Kr$, the log cardinality at depth $a$ is $U_a(t)+o(Z)$ by the [binary estimate (3) modulo powers](common-signed-derivatives-in-every-color-and-every-ideal.md#binary-sums-modulo-a-polynomial-power). The proof there works at every such $t$. In the lower bound, a further nontorsion factor contributes at least $(1-o(1))tH\ge a^2Z-o(Z)$. Every other comparison there is uniform at widths comparable to $r$. The upper bound holds for any fixed bounded alphabet of integers. In particular it applies to translated blocks because $T$ is a unit.

The same lower bound holds simultaneously after retaining any one color per block. Indeed the proof there gives the estimate in expectation for each interval, uniformly by the same estimates, and changing one site changes log support by at most $\ln2$. The bounded differences estimate gives a probability at most $2\exp(-c_{\epsilon,K} Z^2/r)$ of deviation at least $\epsilon Z$ for fixed $\epsilon>0$. This follows also by exposing the colors successively and applying the exponential moment bound for a martingale with increments of range at most $\ln 2$. We have $Z^2/r\gg r/(\ln r)^6$ by $d<r$ and the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). A union bound over $O_{l,q,K}(r^2)$ choices suffices. In the rest of the proof work on this event.

In $R_a$ a set of readings on one block of length $t$ with prescribed image in $R_{a-1}$ has log size at most $V_a(t)+o(Z)$, even with any fixed bounded alphabet. Indeed add to it one binary lift of every attainable value at depth $a-1$ in the same block. All sums are distinct, since the prescribed lower image lets us recover the added lift first. The enlarged alphabet bound at depth $a$ gives the claim. The same argument for any $0\le b\le a$ gives a bound $U_a(t)-U_b(t)+o(Z)$ with depth $b$ prescribed.

For two blocks of lengths $t_1,t_2$ separated by $g$, the number of common depth-$`a`$ signed readings in the kernel of $R_a\to R_{a-1}$ has log size at most

~~~math
                         ((2a-1)Z-gH)_++o(Z).                         \tag{3}
~~~

Extend both blocks away from the gap to the larger length $t=\max(t_1,t_2)$ by padding with zeros, which can only enlarge the set. Multiply by a common power of $T$ to put the second block at zero. Identify the kernel with $\mathcal O=\mathbb Z[\alpha]$ by multiplication by $P^{a-1}$. Write $`\|\cdot\|_t`$ for its norm induced from real words of length $t$ at depth $a$ by orthogonal quotient. Every common reading becomes $y$ with

~~~math
                 \|y\|_t\le\sqrt{t},\qquad
                 \|\alpha^{t+g}y\|_t\le\sqrt{t}.
~~~

Use the norm given by the square root of the sum of the two squared norms, increasing both widths by $v$ for $0\le v\le d$, and scale it by $\sqrt{d/(2t)}$. The [minimum determinant argument following (6)](common-signed-derivatives-in-every-color-and-every-ideal.md#a-bound-for-each-coset) applies. If the least sublattice determinant at $v=0$ occurs in positive rank, the next greatest-rank minimizer contains its image under both identity and multiplication by $\alpha$. Irreducibility forces the rank to increase up to full rank within $d$ steps and the minimum determinant cannot increase. Otherwise the minimum at zero is one.

At $v=d$ the individual unscaled metric gives log covolume $-V_a(t)+o(Z)$ by (6) there. The graph of $\alpha^{t+g}$ adds at least $(t+g)H$ by the exterior power bound. The scaling costs $O(d\ln(2t/d))=o(Z)$. Thus the negative log minimum determinant at $v=0$ is at most $`((2a-1)Z-gH)_++o(Z)`$. The same Gaussian count as there adds only $O(d)$ for the ball of radius $\sqrt d$. This proves (3).

## Two blocks and a prescribed number of initial zeros

Write $M$ for the number of distinct readings at depth $l$ of the union of the two blocks, without colors. For each $0\le b\le l$ first record the depth-$`b`$ readings of each block separately. Then the depth-$`b`$ reading on the full interval is determined. Apply the single-block fiber bound to the enclosing interval of length $t_1+t_2+g$. It gives

~~~math
 \begin{aligned}
  \ln M
   &\le U_b(t_1)+U_b(t_2)+
         U_l(t_1+t_2+g)-U_b(t_1+t_2+g)+o(Z)
   \\ &= U_l(t_1)+U_l(t_2)-
          \sum_{a=b+1}^{l}\big((2a-1)Z-gH\big)+o(Z).
 \end{aligned}
~~~

The summands increase in $a$. Choosing $b$ to omit precisely the nonpositive summands gives

~~~math
          \ln M\le U_l(t_1)+U_l(t_2)-Z L_l(g/r)+o(Z).                \tag{4}
~~~

For a common signed reading of the two full blocks, fix its first $a-1$ coordinates. Subtract a chosen reading in that fiber from every other one and retain the first $a$ coordinates. The differences are common readings with digits of magnitude at most two in the kernel at depth $a$. Doubling the radius in the proof of (3) only costs $O(d)$. Multiplying the resulting bounds on the numbers of extensions from $a=b+1$ through $l$ gives the upper bound of (2). This includes the case of no color constraint.

For the reverse bound take one binary reading per color per block at depth $l$. Record the sum of the two first-color readings and all differences from the first color within each block. There are at most

~~~math
                 M\exp\big((q-1)(U_l(t_1)+U_l(t_2))+o(Z)\big)
~~~

possible records by the enlarged alphabet bound. The number of tuples is $\exp(q(U_l(t_1)+U_l(t_2))+o(Z))$. By (4) some fiber has log size at least $Z L_l(g/r)-o(Z)$. After subtracting one reference tuple, the first component determines the tuple and is a signed common value, since components from the second block have opposite sign. Its first $b$ coordinates have at most $\exp(Z L_b(g/r)+o(Z))$ possibilities by the upper bound at depth $b$. Take the largest such subfiber and subtract a tuple within it. This proves the lower bound in (2).

## Joining several blocks

Write the block lengths as $t_1,\ldots,t_k$. For the lower bound choose one binary value from each block with its prescribed color. When adjoining the next block, fix the total. Subtracting one decomposition of that total from the others gives distinct common signed readings on the enclosing interval of the preceding blocks and the next block, separated by the current gap. Their count is bounded above by (2) without color restrictions and with $b=0$. Hence the log count is at least

~~~math
      \sum_{i=1}^k U_l(t_i)
                        - Z\sum_{i=1}^{k-1} L_l(g_i/r)-o(Z).          \tag{5}
~~~

For the upper bound use the full blocks. Choose one tuple of block readings per attainable total. At each boundary independently choose a common signed value at depth $l$ on the neighboring blocks. Add it to the left reading and subtract it from the right reading. The new tuple determines the original total by summing, hence the chosen original tuple. Subtract it to recover the boundary values successively from left to right. Thus the construction is injective. Each new block reading uses digits from $-2$ through $3$. By the single-block upper bound and the lower bound in (2) the log count is at most (5) with $+o(Z)$ in place of $-o(Z)$. Since $k\le K/l^2$, the errors remain uniform. Expanding (5) gives (1).

The arguments use only the lower single-block counts of the individual color classes. Thus the same conclusion on any fixed pair of blocks holds when identical random colors are used at corresponding positions, provided each block separately has independent uniform colors.

## A test with just the value and the first derivative

Take an arbitrary $n$-bit prime $p$, an $x$ of order at least $n$ and a positive integer $R$ with $9R\le n$. Use the two blocks

~~~math
                [0,4R),\qquad [5R,9R).
~~~

Let $Y$ count ordinary binary sums on their union. Let $U$ count common ordinary signed sums of the two blocks, without colors. Color the positions independently and uniformly with $q$ colors. Let $V$ count the residues $v$ for which **each color of each block** admits a signed polynomial supported there with

~~~math
                         f(x)=0,\qquad f'(x)=v .
~~~

Different representations are allowed in all $2q$ tests.

**Criterion.** Uniform exponential growth is equivalent to the following statement. There exists a fixed positive integer $q$ such that for all sufficiently large $R$ and every such input,

~~~math
                 U^{100}\le Y
                    \quad\Longrightarrow\quad
             \Pr\{V^6\le Y\}\ge 1/2.                                 \tag{6}
~~~

One may also require every coloring to pass, or use the same random coloring at corresponding positions of the two blocks.

Indeed if $F_n\ge cn$, splitting into consecutive pieces of length at most $4R$ gives $cn\le\lceil n/(4R)\rceil F_{4R}$, so $\ln Y\ge2cR$. The smallest color in the first block uses at most $4R/q$ sites. Thus $\ln V\le(4R/q)\ln3$, which suffices for $q\ge 12(\ln3)/c$ regardless of $U$.

Conversely, under failure take $R=r$ above. By (1) and (2) at depths one and two,

~~~math
        \ln Y=(10+o(1))Z,\qquad
        \ln U=o(Z),\qquad
        \ln V=(2+o(1))Z .
~~~

The first two estimates are deterministic and the last holds with probability tending to one for every fixed $q$. Thus the hypothesis in (6) holds while $V=Y^{1/5+o(1)}$ violates its conclusion. In the hypothesis $100$ can be replaced by any fixed positive power, and in the conclusion $6$ can be replaced by any fixed power greater than five. Establishing (6) remains open.
