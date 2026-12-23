# Multiplicative energy and rich lines at every prime

## The maximum on each direction

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$ modulo $p$. Put

~~~math
  A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\quad s=S/n,\quad
  \ell=\ln(1/s),\quad Z=2S-\ln|A+x^n A|.
~~~

Assume $s$ sufficiently small. For **any** integer $j\ge1$, put $B=jA$, the sum of $j$ copies, $`M=|B|`$, and

~~~math
         U(y)=\max_{z\in\mathbb F_p}|B\cap(z+yB)|,\qquad
           U_*(y)=U(y)-1\qquad(y\in\mathbb F_p^\times).
~~~

Thus $U(y)$ counts the maximum number of points on a line of slope $y$ in $B\times B$. The intercept can vary with the direction. Translating both factors of this Cartesian product independently leaves $U(y)$ unchanged. One can also take any subsets of the two translates as long as $M$ still refers to the full alphabet.

**Theorem.** There is an absolute $C$ such that with $R=\exp(CZ/\ell)$,

~~~math
 \boxed{\displaystyle
    \#\{y:U(y)\ge t\}\le R (M/t)^2
                       \qquad(t\ge2,\ t>R M^2/p).}                    \tag{1}
~~~

This is a weak second moment bound above a multiple of the average intersection size. The cost in the exponent is independent of $j$. In particular for binary sums the threshold $R M^2/p$ is less than one and the log error improves the [earlier direction estimate (5)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#the-direction-estimate-for-a-square) from $O(Z\ln(2+\ell)/\ell)$ to $O(Z/\ell)$.

Increasing $C$ when needed gives

~~~math
 \boxed{\begin{aligned}
   \sum_y U_*(y)^2
       &\ll R\left((1+\ln M)M^2+M^4/p\right),
   \\ \sum_y U_*(y)^{2+\delta}
       &\ll (1+\delta^{-1})R
          \left(M^{2+\delta}+M^{4+2\delta}/p^{1+\delta}\right)
                                    &&(0<\delta\le1).
 \end{aligned}}                                                       \tag{2}
~~~

For subsets take the positive part after subtracting one. The subtraction matters for the direction maximum, since every point gives a line in every direction. In particular if $\mathcal L$ is a list of $L$ lines with distinct nonzero slopes, then

~~~math
        \sum_{\lambda\in\mathcal L}
              \#(\lambda\cap(B\times B))
                \le L+O\big(R(M\sqrt L+LM^2/p)\big).                   \tag{3}
~~~

For arbitrary translates $`B_i=b_i+B`$, $1\le i\le4$, the number of solutions satisfies

~~~math
     \boxed{\displaystyle
       \#\{v_i\in B_i:v_1 v_2=v_3 v_4\}
                    \ll R\left((1+\ln M)M^2+M^4/p\right).}            \tag{4}
~~~

The same applies to any sublists without repetitions. It covers all translated signed sums by taking $j=2$ and complementing one binary word. Taking $j=1$ gives the bound $e^{2S+O(Z/\ell)}(1+S)$ on the multiplicative energy after arbitrary translations of the four binary copies.

Here and below $M$ can be estimated using

~~~math
                 S\le\ln M\le S+O((Z/\ell)\ln(2j)).                   \tag{5}
~~~

## The cost of a line

Use the [ordinary optimizer and modular pair kernels](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate). Write $`M_0`$ for the ordinary optimizer at price $u=\ln\sqrt 2$ in the scalar modular kernel at $n$, $k$ for its codimension and $G$ for its monic polynomial gcd. With $X=S-n\ln M(G)$ put

~~~math
                 \varepsilon=k+s^{1/48} X\ll Z/\ell .
~~~

Here $M(G)$ is Mahler measure. We have $1\le k$, $X>0$, $\deg G\le k$ and $G(x)=0$. For $i\ge1$ the [volume estimate (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) gives

~~~math
       \ln|(2i)A|-\ln|iA|\ll \varepsilon,\qquad
       \ln|iA|-S\le k\ln i+O(\varepsilon).
~~~

Indeed apply it to the modular quotient of the recurrence $G$, whose ordinary optimizer is $`M_0`$ and whose excess is $O(X)$ by the [comparison with integral remainders](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). This proves (5).

For a given $y$ put $`g=\ln|B+yB|-\ln M`$. Then

~~~math
                            g\le\ln M-\ln U(y)+O(\varepsilon).                  \tag{6}
~~~

In fact choose a representative pair for each sum in $B+yB$. A largest fiber of the same sum has size $U(y)$ by central symmetry of $B$. Add any pair from that fiber to the chosen representative, coordinate by coordinate. The resulting pair in $(2B)^2$ recovers the sum up to a known translation, then both input pairs. This proves (6). Also all the directions with $U(y)\ge2$ occur as ratios of two nonzero differences, so there are at most $`|B-B|^2\le M^2\exp(O(\varepsilon))`$ of them.

## The lift for an arbitrary alphabet

For the binary alphabet the [simultaneous height bound (2)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md) gives a lift with height controlled by the log gain. We give the argument needed for a growing alphabet. The bound on the cost of padding the pair by one site in each channel must be independent of the digit bound.

Suppose for a sufficiently large absolute $`C_0`$ that

~~~math
         \ln U(y)>C_0 \varepsilon,\qquad
         \ln U(y)>2\ln M-\ln p+C_0 \varepsilon .                               \tag{7}
~~~

For some irreducible factor $P\mid G$ with $P(x)=0$ there exists $\beta$ in $K=\mathbb Q[X]/(P)$, reducing to $y$ by evaluation at $x$ with denominator nonzero there, such that

~~~math
                         H_K(\beta)\le g+O(\varepsilon).                         \tag{8}
~~~

The height is absolute logarithmic Weil height times $[K:\mathbb Q]$.

To verify this, at each width $v\ge n$ use the [weighted cost](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) with price $a=u+\ln j$. Denote its minimum on the scalar kernel by $C(v)$ and that on the pair kernel $`f(x)+y g_0(x)=0`$ by $C(v,y)$. Take greatest rank in ties. At $v=n$ we have

~~~math
               C(n)=\ln M+O(\varepsilon),\qquad
               C(n,y)=\ln M+g+O(\varepsilon).                                  \tag{9}
~~~

Indeed use the same argument as for the [binary pair cost](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images), applying the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) with digit bound $j$ at $G$ and $G(X^2)$ respectively. Their ordinary optimizers are $`M_0`$ and $`M_0\oplus M_0`$ in interleaved coordinates, and the integral excesses are $O(X)$. The corresponding weighted optimizers in the modular kernels contain these lattices at price $u$, hence also at $a$. On the restricted families of codimension at most $2k$ the weighted cost is the log absolute minor sum plus codimension times $\ln j$, up to $O(k)$. This proves (9).

The weighted optimizers contain the translated shorter ones by [submodularity](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion). Their codimensions are nonincreasing. We record why

~~~math
                   C(v+1,y)\le C(v,y)+O(1)
~~~

uniformly in $j$, with the same assertion in one channel. Use the scalar recurrence $G$ at a consecutive ordinary equality $w,w+1$ with $w+1\le n$, exactly as in the [one-site extension (7)](a-submodular-formula-for-all-alphabets.md#extending-one-site-at-any-price). That argument applies since the log rate at $G$ is $O(s)$. It supplies a row with last entry one and squared distance at most two from the span of the preceding lattice at width $w$, padded with zero. Every translate of the lower lattice and of the row fitting inside the $n$ sites belongs to $`M_0`$ by ordinary nesting at the lower price and containment at price $u$. Thus when extending the trial at $v$, translate the row into the last $w+1$ positions, once per channel. Its shifted lower lattice is contained in the old trial, by including a copy of $`M_0`$ in the last $n$ old sites.

Keep all old weights in the weighted functional and set the new ones to one. Since the old weights are at most one, the squared residual norm for each added row is at most two. The two rows are independent modulo the old lattice by the new end coordinates, so the codimension does not increase. The increase in the log covolume and the new weight terms is $O(1)$. Taking the infimum proves the claim. The same translated rows in the new optimizer also give the nonincreasing codimensions directly.

By (6)–(7), both weighted costs are strictly below $\ln p$ through $n+2k+1$ for $`C_0`$ sufficiently large. Their optimizers are saturated in the ambient integer group by the [index argument](the-weighted-cost-of-two-modular-readings.md#saturation-and-the-marked-factor). As the pair codimension starts at most $2k$, there is a consecutive equality at some $m\in[n,n+2k]$. Let $W$ be the orthogonal complement of the pair optimizer there and $r=\dim W$. Use $h$ for [log absolute minor height](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space). Thus

~~~math
            h(W)+r\ln j\le \ln M+g+O(\varepsilon),\qquad r\le2k.               \tag{10}
~~~

We detail the price terms in the [marked-factor argument](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#finding-a-common-marked-factor). Exactly as there, the two projections of $W$ and the two single-channel spaces are recurrence spaces $`V_{A_i},V_{C_i}`$ for $`C_i\mid A_i\mid G`$. Indeed, on the orthogonal complement of the optimizer at $m+1$, both restrictions to $m$ consecutive pairs are isomorphisms onto $W$ by the equal codimensions and both endpoint ranks. Sliding the windows gives simultaneous shift invariance, and the translates of $`M_0`$ give the recurrence $G$ on each channel. Saturation and the pair kernel show $`A_i(x)=0`$, by putting the coefficient row of $`A_i`$ on its own channel. For any divisor $D$ of $G$ with $D(x)=0$,

~~~math
                    h(V_D)+(\deg D)\ln j\ge\ln M-O(k).
~~~

Indeed the initial unit cells translated by distinct integer remainders fit inside a translate of the remainder zonotope dilated by $j+1$, and the remainders distinguish at least $M$ values. If either $`C_i(x)=0`$, splitting off that channel by [coordinate projection (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels) gives $h(W)+r\ln j\ge2\ln M-O(k)$, contradicting (6)–(7) and (10).

Set $`D=\mathop{\mathrm{lcm}}(A_1,A_2)`$. The shift on $W$ has characteristic polynomial divisible by each $`A_i`$ by the two projections. Hence $\deg D\le r$. Choose an irreducible $P\mid D$ vanishing at $x$. Neither single-channel space contains $`V_P`$, so the $P$-primary part is an isomorphism whose restriction to $`V_P`$ is multiplication by some nonzero $\beta\in K$. This uses only shift invariance and cyclicity, as in [the graph on each marked component](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#reading-every-marked-component-of-this-relation). By the [iteration bound (1)](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space),

~~~math
            h(W)+r\ln j\ge h(V_D)+(\deg D)\ln j+H_K(\beta)-O(k)
                          \ge\ln M+H_K(\beta)-O(k).
~~~

This proves the height bound (8).

For the reduction, if both entries of every row of the pair optimizer vanished at $x$, the first $n$ sites of each channel would give at least $M^2$ distinct projections of words onto $W$. Indeed equality of projections would put the difference in the optimizer by saturation. But the number of projections is at most $\exp(h(W))(j+1)^r$, by the [projected cell argument](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#reading-every-marked-component-of-this-relation). A fundamental region of the projected integer lattice can be chosen inside the projected unit cube by rounding, and its translates by the distinct projected words fit inside a translate of the enlarged cube. This contradicts (10) and (6)–(7). Hence some row has $`g_0(x)\ne0`$. Testing on the graph gives $`\beta=-f(\alpha)/g_0(\alpha)`$ for $\alpha=X\bmod P$, with reduction $y$. This completes the proof of (8).

## Packing the lifted slopes

For a fixed number field of degree $d$, the [projective packing proof (3)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#how-many-slopes-have-a-given-height) gives

~~~math
                    \#\{\beta:H_K(\beta)\le L\}\le e^{2L+O(d)}.
~~~

Here is the chordal distance argument. At each archimedean place record either $\sigma\beta$ or its inverse, choosing the chart that gives modulus at most one. There are at most $2^d$ chart profiles. For two distinct points of the same profile the ordinary coordinate distance equals

~~~math
        \frac{|\sigma(\beta-\beta')|}
             {\max(1,|\sigma\beta|)\max(1,|\sigma\beta'|)} .
~~~

This is the projective distance with the maximum norm on the two homogeneous coordinates. The product over the embeddings is at least $e^{-2L}$ by the product formula, since the finite-place factors are at most one. Thus one distance is at least $e^{-2L/d}$. Packing disjoint balls of half this radius in the maximum metric on the product of real intervals and complex disks gives the stated count in real dimension $d$.

Suppose $t>R M^2/p$. If $`\ln t\le C_0 \varepsilon`$, the difference-ratio bound after (6) proves (1), with $C$ large enough in $R$. Otherwise each slope counted by (1) satisfies (7). By (6) and (8) it lifts with height at most $\ln(M/t)+O(\varepsilon)$. There are at most $k$ possible fields indexed by factors of $G$, each of degree at most $k$. In each, different slopes give different elements since reduction is at the prescribed root $x$. Applying the packing estimate and absorbing $\ln k+O(k)$ into $O(\varepsilon)$ proves (1).

## Summing the direction estimates

For $t\ge1$, (1) gives

~~~math
       \#\{y:U_*(y)\ge t\}
                \le R M^2/t^2+p\,\mathbf 1_{\{t\le R M^2/p\}} .
~~~

Below one use the support bound from (6). Integrating against $r t^{r-1}$ through $M$, at $r=2$ the first term costs $O(R M^2\ln M)$ above one. At $r=2+\delta$ it costs $O((1+\delta^{-1}) R M^{2+\delta})$. The second contributes at most $R^r M^{2r}/p^{r-1}$. Increasing the absolute constant in $R$ yields (2). To obtain (3) sum the tail over the prescribed slopes using the smaller of $L$ and the direction count. The first term integrates to at most $2\sqrt R M\sqrt L$, and the exceptional interval contributes at most $LR M^2/p$. Values of $`U_*`$ below one cause no larger term by the same support bound.

For (4) exclude zeros first. Count the ratios $`v_1/v_3=v_4/v_2`$. At a fixed ratio $y$ each of the two pair counts is bounded by $U(y)$. Wherever either count is at least two, their product is bounded by $`4U_*(y)^2`$. All remaining nonzero solutions cost at most $M^2$ by summing one pair count. Finally zero products contribute at most $4M^2$ solutions. This proves (4).

In particular for any $u,v$ the product set $(B-u)(B-v)$ and the quotient set with zero denominator excluded each have size at least

~~~math
                   \gg R^{-1}\min\{M^2/(1+\ln M),p\}.
~~~

Use Cauchy–Schwarz with (4) on the nonzero inputs. The bound keeps the logarithmic factor at the critical moment. The [fixed-field lower estimates (4)](../2026-12-20/the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces) illustrate why a critical logarithm can occur for closely related counts.
