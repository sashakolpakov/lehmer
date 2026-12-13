# Weighted triangle links for affine translations and their word cost

Write $`T:a\mapsto a+1`$ and $`U:a\mapsto xa`$ on $`\mathbb F_p`$, where $`p`$ is an odd prime and $`x\ne0`$. For a translation by $`s`$ let $`l(s)`$ be its shortest word length in $`T^{\pm1},U^{\pm1}`$. The relative Kazhdan constant $`\kappa(p,x)`$ uses these two generators on the orthogonal complement of the translation-fixed vectors.

For the unaugmented geometric generators $`\{\pm x^j:0\le j<n\}`$, with $`n\le K\log p`$, every choice of nonnegative triangle weights has normalized link gap at most

```math
                    \tfrac12+\exp\!\big[-c_K(\log p)^{b_K}\big]             \tag{1}
```

for some $`c_K,b_K>0`$ and all sufficiently large primes. On a larger translation link, a positive margin independent of $`p`$ and mean square word cost $`O((\log p)^2)`$ would give $`\kappa(p,x)\gg1/\log p`$. This affine lower bound, if uniform for multipliers of order at least $`(\log_2 p)^2`$, is equivalent to Lehmer's conjecture. [Relative affine constant and quantifiers](the-relative-kazhdan-constant-of-translation-and-one-dilation.md). [Żuk's criterion, Theorem 5.6.1](https://perso.univ-rennes1.fr/bachir.bekka/KazhdanTotal.pdf#page=263).

## Triangle weights and a positive test

Give nondegenerate triangles in a Cayley graph nonnegative weights invariant under left translation. Choose a triangle orbit according to its weight, order its vertices uniformly, then translate the first vertex to the identity. Write $`(s,t)`$ for the other two vertices. Their symmetric joint law $`\nu`$ defines a reversible link with vertex law $`\mu`$. Each of $`s,t,s^{-1}t`$ has law $`\mu`$, and $`\mu`$ is invariant under inversion. The argument also works for any finite symmetric table of corners with these marginals. Discard vertices of zero mass and take the gap to be zero for a disconnected remaining link.

For a unitary representation $`\pi`$, set $`A=\sum_s\mu(s)\pi(s)`$ and $`F_v(s)=\pi(s)v`$. The normalized Dirichlet energy and variance satisfy

```math
 \tfrac12\mathbb E_\nu\|F_v(s)-F_v(t)\|^2=\langle(I-A)v,v\rangle,\qquad
 \mathbb E_\mu\|F_v-\mathbb E_\mu F_v\|^2=\langle(I-A^2)v,v\rangle.   \tag{2}
```

The first equality uses the law of $`s^{-1}t`$, and the second uses $`A=A^*`$. On a finite-dimensional invariant sector with top eigenvalue $`-1<a<1`$, diagonalization shows that the infimum of the quotient over tests $`F_v`$ with positive variance is exactly $`1/(1+a)`$.

For pure translations apply (2) to $`F(s)=\exp(2\pi i\xi s/p)`$ with $`\xi\ne0`$. Its Rayleigh quotient is $`1/(1+\widehat\mu(\xi))`$ since the Fourier coefficient is real. Thus a link gap $`\lambda>1/2`$ implies

```math
 \kappa(p,x)^2\ \ge
          \frac{2(2-1/\lambda)}{\sum_s\mu(s)l(s)^2}.                   \tag{3}
```

Each nonzero translation character has mean displacement squared at least $`2(2-1/\lambda)`$. Averaging over the character components of any admissible unit vector preserves this lower bound. The triangle inequality bounds its mean displacement squared above by the denominator in (3) times the squared maximum displacement under $`T,U`$.

For the complete link on $`\mathbb F_p^\times`$, every distinct pair is an edge and $`\lambda=(p-1)/(p-2)`$. If more than half the translations occur in words of length at most $`L`$, every translation is the difference of two such elements, giving $`\kappa(p,x)\ge\sqrt{2p/(p-1)}/(2L)`$. For example, at $`x=2`$, binary expansion realizes every translation by a word of length at most $`3\lceil\log_2 p\rceil`$ by visiting and returning from the digit positions. For the uniform law, root mean square word cost is equivalent up to a factor two to maximum cost. Average $`l(b)\le l(a)+l(b-a)`$ over all $`a`$ to obtain $`\max_b l(b)\le2\mathbb E_a l(a)`$. Formula (3) also allows a nonuniform law on a proper subset.

## A dense direction set

Let $`S=-S\subseteq\mathbb F_p^\times`$ have size $`m`$ and write $`k=p-m`$. In its ordinary unweighted link two vertices are adjacent when their difference belongs to $`S`$. If $`m>k`$ and $`k\ge3`$, the gap satisfies

```math
 \lambda\ \ge\ 1-\frac{\sin(\pi(k-1)/p)/\sin(\pi/p)-1}{m-k}
              \ \ge\ 1-\frac{k-2}{m-k}.                               \tag{4}
```

Write $`C_{st}=1_{s-t\notin S}`$ on $`S`$, including the diagonal, and let $`D`$ be the diagonal link degree matrix. Its entries are at least $`m-k`$. The normalized adjacency is $`D^{-1/2}(J-C)D^{-1/2}`$ with $`J`$ the all-ones matrix. By the min-max principle its second eigenvalue is at most the top eigenvalue of $`-D^{-1/2} C D^{-1/2}`$. The matrix $`C`$ is the compression of convolution by $`1_{\mathbb F_p\setminus S}`$ on the whole field. At every nonzero frequency its Fourier eigenvalue is at least one plus the sum of the $`k-1`$ smallest available cosines, since $`0\notin S`$. These are the opposite pairs nearest to angle $`\pi`$. Their sum is $`-\sin(\pi(k-1)/p)/\sin(\pi/p)`$. The zero frequency has eigenvalue $`k`$. This proves (4) by bounding the quadratic form of $`-C`$. The case $`k=1`$ is the complete link.

In particular a limiting density greater than $`0.735259`$ gives a fixed positive margin above $`1/2`$. The threshold from (4) is $`1-a`$, where $`1-2a=2\sin(\pi a)/\pi`$. The symmetric interval $`S=\{\pm1,\ldots,\pm h\}`$ with $`3h<p`$ has gap at most $`1/2`$. Every link triangle lifts to the integers using the indicated representatives. Their values form an odd function of mean zero, and the common corner marginals give it energy equal to half its variance. The exact optimal density threshold is undetermined by these bounds.

## An obstruction for every weighting on the raw geometric directions

Fix $`K>0`$ and $`n\le K\log p`$. Write $`m=\min(n,\mathop{\mathrm{ord}}(x\bmod\{\pm1\}))`$, so the different unsigned directions have unique indices $`0\le j<m`$. There is a set of at most $`D_K`$ exponent differences containing every link step up to sign. Subtracting the least exponent from any signed triple relation gives a normalized nondegenerate three-term word. The anchored three-term bound gives $`O_K(1)`$ such patterns, including repeated positions. Each contributes at most three differences. A radius-$`r`$ ball of the link, or of any subgraph, therefore contains at most $`2(2r+1)^{D_K}`$ vertices. Along a path its net index change is a sum of the permitted differences with coefficients in $`[-r,r]`$. [Unweighted link bounds and completed subgroups](zuks-link-for-geometric-generators-in-a-prime-field.md). [Anchored three-term bound](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases).

Give the triangles any nonnegative weights and suppose their link has gap at least $`1/2`$. For a set $`B`$ of mass $`\mu(B)\le1/2`$, the Poincaré inequality on its indicator gives $`\nu(B,B^c)\ge\mu(B)/4`$. Start a ball at a vertex of mass at least $`1/(2m)`$. Its mass grows by a factor at least $`5/4`$ per new layer while it is at most half. After it exceeds half, outside mass decreases by a factor at most $`4/5`$ per layer. Indeed apply the same boundary inequality to the complement of the next ball, whose outward crossings all land in the new layer. Thus for $`r\ge C\log(2m)`$ with a sufficiently large absolute $`C`$, outside mass is at most $`e^{-cr}`$.

Let $`s_1,\ldots,s_M`$ be the translations in this ball. Pigeonholing the $`p`$ points $`(js_i/p\bmod1)_{i\le M}`$ in a regular grid on the torus gives $`\xi\ne0`$ with $`\max_i\|\xi s_i/p\|_{\mathbb R/\mathbb Z}\ll p^{-1/M}`$ whenever $`p^{1/M}\ge4`$. Hence

```math
  1-\widehat\mu(\xi)\ll e^{-cr}+
             \exp\!\left[-\frac{2\log p}{2(2r+1)^{D_K}}\right].        \tag{5}
```

Take $`D_K\ge1`$ and $`r=\lceil(\log p)^{1/(D_K+1)}\rceil`$. The radius eventually exceeds $`C\log(2m)`$ uniformly. Equation (2) applied to this character gives $`\lambda\le1/(1+\widehat\mu(\xi))`$, proving (1) with $`b_K=1/(D_K+1)`$ after adjusting constants. Every nonempty active link uses translations of word length at least one. Consequently (3) on these directions cannot supply an inverse power of $`\log p`$, even with unbounded ratios of triangle weights.

## When short affine triangles also lift

Let $`x`$ be the reduction of an algebraic unit $`\alpha`$ of degree $`d`$ at a prime with residue field $`\mathbb F_p`$, and put $`H=\log M(\alpha)`$. Enlarge the two affine generators by arbitrary generators expressed in words of length at most $`R`$, retaining $`T,U`$. If

```math
       3R\lt\mathop{\mathrm{ord}}_p(x),\qquad
                  (3R)^d\exp(3RH/2)\lt p,                               \tag{6}
```

every true triangular relator lifts to $`\mathbb Z[\alpha,\alpha^{-1}]\rtimes\mathbb Z`$. The concatenated words have length at most $`3R`$. Their second coordinate returns exactly to zero by the order condition, so the integer height walk has range at most $`3R/2`$. Reading the translation letters at the current height gives a Laurent polynomial whose coefficient sum in absolute value is at most $`3R`$. Trim a power of $`X`$. If the value at $`\alpha`$ is nonzero, its absolute algebraic norm is a positive integer at most the left side of the second inequality in (6). Vanishing at $`x`$ would make this norm divisible by $`p`$. The same argument for length-two words handles coincident labels and inversion.

The group given by these triangular relators surjects onto the displayed infinite amenable group. Its regular representation supplies almost-invariant vectors and infinite order of $`T`$ ensures that it has no nonzero $`T`$-fixed vector. Thus the triangle table alone cannot enforce a positive relative displacement bound under (6). Repeating left translates of a circuit preserves the same relations. Independently of any algebraic lift, if $`3R<\mathop{\mathrm{ord}}_p(x)`$ the integer dilation height on the directions has mean zero and link energy equal to half its variance. This already obstructs a full-group Żuk gap strictly above $`1/2`$ whenever a dilation direction has positive weight.
