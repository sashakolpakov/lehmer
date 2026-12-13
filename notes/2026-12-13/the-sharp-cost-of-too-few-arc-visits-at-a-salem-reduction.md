# The sharp cost of too few arc visits at a Salem reduction

Let $`x\in\mathbf F_p^\times`$ be a reduction of an algebraic unit $`\alpha`$ of degree $`d`$. Set $`n=\lceil\log_2p\rceil`$, $`H=\ln M(\alpha)`$, and let $`I`$ be a fixed arc of length $`a`$ at positive distance from zero in the circle. For uniform $`v\in\mathbf F_p`$ let $`N(v)`$ count the indices $`0\le j\lt n`$ for which $`vx^j/p\bmod 1\in I`$. Write $`Q(b)=\Pr(N<bn)`$. Along any sequence of Salem numbers with $`H\to0`$ and reducing primes sufficiently large that $`d\ln(2n)=o(nH)`$, one has, for each fixed $`0\lt b\lt a`$,

```math
                 \frac{-\ln Q(b)}{nH}\ \longrightarrow\ 1-\frac{b}{a}.
                                                                         \tag{1}
```

Such a sequence of Salem numbers would itself disprove Lehmer's conjecture. The estimate describes what would happen throughout the original binary window at every reduction in the stated range. In particular one can first send the reducing prime to infinity for each fixed source. For the small-factor test $`|\cos(\pi t)|\le1/4`$, $`a=2\arcsin(1/4)/\pi`$ and $`b=1/7`$, the coefficient is $`0.11192318\ldots`$. The scale $`nH`$ and its coefficient both matter. [Connection to the ordinary binary subset sums](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc)

## One Fourier frequency per selected block

Suppose one complex embedding of $`\alpha`$ has modulus $`e^h>1`$. We first prove, as $`h\to0`$,

```math
       \liminf\frac{-\ln Q(b)}{nh}\ \ge\ 1-\frac ba .                  \tag{2}
```

It suffices that $`nh/\ln(1/h)\to\infty`$ and that all zero relations at the prime of degree below $`n`$ and coefficient one-norm at most $`2Tn`$ lift to the unit, for every fixed $`T`$ eventually. The latter holds if $`(2Tn)^d e^{(n-1)H}<p`$, by taking the integral norm of a nonzero native evaluation. It also holds at retained marks by their norm slack. Native Haar characters satisfy the same estimate with no prime condition. [Norm slack at retained marks](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

Fix $`0\lt\delta\lt a-b`$. Approximate a continuous minorant of $`\mathbf1_I`$ from below by a real trigonometric polynomial of mean greater than $`a-\delta/2`$. Let its degree be $`T`$. Any cell of consecutive sites whose arc occupancy is at most $`a-\delta`$ therefore has some harmonic $`1\le l\le T`$ with modulus of its cell mean at least $`c_\delta>0`$. Indeed, the nonconstant Fourier terms must jointly subtract at least $`\delta/2`$ from the mean. Their coefficient one-norm is fixed.

Put $`L=\lceil 1/h\rceil`$ and choose the least positive integer $`K`$ such that $`e^{hKL}-1>4T e^{hL}/h`$. Each block of $`D=KL`$ sites consists of $`K`$ cells of $`L`$ sites. Thus $`hD=\ln(1/h)+O_T(1)`$, $`\ln L\sim hD`$, and the $`m=\lfloor n/D\rfloor`$ complete blocks cover $`n-o(n)`$ sites. If $`N<bn`$, one common cell offset $`t\in\{0,L,\ldots,(K-1)L\}`$ has average occupancy over the $`m`$ blocks at most $`bn/(mD)=b+o(1)`$. At least a fraction $`1-(b+o(1))/(a-\delta)`$ of these cells have occupancy at most $`a-\delta`$.

Fix the offset, a set $`S`$ of these blocks and one witnessing harmonic $`l_i`$ for each $`i\in S`$. Choose an independent uniform $`u_i\in\{0,\ldots,L-1\}`$ in each selected block. The following $`L^{|S|}`$ sums are distinct at the prime:

```math
                  \sum_{i\in S} l_i x^{iD+t+u_i}.                      \tag{3}
```

To prove this, work first in the expanding embedding. In the highest differing block $`i`$ the modulus of the difference is at least $`e^{h(iD+t)}(e^h-1)`$ by the reverse triangle inequality. The sum of the moduli of all earlier differences is at most $`e^{h(iD+t)}2T e^{hL}/(e^{hD}-1)`$, strictly less than half the preceding lower bound. The difference polynomial has coefficient one-norm at most $`2T|S|`$, so prime injectivity follows by lifting.

The characteristic function of (3) is the product of the selected cell means. Its squared modulus averages to $`L^{-|S|}`$ by orthogonality. On the event described by these witnesses its value in squared modulus is at least $`c_\delta^{2|S|}`$. There are at most $`K(T+1)^m`$ choices including omitted blocks. Consequently

```math
 Q(b)\le K(T+1)^m
   (c_\delta^{-2}/L)^{m[1-bn/(mD(a-\delta))]}
```

once $`L>c_\delta^{-2}`$ and the displayed exponent is positive. Divide its negative logarithm by $`nh`$. The pattern cost vanishes since $`hD\to\infty`$, $`D=o(n)`$ and $`\ln K=o(hD)`$. Sending $`\delta`$ to zero gives (2).

For a Salem number $`h=H`$. The width hypothesis of (1) gives $`\ln(1/H)=O(\ln n)`$ and $`nH/\ln n\to\infty`$. The norm condition holds for each fixed $`T`$ because $`\ln p\sim n\ln2`$. For the reverse bound, a torus box keeps a prefix close to zero and gives the other phases total expected occupancy at most their length times $`a+o(1)`$, up to $`O(d/H)`$. Rounding the box to the prime gives $`-\ln Q(b)\le (1-b/a)nH+o(nH)`$. The box proof applies under the present width hypothesis directly: its rounding radius is at most $`d\sqrt n (e^{(n-1)H}/p)^{1/d}/2=o(1/n)`$ since $`d\ln(2n)=o(nH)`$ and $`H\to0`$. This proves (1). [Prefix construction and finite error bound](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#a-set-of-frequencies-with-a-quiet-prefix-and-a-spreading-suffix)

## A ratio of two counts on the same prime cycle

Let $`Y`$ be the number of distinct sums $`\sum_{j<n}\epsilon_j x^j`$ with $`\epsilon_j\in\{0,1\}`$. In exactly the range of (1), both sides of the following comparison can be read from the finite group:

```math
                       \frac{-\ln Q(b)}{\ln Y}\ \longrightarrow\ 1-b/a .
                                                                         \tag{3a}
```

Indeed, for the real Salem embedding $`1<\alpha<2`$ the native binary sums have adjacent gaps at most one. Inductively, the next set is the old set and its translate by $`\alpha^j`$. Each copy has adjacent gaps at most one, and $`\alpha^j\le 1+\sum_{k<j}\alpha^k`$ ensures at most a unit gap between the two copies. The inequality follows by induction starting at $`j=0`$, or by summing the geometric series. The overall span is at least $`\alpha^{n-1}`$, and all native distinctions survive reduction by the norm estimate above. Conversely, count these integral sums in the real and complex embedding coordinates of the order $`\mathbf Z[\alpha]`$. Each real coordinate and each coordinate of a complex pair has absolute value at most $`n\max(1,|z|^{n-1})`$ at the embedding $`z`$. Adding a fundamental parallelepiped of the power basis enlarges each half-width by at most $`d\max(1,|z|^{d-1})`$, and its volume is at least $`2^{-d/2}`$ by the discriminant formula. Consequently $`(n-1)H\le\ln Y\le(n-1)H+O(d\ln(2n))`$. Combining this with (1) proves (3a).

## How many words cover the observed phase records

There is a second count entirely in the prime cycle. At each site partition the circle into $`q\ge2`$ equal half-open arcs, allowing an arbitrary prescribed rotation at every site. Read the arc label of each successive phase. For $`0<b<a_q=1-1/q`$ and $`0<\theta\le1`$, let $`C_n(b,\theta)`$ be the smallest number of length-$`n`$ words on this alphabet whose Hamming balls of radius $`\lfloor bn\rfloor`$ contain the records of at least a fraction $`\theta`$ of the prime frequencies. Centers may be any words on the alphabet. On the same Salem reductions as (1),

```math
       \frac{\ln C_n(b,\theta)}{\ln Y}\ \longrightarrow\ 1-b/a_q .      \tag{3c}
```

This holds even for covering every record and when every center must itself be an observed record, uniformly over all choices of rotations. It also holds if $`\theta`$ varies with $`-\ln\theta=o(nH)`$. For example, for two semicircles the minimum number of observed records needed to describe all the records within $`n/4`$ errors is $`Y^{1/2+o(1)}`$.

For a prescribed center word, the mismatches are visits to sitewise rotations of an arc of length $`a_q`$, the complement of its specified symbol. The probability bound (2) is uniform for these rotations. In a cell, translate the same trigonometric minorant at each site. Its nonconstant terms now give cell means with sitewise coefficients of modulus one. After forming the product over selected blocks, each distinct endpoint in (3) carries a coefficient of modulus $`L^{-|S|}`$. Orthogonality gives the identical squared bound. This argument includes either choice at an endpoint by taking a continuous minorant supported inside each arc. An event with at most $`bn`$ mismatches is contained in the strict-deficit event at any larger threshold; take the latter down to $`b`$. Thus even the largest ball has probability at most $`\exp[-(1-b/a_q-o(1))nH]`$. Multiplying by the number of centers proves the lower bound for covering probability $`\theta`$.

For the upper bound take $`s=\lfloor\lfloor bn\rfloor/a_q\rfloor`$ and store every possible prefix on the first $`m=n-s`$ sites. For each prefix include $`q`$ possible completions, each using one constant symbol throughout the suffix. Some symbol appears at least $`s/q`$ times in any suffix, so this list covers every record with the required number of errors. The number of possible prefixes is at most $`\exp[mH+O_q(d\ln(2n))]`$. For the count, the $`q`$ cuts at a site define translates of its integral character hyperplane in the power-basis torus. Perturb the cuts generically, preserving the labels on the finite set of prime seeds. Each chamber has a vertex since the first $`d`$ sites bound its lifts. For each selection of $`d`$ independent cuts the absolute row determinant counts their intersection points and at most $`2^d`$ chambers meet at a point. Each determinant is at most $`d^{d/2}e^{(m-1)H}`$ by multiplying by the power-basis Vandermonde, applying the row norm bound in conjugate coordinates and dividing by the square root of the integral discriminant. Summing over at most $`q^d\binom md`$ selections gives the claimed upper bound. Combine it with (3a)'s estimate for $`\ln Y`$. [Detailed prefix count, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-observation-schedule-for-every-small-measure-power-cycle.md#an-upper-bound-for-the-number-of-realizable-words)

If centers must be observed, choose in each prefix class a maximal set of observed suffixes at pairwise Hamming distance greater than $`a_qs`$. Maximality gives a cover at radius $`\lfloor a_qs\rfloor\le\lfloor bn\rfloor`$. This costs at most $`q(s+1)`$ centers per prefix. Indeed if the set has size $`V`$ and $`t=\lfloor a_qs\rfloor+1`$, the total distance over ordered pairs is at least $`V(V-1)t`$. At each coordinate, Cauchy–Schwarz on the $`q`$ symbol counts bounds this total by $`V^2(1-1/q)`$. Thus $`V\le t/(t-a_qs)\le q(s+1)`$. The extra logarithm is $`o(nH)`$. This proves the observed-center claim as well.

## Deficits approaching the mean

The same coefficient remains sharp for a moving deficit. Suppose $`\epsilon\downarrow0`$, $`\ln(1/\epsilon)=o(\ln(1/H))`$ and $`d\ln(2n)=o(\epsilon nH)`$ on the Salem reductions above. Then

```math
        -\ln\Pr\{N<(a-\epsilon)n\}
                      =(1+o(1))\,\frac{\epsilon}{a}\,nH .               \tag{3b}
```

Set $`\delta=\epsilon^2`$. The cell test can use $`T\le C_I\delta^{-4}`$ and $`c_\delta\ge c_I\delta/T`$. To see this, choose a piecewise linear cutoff equal to one in $`I`$ except for ramps of width $`\delta/16`$ at its two ends, vanishing off $`I`$. Its Lipschitz constant is $`16/\delta`$. The degree-$`T`$ Fejér kernel has first absolute moment $`O(\ln(2T)/T)`$, by integrating its bound $`\min(T+1,C/((T+1)\|t\|^2))`$. Convolution followed by subtraction of $`\delta/8`$ gives the required minorant for this choice of $`T`$. Every Fourier coefficient has bounded magnitude, proving the claimed bias bound. In particular $`\ln(T/c_\delta)=o(\ln L)`$, and the same choice of blocks has $`HD\sim\ln L`$.

Now $`D/n=o(\epsilon)`$. Any deficient frequency has, at some common offset, at least $`s`$ bad cells where $`s`$ is the ceiling of $`m[1-(a-\epsilon)n/(mD(a-\delta))]`$. In particular $`s/m\sim\epsilon/a`$ and $`s\to\infty`$. Choose exactly $`s`$ cells as witnesses. The union cost is only $`K\binom m s T^s`$. Since $`\ln\binom m s\le s\ln(em/s)`$ and $`\ln(1/\epsilon)=o(\ln L)`$, its logarithm and the bias cost $`2s\ln(1/c_\delta)`$ are $`o(s\ln L)`$. The norm bound continues to hold because $`\ln T=o(\ln(1/H))=O(\ln n)`$. Formula (3) now gives the lower bound on the negative log probability in (3b). For the upper bound, the prefix-box proof has bounded constants for $`a/2\le b<a`$ with $`a`$ fixed: the expectation bound on the suffix is independent of $`b`$, the additional prefix length needed for a strict Markov margin is $`O_I(n\rho_n+d/H+1/H)`$, and the retained fraction is at least $`1/(bnH)`$. Its error is $`o(\epsilon nH)`$ under the stated assumption. This proves (3b).

## Zeros at the critical visit weight

Use the ordinary visit-count polynomial $`F(w)=p^{-1}\sum_v(1+w)^{N(v)}`$. At the rescaled weight $`w=-Hz/a`$, set $`P(z)=F(-Hz/a)`$. Under (1)'s assumptions there is a corner at $`z=1`$:

```math
            \frac{\ln P(t)}{nH}\ \longrightarrow\ -\min(t,1)
                             \qquad(t\ge0\ \text{fixed}).                \tag{4}
```

Jensen's inequality and $`\mathbb E N/n=a+O(1/p)`$ give the lower bound $`-t`$. Restricting to $`N<bn`$ and sending $`b\downarrow0`$ in (1) gives the lower bound $`-1`$. For the upper bound use $`(1-Ht/a)^N\le\exp(-HtN/a)`$. Divide the possible values of $`N/n`$ below $`a`$ into finitely many intervals of mesh $`\epsilon`$, using (1) at their positive upper endpoints strictly below $`a`$. For the last interval and all larger values use probability at most one. Sending the mesh to zero gives the negative infimum of $`1-s/a+ts/a`$ over $`0\le s\le a`$, as asserted. The real log moments are uniformly Lipschitz on each compact interval for small $`H`$, after normalization, so convergence is uniform there.

Define $`e_n`$ as the supremum error in (4) on $`[1/2,3/2]`$. At every sequence of scales $`r\downarrow0`$ with $`e_n=o(r)`$ and $`nHr\to\infty`$, the zeros of $`P`$ satisfy, with multiplicity and for every $`0\le A<B`$,

```math
  \frac{\#\{z:P(z)=0,\ A r<|z-1|\le B r\}}{nH r}
                        \longrightarrow \frac{B-A}{\pi}.                \tag{5}
```

The limiting rescaled measure is $`dy/(2\pi)`$ on the line $`z=1+iry`$ in the original variable $`z`$. To see this, center and normalize the log modulus by writing $`U_n(v)=(1+(nH)^{-1}\ln|P(1+rv)|)/r`$. Nonnegative probabilities in $`F`$ give $`|P(z)|\le P(t')`$ with $`t'=a(1-|1-Hz/a|)/H`$. For $`z=1+rv`$ in a fixed rescaled compact set, $`t'=\Re z+O(Hr^2)`$. Equation (4) now bounds $`U_n(v)`$ above by $`\max(0,-\Re v)+o(1)`$, with equality to $`o(1)`$ at real $`v=\pm1`$. Every subsequential local subharmonic limit attains its harmonic upper bound at these two interior points. The maximum principle on each half-plane determines the limit, and its distributional Laplacian divided by $`2\pi`$ gives the claimed line measure. The subharmonic compactness alternative of escape to minus infinity is excluded by the real point values. The circles bounding (5) have zero limiting mass. [Subharmonic compactness and the zero measure in the signed-return problem](../../solved-conjectures/research/lehmer-mahler-measure/where-the-complex-zeros-of-the-original-binary-return-accumulate.md#the-limiting-measure-in-a-shrinking-annulus)

There is also a positive regularized sum over all the zeros:

```math
                  \frac1{nH}\sum_{P(z)=0}
                      \frac{r}{|z-1|^2+r^2}\ \longrightarrow\ \frac12 . \tag{6}
```

Indeed, positivity of the original visit probabilities gives $`|P(1+v)|/P(1)\le(1+H|v|/(a-H))^n`$ for $`H<a`$. Jensen's formula at radius $`2s`$ bounds the zero count at radius $`s`$ about one by $`C_a nHs`$ for every $`s>0`$. Summing on dyadic annuli, zeros at distance greater than $`Rr`$ contribute at most $`C_a/R`$ to (6). For the rest apply the rescaled line measure and integrate $`(1+y^2)^{-1}`$. Each normalized summand is at most $`1/(nHr)\to0`$, while their sum has a positive limit.

The zeros in (5) concern the polynomial of the observed arc counts. Its critical weight in the original variable is $`w=-H/a`$ to first order. The estimate supplies no absolute lower bound on $`H`$. The same real pressure and zero-count conclusions apply to the moving-prime families for which several expanding conjugates recover the full height. [Multidimensional estimate](how-several-expanding-conjugates-control-the-same-arc-count.md)
