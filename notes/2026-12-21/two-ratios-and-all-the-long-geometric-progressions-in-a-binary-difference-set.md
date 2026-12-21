# Two ratios and all the long geometric progressions in a binary difference set

## A finite test without a prescribed stride

Let $m$ be a large integer. Choose a prime $p$ of bit length $m^3$ and $`y\in\mathbb F_p^\times`$ of order greater than $\sqrt p$. Define

~~~math
 \begin{gathered}
 B_j=\left\{\sum_{i=0}^{j-1}b_i y^i:b_i\in\{0,1\}\right\},\qquad
 D_j=B_j-B_j,\quad R_m=(D_m\setminus\{0\})/(D_m\setminus\{0\}),
 \\ t=\lfloor\sqrt m\rfloor,\qquad L=m-\lfloor m^{3/4}\rfloor,\qquad
                        \rho=10^{-6}.
 \end{gathered}
~~~

Use the prefix condition $`\ln|B_t|\le\rho t`$. The large prime size lets us test powers as ratios using just two exponents. Put

~~~math
 \mathcal Z=\{z\in\mathbb F_p^\times:
          \mathop{\mathrm{ord}}_p(z)>m,\qquad z\in R_m,\quad z^L\in R_m\}.
                                                                      \tag{1}
~~~

The two ratios may have unrelated numerators and denominators. For any slope $z$ and nonnegative integer $N$ count the nonzero starts of geometric progressions through step $N$,

~~~math
             T_z(N)=\#\{u\ne0:u,zu,\ldots,z^N u\in D_m\}.
~~~

**Theorem.** At every sufficiently large $m$, each eligible input has an integer $k\ge1$, a cyclic subgroup $`U\subseteq\mathbb F_p^\times`$ of size $w$, and a slope $g$ with $y\in U g^k$, such that

~~~math
       \boxed{\displaystyle
             \mathcal Z=\bigsqcup_{1\le |a|\le k} U g^a,\qquad
             z\in\mathcal Z
                 \ \Longleftrightarrow
             \ \mathop{\mathrm{ord}}_p(z)>m\ \text{ and }\ T_z(L)>0 .}     \tag{2}
~~~

There is an absolute bound $k w\ll(\ln m)^3$. Two members of $\mathcal Z$ belong to the same displayed class precisely when their ratio has order at most $m$. Hence $2k$ is computable directly as the maximum size of a sublist in (1) whose pairwise ratios have order greater than $m$.

For every $z\in U g^a$ in (2), uniformly for all $N\ge0$,

~~~math
 \boxed{\displaystyle
     \ln(1+T_z(N))=
       \left(1-\frac{|a|N}{km}\right)_+\ln|B_m|
                                      +O(\sqrt m(\ln m)^4).}         \tag{3}
~~~

In particular the log number of starts at step $L$ is at least a positive constant times $m^{3/4}(\ln\ln m/\ln m)^3$ for every slope in (1). The maximum possible last step over all slopes of order greater than $m$ is

~~~math
                     km+O(\sqrt m(\ln m)^7).                      \tag{4}
~~~

The number $k$ is therefore also obtained by dividing that maximum by $m$ and rounding. The bound on $k$ alone is

~~~math
       k\le\left(\frac{4\rho}{9}+o(1)\right)
                         \left(\frac{\ln t}{\ln\ln t}\right)^3 .      \tag{5}
~~~

**Open question.** Is the length of every geometric progression of distinct nonzero elements of $`D_m`$ at most $C m$ for an absolute $C$ on these inputs? Equivalently, is the number of classes in (2) bounded by an absolute constant? Both assertions are equivalent to uniform exponential growth of ordinary binary sums. A progression with slope of order at most $m$ already has length at most $m$.

The [earlier restriction on progression ratios](../2026-12-15/the-ratios-of-long-geometric-progressions-among-ordinary-cyclic-subset-sums.md) treats more general changes of coordinates and another width range. Here the small prefix gives both directions, a list covering every slope, and the counts along each direction.

## Lifting two unrelated quotients

The [short prefix argument](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md#a-small-measure-from-the-prefix) applies to $y$ directly. Indeed the order exceeds $2t^2$, the bit length is more than sufficient for the short resultants, and $`\rho<(\ln2)/150`$. Thus there is a nontorsion unit $\beta$ of degree $`d<t`$ reducing to $y$. Set

~~~math
    F=\mathbb Q(\beta),\qquad H=\ln M(\beta),\qquad
                  S=\ln |B_m|.
~~~

We have

~~~math
        (\ln\ln t/\ln t)^3\ll H\le\rho,\qquad
          jH\le\ln|B_j|\le jH+d\ln(8j) \qquad(1\le j\le m).          \tag{6}
~~~

For clarity, the small prefix gives $`H<1/50`$ and log count at least $tH$ by [the contracting volume estimate and its converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), so $H\le\rho$. The lower bound on $H$ uses the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md). The lower count follows by the same volume bound and the upper by packing at all embeddings.

At a prime above the reduction $\beta\mapsto y$, the residue field is $`\mathbb F_p`$. Indeed the absolute discriminant of the power basis is at most $`d^d e^{2(d-1)H}<p`$ by the Vandermonde row norm bound. The index of $\mathbb Z[\beta]$ in the ring of integers is prime to $p$, so the reduction on this order suffices.

Represent signed sums by the corresponding polynomials at $\beta$. At an embedding $\sigma$ their magnitudes are at most

~~~math
                 M_\sigma=m\max(1,|\sigma\beta|)^m,\qquad
                 \sum_\sigma\ln M_\sigma=mH+d\ln m.
~~~

Every congruence between products of at most $2m$ such signed sums on each side lifts to an exact identity. A nonzero difference has absolute norm at most $`2^d\exp(2m(mH+d\ln m))<p`$. In particular the elements of $`D_m`$ have unique lifted values. A slope in $`R_m`$ has a unique quotient lift $\gamma$ of two such nonzero values.

If $z$ passes (1) and $z^L$ is the reduction of $u'/v'$ for two signed sums, then $\gamma^L=u'/v'$ by the product comparison. With $h$ denoting absolute logarithmic Weil height,

~~~math
             Ld h(\gamma)\le mH+d\ln m .                             \tag{7}
~~~

Indeed the projective height of the integral pair $(u',v')$ has nonpositive finite contributions and the archimedean contributions are bounded by the indicated $`\ln M_\sigma`$. In particular $d h(\gamma)\le 2\rho$ for large $m$. This implies that $\gamma$ is a unit since a nonunit has log measure at least $\ln2$. It is nontorsion by the order cutoff. Indeed a root of unity in $F$ has order at most $2d^2$, and $d\le t\rho/\ln 2$ since the first $d$ powers of $\beta$ give $2^d$ distinct sums in the prefix.

## All the slopes lie on one line in the unit group

If $\gamma$ and $\beta$ were multiplicatively independent, [Pontreau's product estimate](the-nearly-preserving-multipliers-at-minimum-additive-doubling.md#the-joint-inequality) in their joint field $F$ would give

~~~math
       2\rho^2\ge H d h(\gamma)
                     \ge \frac{4\cdot10^{-42}d}{(\ln(3d))^{26}} .
~~~

This is impossible. By [Voutier's theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=3), $H>\tfrac14(\ln\ln d/\ln d)^3$. Thus $d>e^{256}$, since for $3\le d\le e^{256}$ the minimum in this bound occurs at an endpoint and exceeds $\rho$. Degrees one and two are excluded directly, since a quadratic nontorsion unit has measure at least the golden ratio by its trace and norm. For $d\ge e^{256}$ the displayed lower bound from Pontreau is increasing and already exceeds one.

Let $\mu$ be the roots of unity in $F$ and $`w=|\mu|`$. In the free abelian group of units modulo $\mu$, choose the primitive generator on the line of $\beta$ with positive orientation. Lift this generator to a unit $\theta$. Thus

~~~math
           \beta=\xi\theta^k,\qquad
           \gamma=\zeta\theta^a,\qquad \xi,\zeta\in\mu,\quad
                       k\ge1,\quad a\in\mathbb Z\setminus\{0\}.
~~~

This choice of $\theta$ is common to all slopes in (1). We have $d h(\theta)=H/k$, so the log measure of $\theta$ is at most $H/k$. Applying the degree estimate of (6) to $\theta$ proves (5) whenever $k$ tends to infinity, and bounded $k$ satisfies it automatically.

For a uniform bound on the list of directions use [the relative bound (1) for units of small measure](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) at $\theta$. Write $r=[\mathbb Q^{\rm ab}(\theta):\mathbb Q^{\rm ab}]$, with $\mathbb Q^{\rm ab}$ the abelian closure. Since $F$ contains the $w$-th roots of unity we have $r\le [F:\mathbb Q(\mu)]=d/\varphi(w)$. Thus

~~~math
       \frac{H}{k}=d h(\theta)\gg
             \frac d r\left(\frac{\ln\ln t}{\ln t}\right)^3
               \ge\varphi(w)\left(\frac{\ln\ln t}{\ln t}\right)^3.
~~~

This gives $w\ll(\ln m)^6$ using $w\le2\varphi(w)^2$. Also $`w/\varphi(w)\le 1+\log_2 w`$, since the $i$-th smallest prime divisor is at least $i+1$ and the product of the first $s$ factors $(i+1)/i$ is $s+1$. Hence $kw\ll(\ln m)^3$. Now (7) gives

~~~math
       |a|\le k\frac m L\left(1+\frac{d\ln m}{mH}\right)=k+o(1).
~~~

Hence $`1\le |a|\le k`$. Write $g$ for the reduction of $\theta$ and $U$ for the reduction of $\mu$. This reduction is injective on $\mu$ since $`w<p`$ and the residue characteristic does not divide $w$. We have $y\in U g^k$, so the order of $g$ is greater than $\sqrt p/w$. In particular different exponents in $[-k,k]$ give slopes with pairwise ratios of order greater than $m$, even after multiplying by any roots from $U$. This proves the inclusion of $\mathcal Z$ in the stated disjoint union.

## An upper bound from the two ends

We next work with **any** $\gamma=\zeta\theta^a$ for $`1\le |a|\le k`$, and let $z$ be its reduction. A progression in $`D_m`$ lifts exactly to one of ratio $\gamma$. For a direct verification,

~~~math
               |\sigma\gamma|=|\sigma\beta|^{a/k}
                              \le\max(1,|\sigma\beta|,|\sigma\beta|^{-1}).
~~~

If $`u_{i+1}=zu_i`$ holds after reduction of two signed sums, their lifted difference $`u_{i+1}-\gamma u_i`$ has norm of magnitude at most $`2^d e^{mH+d\ln m+2H}<p`$, hence is zero. This argument covers any number of steps.

A nonzero initial value $u$ must then satisfy at every embedding

~~~math
             |\sigma u|\le M_\sigma\min(1,|\sigma\gamma|^{-N}).
~~~

The product of these bounds is $`\exp(mH+d\ln m-N|a|H/k)`$. If it is below one there is no start. Otherwise norm packing bounds the log number of starts including zero by

~~~math
                   mH-N|a|H/k+d\ln(8m).                             \tag{8}
~~~

When some radii are small, rescale each real coordinate or complex plane to make all radii equal to the geometric mean, counting a plane twice. The rescaling preserves the product of the absolute embedding coordinates, so distinct lattice points still cannot belong to the same box with side lengths $1/2$. The common radius is at least one. This proves the upper bound of (3) and gives the stronger exclusion

~~~math
                     T_z(N)>0
          \quad\Longrightarrow\quad
                  N\le\frac k{|a|}\left(m+\frac{d\ln m}{H}\right).
                                                                      \tag{9}
~~~

## Filling all intermediate positions by a common difference

Consider the $kw$ elements

~~~math
             \mathcal E=\{\varepsilon\theta^b:
                             \varepsilon\in\mu,\ 0\le b\lt k\}.
~~~

For each $1\le j\le m$, take a tuple of lifted binary sums $`v_\delta\in B_j`$ indexed by $\delta\in\mathcal E$. Record only

~~~math
             (v_\delta-\delta v_1)_{\delta\ne1}.
~~~

For each recorded coordinate the number of possibilities is at most $e^{jH}(16j)^d$. Indeed its absolute value in embedding $\sigma$ is at most $`2j\max(1,|\sigma\beta|)^j`$ since $`|\sigma\delta|=|\sigma\beta|^{b/k}`$. Use norm packing as before. The tuples number at least $e^{kw jH}$ by (6). Some record therefore has at least

~~~math
                    \exp\{jH-(kw-1)d\ln(16j)\}                      \tag{10}
~~~

preimages. Fix one preimage and subtract it from all preimages. The first-coordinate differences $u$ are distinct because the first coordinate and the record determine the tuple. All $\delta u$ lie simultaneously in the lifted $`D_j`$.

Take $a>0$ and put $j=m-\lfloor aN/k\rfloor$. When $j\ge1$, every $0\le i\le N$ satisfies

~~~math
        \gamma^i=\beta^{\lfloor ai/k\rfloor}\delta_i,\qquad
                         \delta_i\in\mathcal E.
~~~

Multiplication by the indicated power of $\beta$ shifts the signed word within $m$ positions. Thus all $u$ counted by (10) except zero give nonzero starts after reduction, **for all these slopes and steps whose shifts fit**. Negative $a$ gives the same count by reversing the progression. If $j\le0$ the target lower bound is trivial. It follows from (6), (8) and (10) that

~~~math
           \ln(1+T_z(N))=(m-|a|N/k)_+ H+O(kw d\ln(16m)).
~~~

This proves (3), using $kw\ll H(\ln m)^3$ from the relative estimate above. At $N=L$ the main term is at least $\lfloor m^{3/4}\rfloor H$, dominating the error uniformly, so every claimed slope occurs. A progression through step $L$ puts $z$ and $z^L$ in $`R_m`$ by division by its starting point. This finishes (2).

For (4) use (9) for the upper bound. For the lower bound take $a=1$ and $`j_0=\lceil 2kw d\ln(16m)/H\rceil`$. Then $`j_0\ll d(\ln m)^4`$ and (10) with $`j=j_0`$ exceeds one. It supplies a start through $`k(m-j_0)`$ steps for the ratio $g$. All the terms are distinct since the order of $g$ exceeds $\sqrt p/w$. This proves (4), since $k\ll(\ln m)^3$. Any progression longer than $L+1$ with distinct terms and slope of order greater than $m$ has its slope in (1).

## Which integers occur

Let $`h_*`$ be the infimum of positive log measures of algebraic units. If $`h_*>0`$ then $`H/k\ge h_*`$ by the measure of $\theta$, so $`k\le\rho/h_*`$. Thus the number of classes and the longest progression divided by $m$ are bounded.

If $`h_*=0`$, then **every prescribed positive integer $b$ occurs as $k$**, at a positive proportion of primes of bit length $m^3$ for every sufficiently large $m$ depending on $b$. Choose a unit $\alpha$ of least degree with $`0<\ln M(\alpha)<\rho/(2b)`$ and then of least log measure in that degree. The coefficient bound in fixed degree makes this choice possible. Every positive power generates $\mathbb Q(\alpha)$, since otherwise taking the norm down to the field of that power gives a nontorsion unit of smaller degree and no larger measure. Also the class of $\alpha$ modulo the roots of unity of its field is primitive. A proper root modulo torsion would have strictly smaller log measure and at most the same degree.

Use $\beta=\alpha^b$ and the [large-order reductions](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) for this fixed unit. They yield $y$ of order greater than $\sqrt p$, even with the extra upper bound $(p-1)/2$. By norm packing the log prefix count is at most $t\ln M(\beta)+d\ln(8t)\le\rho t$ eventually. We may use this $\beta$ in the entire proof since it has fixed degree and the required reduction and measure. Its exponent on the primitive line is $b$. Thus (2) gives $k=b$ exactly.

Consequently another equivalent question is whether some integer $b$ is **missing** from the rounded values of the longest progression length divided by $m$, for every sufficiently large $m$. This uses the [binary growth equivalence](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients). Even an unbounded sequence of lengths with the same missing integer would suffice, and we may discard a vanishing proportion of primes at each length. No such missing value is proved here.
