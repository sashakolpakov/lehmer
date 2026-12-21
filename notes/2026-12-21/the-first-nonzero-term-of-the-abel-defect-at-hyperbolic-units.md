# The first nonzero term of the Abel defect at hyperbolic units

## A finite prime minimum

At an $m$-bit prime $p$ use $`y\in\mathbb F_p^\times`$ of order at least $m$. Define

~~~math
 \begin{gathered}
       B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad S=\ln|B|,\qquad
       f_j=\ln\frac{|B+y^jB|}{|B|},
       \\ r=1-1/m,\qquad F=\frac{\sum_{j=1}^m r^{j-1} f_j}
                                    {\sum_{j=1}^m j r^{j-1}},\qquad
       D=mF-f_m .
 \end{gathered}
~~~

Fix any sufficiently large integer $a$, put $\rho=(\ln2)/a$, and consider just the inputs with $S\le\rho m$. Let $`P_m`$ be the minimum of $mD$ over these inputs, using $+\infty$ for an empty minimum. Call an algebraic unit hyperbolic if none of its conjugates lies on the unit circle.

**Theorem.** There is an explicit positive number $C(\beta)$ for each hyperbolic unit $\beta$ of log Mahler measure $H\le1/400$ and degree $d$. We have

~~~math
 \boxed{\begin{aligned}
        \lim_{m\to\infty} P_m
             &=\min_{\beta\ \mathrm{hyperbolic},\ 0\lt H<\rho} C(\beta),
        \\ (1-2/e) C(\beta)&\ge
                      \frac{\pi^2 d^2}{24H}-\frac{d\ln 2}{2}.
 \end{aligned}}                                                       \tag{1}
~~~

The minimum on the right, when finite, is attained. The [transfer matrix below](#a-rational-series-behind-the-logarithms) determines the whole series in (2), including its radius of convergence. Removing an arbitrary vanishing fraction of primes at each length does not change the limit. In fact the finite subsequential limits of $mD$ on individual inputs are exactly the numbers on the right before minimization. Only finitely many values lie in any bounded interval.

Thus divergence of $`P_m`$ at one such threshold is equivalent to a uniform gap for hyperbolic units. A gap for units with a conjugate on the unit circle needs a separate argument. The [unscaled divergence question](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question) concerns both kinds of units.

## The series giving the constant

Fix such a hyperbolic $\beta$ and work in the real embedding space of its field, using one plane per conjugate pair. Let $`T_-`$ be multiplication by the contracting conjugates, and $`T_+`$ multiplication by the inverses of the expanding conjugates, on their respective spaces. Both are invertible strict contractions in Euclidean norm. For either one, put

~~~math
 E(T)=\left\{\sum_{i\ge0} e_i T^i\mathbf 1:e_i\in\{0,1\}\right\},
 \qquad E_j(T)=E(T)+T^jE(T),
~~~

where $\mathbf 1$ is the vector of ones in embedding coordinates. Use Lebesgue volume on each space and set

~~~math
  L_j=\sum_{T=T_-,T_+}\ln\frac{|E_j(T)|}{|E(T)|},\qquad
  A_\beta(z)=\sum_{j\ge1}L_j z^{j-1},\qquad
  C(\beta)=\frac{A_\beta(1)}{1-2/e}.                                  \tag{2}
~~~

The sum takes both endpoint labels even when the two maps agree. Both endpoint volumes are positive by the [interior and filling theorem](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements). We shall show that $`A_\beta`$ has radius of convergence strictly greater than one. Use the preceding binary definitions at $\beta$ in characteristic zero as well. For some $c>0$ depending on $\beta$,

~~~math
 \boxed{\begin{aligned}
       f_j&=jH+L_j+O_\beta(e^{-cm})\qquad (1\le j\le m),
       \\ mD&=\frac{m^2 A_\beta(1-1/m)}
                      {\sum_{j=1}^m j(1-1/m)^{j-1}}
                             +O_\beta(e^{-cm}).
 \end{aligned}}                                                       \tag{3}
~~~

In particular $`mD=C(\beta)+O_\beta(1/m)`$. It matters here that the first formula holds with a summable error after adding all $m$ shifts and multiplying by $m$. Qualitative convergence of the filling fraction alone would not give (3). Throughout the proof we may decrease $c$ finitely many times.

## Exponential decay of the uncovered volume

Fix one of the two contractions $T$, abbreviate its sets by $`E,E_j`$, and write $`\mathcal P_l`$ for the finite sums on its first $l$ positions, including $`\mathcal P_0=\{0\}`$. Use an open ball $W$ of sufficiently small fixed radius about $`\tfrac12\sum_{i\ge0}T^i\mathbf1`$ contained in $E$, as in the [endpoint patches](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#filling-the-two-endpoint-sets). For $0\le l\le M$ the open sets

~~~math
            P+T^j P'+T^l W,\qquad
             P\in\mathcal P_l,\quad P'\in\mathcal P_{(l-j)_+}         \tag{4}
~~~

lie in $`E_j`$. Let $`U_{j,M}`$ be their union. For the single endpoint $E$ omit the second prefix and use the same convention throughout. We show uniformly in $j$ that

~~~math
       |E_j\setminus U_{j,M}|
          + |(E_j+T^M B_R)\setminus E_j|\ll_\beta e^{-cM},             \tag{5}
~~~

where $`B_R`$ is the closed ball of a sufficiently large fixed radius $R$ about zero. The estimate holds also if $W$ is replaced by its concentric half-ball.

For each $`x\in E_j`$ and $l\le M$, read the two prefixes of a representation. The unused tail after removing both prefixes equals $T^l v$ with $v$ in a fixed bounded ball, independently of $j,l$. Indeed if $j\ge l$ the entire second term after this rescaling is in $T^{j-l}E$. Thus $`x+T^l B_R`$ contains a translate of $T^l W$ from (4), using $R$ sufficiently large.

Put $`K=E_j\setminus U_{j,M}`$ and $`K_l=K+T^l B_R`$. The sets $`K_l`$ are nested. At each scale $l\le M$, take a maximal family of disjoint sets $`x+T^l B_R`$ centered at points of $K$. This family is finite by volume. Doubling the radii covers $K$, and tripling them covers $`K_l`$. In every original ball the indicated patch avoids $K$. Its concentric half avoids even $`K_{l+h}`$, for a fixed $h$ such that $`\|T^h\|R`$ is less than half the radius of $W$. Consequently

~~~math
      |K_{l+h}|\le (1-\delta)|K_l|,\qquad
                    \delta=\frac{|W/2|}{|B_{3R}|}>0 .
~~~

The initial volume is uniformly bounded. Iterating gives $`|K_M|\ll_\beta e^{-cM}`$. Since $`\partial E_j\subseteq K`$, every point of $`(E_j+T^M B_R)\setminus E_j`$ belongs to $`K_M`$, by taking the last boundary point on a segment. This proves (5). In particular $`E\subseteq E_j\subseteq E+T^j B_R`$ and the single-endpoint estimate at $M=j$ give $`0\le L_j\ll_\beta e^{-cj}`$.

## Filling all the mixed sets at once

Write $\mathcal R=\mathbb Z[\beta]$, viewed as a lattice in embedding space, and $v$ for its covolume. For $n=m+j$ let $`R_n`$ leave contracting coordinates unchanged and multiply expanding coordinates by $\beta^{1-n}$ at the corresponding embeddings. The lattice $`R_n\mathcal R`$ has covolume $v e^{-(n-1)H}$. The key identity is

~~~math
        B_m+\beta^j B_m=B_n+\beta^j B_{m-j}.                          \tag{6}
~~~

Indeed the ranges give identical independent binary choices at each position, counted twice in the overlap. In particular $`R_n`$ takes every value on the left into $`E_j(T_-)\times E_j(T_+)`$, reading the high end in reverse order.

Take $M=\lfloor m/5\rfloor$. For all sufficiently large $m$ the normalized set in (6) contains **every** point of $`R_n\mathcal R`$ in the product of the two patch unions $`U_{j,M}`$. To prove this choose patches at the two ends of lengths $`l_-,l_+\le M`$ witnessing membership. Impose their primary prefixes in the first and last positions of $`B_n`$. Impose the secondary prefixes of lengths $`(l_\pm-j)_+`$ at the two ends of the second word in (6), setting its unused bits to zero. These choices fit without conflict. When both secondary prefixes are nonempty their combined length is at most $2M-2j\le m-j$, and a single nonempty prefix also fits.

Let $z$ be the original lattice point before normalization. Subtract the specified powers from $z$ and divide by $`\beta^{l_-}`$. The result is in $\mathcal R$ since $\beta$ is a unit. Its remaining width is $`k=n-l_--l_+\ge3m/5`$. After normalization by $`R_k`$, each endpoint belongs to $W$ up to an error tending to zero uniformly. In fact the still unaccounted contribution of the opposite prescribed end after rescaling is bounded by the geometric tail starting at $k$. At the expanding end the normalization after division gives precisely the factor $`T_+^{-l_+}`$ on the original normalized error, since $`k=n-l_--l_+`$. Each finite midpoint tends to the corresponding infinite midpoint. With the radii of $W$ chosen sufficiently small the [central filling theorem (1)](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) now gives a binary word for the remainder. Its count condition poses no restriction here. In $\mathcal R/(\beta-1)\mathcal R\simeq\mathbb Z/P(1)\mathbb Z$, where $P$ is the minimal polynomial, choose the required count in the right residue class within $`|P(1)|`$ of $k/2$. This proves the inclusion. The same proof omitting the secondary word works for $`B_m`$ alone with $n=m$.

Take a bounded centered fundamental cell $Q$ of $\mathcal R$. The translates of

~~~math
                  R_n(\beta^{\lfloor(n-1)/2\rfloor} Q)
~~~

tile up to boundaries at the normalized lattice points. In each endpoint this cell is contained in $`T^M B_R`$ for large $m$, and in fact the radius after applying $T^{-M}$ tends exponentially to zero. This follows from the contraction at either end and the choice of a middle power, which preserves the lattice. Therefore the cells centered at the normalized sums are contained in the product of the enlarged endpoint sets in (5). Conversely they cover, up to null sets, the product of the patch unions formed using the half-balls. Indeed the center of a cell meeting such a product lies in the original patch product, as each patch has length at most $M$. By (5),

~~~math
 \begin{aligned}
      v e^{-(m+j-1)H}|B_m+\beta^j B_m|
          &= |E_j(T_-)|\,|E_j(T_+)|+O_\beta(e^{-cm}),
      \\ v e^{-(m-1)H}|B_m|
          &= |E(T_-)|\,|E(T_+)|+O_\beta(e^{-cm}).
 \end{aligned}                                                       \tag{7}
~~~

Taking the log ratio proves the first part of (3). The linear terms cancel in $D$, the term $`m L_m`$ decays exponentially, and the discarded series tail decays exponentially too. This gives the second part of (3). Finally $`m^{-2}\sum_{j=1}^m j(1-1/m)^{j-1}=1-2/e+O(1/m)`$ by a Riemann sum, and $`A_\beta`$ is analytic near one.

## The cost at the different radii

For either endpoint,

~~~math
       \frac{|E(T)+T^j E(T)|}{|E(T)|}
                   \ge\prod_i(1+|\lambda_i(T)|^j)
~~~

where the eigenvalues include both members of each conjugate pair. One can use the [volume inequality for powers](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#increasing-the-volume-in-each-invariant-quotient) also on compact sets. To see this, split off a real line or a complex plane on which $T$ acts by a similarity of ratio $u$. The superlevel set of section volumes at level $t$ in the projection is sent, on adding its image under the induced $`j`$th power, into the superlevel set at $(1+u^j)^k t$ for the sumset, by Brunn–Minkowski on the fibers of dimension $k$. Use closed superlevels at $t>0$, which are compact by upper semicontinuity of section volumes for compact sets. Induct on the remaining blocks and integrate in $t$. The last block uses Brunn–Minkowski directly.

Consequently, writing $`u_\sigma=|\ln|\sigma\beta||>0`$,

~~~math
           L_j\ge\sum_\sigma\ln(1+e^{-j u_\sigma}).
~~~

For $g(x)=\ln(1+e^{-x})$, convexity and the trapezoidal bound give
$`\sum_{j\ge1}g(ju)\ge u^{-1}\int_0^\infty g(x)\,dx-g(0)/2`$. The [integral](the-abel-defect-of-four-dilates-at-one-scale.md) is $\pi^2/12$ by integrating the logarithm series. Since $`\sum_\sigma u_\sigma=2H`$, Cauchy–Schwarz gives $`\sum_\sigma 1/u_\sigma\ge d^2/(2H)`$. This proves the numerical bound in (1).

## Compactness at the prime minimum

Take any sequence of eligible inputs with $mD$ bounded and $m\to\infty$. The [dimension and saturation bounds (1)–(2)](the-freiman-dimension-and-the-degree-at-small-abel-defect.md) at stride one give a nontorsion unit $\beta$ reducing to $y$ of degree

~~~math
                    d\ll\sqrt{D(f_m+D)}=O(1),\qquad H\le S/m\le\rho.
~~~

Here $`f_m\le S`$ by the elementary upper bound on a sumset. We have $`H<\rho`$ since the Mahler measure of a unit is itself an algebraic unit, by taking the product of the expanding conjugates up to sign. Its $`a`$th power cannot be two. Bounded degree and measure leave only finitely many minimal polynomials by bounding the elementary symmetric functions. Pass to a subsequence with one fixed polynomial.

Every mixed binary partition through the shifts in $D$ now agrees with the one at $\beta$. Indeed a nonzero difference has log absolute norm at most $`2mH+d\ln(4m)<\ln p`$ eventually, whereas a difference vanishing modulo $p$ has norm divisible by $p$. If $\beta$ had any conjugate on the unit circle, the [fixed-unit neutral estimate (1)](the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#the-abel-deficit) for sufficiently small $\rho$ would give a strictly positive lower limit of $D$, impossible here. Thus $\beta$ is hyperbolic and (3) applies. In particular the bounded limit points come from a finite list on each bounded interval. The lower bound in (1) gives the same finiteness directly for $C(\beta)$.

Conversely fix any hyperbolic unit as on the right of (1). At a positive fraction of the primes of each sufficiently large length there is a [large-order reduction](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). The same norm argument applies. Formula (7) gives $`S=mH+O_\beta(1)\le\rho m`$ eventually, and (3) gives $mD\to C(\beta)$. Removing a vanishing fraction of primes still leaves such inputs. Taking the minimum and applying the compactness argument proves (1), including divergence for an empty list.

## A rational series behind the logarithms

For the same hyperbolic unit set $M=e^H$ and

~~~math
                W(z)=\sum_{j\ge1}(e^{L_j}-1)z^{j-1}.
~~~

This is a **rational function over $\mathbb Q(M)$**. Its radius of convergence $R$ is the same as that of $`A_\beta`$, and

~~~math
         1\lt R\le \exp\left(\min_\sigma u_\sigma\right)
                                     \le e^{2H/d}.                    \tag{8}
~~~

Moreover $`A_\beta`$ extends meromorphically to the plane and its poles on $`|z|=R`$ have precisely the principal parts of $W$. In particular the leading singularity at the positive real radius is a pole, and its position is algebraic.

Here is a finite construction of $W$. Use the [canonical word argument](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#a-periodic-limit-for-the-prefix-counts), allowing the alphabet at each site to be either $`\{0,1\}`$ or $`\{0,1,2\}`$. Retain exactly the lexicographically first word for each value, in order from high powers to low. To test whether an earlier word of the prescribed type exists, read an input digit $a$ and a possible competitor $b$ simultaneously. Keep the order comparison at the first difference and the carry $c$, initially zero and updated by $c\mapsto\beta c+a-b$. Equal final values mean final carry zero. On any path ending at zero every carry belongs to the finite set

~~~math
            \left\{c\in\mathcal R:
                 |\sigma c|\le \frac{2}{\big||\sigma\beta|-1\big|}
                         \quad\text{for every }\sigma\right\}.
~~~

At contracting places sum the past differences, and at expanding places solve backwards from the final zero. Finiteness follows from the lattice embedding. Keeping the set of possible pairs of carry and comparison state reachable after each input prefix makes the test deterministic. Accept if at the end there is no earlier competitor with carry zero.

Let $U,V$ be the integer transition count matrices for binary and ternary sites, with common initial row $u$ and final indicator column $v$. Each entry counts input digits leading to that transition. Then

~~~math
         |B_m|=uU^m v,\qquad
         |B_m+\beta^j B_m|=u U^j V^{m-j} U^j v .
~~~

The second identity uses (6), which has $j$ binary sites, $m-j$ ternary sites and $j$ binary sites. We extract the coefficient of a simple pole, using the matrices

~~~math
     P_U=\mathop{\mathrm{CT}}_{x=1/M}(1-Mx)(I-xU)^{-1},\qquad
     P_V=\mathop{\mathrm{CT}}_{x=1/M}(1-Mx)(I-xV)^{-1}.
~~~

Here $`\mathop{\mathrm{CT}}`$ means the constant Laurent coefficient about the indicated point. Individual entries may have higher poles. These coefficients belong to $\mathbb Q(M)$ by rationality. In the scalar readings used below all limits exist. Indeed (7) gives $`|B_m|/M^m\to c_0>0`$ and, for fixed $j$ and $k=m-j\to\infty$,

~~~math
        \frac{u U^j V^k U^j v}{M^k}
                      \longrightarrow c_0 M^{2j} e^{L_j}.
~~~

Multiplying a generating series of a convergent sequence by $1-t$ and letting $t\uparrow1$ recovers its limit by splitting off any fixed initial segment. Applying this with $t=Mx$ to the two scalar resolvents gives

~~~math
                 e^{L_j}=\frac{uU^j P_V U^j v}
                                    {M^{2j}\,uP_U v}.
~~~

The numerator is obtained by iterating $X\mapsto U X U$ on the fixed matrix space. Summing the resulting geometric series and subtracting $1/(1-z)$ proves rationality. In particular the endpoint volumes need not be evaluated by geometric integration to recover the coefficients.

By (5) and the radial lower estimate, $`e^{L_j}-1\sim L_j`$ and both sequences decay exponentially but at least one summand of $`L_j`$ is bounded below by $`\tfrac12\exp(-j\min_\sigma u_\sigma)`$. This proves (8). The pole at positive $R$ follows also directly from positivity. If $W$ were regular there, a Taylor expansion about a positive $`r<R`$ sufficiently close to $R$ would converge at some real $x>R$ by finiteness of the pole set. All the Taylor coefficients there can be expanded from the original series at $r$ with nonnegative terms. Interchanging the sums by positivity would give convergence at $x$, a contradiction.

Finally put $`w_j=e^{L_j}-1`$. For each $k\ge1$ the series of $`w_j^k`$ is rational, since a finite linear recurrence raised to a fixed power is represented on the corresponding tensor power of its matrix space. For each integer $K\ge1$ subtract from $`A_\beta`$ the alternating sum of these rational series for $k=1,\ldots,K$ with weights $(-1)^{k+1}/k$. The remaining coefficients are $`O_K(w_j^{K+1})`$ for all large $j$, so the remainder is analytic for $`|z|<R^{K+1}`$. This proves the continuation and the principal part assertion.

The bounds show that a proof of $d\ln R\ge c>0$ uniformly for all sufficiently small $H$ in this class would give a hyperbolic gap. The strict inequality $R>1$ obtained here depends on the unit.
