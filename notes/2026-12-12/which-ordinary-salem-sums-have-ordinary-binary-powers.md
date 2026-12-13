# Which ordinary Salem sums have ordinary binary powers

At a prime $p$ write $S_m(x)$ for the sums of subsets of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. A test using only the two-term inputs $1+x^j$ recovers both a fixed Salem number $1<\beta<\sqrt2$ and its degree $d$ from the reductions $x$ of its minimal polynomial. Take $w=\lfloor\tfrac12\log_2\log p\rfloor$. For a fixed $1<\lambda\le2$ put $k_j=\lceil\lambda^j\rceil$ and test whether $(1+x^j)^{k_j}\in S_{2wk_j}(x)$ for $1\le j<w$. At every choice of reducing roots, as $p\to\infty$ the fraction passing tends to $3^{-(d-2)/2}$ for $\lambda\le\beta$ and to zero for $\lambda>\beta$. The parameters of the test use only $p$ and $\lambda$. [Proof of the two-term test](#the-fraction-of-two-term-inputs-that-pass).

A four-term version raises the limiting fraction to one throughout $1<\lambda\le\beta$. With a larger choice of exponents a single index suffices to determine which side of the threshold contains $\lambda$ at every sufficiently large reducing prime. [Four-term tests and their proof](#four-terms-recover-the-full-limiting-fraction).

Fix a Salem number $1<\beta<\sqrt2$ with minimal polynomial $P$, field $K=\mathbb Q(\beta)$, order $O=\mathbb Z[\beta]$, degree $d=2+2s$, and $H=\log\beta$. An ordinary sum of width $n$ belongs to $`S_n=\{\sum_{j=0}^{n-1}b_j\beta^j:b_j\in\{0,1\}\}`$. Write $S=\bigcup_n S_n$. For a nonzero $z\in S$ other than a single power of $\beta$, the following are equivalent.

1. Infinitely many positive powers of $z$ belong to $S$.
2. Every sufficiently large positive power of $z$ belongs to $S$.
3. The real number $z$ is Pisot and generates $K$.

There is also an exact answer when prime divisors are prescribed. Every ideal of $O$ with a totally positive generator has a generator whose every positive power belongs to $S$. The least additional ideal norm required for any invertible ideal is determined by its narrow ideal class.

## The obstruction at each conjugate

Write $y_+,y_-$ for the images at $\beta,\beta^{-1}$ and $y_i$ for one image at each complex conjugate pair. Put $L=(1-\beta^{-1})^{-1}$. For a sum $y$ of $m$ distinct powers, positivity and Cauchy–Schwarz give $y_+y_-\ge m^2$. The least and greatest exponents $a,b$ obey

```math
-\log(y_-)/H\le a\le b\le\log(y_+)/H,\qquad
 |y_i|\le b-a+1\le1+\log(y_+y_-)/H .
```

These bounds even allow negative exponents. For ordinary sums $0<y_-<L$ also holds. A monomial has real product one and hence cannot have a representation with two or more terms. Zero and the ordinary monomials have ordinary powers of every order.

For a nonmonomial $z\in S$, we have $z_+>1$ and $z_+z_-\ge4$. Apply the bounds to $y=z^k$ for an unbounded sequence of admissible $k$. They give $z_-\le1$ and $|z_i|\le1$. Equality $z_-=1$ would imply $z=1$. Let $\iota$ send $\beta$ to $\beta^{-1}$. At every neutral embedding it acts as complex conjugation. Thus $|z_i|=1$ at even one such embedding forces $z\iota(z)=1$ in $K$, contradicting $z_+z_-\ge4$. Exactly one embedding of $K$ takes $z$ outside the unit disk. Each embedding of $\mathbb Q(z)$ has $[K:\mathbb Q(z)]$ extensions, proving that $z$ generates $K$ and is Pisot.

## Representing the powers and their products

We use the fixed-source interior lemma for integer intervals $[a,b]$. If the two ratios $y_+/\beta^b$ and $y_-/\beta^{-a}$ lie in a fixed compact subinterval of $(0,L)$, and the neutral coordinates of the order point $y$ have bounded absolute value, then $y$ has a binary representation on that interval once $b-a+1$ is large enough. The threshold is uniform in shifts of the interval. The proof fills the two real coordinates on opposite ends of a word and uses a binary representation theorem for the remaining lattice point. [Interior lemma and proof](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Underlying binary representation theorem](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class).

For a positive order point $y$ with $0<y_-<1$ and $|y_i|<1$ take

```math
 a=\lfloor-\log(y_-)/H\rfloor,\qquad b=\lceil\log(y_+)/H\rceil .
```

Both normalized readings lie in $[\beta^{-1},1]$ and $a\ge0$. Thus $\log(y_+y_-)/H$ exceeding a fixed threshold suffices. For a Pisot generator $z\in S$ other than a monomial, $y=z^k$ satisfies this for all large $k$ since $z_+z_-\ge4$. More generally any product of $k$ such ordinary Pisot generators works uniformly in the factors for $k$ sufficiently large at this $\beta$. For any representing interval $[a',b']$, geometric summation gives $y_+\le L\beta^{b'}$ and $y_-\le L\beta^{-a'}$. Together with the constructed interval, this gives

```math
 \min (b'+1)=\frac{\log y_+}{H}+O_\beta(1),\qquad
 \min (b'-a'+1)=\frac{\log(y_+y_-)}{H}+O_\beta(1).
```

The first minimum measures ordinary width from exponent zero. The second measures occupied span. In both minima the error is independent of the number and choice of the factors.

## Realizing prescribed ideals with the least extra norm

Call a nonzero integral ideal narrowly principal if it has a generator positive at both real embeddings. For every such ideal $J$ of norm $M=[O:J]$, there is a generator $z$ such that $z^k\in S$ for **every** integer $k\ge1$. Its ordinary width is $\log M/H+O_\beta(1)$.

To prove this, start with a totally positive generator. The logarithms of the absolute values of totally positive units of $O$ form a full lattice in the weighted sum-zero hyperplane, with weight two at complex places. Indeed the unit theorem gives this for the maximal order, the kernel of reduction modulo a positive integer multiple of the maximal order contained in $O$ consists of order units, and imposing positive signs has finite index. Let $R$ bound the covering radius in sup norm. In the affine hyperplane of weighted sum $\log M$, choose internal target coordinates all equal to $-B$ and expanding target coordinate $\log M+(d-1)B$. Multiply the original generator by a totally positive order unit to bring every log coordinate within $R$ of its target. [Dirichlet's unit theorem](https://assets.cambridge.org/97811070/97605/excerpt/9781107097605_excerpt.pdf).

Take $B>R$ so large that $2s(B-R)/H$ exceeds the threshold in the preceding section. The new generator satisfies $0<z_-<1$ and $|z_i|<1$. The norm identity gives $\log(z_+z_-)\ge\log M+2s(B-R)$. Thus the interval construction works for every power starting at $k=1$. Its ordinary width at $k=1$ is $\log M/H+O_\beta(1)$. Conversely any nonmonomial ordinary sum with infinitely many ordinary powers has $M=|N_{K/\mathbb Q}z|<z_+$ and $z_+<\beta^n/(\beta-1)$ at width $n$. This gives the matching lower bound. In particular the prescribed ideal is generated exactly, including all of its prime-ideal multiplicities whenever unique ideal factorization applies.

For an invertible integral ideal $I$ of norm $D$, let $m(c)$ be the least norm of an integral invertible ideal in the narrow ideal class $c$ of $O$. Every class admits such representatives by clearing denominators with a positive integer. Then

```math
\min_{\substack{0\ne z\in I\cap S,\ z\ {\rm nonmonomial}
                  \\ z^k\in S\ {\rm for\ infinitely\ many}\ k}}
       |N_{K/\mathbb Q}z|
       =D\,m([I]^{-1}).
```

Indeed $(z)I^{-1}$ is integral and invertible and lies in $[I]^{-1}$ by positivity. Indices are multiplicative for invertible ideals. Conversely choose a minimizing ideal $A$ and apply the generator construction to $J=IA$. The same minimum is attained even if all positive powers are required to be ordinary. Its attaining width is $`\log(D\,m([I]^{-1}))/H+O_\beta(1)`$. For a degree-one prime ideal at a reducing root $x$ modulo $p$, membership of the represented word in that ideal says exactly that its binary subset sums to zero at $x$ in the additive group of the prime field.

There is a degree bound on the excess log norm. Minkowski's ideal bound in the lattice of $I$ gives a nonzero $v\in I$ with $`|N v|/D\le (4/\pi)^s(d!/d^d)\sqrt{|\mathop{\mathrm{disc}}P|}`$. The convex-body proof uses only the covolume of $I$ and therefore applies in the order. The signs at the two real places can be made positive using $-1$ and, if necessary, $\beta-1$, which has opposite signs there. The norm cost of that correction is at most $|P(1)|$. Thus $\log m(c)\le (d/2)\log d+O(d)$ in every narrow class, by $|P(1)|\le 2^{d-2}(\beta-1)^2/\beta$ and $`|\mathop{\mathrm{disc}}P|\le d^d\beta^{2d-2}`$. The latter estimate also follows directly from Hadamard's inequality on the Vandermonde rows after dividing each row by $\max(1,|\sigma\beta|)^{d-1}$.

For a fixed nonmonomial generator from the classification, $z_+>|N z|$. Reusing this generator $k$ times costs $k\log z_+/H+O_\beta(1)$ positions. Rebalancing the generator of $(z)^k$ gives width $k\log|N z|/H+O_\beta(1)$ with the same ideal. The first cost exceeds the second by a positive quantity linear in $k$.

## Counting these sums in every residue class

Let $T=\beta^{n-1}$ and let $`\Delta=|\mathop{\mathrm{disc}}(P)|`$. Uniformly over nonzero integral ideals $I$ of index $D=o(T)$ and all cosets $a+I$, the count of distinct nonmonomial elements of $S_n\cap(a+I)$ with infinitely many ordinary powers is asymptotic to

```math
       \frac{(2\pi)^s}{(\beta-1)\sqrt{\Delta}}\,
                  \frac{\beta^n}{D}\qquad(n\to\infty,\ \beta\ \text{fixed}).
```

In the embedding space divide the expanding coordinate by $T$. The scaled ideal lattice has covolume $`2^{-s}\sqrt{\Delta}\,D/T`$. For each nonzero $v\in I$, its absolute field norm is a multiple of $D$ since $(v)\subset I$. The first successive minimum of the scaled lattice is therefore $\gg_d(D/T)^{1/d}$. Minkowski's second theorem bounds the last minimum and hence the covering radius by $O_\beta((D/T)^{1/d})$. Comparing the cells about each coset point with a fixed window and its shrinking boundary layer gives volume divided by covolume, with relative error tending to zero for bounded Jordan windows of positive volume.

Use the outer window $`(0,L)\times(0,1)\times\prod_i\{|z_i|<1\}`$. Necessity puts all counted points there. For the lower bound trim the expanding coordinate to $[\epsilon,L-\epsilon]$ and the contracting coordinate to $[\epsilon,1-\epsilon]$. The interior lemma on $[0,n-1]$ makes every point in the trimmed window ordinary once $n$ is sufficiently large. Its expanding coordinate before rescaling exceeds one, and only that embedding can expand. Hence every such point is a Pisot generator with infinitely many ordinary powers. Letting $\epsilon$ decrease to zero gives the constant from the volume $L\pi^s$. This uniformity over ideals holds for each fixed $\beta$.

## A single power test in a prime cycle

For a prime $p$ and any root $x$ of $P$ modulo $p$, let $S_n(x)$ be the width-$`n`$ ordinary subset sums in $\mathbb F_p$. Given $u\in S_w(x)$, test just whether $u^k\in S_N(x)$. Here $N=\lceil k(w+C)\rceil$, with a fixed $C>3+\log L/H$. At short enough widths this classifies every input, including zero and single powers, according to whether its native lift has infinitely many ordinary powers.

For the exact test take $k=\lceil A_\beta(w+1)\beta^w\rceil$ with $A_\beta$ sufficiently large. A stable lift passes for all sufficiently large $w$ by the uniform interval construction, since $z_+<L\beta^{w-1}$. Zero and single powers also pass. Suppose an unstable lift has an ordinary $`k`$th power, even allowing arbitrarily large output width. The exponent-span bound gives $z_-^k<L$ and $|z_i|^k\le 1+k(w+C')$ with $C'$ fixed at this source. In particular $z_-$ and all $|z_i|$ are at most two for large $w$. For a violation $z_->1$ apply the integer norm bound to $z-1$. Its absolute value at the expanding place is $O_\beta(\beta^w)$ and all its neutral readings are bounded, so $z_--1\gg_\beta\beta^{-w}$. For a violation $|z_i|>1$ apply the norm in $K^\iota$ to $z\iota z-1$. Its expanding trace-field reading is $z_+z_--1=O_\beta(\beta^w)$, and the other $s-1$ unselected readings are bounded. Hence $|z_i|^2-1\gg_\beta\beta^{-w}$. At least one violation occurs. In the first case $z_-^k>L$, and in the second $|z_i|^k>1+k(w+C')$ for large $A_\beta$. Both contradict acceptance. This applies to every larger $k$ as well, since $\log(1+k(w+C'))/k$ decreases with $k$.

To transfer the test, any nonzero difference between $z^k$ and $v\in S_N$ has absolute norm at most

```math
       (w^k+N)^d\,\beta^{\max\{k(w-1),N-1\}}.
```

The power of $\beta$ is needed only at the expanding place. A strict upper bound below $p$ makes reduction preserve every one of the tested equalities. It also preserves the distinct width-$`w`$ inputs, either by the same estimate on two short words or directly by $w^d\beta^{w-1}<p$. For every fixed $0<\epsilon<1$ the choice

```math
 w=\left\lfloor(1-\epsilon)\frac{\log\log p}{H}\right\rfloor
```

has $kw=o(\log p)$. More precisely the same conclusion holds with $w=\lfloor(\log\log p-(2+\epsilon)\log\log\log p)/H\rfloor$. Thus for all sufficiently large reducing primes every individual answer to this single-power test is exact.

One can go to much larger input widths if a relative count suffices. Let $w\to\infty$ with $w=o(\log p/\log\log p)$, take $k=\lfloor\log p/(2Hw)\rfloor$, and use the same $N$. The logarithm of the norm bound is at most $Hkw+o(kw)<\log p$. All accepted lifts satisfy $z_-\le L^{1/k}$ and $|z_i|\le N^{1/k}$. Both upper bounds tend to one since $\log N=o(k)$. Every nonmonomial extra acceptance lies in the shrinking shell between these enlarged internal windows and the stable window. The cell count of the previous section bounds their number by $o(\beta^w/D)$ in each coset of every ideal of index $D=o(\beta^w)$, uniformly, by enclosing the shell in a fixed slightly larger one and then shrinking it. Monomials and zero may be removed from both tallies explicitly. Thus the test recovers the same leading constant for distinct nonmonomial sums at these larger widths.

## How long an unstable sum can keep passing

Define $K_w$ as the largest $k\ge1$ for which some unstable $z\in S_w$ has $z^k\in S$. Here unstable means that only finitely many powers are ordinary. The preceding norm argument gives $K_w\le A_\beta(w+1)\beta^w$ for all sufficiently large $w$. A two-bit witness gives the matching exponential lower rate, even if every power up to $k$ has to be ordinary.

Indeed, writing $\zeta_i$ for the neutral readings of $\beta$, the vectors $(\zeta_i^j)_i$ visit any fixed neighborhood of $(-1,\ldots,-1)$ with bounded gaps. For the independence needed here, suppose a product $\prod_i\zeta_i^{m_i}$ is torsion. Apply a splitting-field automorphism sending one selected $\zeta_i$ to $\beta$. Only its inverse could map to $\beta^{-1}$ and that inverse is absent from the chosen list. Taking absolute values gives $\beta^{m_i}=1$. This holds for every $i$. Torus equidistribution follows, and a finite cover by backward iterates of the neighborhood gives bounded gaps.

For each such $j$ in a sufficiently small neighborhood take $z=1+\beta^j$, so $|z_i|<1$ for every $i$ but $z_-=1+\beta^{-j}>1$. Fix any $0<c<\log L$. For all $1\le k\le c\beta^j$ we have $1<z_-^k\le e^c<L$. Use the interval $[0,\lceil k\log(z_+)/H\rceil]$. Its normalized expanding coordinate lies in $[\beta^{-1},1]$, its contracting coordinate in $[1,e^c]$, and all its neutral readings have modulus at most one. Its length tends to infinity already at $k=1$, so the interior lemma represents every one of these powers for large $j$. Conversely ordinariness requires $k<\log L/\log(1+\beta^{-j})$. Thus the length of the initial run of ordinary powers for these two-bit words is asymptotic to $(\log L)\beta^j$. Bounded gaps allow $j=w-O_\beta(1)$ with $j<w$ for every sufficiently large $w$. Consequently

```math
        c_\beta\beta^w\le K_w\le A_\beta(w+1)\beta^w,\qquad
        \lim_{w\to\infty}\frac{\log K_w}{w}=\log\beta .
```

The same limit holds for the longest initial run among unstable words. At the double-logarithmic prime widths above, the norm bound transfers every membership check throughout this run, using the output width $\lceil k(w+C)\rceil$. A stable word could fail for a bounded number of small exponents, uniformly at the fixed source, so these do not affect the exponential rate.

## Measuring the exponent using only a prime and a multiplier

There is a version whose parameters do not use the degree, polynomial, or real root. Fix $0<\epsilon<1$ and put $w=\lfloor(1-\epsilon)\log_2\log p\rfloor$. For each $u\in S_w(x)$ record the **first** integer $1\le k\le 2^w$ for which $u^k\notin S_{2wk}(x)$, if such a failure occurs. Let $R(p,x)$ be the largest recorded integer, or zero if there are none. For each fixed Salem number in the stated range, along all primes at which its minimal polynomial has a root, for every choice of these roots $x$,

```math
                \lim_{p\to\infty}\frac{\log R(p,x)}{w}=\log\beta .
```

Indeed $2^w w=o(\log p)$, so the norm bound transfers every test in the finite experiment at once, with $N=2wk$, for all large reducing primes. If a native power is ordinary in any width, positivity bounds the greatest exponent of a representing word by $k\log(z_+)/H<k(w+\log L/H)$, so this output width includes it. The case $z=0$ passes directly. For large $w$ the cap $2^w$ exceeds $A_\beta(w+1)\beta^w+2$. Every unstable word therefore has a recorded first failure. A stable word with a first failure has it at a bounded exponent by the uniform product argument. The upper bound on $K_w$ and the two-bit lower bound on consecutive successes now give the limit. The lower bound also guarantees $R>0$ eventually.

This recovers the growth exponent from modular membership queries alone on this family. At $x=2$, for example, the ordinary integer binary expansion gives $u^k\in S_{2wk}(2)$ for every tested input, so $R(p,2)=0$ although all the width-$`w`$ words have distinct sums for large $p$. A uniform finite-group argument would have to accommodate such fast-growing inputs as well as the fixed Salem families.

## The fraction of two-term inputs that pass

Keep $1<\lambda\le2$ fixed and write $k_j=\lceil\lambda^j\rceil$. Along the same primes and roots as in the preceding section, the statistic

```math
 \frac{1}{w-1}\#\{1\le j\lt w:(1+x^j)^{k_j}\in S_{2wk_j}(x)\}
 \longrightarrow
 \begin{cases}
  3^{-s},&1<\lambda\le\beta,
  \\ 0,&\beta<\lambda\le2 .
 \end{cases}
```

The norm bound transfers all these tests simultaneously since $k_j\le 2^w$ and $w2^w=o(\log p)$. For the lift $z=1+\beta^j$ the necessary real-embedding bound is $(1+\beta^{-j})^{k_j}<L$. If $\lambda>\beta$, its left side tends to infinity with $j$, so only a bounded initial list can pass. If $\lambda\le\beta$ its upper limit is at most $e$, which is strictly smaller than $L$ throughout $1<\beta<\sqrt2$. Hence these contracting readings remain in a compact subinterval of $(0,L)$ for all sufficiently large $j$, including the endpoint $\lambda=\beta$.

Suppose all $|1+\zeta_i^j|<1$. The normalized expanding reading of $z^{k_j}$ lies in $[\beta^{-1},1]$ on the interval $[0,\lceil k_j\log(1+\beta^j)/H\rceil]$, its neutral readings are bounded, and the interval length grows with $j$. The interior lemma supplies the word. Its width is at most $2wk_j$ for all sufficiently large $w$ and $j<w$. Conversely, if some $|1+\zeta_i^j|\ge1+\delta$ for fixed $\delta>0$, its modulus raised to $k_j$ eventually exceeds $1+k_j(j+C_\beta)$, the largest possible neutral magnitude for any positive representation by the real-span bound. Such $j$ fail.

On the unit circle the arc $|1+\zeta|<1$ has normalized length $1/3$. Equidistribution on the product torus gives frequency $3^{-s}$ for simultaneous success on these open arcs. The possible extra indices lie in the difference between the product of the arcs $|1+\zeta|<1+\delta$ and the product of the original arcs, up to a bounded prefix. Its Haar measure tends to zero with $\delta$. This proves the limit. Thus the last value of $\lambda$ with a positive limiting fraction gives $\beta$, and that fraction gives $s=(d-2)/2$.

## Four terms recover the full limiting fraction

The exponentially small factor $3^{-s}$ can be removed by giving each input a choice among four-term words. This also gives a test with limiting output zero or one for every fixed source in the stated range.

Take $w=\lfloor\tfrac12\log_2\log p\rfloor$ and $t=\lfloor\log_{16}w\rfloor$. For each $1\le j<w$ and each $m=16^\ell$ with $1\le\ell\le t$, form

```math
 u_{j,m}=(1+x^j)(1+x^{mj})
        =1+x^j+x^{mj}+x^{(m+1)j}.
```

Record one success at $j$ if at least one such $u_{j,m}^{k_j}$ belongs to $`S_{\,2w(m+1)k_j}(x)`$, with $k_j=\lceil\lambda^j\rceil$ as before. The fraction of successful indices tends to **one** for $1<\lambda\le\beta$ and to **zero** for $\beta<\lambda\le2$. The menu and all the output widths are specified by $p,\lambda$ alone.

The four input positions are distinct. The largest output width is $O(w^2 2^w)$, which is $o(\log p)$, and the ordinary inputs have width at most $w(w+1)$. For this fixed field the logarithm of the transfer norm bound is $O_\beta(w^2 2^w)$, uniformly in the menu. The contracting reading at $\beta^{-1}$ of the native input to the $`k_j`$th power is

```math
          [(1+\beta^{-j})(1+\beta^{-mj})]^{k_j}.
```

For $\lambda>\beta$ it tends to infinity uniformly in $m$, so all large $j$ fail. For $\lambda\le\beta$ its upper limit is at most $e$ uniformly in $m\ge2$, since $k_j\beta^{-mj}\to0$. Take angles $\theta_i$ with $\zeta_i^j=e^{2\pi i\theta_i}$. If the fractional part of $16^\ell\theta_i$ lies in $[7/16,9/16)$ for every $i$, then

```math
 |(1+\zeta_i^j)(1+\zeta_i^{mj})|\le 4\sin(\pi/16)<1 .
```

All neutral readings are then bounded under powering. The interval starting at zero with upper end $\lceil k_j\log[(1+\beta^j)(1+\beta^{mj})]/H\rceil$ puts both normalized real readings inside a fixed compact subinterval of $(0,L)$. Its width fits in $2w(m+1)k_j$ for all large $j<w$. The interior lemma therefore supplies an ordinary output.

Under uniform torus measure, each of the indicated events has probability $8^{-s}$. For different $\ell$ they are independent: in each angle the event selects two of the sixteen possible digits at position $\ell+1$ in base sixteen, and distinct digit positions are independent. For every fixed $r$, equidistribution of the phases shows that the lower limiting fraction of successful $j$ using just the first $r$ choices is at least $1-(1-8^{-s})^r$. Their boundaries have measure zero. The growing menu eventually includes those choices for every fixed $r$. Let $r$ tend to infinity to obtain the claimed limit. This last argument takes $p\to\infty$ at fixed $\beta$. Its finite-menu estimate displays explicitly where the degree enters.

There is also a deterministic version using a single input index and a larger finite menu. Put $j=\lfloor\sqrt{\log\log p}/2\rfloor$, $M=\lfloor e^{j^2}\rfloor$, and $k=\lceil\lambda^j\rceil$. Ask whether **any** integer $2\le m\le M$ satisfies

```math
       [(1+x^j)(1+x^{mj})]^k\in S_{2j(m+1)k}(x).
```

For every sufficiently large reducing prime the answer is yes if $\lambda\le\beta$ and no if $\lambda>\beta$. Here sufficiently large depends on the fixed $\beta,\lambda$. Indeed $jM2^j=o(\log p)$ transfers the full menu. For $\lambda>\beta$ the contracting obstruction applies to all $m$.

For $\lambda\le\beta$, take a fixed open box in the torus on which every $|1+e^{2\pi i\theta_i}|<1/2$. Its indicator has a finite trigonometric polynomial minorant with positive mean, by uniformly approximating a continuous bump supported inside and subtracting the approximation error. For each of its finitely many nonzero integer frequencies $h$, the number $\eta_h=\prod_i\zeta_i^{h_i}$ is a nontorsion algebraic unit. In the fixed splitting field the norm of $1-\eta_h^j$ is a nonzero integer, and its other conjugates are bounded by $\exp(O_{\beta,h}(j))$. Hence $|1-\eta_h^j|\ge e^{-C_{\beta,h}j}$ for a fixed constant. Averaging the character $(\eta_h^j)^m$ over $2\le m\le M$ has magnitude at most $2e^{C_{\beta,h}j}/(M-1)=o(1)$. The minorant then has positive average. At least one $m$ puts all the phases $\zeta_i^{mj}$ in the box, so the four-term input contracts at every neutral embedding. The interval construction gives its ordinary output. The test removes the averaging in $j$ while retaining source-dependent onset.

Across the whole prime field this deterministic test accepts at most $p^{o(1)}$ multipliers, for every large prime, with no algebraic-source hypothesis. To see this, put $N=2j(M+1)k=o(\log p)$. Each acceptance gives a root of a polynomial

```math
          [(1+X^j)(1+X^{mj})]^k-G(X)
```

for some menu choice and an ordinary binary polynomial $G$ of width at most $N$. Its coefficient at $X^j$ equals $k$ or $k-1$, both nonzero modulo $p$ for large $p$. Its degree is at most $N$. The root bound over a field and a union bound over the choices give at most $MN2^N=p^{o(1)}$ accepting residues. On the specified Salem reductions the preceding test determines exactly when their roots belong to this set.

## Sampling subsets with fair bits

Distinct sums can have many representations. If each subset of $[0,n-1]$ is equally likely, its probability of giving a nonmonomial endpoint with infinitely many ordinary powers is asymptotic to

```math
 p_\beta(4/n)^s,\qquad
 p_\beta=\Pr\!\left\{\sum_{j=0}^\infty B_j\beta^{-j}<1\right\},
```

where the $B_j$ are independent fair bits. In particular $p_\beta>0$, as seen by fixing a sufficiently long initial string of zeros.

For a proof, let $v_j$ list the real and imaginary parts of the $s$ neutral readings of $\beta^j$, and put $Y_n=\sum_{j<n}B_jv_j$. Its mean stays bounded by geometric summation. The conjugates and their complex conjugates are distinct, so $n^{-1}\sum_{j<n}v_jv_j^{\mathsf T}\to I/2$. Its covariance divided by $n$ tends to $I/8$. The characteristic function at frequency $t$ with Fourier convention $2\pi$ has modulus $\prod_{j<n}|\cos(\pi\langle t,v_j\rangle)|$. This is bounded by $\exp(-c_\beta n|t|^2)$ on a fixed neighborhood of zero for large $n$.

On every compact frequency annulus the bound improves to $\exp(-c n)$ with $c>0$ depending on the annulus. Indeed the average of $\sin^2(\pi\langle t,v_j\rangle)$ converges uniformly there to its Haar mean on the closure of the orbit of the vector of neutral conjugates. This follows from equidistribution of a cyclic rotation on its closure and equicontinuity in $t$. If the mean vanishes then every $\langle t,v_j\rangle$ is an integer. This bounded sequence satisfies the monic recurrence $P$, so its successive $d$-tuples take only finitely many values and it is eventually periodic. A sum of exponentials at the distinct, nontorsion neutral conjugates can be eventually periodic only if every coefficient vanishes, by subtracting the period shift and using a Vandermonde matrix. This forces $t=0$.

At frequencies $t/\sqrt n$ the characteristic functions converge to $\exp(-\pi^2|t|^2/4)$, by Taylor expansion using the bounded summands and the covariance limit. Fourier inversion now gives $n^s\mathbb E f(Y_n)\to(4/\pi)^s\int f$ for Schwartz functions of compact Fourier support. The scaled measures give uniformly bounded mass to each unit cube, by translating a nonnegative Schwartz function of compact Fourier support which is at least one there and integrating the absolute characteristic-function bounds. Such a majorant is obtained by squaring and rescaling a band-limited Schwartz function nonzero at the origin. Fourier truncation approximates each smooth compactly supported test in Schwartz seminorms, so summing its error over these cubes extends the limit to such tests. Approximation from inside and outside gives the limit for every bounded Jordan window. This proof still applies after deleting any fixed number of initial terms and translating by a fixed vector.

Condition on the first $m$ bits. Their contracting sum brackets the complete contracting reading with error at most $L\beta^{-m}$. Conditional on this prefix the neutral window is a fixed translate of a product of unit disks and its volume is $\pi^s$. Apply the local limit with $m$ fixed, then let $m\to\infty$. The infinite contracting sum has no atom at one. Indeed for any fixed tail, the prefix subsets achieving one specified value form an antichain by strict positivity, so their probability is at most $2^{-m}\binom m{\lfloor m/2\rfloor}$. This gives the displayed constant. Zero and monomials occur only for the empty word and the one-bit words by the real product bound. The same argument sandwiches the enlarged windows of the preceding modular test, giving the same fair-bit asymptotic in its larger-width regime.

The size of the contracting factor alone has an elementary estimate as $H=\log\beta$ decreases to zero, valid for every real $\beta>1$. For $\ell=\log(1/H)/H$ it satisfies $\log p_\beta\sim-(\log 2)\ell$. Indeed, setting the first $\lceil\log(2L)/H\rceil\sim\ell$ bits to zero makes the whole sum less than one. Conversely each of the first $m=\lfloor(1-\epsilon)\ell\rfloor$ terms, when present, weighs at least $H^{1-\epsilon}$. At most $H^{-1+\epsilon}=o(m)$ can be present. Those initial patterns have total probability $\exp(-m\log2+o(m))$ by the binomial bound. Let $\epsilon$ tend to zero. The fair-bit asymptotic above takes the width limit at fixed $\beta$.

## An exact example in Lehmer's field

Take $P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. The six consecutive bits $z=\beta^9+\beta^{10}+\cdots+\beta^{14}$ give a Pisot unit. The resultant of $P(X)$ and $t-\sum_{j=9}^{14}X^j$ equals

```math
 Q(t)=t^{10}-42t^9+68t^8-20t^7-21t^6-8t^5+38t^4-16t^3-6t^2+4t+1 .
```

For the polynomial $(1-u)^{10}Q((1+u)/(1-u))$ the Routh table has first-column signs $+,+,+,+,+,-,-,-,-,-,-$, with no zero pivots. Thus exactly one root counted with multiplicity lies in the exterior of the unit disk. Here $Q(-1)\ne0$ and the table has no row of zeros. The real reading $z>1$ accounts for that root, so $z$ is a Pisot generator. Its norm is one. PARI/GP gives order index one in the maximal order, discriminant $1332031009$, and certified class number and narrow class number both one. Thus **every prescribed finite product of prime ideals in this field**, including each individual reducing prime ideal, has an ordinary binary generator with all positive powers ordinary. The exact checks can be reproduced with the following GP commands.

~~~
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
b=bnfinit(P,1);
[poldisc(P),b.disc,b.index,b.no,bnfnarrow(b)[1],bnfcertify(b)]
z=Mod(sum(j=9,14,x^j),P);
[norm(z),charpoly(z,'y)]
z^2 == Mod(x+x^16+x^36+x^44,P)
~~~

In particular the square of this six-bit unit uses just four bits, at positions $1,16,36,44$. Reducing either side in the power basis gives the integer vector $(-56,-103,-87,-18,40,90,132,168,142,65)$.

For an explicit prime divisor, the three bits at positions $1,49,50$ already generate the prime ideal $(59,\beta+5)$. Their absolute resultant with $P$ is $59$, and the monic gcd over $\mathbb F_{59}$ is $X+5$. At the marked root $54$ their readings are $54,43,21$, summing to $118=2\cdot59$. For this word's characteristic polynomial the same transformed Routh table has nine positive pivots followed by two negative ones, and its value at $-1$ is $169$. Hence this three-bit generator is Pisot and its sufficiently large powers all have ordinary representations. The generator theorem also produces a representative of the same ideal whose powers are ordinary starting at the first power.

The width per unit of logarithmic norm is $1/H$ throughout. Exact control of the prime divisors and of all sufficiently large powers therefore leaves open whether the exponential growth rate of the original binary subset sums has an absolute positive lower bound as the source varies.
