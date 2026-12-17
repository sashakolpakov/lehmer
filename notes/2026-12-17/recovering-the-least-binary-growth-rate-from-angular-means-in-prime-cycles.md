# Recovering the least binary growth rate from angular means in prime cycles

Let $`Y_j(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{j-1}`$ at a prime $`p`$. The following observable uses only the short ordinary counts at this same multiplier. Put

~~~math
 n=\lceil\log_2p\rceil,\qquad
 J=\left\lfloor\frac{n}{4\ln n}\right\rfloor,\qquad
 r=\exp\!\left(-\frac{32(\ln n)^2}{n}\right).
~~~

At each $`0\le t\le\ln2`$ keep the indices $`1\le j\le J`$ prime to three with $`Y_j(x)\ge e^{tj}`$. Let $`L_x(t)`$ be the mean cosine of the argument of the resulting product on the circle of radius $`r`$,

~~~math
 X_{x,t}(q)=q^{-1}\prod_{j\ {\rm kept}}(1-q^j)^{12},\qquad
 L_x(t)=\int_0^1 \frac{\Re X_{x,t}(r e^{2\pi i a})}
                         {|X_{x,t}(r e^{2\pi i a})|}\,da .
~~~

The full-prefix value $`L_0=L_x(0)`$ is independent of $`x`$. It tends to a strictly negative absolute constant. For all sufficiently large $`p`$ define

~~~math
 W_{p,x}=\int_0^{\ln2}
       \min\{1,\max\{0,L_x(t)/L_0\}\}\,dt .
~~~

The threshold integrand is constant between the finitely many values $`(\ln Y_j(x))/j`$. For a nontorsion algebraic unit $`\beta`$ let $`h_\beta=\lim_{j\to\infty}(\ln Y_j(\beta))/j`$ and $`h_*=\inf_\beta h_\beta`$.

**Theorem.** At every sufficiently large prime and every multiplier of order at least $`n`$,

~~~math
 W_{p,x}\ge\max\left\{h_*,
                \frac{\ln Y_n(x)}{n+J}\right\}.
~~~

At every sufficiently large degree-one reduction $`x`$ of any fixed nontorsion unit $`\beta`$ of degree $`d`$, there is also the quantitative estimate

~~~math
                 0\le W_{p,x}-h_\beta
                     \ll d\,\frac{(\ln n)^2}{\sqrt n}.
~~~

The implied constant is absolute and the onset can depend on the unit. In particular the liminf, over primes, of the minimum of $`W_{p,x}`$ over eligible multipliers equals $`h_*`$. For each $`\epsilon>0`$, a positive proportion of primes in **every** sufficiently large dyad admit an eligible mark with $`W_{p,x}<h_*+\epsilon`$. Consequently a fixed positive lower bound for this angular integral at all eligible marks on a density-one set of primes is equivalent to exponential ordinary growth in the finite-field formulation. A positive lower bound uniform in the prime remains open. [Binary growth infimum and the finite-field minimum](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy) · [Breuillard and Varjú, Theorems 1 and 4](https://arxiv.org/pdf/1810.13363)

## The two angular estimates

For the full infinite product on the indices prime to three, the mean cosine tends to $`-\kappa<0`$. The product is $`(\eta(z)/\eta(3z))^{12}`$ with $`q=e^{2\pi iz}`$. Its order-three elliptic point gives greater hyperbolic area to the left half-plane, including after weighting by the absolute cosine. For the tail beyond $`J`$, the absolute change of angle after choosing the logarithms vanishing at the origin is bounded by

~~~math
 12\sum_{j>J}-\ln(1-r^j)
     \le\frac{12r^{J+1}}{(1-r)(1-r^{J+1})}=o(1).
~~~

Here $`r^{J+1}\le n^{-8}`$. Thus $`L_0\to-\kappa`$. For any finite selection of indices at most $`K`$, with $`D=6\sum_{j\ {\rm kept}}j`$, the mean obeys $`|L_x(t)|\le1-r^{2D}\le2D(1-r)`$ when the selection is nonempty. This is the coefficient bound for the finite Blaschke product with value $`r^D`$ at zero. The empty selection gives zero directly. In particular $`|L_x(t)|\ll K^2(1-r)`$ whenever $`K\ge1`$. [Modular bias and finite-product inequality](a-half-plane-bias-for-the-level-three-threshold-product.md)

## Bounds at the observed prime

Concatenation and padding by zero give $`Y_n(x)\le Y_j(x)^{\lceil n/j\rceil}`$. For all $`j\le J`$, the short rate is therefore at least $`(\ln Y_n(x))/(n+J)`$. Up to this threshold the integrand is exactly one.

The full partition at width $`J`$ also occurs at a nontorsion algebraic unit. Indeed $`J^{J-1}<p`$ eventually. Writing $`o`$ for the order of $`x`$, one has $`\varphi(o)\ge o/(1+\log_2 o)>J`$ for $`o\ge n`$ eventually. The totient inequality follows by bounding the $`i`$th smallest distinct prime divisor below by $`i+1`$. The integral relation matrix of the width-$`J`$ signed differences then has the same rank over the rationals and modulo $`p`$, and the order bound excludes cyclotomic factors. The resulting native unit matches all equalities simultaneously, including the shorter widths by padding. In the collision-free case one can take $`1+\sqrt2`$. Since each native rate is at least $`h_*`$ at every width by subadditivity, all thresholds up to $`h_*`$ also give integrand one. [Partition transfer and its cyclotomic exclusion](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

For a fixed source $`\beta`$ of log measure $`H`$, each nonzero native difference at width $`J`$ has absolute norm at most $`J^d e^{(J-1)H}<p`$ eventually. Thus every reduction preserves the full prefix. In particular $`W_{p,x}\ge h_\beta`$. The native packing estimate gives $`\ln Y_j(x)\le j h_\beta+d\ln(8j)`$. For $`t=h_\beta+v`$ with $`v>0`$, every selected index consequently satisfies $`j\le d\ln(8J)/v`$. The finite-product inequality and $`|L_0|\ge\kappa/2`$ bound the integrand by $`\min(1,A^2/v^2)`$, with $`A=C d\ln(8J)\sqrt{1-r}`$ and $`C`$ absolute. Integration over $`v>0`$ costs at most $`2A`$. This proves the claimed error. [Uniform native packing estimate, equation (5)](the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#the-native-support-and-its-rate)

Fix $`\beta`$ with $`h_\beta<h_*+\epsilon/2`$. The prime ideal theorem gives $`(1+o_\beta(1))X/\ln X`$ degree-one prime ideals in $`(X,2X]`$. Those reducing $`\beta`$ to order below $`\lceil\log_2(2X)\rceil`$ divide a product of $`\beta^j-1`$ through that index. Its log absolute norm is $`O_\beta((\ln X)^2)`$, by the bound $`2^d e^{jH}`$ on each factor's norm. Each rational prime accounts for at most $`d`$ ideals. The resulting positive proportion and the fixed-source estimate give the liminf and density assertions. [Prime ideal theorem in dyads](https://arxiv.org/pdf/1803.02823#page=2)

## Two multipliers with identical prefixes at the same prime and order

There is a limitation on a pointwise converse. Fix a nontorsion unit $`\beta`$ with $`H=\ln M(\beta)<t<(\ln2)/2`$. There is a constant $`\delta>0`$ such that on a positive proportion of primes in infinitely many dyads there are **two squares of the very same order** $`o>\sqrt p`$, called $`x,y`$, for which

~~~math
 \begin{aligned}
 Y_j(x)&=Y_j(y)=2^j\qquad (1\le j\le\delta n),
 \\ \frac{\ln Y_n(x)}n&\le t,\qquad
 \frac{\ln Y_n(y)}n\ge\frac{\ln2}{2}-O\!\left(\frac{\ln n}{n}\right).
 \end{aligned}
~~~

In particular $`W_{p,x}=W_{p,y}=\ln2`$ exactly. The degree-ten unit already allows $`t=1/5`$ unconditionally. If the measure gap fails then $`t`$ can be arbitrarily small, with a new fixed source and a possibly smaller $`\delta`$. This distinguishes recovery of the infimum from estimating every individual natural-width rate using its short prefix. [The degree-ten unit and its measure bound](the-exact-modular-approximation-error-for-the-winning-degree-partition-product.md#the-baseline-and-the-first-drop)

Let $`d=\deg\beta`$ and choose an integer $`k`$ so large that $`Y_k(\beta)\le e^{tk}`$, using $`h_\beta\le H<t`$. Choose $`0<\delta<\min(d/k,\ln2/(4\ln3))`$. For each sufficiently large prime $`b`$, take $`n=bk`$, $`X=2^{n-1}`$, and a radical $`\alpha^b=\beta`$. Its degree is $`bd`$ and its log measure is $`H`$. Indeed reducibility of $`T^b-\beta`$ over $`\mathbb Q(\beta)`$ would, by taking the norm of a root of a proper factor and applying Bézout, make $`\beta`$ a $`b`$th power in that field. This is impossible for all large primes $`b`$ by the unit theorem. Thus the first $`\lfloor\delta n\rfloor`$ sites are linearly independent over the rationals. Splitting all $`n`$ sites into $`b`$ rows modulo $`b`$ bounds $`Y_n(\alpha)`$ by $`Y_k(\beta)^b`$. [Radical degrees and the row decomposition](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md#fixing-the-integer-dyad-from-the-native-first-collision)

Work in the fixed field $`D=\mathbb Q(\sqrt\beta)`$. Degree-one ideals in $`(X,2X]`$ have total log norm $`(1+o_D(1))X`$. Removing those at which $`\beta`$ has order at most $`\sqrt{2X}`$ costs at most $`(2H+o_D(1))X`$, by summing $`\ln|N_{D/\mathbb Q}(\beta^j-1)|`$ up to that bound. Remove also $`p\equiv1\bmod b`$ at cost $`o_D(X)`$ by Brun–Titchmarsh. Now the unique $`b`$th root $`x`$ of the reduced $`\beta`$ is a square of the same order. A nonzero signed difference on the prefix has absolute norm at $`\alpha`$ with logarithm $`O_{\beta,k}(n\ln n)`$, so each of the at most $`3^{\delta n}`$ differences excludes $`O_{\beta,k}(\ln n)`$ further dyadic primes. This costs $`o(X/\ln X)`$ primes. All surviving marks have the free prefix and obey $`Y_n(x)\le Y_k(\beta)^b`$. [Order sieve and Brun–Titchmarsh estimate](the-discounted-subset-count-at-any-prescribed-intermediate-scale.md#reductions-at-a-positive-proportion-of-primes-at-every-width)

At each such prime choose $`y`$ uniformly among the $`\varphi(o)`$ elements of order $`o`$. They are all generators of the same subgroup and all are squares. At most $`n3^{\delta n}`$ of them lose prefix injectivity, by the field root bound. This is a vanishing proportion since $`\varphi(o)\ge\sqrt p/(1+\log_2p)`$. For two independent fair width-$`n`$ words the mean collision probability, averaged also over $`y`$, is at most $`2^{-n}+n/\varphi(o)`$. Identical words contribute the first term and every unequal pair contributes at most $`n`$ possible roots. For at least half the marks the collision probability is at most twice this bound. Cauchy–Schwarz gives the reciprocal lower bound for $`Y_n(y)`$. Some such mark retains the whole free prefix, proving the assertion.
