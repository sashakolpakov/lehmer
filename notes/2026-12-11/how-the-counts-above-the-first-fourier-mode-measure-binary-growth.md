# How the counts above the first Fourier mode measure binary growth

Put $`Q=\ln p`$, $`n=\lfloor\log_2 p\rfloor`$, and let $`y\in\mathbb F_p^\times`$ have order greater than $`p^{1/3}`$. For the additive Cayley graph on the signed powers through width $`j`$, use the lazy Laplacian energies and their counting function

```math
 E_j(a)=j^{-1}\sum_{i\lt j}\sin^2(\pi a y^i/p),\qquad
 N_j(s)=\#\{a\in\mathbb F_p:E_j(a)\le s\}.
```

The first nonzero energy at width $`n`$ is $`\lambda_*`$. Write $`T=\tfrac12\ln(1/\lambda_*)`$. There are absolute constants $`A,C`$ such that, for every sufficiently large eligible prime and mark with $`T\ge A\ln n`$, one marked irreducible nontorsion unit polynomial $`P`$, of degree $`d`$ and log Mahler measure $`0<H<\ln2`$, satisfies

```math
 dT=Q-nH+O(d\ln n),\qquad
 \left|\ln N_j(e^{-2t})-[Q-jH-dt]_+\right|\le C d\ln n                 \tag{1}
```

simultaneously for $`\lfloor n/2\rfloor\le j\le n`$ and real $`t\ge A\ln n`$. Here $`[v]_+=\max(v,0)`$ and $`d\ll Q/T`$. The ordinary binary partitions at $`y`$ and at a complex root of $`P`$ agree on the full width $`n`$. All logarithms in the counting estimates are natural.

In particular for fixed $`0<\theta<1`$ with $`\theta T\ge A\ln n`$,

```math
 \ln N_n(\lambda_*^\theta)=(1-\theta)(Q-nH)+O(d\ln n).                \tag{2}
```

In the whole intermediate regime $`\ln n=o(T)`$ and $`T=o(Q)`$, a count at the square root of the first nonzero energy estimates $`H`$ by $`(Q-2\ln N_n(\sqrt{\lambda_*}))/n`$, with error $`O(\ln n/T)`$. For two fixed interior exponents $`\theta_1<\theta_2`$, the ratio of their counts, smaller divided by larger, is $`\exp(-d(\theta_2-\theta_1)T+O(d\ln n))`$. The intervening annulus therefore contains a fraction tending to one of the larger count. Earlier results treat a fixed source, sources already known to have small measure and controlled degree, or a prescribed narrow arc at scale $`e^{-\sqrt Q}`$. [Fixed-source spectral count](../../solved-conjectures/research/lehmer-mahler-measure/how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md) · [Changing sources with small measure](../../solved-conjectures/research/lehmer-mahler-measure/how-many-characters-stay-close-to-one-along-geometric-powers.md) · [Narrow-arc recurrence](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md)

## Two comparisons with finite digit boxes

Write $`B_{j,L}=L(S_j-S_j)`$ for the image of the integer box $`[-L,L]^j`$, where $`S_j`$ is the ordinary binary support. For absolute $`c_0,C_0>0`$, at $`t\ge A\ln n`$,

```math
 \frac{p}{2|B_{j,\lceil C_0e^t\rceil}|}\le N_j(e^{-2t})
 \le \frac{2p}{|B_{j,\lfloor c_0e^t/j\rfloor}|}.                     \tag{3}
```

For the lower bound use independent digits supported on $`[-L,L]`$ whose masses are proportional to the squares of the first Dirichlet sine vector. Push their sum to the field and let $`f`$ be the square root of its probability law. Translation of one digit has affinity $`\cos(\pi/(2L+2))`$, and pushing forward increases the affinity. Consequently the normalized lazy Dirichlet energy of $`f`$ is at most $`(1-\cos(\pi/(2L+2)))/2`$. For $`L=\lceil C_0 e^t\rceil`$ this places at least half of its unit Fourier mass below energy $`e^{-2t}`$. Each character receives at most $`|B_{j,L}|/p`$ by Cauchy–Schwarz. [Sine-digit Fourier test](../../solved-conjectures/research/lehmer-mahler-measure/the-spectral-gap-and-the-height-of-all-additive-relations.md#how-many-almost-invariant-characters-a-small-binary-set-forces)

For the other bound let $`z_i`$ be the centered representative of $`a y^i/p`$ modulo one. If $`E_j(a)\le e^{-2t}`$ then $`\sum|z_i|\le j e^{-t}/2`$, using $`|\sin(\pi z)|\ge2|z|`$. At every element of $`B_{j,\lfloor c_0e^t/j\rfloor}`$ this character has angle within $`c_0/2`$ turns of zero. Choose $`c_0\le1/4`$. The Fourier transform of the uniform ball probability has squared modulus at least one half on these characters. Parseval proves (3).

## One source over all the widths and thresholds

Let $`D_n`$ be the diameter for the signed powers. The spectral diameter bounds give $`\ln D_n=T+O(\ln n)`$. The finite diameter inverse at $`w=\ln(D_n/(2A_0 n))`$, $`A_0=2\sqrt{\mathrm e}/\pi`$, gives a primitive marked polynomial $`F`$ and a positive integer $`k\le Q/w`$ with $`\deg F\le k`$ and $`(n-2k)\ln M(F)+wk<Q`$. Here $`w>3\ln2`$ and $`Q<(n+1)\ln2`$, so $`M(F)<2`$. Remove any initial monomial and take a marked irreducible factor $`P`$. Its end coefficients have absolute value one and high order excludes cyclotomic labels. For its degree $`d\le k`$ and log measure $`H`$,

```math
 d\ln D_n\le Q-nH+O(d\ln n).
```

The reverse inequality follows from $`p\le(1+2D_n e^{(n-1)H/d})^d`$, by covering the native total-cost ball in embedding coordinates. This gives the first part of (1). Any signed word $`W`$ of width $`n`$ has $`|\mathop{\mathrm{Res}}(P,W)|\le n^d e^{nH}<p`$ because $`w-2H>\ln n`$. Thus $`W(y)=0`$ implies $`P\mid W`$, and reduction proves the converse. [Finite diameter inverse and total-cost count](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md) · [Diameter and the first Fourier minimum](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#the-same-optimal-exponent-for-the-first-laplacian-eigenvalue)

At the larger radius in (3), the native embedding box gives $`\ln|B_{j,L}|\le jH+d\ln(C_1 jL)`$ for an absolute $`C_1`$. Together with the trivial character this gives the required lower bound on $`\ln N_j`$. For the upper bound, apply the finite growing-alphabet estimate to the smaller radius of (3). Its alphabet parameter is $`J=2\lfloor c_0e^t/j\rfloor`$, its Gaussian tail parameter is $`2\ln n`$, and its slope cutoff is $`w'=\ln J-\ln(2\ln n)-O(1)=t-O(\ln n)`$. If $`J\ge p-1`$ the box is full already. Otherwise the estimate gives either $`\ln |B_{j,J/2}|\ge Q-O(1)`$ or a marked primitive irreducible factor $`P'`$ of degree $`d'\le Q/w'`$ and log measure $`H'<Q/j`$ satisfying

```math
  \ln |B_{j,J/2}|\ge jH'+d'(t-O(\ln n))-O(1).
```

These constants are uniform for the indicated widths. In the prefix proof the only width bounds needed here are $`w'>2Q/j`$ and $`2H'<2Q/j=O(1)`$. The Gaussian tail loss is $`8j e^{-2\ln n}\le 8/n`$. This also covers the floor in the natural width. [Finite growing-alphabet bound, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

For sufficiently large absolute $`A`$, the degrees of $`P,P'`$ sum to less than $`Q/(2\ln n)`$. Distinct factors would give a squarefree product $`G`$ of degree $`b`$ with $`1\le|\mathop{\mathrm{disc}}G|\le b^b M(G)^{2b-2}<p`$, using bounded measure and the Vandermonde determinant. Its reduction has a repeated root at $`y`$, a contradiction. This identifies $`P'=P`$ whenever the polynomial alternative occurs. In the other alternative (3) gives $`\ln N_j=O(1)`$. Combining the bounds proves (1), including the positive part and the uniformity in the two parameters.

## Independent directions among the smallest modes

At width $`n`$ the centered phase vectors are representatives of the lattice $`\Lambda=\mathbb Z^n+\mathbb Z(1,y,\ldots,y^{n-1})/p`$ modulo $`\mathbb Z^n`$. Write $`K(s)=|\Lambda\cap sB_2^n|`$ and $`r(s)=\dim_{\mathbb R}\mathop{\mathrm{span}}(\Lambda\cap sB_2^n)`$. For $`s=\sqrt n\,e^{-t}<1/2`$, the elementary sine inequalities sandwich $`K(s)`$ between the energy counts at constant multiples of $`e^{-2t}`$. Each lattice point in this Euclidean ball is already a distinct centered representative. In particular

```math
 \ln K(\sqrt n\,e^{-t})=[d(T-t)]_+ +O(d\ln n)                         \tag{4}
```

when $`t\ge A\ln n+2`$. For $`0<s<R`$ one has

```math
 \left\lfloor\frac{R}{(r(s)+1)s}\right\rfloor^{r(s)}
       \le\frac{K(R)}{K(s)}
       \le \left\lceil\frac{2R}{s}\right\rceil^{r(R)}.                  \tag{5}
```

For the upper bound reduce modulo $`q=\lceil2R/s\rceil`$ in the rank-$`r(R)`$ lattice cut out by the span at radius $`R`$. In each residue class subtract a representative and divide by $`q`$ to inject into the smaller ball. For the lower bound take $`r=r(s)>0`$ independent points in the smaller ball and form their binary cube $`C`$, of radius at most $`rs`$. Write $`E=\Lambda\cap sB_2^n`$. For integer $`u\ge1`$, adding $`u`$ copies of $`E`$ and $`u-1`$ copies of $`C`$ gives at least $`u^r|E|`$ points by iterating the discrete Brunn–Minkowski bound with one free basis cube. The whole sum has radius at most $`u(r+1)s`$. The lower bound is trivial for a zero floor or rank zero, using the value one in dimension zero. [Brunn–Minkowski with a free basis cube, (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md)

If $`\ln n=o(T)`$ and $`0<\theta<1`$ is fixed, (4)–(5) imply

```math
 r(\sqrt n\,e^{-\theta T})=d\big(1+O_\theta(\ln n/T)\big).             \tag{6}
```

For the lower bound use the upper inequality of (5), comparing thresholds $`\theta T`$ and $`T`$. For the upper bound use its lower inequality, comparing thresholds $`\theta T/2`$ and $`\theta T`$. The factor $`r+1\le n+1`$ costs $`O(\ln n)`$ in the log radius. The same estimates for the inclusion of energy sublevel sets give (6) for their real span. More precisely, whenever $`\ln n=o(v)`$ and $`v=o(T)`$, at least $`d(1-O(\ln n/v))`$ independent centered modes have energy at most $`\lambda_* e^{2v}`$. Apply the upper bound of (5) at thresholds $`T-v+O(1)`$ and $`T+O(1)`$. This controls the successive minima even when $`T=o(\sqrt Q)`$.

## The prime-cycle binary count

When $`n=2m`$, let $`\Gamma_m(s)=\{a:E_m(a)\le s\}`$. At $`s=\lambda_*^\theta`$ in the range of (2),

```math
 \ln\frac{|\Gamma_m(s)|}
 {|\Gamma_m(s)\cap y^{-m}\Gamma_m(s)|}=mH+O(d\ln n).
```

Indeed $`E_n(a)=(E_m(a)+E_m(ay^m))/2`$, so the intersection lies between the width-$`n`$ sublevel sets of energies $`s/2`$ and $`s`$. Apply (1) at both widths. Once $`\ln n=o(T)`$, the estimate for $`H`$ in (2) also bounds the original binary rate $`h=n^{-1}\ln|S_n|\ge I(H)`$, where $`I`$ is the finite binary atom bound with $`I(u)/u\to1`$ at zero. Thus any sequence in this regime with $`h\to0`$ must satisfy $`N_n(\lambda_*^\theta)=p^{1-\theta+o(1)}`$. A fixed positive saving below this exponent would exclude these sequences. [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For fixed $`\theta\in(0,1)`$, let $`H_*`$ be the infimum of the positive log Mahler measures of algebraic units. The supremum of $`\eta\ge0`$ for which some fixed $`A_1`$ gives, at all sufficiently large eligible primes and marks,

```math
 \lambda_*\le n^{-A_1}\quad\Longrightarrow\quad
 N_n(\lambda_*^\theta)\le p^{1-\theta-\eta}
```

is $`(1-\theta)H_*/\ln2`$, taking zero as the lower endpoint of the possible savings if no positive one exists. Each strictly smaller positive saving follows from (2) by taking $`A_1`$ large, since $`d\ln n\ll Q/A_1`$. Conversely, for any fixed nontorsion unit of log measure $`H<\ln2`$, a positive density of split primes gives high-order reductions with $`dT=Q-nH+O_P(\ln n)`$. These reductions qualify at every fixed polynomial threshold. Their exponent in (2) tends to $`(1-\theta)(1-H/\ln2)`$. Taking measures approaching $`H_*`$ proves sharpness, also after deleting any density-zero set of primes. At $`\theta=1/2`$ the outstanding gap asks for a uniform positive saving below $`p^{1/2}`$ in a single spectral count. [Fixed-source diameter and spectral realization](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md)
