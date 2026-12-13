# Three ordinary subset counts at every reduction of a short signed relation

Let $Q=\ln p$, $n=\lceil\log_2p\rceil$, and write $Y_m(x)$ for the number of binary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Suppose a monic irreducible nontorsion unit polynomial $P$ of degree $d$ has a root $x\bmod p$. Put $H=\ln M(P)$ and let $s(\alpha)$ be the limiting log support per digit at a complex root of $P$. At every sufficiently large prime, each of the following two conditions suffices for the implication below, uniformly over the polynomials and roots:

| Upper bound for $M(P)$ | Upper bound for $d\ln(3n)/Q$ |
|---|---|
| $\sqrt{29}$ | $1/8$ |
| $\sqrt{53}$ | $1/1000$ |

If $Y_n(x)Y_{2n}(x)Y_{3n}(x)<p$, the binary word partitions at $x$ and $\alpha$ coincide through width $3n$, and

```math
 s(\alpha)<\frac{Q-3\ln2}{6n-3}<\frac{\ln2}{6},\qquad
 M(P)<2^{1/6}\exp(0.00000084)<1.122462992 .                         \tag{1}
```

In particular this gives an every-prime inverse from a signed relation of weight at most $29$ or $53$, with span $d_0$ satisfying the corresponding degree bound and $\varphi(\mathrm{ord}_p x)>d_0$. Trim the initial monomial and normalize its leading sign. Every irreducible factor marked at $x$ is a monic nontorsion unit, has degree at most $d_0$, and has measure at most the square root of the weight by Jensen's inequality and Parseval. Thus (1) holds for **every** marked factor. It also applies to a factor satisfying the table when the full relation exceeds either bound. A sequence of exceptions arising at larger degrees or heights is still possible. [The three-width threshold on density-one primes](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md#what-a-fixed-number-of-factors-would-establish)

## A finite test at a single prime

Write $B=Q-d\ln(3n)$. When $B\ge H>0$, define

```math
 t_j=\min\{jn,\lfloor B/H\rfloor\},\quad 1\le j\le3,
 \qquad I(H)=v\,\mathrm{arctanh}(v)-H,\quad v=\sqrt{1-e^{-2H}} .
```

The ordinary word partition through each $t_j$ is exactly the native partition. A nonzero native signed difference has absolute norm at most $(3n)^d\exp[(t_j-1)H]<p$. If it vanished at $x$, its norm would be divisible by $p$, since reduction at $x$ maps $\mathbb Z[\alpha]$ onto $\mathbb F_p$. The native largest-atom bound and monotonicity of the support give the entirely finite certificate

```math
                  \ln(Y_nY_{2n}Y_{3n})\ge I(H)\sum_{j=1}^3 t_j.       \tag{2}
```

The exact native counts at the three $t_j$ may replace the atom estimates. In particular the loss of the last portion of the longest window still leaves the previous intact windows in the test. [Native atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Norm bound at a marked factor](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md#finding-the-factor-from-the-observed-atom)

Put $a=\ln2$, $\eta=d\ln(3n)/Q$ and $J(H)=I(H)\sum_{j=1}^3\min(j,a/H)$. Since $Q\le na$, taking the integer parts in (2) gives

```math
              \ln(Y_nY_{2n}Y_{3n})\ge (1-\eta)(Q/a)J(H)-3I(H).       \tag{3}
```

For $H\le a/4$ the table gives $3nH<B$ for all sufficiently large $n$, so the entire three windows lift. Suppose instead $a/4\le H\le (\ln53)/2$. On the three successive intervals with endpoints $a/4,a/3,a/2,a$, lower bounds for $J(H)$ are respectively $6I(a/4)>0.927$, $5I(a/3)>0.992$ and $3I(a/2)>0.829$. These follow from monotonicity of $I$ and the minimum clipped lengths on each interval. For $H\ge a$, $J(H)/a=3I(H)/H$ decreases. Indeed $I'(H)=(1/v-v)\mathrm{arctanh}(v)$ has power series $1-\sum_{k\ge1}2v^{2k}/[(2k-1)(2k+1)]$, decreasing in $v$. At $H=(\ln29)/2$, the ratio $3I(H)/H$ exceeds $1.146$, and at $H=(\ln53)/2$ it exceeds $1.002$. These inequalities follow by substitution using $\mathrm{arctanh}\sqrt{1-1/w}=\ln(\sqrt w+\sqrt{w-1})$. In both rows the factor $(1-\eta)J(H)/a$ in (3) is uniformly greater than one on the indicated range, while the rounding loss is bounded. Hence a violation requires $H<a/4$ and full lifting.

For native counts $V_m$, submultiplicativity after sharing one digit gives $V_m\ge2\exp[(m-1)s(\alpha)]$. Multiplying at the three widths gives the first inequality of (1), including its finite margin. [Counting along the shared digit](../../solved-conjectures/research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut)

## Converting the support threshold to a measure threshold

Set $s_0=(\ln2)/6+0.00000084$, $b=e^{-s_0}$, and let $\phi$ be the standard Gaussian density, with $\phi_b(y)=\phi(y/b)/b$. We use a spacing of one and permit each source at $y$ to send mass to the two targets $y\pm h$, with $h=1/2$. The dimension-independent routing bound gives $s(\alpha)\ge s_0-\ln(1+\epsilon)$ for **every** $H\ge s_0$ if, on every translated integer lattice, every finite interval of sources of mass $\phi_b$ fits into its adjoining targets of mass $(1+\epsilon)\phi$. The same statement holds for reducible monic unit polynomials. The underlying stable-companion argument permits every fixed $h>0$, since a common rescaling of the two digits preserves all word equalities. For $H>s_0$ the compressed source density is pointwise at most $e^{H-s_0}\phi_b$ and this extra factor cancels in the volume bound. [Interval routing and comparison at a smaller log measure](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#several-consecutive-digits)

Put $X=2\pi^2 b^2$ and $Y=2\pi^2$. The absolute discrepancy between the source and target masses over their whole lattices is at most

```math
 D=2\left(\frac{e^{-X}}{1-e^{-3X}}+\frac{e^{-Y}}{1-e^{-3Y}}\right).
```

This is Poisson summation and $j^2\ge1+3(j-1)$ for $j\ge1$. An interval lying on one side of $[-h,h]$ can use its inward slots individually. On $y\ge h$, $\ln(\phi_b(y)/\phi(y-h))$ decreases and at $h$ equals $s_0-h^2/(2b^2)<0$. Reflection handles $y\le-h$. Every remaining interval contains a source in $[-h,h]$, since successive sources are spaced by one.

For such a central interval, pair omitted sources on the right with their outward slots $z=y+h$. On the left use reflection. The first omitted right source has $y\ge h$, so $z\ge1$. The difference in each omitted pair is $\phi(z)-\phi_b(z-h)$, and its log density ratio in the same order is

```math
 g(z)=\frac{(z-h)^2}{2b^2}-\frac{z^2}{2}-s_0 .
```

Write $z_0$ for the larger zero of $g$, $c=g'(z_0)$, $k=(b^{-2}-1)/2$ and $v=e^{-z_0}$. Explicitly

```math
 z_0=\frac{h+\sqrt{b^2h^2+2b^2(1-b^2)s_0}}{1-b^2}.
```

Here $g(1)<0$. Positive terms occur only at $z=z_0+w$ with $w>0$. Each is bounded by $\phi(z_0)(cw+kw^2)e^{-z_0w}$, using $1-e^{-g}\le g$ and dropping the factor $e^{-w^2/2}$. Enlarge the positive tail to start at some $0\le w<1$ on the same lattice. For the first site use the maxima of $w e^{-z_0w}$ and $w^2 e^{-z_0w}$. At sites $j+w$, $j\ge1$, both functions decrease because $z_0>2$. Summation bounds the positive part of each omitted tail by

```math
 E=\phi(z_0)\left(\frac{c}{e z_0}+\frac{4k}{e^2z_0^2}
             +\frac{cv}{(1-v)^2}+\frac{kv(1+v)}{(1-v)^3}\right).
```

Thus source mass minus target mass on the chosen interval is at most $D+2E$. If an omitted tail starts at $1\le z\le4$, convexity and $g(1),g(4)<-0.35$ yield a negative term of absolute size at least $\phi(4)(e^{0.35}-1)>0.00005$. This exceeds $D+2E$ and the interval already fits. In the remaining case the included target slots extend past both $-3$ and $3$. Their mass is greater than $0.988$. In fact the full target lattice mass is at least $1-2e^{-Y}/(1-e^{-3Y})$, and the omitted mass at either end is at most $`\phi(3)+\int_3^\infty\phi(t)\,dt\le (4/3)\phi(3)`$.

For the displayed parameters, $4.7797<z_0<4.7798$, $D<3.194\times10^{-7}$ and $E<2.470\times10^{-7}$. Consequently one may take $\epsilon=(D+2E)/0.988<8.24\times10^{-7}$. This proves $s(\alpha)>(\ln2)/6$ whenever $H\ge s_0$. At the other end, $s(\alpha)\le H$ by the embedding-lattice count. Thus a unit with $M(\alpha)<2^{1/6}$ would violate the support threshold. The two measure cutoffs differ by less than $9.43\times10^{-7}$. The existence of any unit below the lower cutoff is itself open. [Three-width reductions of a fixed unit](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md#what-a-fixed-number-of-factors-would-establish)

## The common divisor and a finite alternative without a sparse host

Suppose the product is below $p$ and $\varphi(\mathrm{ord}_p x)>n$. Set $u=\lfloor\log_2 Y_n(x)\rfloor+1$. There is a nonzero signed return $W_0$ of width $u$ by counting, since $Y_n<p^{1/3}$ and the $2^u$ prefix words belong to $S_n$. Trim its initial monomial and normalize its sign. Thus $\deg W_0\le\log_2Y_n<n/3$. Let $D$ be the monic noncyclotomic part, **with multiplicity**, of the gcd of $W_0$ and all signed returns of width $3n$ (including shorter ones by padding). At every such prime one of the following holds.

* If $D\ne1$, its log measure is $<s_0$ and its native limiting log support per digit is $<a/6$. These claims concern the entire product $D$. Indeed the native support in $\mathbb Z[T]/D$ at each of the three widths has at most $Y_{jn}$ elements: equality modulo $p$ for a pair of words implies their difference is divisible by $D$. Submultiplicativity gives $6n s(D)\le\ln(Y_nY_{2n}Y_{3n})<Q$. The same Gaussian routing bound applies to monic unit polynomials, including reducible ones. When a factor from the table is marked, it necessarily divides $D$ since all three windows lift.
* If $D=1$, there are $W_0$ and at most $K=O((\ln n)^4/(\ln\ln n)^3)$ further signed returns of width $3n$ whose common factors are all cyclotomic. For each distinct noncyclotomic factor of $W_0$ choose one return which it does not divide. If there are $k$ such factors, Jensen and the degree-uniform Dobrowolski bound give $k\ll (\ln M(W_0))(\ln n/\ln\ln n)^3\le K$. The same estimate counts multiplicities if needed. In fact a single integral combination $U$ of these returns has width at most $3n$, coefficient height at most $k^2$, and only cyclotomic common factors with $W_0$. Choose its $k$ coefficients independently from $0,\ldots,k$. For each unwanted factor at least one coefficient is effective, so its probability of dividing $U$ is at most $1/(k+1)$. Here $k\ge1$ since some factor of $W_0$ is marked and every cyclotomic factor has degree below $\varphi(\mathrm{ord}_p x)$.

In the second case, set $C=\gcd(W_0,U)$ monic. Since $C(x)\ne0$, the prime divides the nonzero integer $\mathrm{Res}(W_0/C,U/C)$. Its logarithmic absolute value is $O(n\ln(2n))$. To see this without estimating quotient coefficients, put $f=W_0$, $g=U$, $c=\deg C$. The columns $T^i f$ for $i<\deg g-c$ and $T^i g$ for $i<\deg f-c$ are the Sylvester columns of $f/C,g/C$ multiplied by $C$. Keeping the highest $\deg f+\deg g-2c$ output positions makes multiplication by the monic $C$ triangular with diagonal one. The resulting determinant is the cofactor resultant up to sign. Hadamard bounds its absolute value by $(\sqrt{3n}\max(1,k^2))^{4n}$. The same proof handles a constant cofactor. This gives an explicit nonzero resultant divisible by the prime at any violation of the second kind. Eliminating such primes requires further control of the divisors of these moving integers. [Degree-uniform Mahler estimate](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

There is also a four-word probabilistic certificate, with a slightly weaker height threshold. Draw independently, at each of the widths $n,2n,3n$, the difference of two uniformly random fair words conditioned on returning at $x$. Let $D'$ be the full noncyclotomic gcd of these three returns and the fixed $W_0$. For every fixed $b>0$,

```math
 \Pr\{I(\ln M(D'))\ge a/6+b\}\le \exp[-6nb+O(K)] .               \tag{4}
```

Indeed the product of the three conditioning probabilities is at least $(Y_nY_{2n}Y_{3n})^{-1}>1/p$ by Cauchy–Schwarz. For any fixed noncyclotomic divisor $A$ of $W_0$, the unconditioned probability of dividing all three differences is at most $e^{-6n I(\ln M(A))}$ by the native maximum-atom bound. The number of candidate divisors is at most $2^{O(K)}$ by the multiplicity count. A union bound proves (4), uniformly in the prime and the mark. Thus the four short returns can isolate a common divisor of total measure at most $e^{I^{-1}(a/6)+o(1)}=1.13373466469\ldots+o(1)$, allowing the divisor one. For example take $b=n^{-1/2}$, for which $K=o(\sqrt n)$. When this common factor is one, the same bounded-coefficient combination and cofactor resultant apply to the three new returns. The finite alternative above achieves the smaller bound $e^{s_0}$ using up to $K$ witnesses.
