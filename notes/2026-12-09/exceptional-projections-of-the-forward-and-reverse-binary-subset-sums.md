# Exceptional projections of the forward and reverse binary subset sums

For $n=\lfloor\log_2p\rfloor$ let $U$ range over the ordinary binary polynomials of degree below $n$, including zero. Write $K_n(y)$ for the number of distinct $U(y)$ and form the set of points

```math
  P_n(y)=\{(U(y),U(y^{-1})): U\text{ as above}\}\subset\mathbb F_p^2.
```

Both coordinates use the same bits. For a direction $\ell\in\mathbb P^1(\mathbb F_p)$ let $M_\ell$ be the number of lines parallel to $\ell$ meeting $P_n(y)$. This counts the distinct values of any nonzero linear combination of the two coordinates with kernel $\ell$.

There is an absolute $\eta>0$ and a density-one set of primes with the following property. At every $y$ of multiplicative order greater than $p^{1/3}$ and $K=K_n(y)\le p^\eta$, the set $P_n(y)$ has exactly $K$ points. For every subset of $N$ of its points and every $1\le T\le cN$, the number of directions in which those points occupy at most $T$ lines is

```math
                        O(1+T^2/N).
```

The same bound holds for every subset of the Cartesian square of the ordinary support. All constants here are absolute, and the subsets and directions may depend on the prime. A folded version below gives a growing factor beyond the square root of the effective number of endpoints. For a fixed small Salem number we determine the exceptional direction count up to constant factors, including a matching lower bound. The general finite-plane exceptional projection problem is discussed by Bright and Gan. [Exceptional set estimates in finite fields](https://arxiv.org/abs/2302.13193)

## Preserving the parallel classes

Use dyads $X=2^n\le p<2X$. By the marked-unit theorem there is a monic irreducible polynomial of a nontorsion unit $\alpha$, with a marked reduction $\alpha\mapsto y$. We may take its degree $d=O(n)$ and $H=\ln M(\alpha)=O(\eta+1/n)$. For all these marks the candidate list in the dyad has size $\exp(O(1+\eta^2 n))$. Indeed one can use the level $\lceil\eta\ln(2X)\rceil$ of the log-support catalogue. The signed support at the original window is at most $K^2$. Taking $\eta$ sufficiently small in the all-digit lifting bound gives the exact ordinary partition there. Smyth's bound then makes the marked unit reciprocal. In particular $\iota(\alpha)=\alpha^{-1}$ defines an involution of its field, and the native point set consists of the pairs $(u,\iota u)$ for $u\in S_n(\alpha)$. Its two coordinates, including the inverse one, reduce under the same homomorphism. The first coordinate alone distinguishes all $K$ points. [Catalogue and the exact partition](one-algebraic-factor-controls-every-digit-box-before-its-signed-support-fills-the-prime.md) · [Catalogue size and reciprocity](how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md#native-uniqueness)

For each candidate with native support at most $(2X)^\eta$, take one binary representative of every native endpoint. Its pairs give at most $(2X)^{2\eta}$ differences $z$. Two nonzero difference vectors have the same direction precisely when

```math
                          z\iota(w)-w\iota(z)=0.
```

There are at most $(2X)^{4\eta}$ tests per candidate. The logarithm of the absolute norm of a nonzero test is at most $d\ln(2n^2)+2(n-1)H$. Indeed the two readings in each product use opposite exponents, and at each embedding with modulus $r$ their product has magnitude at most $n^2\max(r,1/r)^{n-1}$. Each failed comparison thus costs $O(\ln(2n))$ dyadic prime divisors. After shrinking the absolute $\eta$, the entire exclusion is $X^{4\eta+O(\eta^2)+o(1)}=o(X/\ln X)$. Native zero comparisons always reduce to zero. This preserves every parallelism of secants, and hence every collinear triple, at every remaining mark. The same list of tests works for all subconfigurations.

For the Cartesian square $S_n(y)^2$, the two endpoints in each point may be chosen independently. A determinant comparison now uses four ordinary endpoint differences, so there are at most $(2X)^{8\eta}$ tests. Every product of two signed words at a conjugate of modulus $r$ is bounded by $n^2\max(1,r)^{2(n-1)}$. The same norm estimate applies. Choose $\eta$ with $8\eta+O(\eta^2)<1$ to preserve every parallel class on the square simultaneously.

In particular each direction supporting a nontrivial collision lifts to a complex direction with **exactly the same partition** of the chosen points by parallel lines. Distinct such directions have distinct lifts. For $R$ directions with at most $T<N$ outputs use the complex point-line incidence bound with at most $RT$ lines. It gives $RN\ll (NRT)^{2/3}+N+RT$. Absorbing the last term for $T\le cN$ gives the claimed count. For $R\ge2$, the largest projection among any $R$ directions is at least an absolute constant times $\min(N,\sqrt{RN})$. The incidence inequality gives this for $R$ larger than an absolute constant. For bounded $R\ge2$, two distinct linear readings together distinguish all $N$ points, so one has at least $\sqrt N$ outputs. [Zahl, complex Szemerédi–Trotter theorem](https://arxiv.org/abs/1203.4600)

## A single folded word at the original width

Let $m=\lfloor(n-1)/2\rfloor$ and write

```math
 B_m(y)=\left\{\sum_{i=-m}^m b_i(y^i+y^{-i}):b_i\in\{0,1\}\right\}.
```

The two opposite sites have independent bits, so their combined coefficient can be zero, one or two. Let $h_n$ be the Shannon entropy in nats of $U(y)$ under independent fair bits. On the retained primes and at every mark above,

```math
                |B_m(y)|\gg
                 e^{h_n/2}\sqrt{\frac{n}{1+h_n}} .
```

Take $r=\max(1,\lfloor n/(8(1+h_n))\rfloor)$ and $L=2(m-r)+1$. For large $n$, $L\ge n/2$ and $n-L\le2r+1$. Place a length-$`L`$ word at sites $r,\ldots,2m-r$. For every center $j=m-r,\ldots,m+r$ the shifted sites then lie in $[-m,m]$. Its folded value is the projection

```math
                 y^{r-j}U(y)+y^{j-r}U(y^{-1}).
```

The $2r+1$ directions are distinct by the order cutoff. The joint set for the shorter word has at least $L$ points from its single-site words and at least $e^{h_L}$ points by entropy. It is a subset of the unshifted full-word point set, and so the projection estimate applies. The entropy increments $h_{k+1}-h_k$ decrease with $k$ because the increment is the mutual information supplied by a fresh end bit about its noisy sum, and adding an independent bit at the opposite end is a further noise convolution. Translation of the powers by one place only dilates the sum. Thus $h_L\ge (L/n)h_n\ge h_n-O(1)$, using $h_n\le n\ln2$. Since $L\ge2r+1$, the maximum-projection estimate gives the displayed bound.

There is also a statement about the ordinary support itself over a number field. For any fixed reciprocal unit $\alpha$ of infinite order, define $K_j=|S_j(\alpha)|$, define $B_m(\alpha)$ by the same folding, and let $h=\lim_{j\to\infty}j^{-1}\ln K_j$. Submultiplicativity gives the limit. A conjugate of modulus greater than one gives $h>0$ by taking powers at a fixed spacing large enough for all those binary sums to be distinct. Then, for at least half the integers $m$ in every sufficiently large dyadic interval $[M,2M)$,
```math
                 \frac{|B_m(\alpha)|^2}{K_{2m+1}}\gg\frac1h .
```
The implied constant is absolute. To prove this choose $r=\lceil1/h\rceil$. The $2r+1$ center projections of the $K_{2(m-r)+1}$ shorter points are contained in $B_m(\alpha)$. These are distinct complex directions. For large $m$ the shorter support exceeds $2r+1$, so the maximum-projection bound gives $|B_m(\alpha)|^2\gg rK_{2(m-r)+1}$. Put $g_m=\ln K_{2m+1}$. The sum of $g_m-g_{m-r}$ over the dyadic interval cancels except at the two ends. Dividing by $M$ gives $2rh+o(1)$ for fixed $r,\alpha$, since $g_m=2mh+o(m)$. At least half of the nonnegative differences are at most twice their mean. Since $h\le\ln2$ and $r=\lceil1/h\rceil$, the corresponding ratios of ordinary support sizes are bounded by an absolute constant. This proves the claim. In particular for a Salem number $\beta$ below $\sqrt2$, $h=\ln\beta$ by the native count. An absolute upper bound for this folded ratio at all sufficiently large widths along a hypothetical sequence $\beta\downarrow1$ would rule out that sequence. For a hypothetical sequence of Salem numbers tending to one, the geometric count below in fact forces this ratio to grow exponentially in degree. [The volume in the trace field](the-volume-of-the-folded-binary-support-at-a-salem-number.md)

## The full count at a fixed Salem number

Let $1<\beta<\sqrt2$ be a fixed Salem number of degree $d=2r$, and let $y$ be any reduction to $\mathbb F_p$. At every sufficiently large such prime, writing $K=K_n(y)$, one has

```math
 \min_{\ell}M_\ell\asymp_\beta \sqrt K,\qquad
 \#\{\ell:M_\ell\le T\}\asymp_\beta T^2/K
       \quad(C_\beta\sqrt K\le T\le c_\beta K).
```

There are also $\asymp_\beta K$ directions with any loss at all. This part holds at all sufficiently large reducing primes and does not require the small-support cutoff $\eta$ in the general theorem.

Let $F=\mathbb Q(\beta+\beta^{-1})$, a totally real field of degree $r$. Center each native endpoint by multiplying it by $\beta^{-\lfloor n/2\rfloor}$ and write the result as $a+\beta b$. Here $a,b\in\mathcal O_F$ because $\beta^2=(\beta+\beta^{-1})\beta-1$ and $\beta^{-1}=(\beta+\beta^{-1})-\beta$. At the distinguished real place of $F$, both readings of the centered word have modulus $O_\beta(\beta^{n/2})$. At every other place both have modulus at most $n$. Solving the two equations for $a,b$ gives those same bounds, up to fixed constants, since all the conjugate pairs are distinct. Put $V=\beta^{n/2}n^{r-1}$. Dirichlet's unit theorem supplies a single unit of $F$ which balances these radii within a fixed factor of $V^{1/r}$ at every place. Multiply all coefficient pairs by this unit. Thus the native set lies in $\mathcal O_F^2$ with both coordinates of size $O_\beta(V^{1/r})$ at every embedding. Its size is $\asymp_\beta V^2$ by the native subset-sum theorem. [Binary support below the square root of two](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

These linear changes induce invertible changes of plane coordinates at the prime. The two evaluation rows before centering are $(1,y),(1,y^{-1})$ and $y\ne y^{-1}$ for sufficiently large reducing primes. All units are invertible there. Also a nonzero difference of two ordinary words has absolute norm $O_\beta(\beta^n n^{d-2})=O_\beta(V^2)$ by the bounds at the expanding, contracting and unit-circle embeddings. Thus its ordinary reading remains distinct modulo $p$ for large $p$, and $|P_n(y)|=K$. Since $V^2=o(p)$, no nonzero coordinate difference can vanish modulo the prime ideal by the norm bound. More generally, no nonzero determinant of two differences can vanish, since every real embedding of the determinant has size $O_\beta(V^{2/r})$. Every colliding prime direction therefore preserves the entire native projection partition for the line of any one of its difference vectors.

For clarity, use relative projective height

```math
 D([s:t])=\frac{\prod_{\sigma:F\hookrightarrow\mathbb R}
                 \max(|\sigma s|,|\sigma t|)}
                {N((s,t))}.
```

The denominator uses the fractional ideal generated by $s,t$, making $D$ independent of scaling. In each ideal class put $(s,t)$ equal to a fixed integral ideal by rescaling the pair. Exclude the finitely many rational primes dividing their norms. Multiplication by a unit then puts the archimedean maxima all between fixed positive multiples of $D^{1/r}$. The number of directions with $D\le B$ is $\asymp_F B^2$ for large $B$ by the standard count of points of bounded height on the projective line (absolute multiplicative height is $D^{1/r}$ here). The upper bound also follows by counting normalized pairs in a cube. For the lower bound one may count coprime pairs of integers of $F$ in an archimedean shell of side $B^{1/r}$. Coprimality has positive density by the ideal sieve. After the finite-prime sieve a remaining prime ideal of norm $q>Y$ divides at most $O_F((1+B/q)^2)$ such pairs by norm separation. Only $q=O_F(B)$ occur if one coordinate has size comparable to the shell at all embeddings. Summing over prime ideals costs $O_F(B^2/Y+B\ln(2B))$. Each coprime pair then has at most $O_F(1)$ unit associates in the shell.

Any native collision direction has $D\ll_\beta V$ by using a difference as representative. All normalized directions of height $D\ll_\beta V$ reduce distinctly, by the determinant norm bound. Along a line of direction $(s,t)$ the differences from one point are $z(s,t)$ with $z\in(s,t)^{-1}$ and $|\sigma z|\ll_\beta(V/D)^{1/r}$ for every $\sigma$. Lattice packing gives at most $O_\beta(1+V/D)$ points on the line. On the other hand all projected values $ta-sb$ lie in the integer lattice of $F$ in a box of side $O_\beta((VD)^{1/r})$. There are $O_\beta(VD)$ such values. Consequently, for each normalized direction with $D\ll_\beta V$,

```math
                          M_\ell\asymp_\beta VD .
```

Indeed a newly merged pair of parallel lines after reduction would produce a vanishing nonzero determinant of the coefficient difference with $(s,t)$, whose absolute norm is $O_\beta(VD)<p$. The lower bound now follows by dividing $K\asymp_\beta V^2$ by the maximum line size. Every other direction is injective. Counting heights through constant multiples of $T/V$ gives both estimates, with the constants in the stated range chosen so the lower height count applies. Counting through height $cV$ gives $\gg_\beta K$ colliding directions, while all collisions have height $O_\beta(V)$, giving the upper bound. In particular the lower end of the exceptional-projection scale is attained at a bounded-height direction in the centered coefficient coordinates.

## Lines with a prescribed multiplicity

For $2\le k\le c_\beta\sqrt K$, the number of affine lines containing at least $k$ of the paired endpoints is $\asymp_\beta K^2/k^3$. For the upper bound a line contributing a pair has direction height $D\ll_\beta V$. The maximum fiber estimate then gives $k\ll_\beta V/D$, so $O_\beta((V/k)^2)$ directions contribute. Each has at most $K/k$ such lines. This upper bound covers every nonempty range up to the maximum possible multiplicity $O_\beta(V)$.

For the lower bound, count directions in $aV/(Bk)\le D\le aV/k$ with small fixed $a>0$ and large fixed $B$, both depending only on $\beta$. The height estimates give $\gg_\beta(V/k)^2$ directions after decreasing $c_\beta$. In each of them there are at most $K/(2k)$ occupied lines by the projection upper bound. Lines with fewer than $k$ points therefore account for at most half the points, and each remaining line has at most $O_\beta(k)$ points by the fiber bound. This gives $\gg_\beta K/k$ rich lines per direction. The total number of unordered collinear triples is consequently $\asymp_\beta K^2\ln K$, by summing the rich-line counts with weights $\binom{k-1}{2}$ for $k\ge3$.

At Lehmer's degree-ten Salem number, $\log_2\beta=0.23423\ldots$. The least scalar reading has $p^{0.11711\ldots+o(1)}$ values. For fixed $\tfrac12\log_2\beta<s<\log_2\beta$, the number of directions with at most $p^s$ values is $p^{2s-\log_2\beta+o(1)}$. These counts describe the projections for a specified source. A uniform positive lower bound for $K_n(y)$ at every eligible multiplier still requires a separate argument.

For an exact small example put $p=1291$, $y=2$ and $n=10$. Here $P_\beta(2)=1291$ for Lehmer's polynomial. The ordinary forward sums are precisely $0,\ldots,1023$. Enumerating $z-sx$ and the vertical projection over the paired points $(x,z)$ gives minimum 162 at $s=440,469$ and 283568 unordered collinear triples. At fixed width ten the native configuration has 219716 triples. The difference of 63852 illustrates the separate determinant test required to preserve directions even when all ordinary endpoints remain distinct. To verify the native count one can perform the same enumeration at $y=1004$ modulo the prime $P_\beta(1004)=1041764314397931986243028153901$. Every nonzero determinant at width ten has absolute norm at most $200^{10}2^{18}$, below this prime. For either enumeration, tally the other endpoints by direction through each base point, add $\binom{j}{2}$ for buckets of size $j$, and divide the total by three.
