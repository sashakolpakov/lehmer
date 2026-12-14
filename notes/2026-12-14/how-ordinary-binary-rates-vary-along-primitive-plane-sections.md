# How ordinary binary rates vary along primitive plane sections

Fix a primitive, absolutely irreducible integral Laurent polynomial $F(X,Y)$ with two-dimensional Newton polygon, $k$ nonzero coefficients and logarithmic Mahler measure $B=m(F)>0$. On an integer rectangle in the plane, sum its monomials with independent fair binary coefficients modulo $F$. Let $s_0(F)$ be the limiting log number of distinct values per site as both sides grow.

Take any sequence of coprime integer directions $(m,n)$ whose maximum coordinate in absolute value tends to infinity. We use coordinates with $|m|\le n$, $n>0$, by swapping the axes and reversing signs as needed. These finitely many changes preserve the plane rate by symmetries of rectangles. Write $D$ for the range of $mi+nj$ on the exponent sites $(i,j)$ of $F$. Trim the initial Laurent monomial from $F(T^m,T^n)$ to obtain $G$. Consider sections whose two end coefficients have absolute value one. For large $n$ the projected exponents are distinct and $\deg G=D\asymp_F n$. Indeed an equality forces $n\mid i-i'$, and the directional width of a fixed two-dimensional polygon has a positive minimum on the unit circle.

Let $P$ be **any** noncyclotomic monic irreducible factor of $G$, $d=\deg P$, $r=d/D$ and $H(P)=\ln M(P)$. For a root $\alpha$ write $Y_N(P)$ for the number of distinct sums of $1,\alpha,\ldots,\alpha^{N-1}$ using each at most once. The following conclusions are uniform in the primitive direction and the factor for this fixed $F$.

If $r\to1$, then at every sequence of widths $N/n\to\infty$,

```math
                        \frac{\ln Y_N(P)}{N}\longrightarrow s_0(F).
```

The limiting ordinary rate $s_0(P)=\inf_{N\ge1}\ln Y_N(P)/N$ has the same limit. The statement also holds for the Rényi entropies of independent bits of any fixed bias and any fixed order, including the largest atom.

Every factor, including a factor with a smaller degree share, satisfies

```math
   \left|\frac{H(P)}r-B\right|\ll_F (\ln(2n))^5
                                  n^{-\min(1/2,\,1/(k-1))}.              \tag{1}
```

If $s_0(F)=B$, then $s_0(P)/r\to B$ uniformly over all factors. The same holds for $\ln Y_N(P)/(Nr)$ whenever $N/(n\ln(2n))\to\infty$.

The degree share uses the width in the actual direction, which can vary across slopes even after division by $n$. The two-dimensional polygon condition covers all positive-measure cases under the other hypotheses. An absolutely irreducible Laurent polynomial with one-dimensional polygon is a binomial in a primitive monomial. Unit section ends then give both coefficients absolute value one and logarithmic measure zero. [Sections with first exponent one](how-the-factors-of-a-plane-section-share-its-mahler-measure.md) · [Finite strip bound with a two-power example](counting-binary-words-that-share-roots-with-a-polynomial.md)

## Comparing one factor with the plane

For $1\le u\le n$ and $L\ge1$ use the $uL$ sites

```math
         E_{u,L}=\{(i,j-\lfloor mi/n\rfloor):0\le i\lt u,\ 0\le j\lt L\}.
```

They project to distinct positions $(mi\bmod n)+nj$ of the ordinary word of length $nL$. For $u=n$ they cover that word. Write $w$ for the horizontal width of the Newton polygon of $F$. The mixed area of this polygon and the hull of a word difference on $E_{u,L}$ is at most $(u-1)D/n+wL$. Indeed the lifted sites lie in the parallelogram spanned by $(u-1)(1,-m/n)$ and $(0,L)$, up to translation. Mixed area with these segments uses respectively the directional widths $D/n$ and $w$.

If $(u-1)D/n+wL<d$, the word values on this strip have identical equality partitions modulo $F$ and at $\alpha$. A difference vanishing at $\alpha$ gives all $d$ distinct torus points $(z^m,z^n)$ of the conjugates $z$ as common zeros with $F$. The points are distinct since $m,n$ are coprime. Bernstein's intersection bound then forces the difference to be divisible by the absolutely irreducible $F$. Conversely every such multiple vanishes at the point. This proof works for any finite digit alphabet. One may take $u=\max(0,\lceil n(d-wL)/D\rceil)$, with the empty strip when $u=0$. [Mixed-area proof, including multiplicities](counting-binary-words-that-share-roots-with-a-polynomial.md#a-strip-of-the-original-word)

For independent bits let $s_q(F)$ and $s_q(P)$ denote the limiting entropy per site of the formal plane and ordinary values, respectively, at Rényi order $0\le q\le\infty$. At zero this is log support, at one Shannon entropy and at infinity negative log largest probability. Translation preserves all these entropies because it multiplies the values by a nonzero monomial in a domain. A sum of disjoint independent rectangles is an image of the tuple of their values, so tiling proves the rectangular limit equals the infimum of the normalized rectangular entropies. The same statement in one variable follows by subadditivity.

Every $E_{u,L}$ with $u>0$ tiles the integer plane by translations through $(u,0)$ and $(0,L)$. Each residue pair modulo $u,L$ occurs once in the shape. Tiling increasingly large squares by its translates, allowing a boundary of vanishing relative size for the fixed shape, proves its entropy is at least $uL s_q(F)$. At $\alpha$, adding the remaining independent bits cannot decrease this entropy, since convolution is an average of translates. Joining blocks of length $nL$ loses at most $d\ln(10nL)$ per join at every order, by the maximum number of distinct pairs of block values consistent with one endpoint. Thus for every $L$,

```math
    s_q(P)\ge \left(r-\frac{wL}{D}\right)s_q(F)-\frac{d\ln(10nL)}{nL}. \tag{2}
```

The bound remains valid when $u=0$. For digits $0,\ldots,K$ the same proof gives the support version with $\ln(10KnL)$ in the final term. For each fixed $K$ the scalar support rate is at most $H(P)$. All powers evaluated at a conjugate $z$ give sums of size at most $KN\max(1,|z|)^{N-1}$, and integral norm separation bounds the number of endpoints by $(C KN)^d M(P)^{N-1}$. The plane support per site is at least $J_K(B)=\ln\vartheta(1/K)-\ln\vartheta(e^{2B}/K)$, with $\vartheta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}$. Hence (2) gives

```math
    H(P)\ge \left(r-\frac{wL}{D}\right)J_K(B)-\frac{d\ln(10KnL)}{nL}.  \tag{3}
```

The digit inequality holds for each $K$ at each input, so $K$ may vary with $n$. [Carry bound for every entropy order](which-plane-subset-sums-survive-at-an-individual-power.md#passing-from-one-rectangle-to-every-ordinary-width) · [Digit support and Gaussian theta estimate](which-plane-subset-sums-survive-at-an-individual-power.md#the-sharp-measure-bound-at-an-individual-factor)

For the upper bound at arbitrary $N/n\to\infty$, add independent bits up to the next multiple $nL$ of $n$. This increases the entropy and changes the length by $o(N)$. The native entropy on the padded word is at most the formal entropy on $E_{n,L}$. These full shapes have vanishing relative boundary as $n,L\to\infty$, uniformly for $|m|\le n$. Adjacent column offsets differ by at most one. Translation by either coordinate unit vector therefore changes at most $2L+2n$ sites. For any fixed rectangle, tiling its interior copies in $E_{n,L}$ leaves $o(nL)$ sites because each missed site is within a bounded lattice distance of the boundary. Their entropy costs at most $\ln2$ per site. Taking the infimum over rectangle sizes gives the upper limit $s_q(F)$. If $r\to1$, choose $L=\lceil\sqrt n\rceil$ in (2). Its errors tend to zero, and every finite native entropy per site is at least $s_q(P)$. This proves the full-degree comparison.

## Sharing the whole measure across all factors

Put $\ell=\ln(2n)$. The point $(\alpha^m,\alpha^n)$ lies on the fixed curve and has multiplicatively dependent coordinates. The curve has no translate of a subtorus as a component by absolute irreducibility and its two-dimensional polygon. The bounded-height theorem of Bombieri, Masser and Zannier bounds the absolute logarithmic height of each coordinate by a constant depending only on $F$. In particular $`nH(P)/d=n\,\mathrm h(\alpha)=\mathrm h(\alpha^n)\ll_F1`$. Voutier's lower bound gives $H(P)\gg1/(\ln(3d))^3$ for nontorsion units, including small degrees by finiteness. Together with $d\le D\ll_F n$ this gives

```math
                      d\gg_F n/\ell^3,\qquad r\gg_F\ell^{-3}.             \tag{4}
```

The absolute height is normalized by the degree of the number field. [Bombieri, Masser and Zannier, Theorem 1](https://doi.org/10.1155/S1073792899000628) · [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

Take $K=n$ and $L=\lceil\sqrt{d\ell}\rceil$ in (3). Poisson summation gives $J_n(B)=B+O_F(e^{-c_F n})$ for some $c_F>0$. The loss divided by $r$ is $O_F(L/d+\ell/L)$ since $D/n\asymp_F1$. Thus, by (4),

```math
             H(P)\ge r\big(B-O_F(\ell^2/\sqrt n)\big).                  \tag{5}
```

By the quantitative Boyd–Lawton theorem, $|m(G)-B|\ll_F\ell^2 n^{-1/(k-1)}$. Its relation parameter is exactly $n$ because the primitive integer kernel of $(m,n)$ is spanned by $(n,-m)$. The torus curve contains finitely many torsion points. Every distinct cyclotomic root of $G$ supplies a distinct such point, and its multiplicity is at most $k-1$ by the Vandermonde determinant on the exponent positions of the univariate section. Thus the total cyclotomic degree is $O_F(1)$. [Brunault, Guilloux, Mehrabdollahei and Pengo, Theorem 4.1](https://aif.centre-mersenne.org/item/10.5802/aif.3611.pdf#page=15) · [Beukers and Smyth, cyclotomic points on curves](https://www.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

List the noncyclotomic factors with multiplicity. Their measures $H(P)$ sum to $m(G)$ by the unit ends, and their degree fractions $r$ sum to $1+O_F(1/n)$. Subtract (5) for all occurrences except one from this total measure. The remaining occurrence has $H(P)-rB\ll_F\ell^2(n^{-1/2}+n^{-1/(k-1)})$. Divide by (4) and apply (5) for the opposite inequality to prove (1).

When $s_0(F)=B$, the same choice of $L$ in (2) gives $s_0(P)\ge r(B-O_F(\ell^2/\sqrt n))$. The scalar upper bound $s_0(P)\le H(P)$ and (1) prove the limiting rate. The join estimate at length $N$ gives $0\le N^{-1}\ln Y_N(P)-s_0(P)\le d\ln(10N)/N$. Dividing by $r$ gives an error tending to zero when $N/(n\ell)\to\infty$.

## Passing the finite binary count to a prime

Let $x\in\mathbb F_p$ satisfy $P(x)=0$ at a prime $p$. The unit constant coefficient ensures $x\ne0$. For any width $N\ge1$, a nonzero native difference of binary words has nonzero integer norm of absolute value at most $N^d e^{(N-1)H(P)}$. Indeed each factor in the product over conjugates has modulus at most $N\max(1,|z|)^{N-1}$. If the difference vanishes at $x$, then $p$ divides this norm by the resultant identity. Consequently for $p>N^d e^{(N-1)H(P)}$ the entire binary equality partition, all its atom probabilities and its ordinary support count agree at $x$ and at $\alpha$. The rate conclusions at finite widths carry over along any sequence satisfying that prime bound.
