# Near-unit frequency annuli of the ordinary subset-sum Cayley graph

Let $\alpha$ be a fixed algebraic unit of degree $d$, let $H=\ln M(\alpha)$ satisfy $0<H<\ln2$, and let $u$ count its conjugates of modulus one. For each prime $p$ admitting a root $y$ of its minimal polynomial, take $n=\lfloor\log_2p\rfloor$. The additive Cayley operator translates by a random endpoint of the ordinary one-bit sum on $1,y,\ldots,y^{n-1}$. Write $\mu$ for its step law. Its Fourier eigenvalue at $h\in\mathbb F_p$ is $\widehat\mu(h)$ and we count radial defects $D(h)=1-|\widehat\mu(h)|^2$, the Laplacian eigenvalues of the walk that subtracts two independent endpoints.

Take the corresponding native endpoint in $O=\mathbb Z[\alpha]$, in its integral power basis. Let $\Sigma$ be its covariance matrix and $W=\sqrt{\det\Sigma}$. The determinant does not change under integral changes of basis or multiplication by a unit of the order. The two laws below have different $W$.

* For **independent fair bits**, $W\asymp_\alpha e^{nH}n^{u/2}$ at every source above.
* For the **uniform law on distinct endpoints**, take a fixed Salem number $1<\alpha<\sqrt2$. Then $W\asymp_\alpha K_n(y)\asymp_\alpha \alpha^n n^{d-2}$, where $K_n(y)$ counts the endpoints. The same statements with $W\asymp K_n(y)$ hold for the irreducible radicals described below.

Put $t=(W/p)^{1/d}$. For all sufficiently large reducing primes and all their roots there is a $c_\alpha>0$ such that

```math
 \min_{h\ne0}D(h)\asymp_\alpha t^2,\qquad
 \#\{h:D(h)\le b\}\asymp_\alpha 1+b^{d/2}/t^d
                         \quad(0\le b\le c_\alpha).                      \tag{1}
```

For $0\le a<b\le c_\alpha$ and $b\ge t^2$, the actual annular count satisfies, with $\kappa_d$ the volume of the Euclidean unit ball,

```math
 \#\{h:a\lt D(h)\le b\}
 =\frac{p\kappa_d}{(2\pi)^dW}
  \left[(b^{d/2}-a^{d/2})(1+O_\alpha(b))
                    + O_\alpha(t b^{(d-1)/2})\right].                   \tag{2}
```

Thus a relative asymptotic holds whenever $b\to0$ and $(1-a/b)\sqrt b/t\to\infty$, including annuli of vanishing relative thickness. The normalization uses the covariance of the selected law at this very width. All implied constants and the prime threshold in (1)–(2) can depend on the fixed source. These are counts of the Fourier eigenvalues of an additive convolution on $\mathbb F_p$. For an earlier annulus estimate with a restricted word law and a specified frequency window see [Fourier coefficients of positive representations of one](counting-decaying-fourier-coefficients-at-reductions-of-a-salem-number.md).

## The window in which a character has one real lift

In order coordinates let $I$ be the kernel of reduction $O\to\mathbb F_p$ and let $\Lambda$ be its ordinary dot-product dual lattice in $\mathbb R^d$. The characters are $\Lambda/\mathbb Z^d$, and $\Lambda$ has covolume $1/p$. Write $v_j$ for the integer coordinate column of $\alpha^j$.

For fair bits the squared modulus of the multiplier is $\prod_{j<n}\cos^2(\pi t_j)$, where $t_j$ is the centered representative of the phase $hy^j/p$. If the defect is at most a sufficiently small $c_\alpha$, then $\sum t_j^2\ll D(h)$ by $-\ln\cos^2(\pi t)\gg t^2$. For the minimal polynomial $P$ of $\alpha$, each shifted recurrence $\sum P_i t_{i+j}$ is an integer of absolute value at most $`\|P\|_2(\sum t_j^2)^{1/2}<1`$. Thus the shifts all vanish. The first $d$ powers form the coordinate basis, so these centered phases give a unique lift $\xi\in\Lambda$ with $v_j^{\mathsf T}\xi=t_j$ on the full word. Conversely a lift satisfying $4\pi^2\xi^{\mathsf T}\Sigma\xi\ll1$ has every phase small, since $4\Sigma=\sum v_jv_j^{\mathsf T}$. Different such lifts in one character class coincide, by the first $d$ phases.

To compute $W$, use embedding coordinates and the generating columns $(\lambda^j)_\lambda$ for the conjugates $\lambda$. Divide each expanding row by $\lambda^{n-1}$, leave contracting rows fixed, and divide neutral rows by $\sqrt n$. The normalized Hermitian Gram matrix tends to a fixed positive definite matrix. For the expanding rows the limit is the Gram matrix of the square-summable sequences $(\lambda^{-j})_{j\ge0}$, by reading from the last site. For the contracting rows it uses $(\lambda^j)_{j\ge0}$ starting at the first site. Each block is positive definite by the Vandermonde determinant. The neutral block tends to the identity by geometric summation. Cross terms with neutral rows tend to zero by summability at the growing or decaying end. Cross terms between the two ends tend to zero by truncating both square-summable rows to disjoint fixed end blocks. Passing from conjugate pairs to real and imaginary coordinates changes determinants by a fixed factor. Reinstating the row scales gives $W\asymp_\alpha e^{nH}n^{u/2}$.

For the law uniform on distinct Salem readings, uniform comparison with cubes is available after multiplying by one unit of the order. First center the powers by multiplying by $\alpha^{-\lfloor n/2\rfloor}$. The two real scales of the ordinary endpoint box are comparable to $\alpha^{n/2}$ and the remaining scales are $n$. The original support lies inside such a box and contains all order points in a translate of a box with these same scales up to constants depending only on $\alpha$, using a centered subwindow of odd length. Their product is comparable to $K_n$. The unit theorem in the power order balances all radii within fixed multiples of $L=K_n^{1/d}$; its unit logarithms have full rank, since the units of any order have finite index in those of the maximal order. In the fixed integral basis the resulting native set therefore lies in a translated coordinate cube of side $C_\alpha L$ and contains a translated integer cube of side at least $c_\alpha L$. The latter claim follows by inscribing an ordinary cube in the inner transformed box and rounding its center. The reduction is injective on the native endpoints for large $p$, since a nonzero difference in the centered box has absolute norm $O_\alpha(\alpha^n n^{d-2})<p$. Multiplication by a unit only permutes the prime-field frequencies. [Native full-lattice box](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class) · [Balanced cap counts](how-folding-and-increasing-the-digit-cap-count-dimension-at-a-salem-reduction.md)

The inner cube carries a positive $\alpha$-dependent proportion of the uniform mass. Its covariance is bounded below by $c_\alpha L^2$ in every unit direction. Conditioning on membership there and using the outer cube gives $c_\alpha L^2 I_d\le\Sigma\le C_\alpha L^2I_d$ in the balanced coordinates. Also $1-|\widehat\mu|$ is bounded below by the inner proportion times the defect $1-|\widehat\nu|$ of the uniform cube law. For a uniform integer interval of length $l$ this last defect is $`\gg\min(1,l^2\|x\|_{\mathbb R/\mathbb Z}^2)`$ at phase $x$, for $l\ge2$. For $`\|x\|\ge1/l`$ use the sine quotient; below $1/l$ average $1-\cos(2\pi jx)$ over interval differences with $l/8\le |j|\le l/2$, adjusting bounded $l$ directly. Factoring the cube transform proves that every small-defect character has its unique centered lift of norm $O_\alpha(\sqrt{D(h)}/L)$. Conversely every lift with sufficiently small covariance norm is in this local region.

## Counting the dual lattice after whitening by the covariance

Write $z=2\pi\Sigma^{1/2}\xi$. The transformed lattice has covolume $v=(2\pi)^d W/p$. Its shortest nonzero vector and its covering radius are both comparable to $t$. Here is an argument that also applies in the unbalanced integral basis for the fair measure. Multiplication by $\alpha$ on $O$ has an integral companion matrix $A$ with irreducible characteristic polynomial. Its transpose preserves $\Lambda$, since multiplication preserves the evaluation ideal. In the fair covariance norm, $A^{\mathsf T}$ has bounded operator norm independently of $n$. Indeed it shifts the sequence $v_j^{\mathsf T}\xi$ by one, and the new terminal term is a fixed linear combination of the previous $d$ terms by the recurrence. In the distinct-endpoint case this boundedness follows from the balanced cube bounds and the fixed matrix $A$; the balancing unit commutes with $A$.

For any shortest nonzero vector, its first $d$ iterates, counting the vector itself, are linearly independent: before whitening it is a rational vector and cannot have a rational annihilating polynomial of degree below $d$. Each iterate has length at most a fixed multiple of the shortest length. The parallelepiped they span has volume at least $v$, giving the lower bound on the shortest length by Hadamard. Minkowski's first theorem gives the upper bound, and the spanning parallelepiped gives a covering radius $O_\alpha(t)$. The same argument gives a lower bound on that radius by volume. [An earlier use of the companion iterates to control shape](counting-decaying-fourier-coefficients-at-reductions-of-a-salem-number.md)

Let $X,X'$ be independent native draws and set $V=\Sigma^{-1/2}(X-X')$. Its covariance is $2I_d$ and every directional fourth moment is bounded uniformly in $n$ at the fixed source. For the distinct-endpoint law this follows from the two cube bounds. For fair bits each directional coordinate is a linear combination of independent centered bounded binary differences, and expansion of the fourth moment bounds it by a constant times the square of its variance. The exact smooth defect on the real covering space is $F(z)=\mathbb E[1-\cos\langle z,V\rangle]$. Uniformly in directions $e$ of norm one,

```math
 F(re)=r^2+O_\alpha(r^4),\qquad
 \frac{d}{dr}F(re)=2r+O_\alpha(r^3).
```

These follow by Taylor bounds before expectation. The Hessian differs from $2I_d$ by $O_\alpha(|z|^2)$ near zero, using Cauchy–Schwarz on fourth moments. The small local sublevels are therefore convex, with inner and outer radii comparable to $\sqrt b$. The lift results above show that precisely their lattice points count the characters with corresponding defects. A nonzero local vector cannot represent the trivial character: the local uniqueness proved for the selected law already accounts for that character at zero. Conversely a shortest nonzero lattice vector is local for large $p$, since $t\to0$. This proves the gap in (1), and packing and covering prove the count there.

For the sharper annulus formula let $r_e(v_0)$ solve $F(r_e e)=v_0$ on the local radius. The two Taylor estimates give $r_e(v_0)=\sqrt{v_0}(1+O_\alpha(v_0))$ and $r'_e(v_0)=(2\sqrt{v_0})^{-1}(1+O_\alpha(v_0))$ for $v_0>0$. Polar integration on $a<v_0\le b$ gives volume $\kappa_d (b^{d/2}-a^{d/2})(1+O_\alpha(b))$. To count lattice points, use Voronoi cells of radius $O_\alpha(t)$ at each of the two sublevel boundaries. A convex sublevel at height $v_0\gg_\alpha t^2$ contains a ball of radius comparable to $\sqrt{v_0}$, so the boundary cells have total volume $O_\alpha(t v_0^{(d-1)/2})$ by dilation about zero. For $v_0=O_\alpha(t^2)$ their total volume is $O_\alpha(t^d)$. Subtracting the two volume counts and dividing by $v$ proves (2) for every $b\ge t^2$.

## The same support exponent with arbitrarily different gap exponents

Fix a Salem number $1<\beta<\sqrt2$ of degree $d_0$. At every fixed odd prime $q$ for which $[\mathbb Q(\alpha):\mathbb Q(\beta)]=q$ with $\alpha=\beta^{1/q}$, the powers split into $q$ independent lanes on the integral summands $\alpha^j\mathbb Z[\beta]$ of $\mathbb Z[\alpha]$. Their widths differ by at most one. All sufficiently large prime $q$ qualify: otherwise the relative norm of $\alpha$ makes $\beta$ a $`q`$th power in its fixed field, by Bézout with the smaller extension degree. This cannot occur for unbounded $q$ by bounded-height finiteness. The common choice of a centering power of $\beta$ and a balancing unit of $\mathbb Z[\beta]$ works in all $q$ lanes, by nesting between source widths which differ by one. Their Cartesian product contains and is contained in translated integral cubes with sides comparable to $K_n^{1/(d_0q)}$. Reduction remains injective for fixed $q$ and large $p$, since the log norm of any nonzero ordinary difference is at most $n\ln\beta+d_0 q\ln n<\ln p$. The proof for uniform distinct endpoints thus applies in dimension $d_0q$; the fair-bit result already applies because $M(\alpha)=\beta$. [Integral lane decomposition and high-order prime transfer](how-folding-and-increasing-the-digit-cap-count-dimension-at-a-salem-reduction.md)

With $q$ fixed before $p\to\infty$, the binary support has $\ln K_n/\ln p\to\log_2\beta$ in every case. Under either law the quotient $-\ln\min_{h\ne0}D(h)/\ln p$ tends to $2(1-\log_2\beta)/(d_0q)$. At each source a positive density of completely split primes has reduction order greater than $p^{1/3}$, by the norm count in the linked proof. Thus arbitrarily small positive gap exponents coexist with a single positive ordinary-support exponent. The two laws at a Salem source have the same power of $p$ in (1) but different logarithmic factors.

## What a single Fourier coefficient measures when the source varies

Write $g=\min_{h\ne0}(1-|\widehat\mu(h)|^2)$ for the **fair** law. On one density-one set of primes, consider any sequence of $y$ of order greater than $p^{1/3}$ with $\ln K_n(y)=o(n)$. Let $P$ and $d$ be its marked native polynomial and degree, and $\ell$ the degree of a shortest nonzero signed relation after removing outer zero coefficients. Simultaneously over all these marks,

```math
 g\gg \min\{1/(\ell+1),p^{-2/d}\}.                                     \tag{3}
```

In particular, $d\ge 2\ln p/\ln n$ implies $g\gg1/n$. In the range $d=o(\ln p/\ln n)$,

```math
                      -\ln g=(2+o(1))\frac{\ln p}{d}.                   \tag{4}
```

Both statements concern the actual original width. The implied constant in (3) is absolute; (4) allows the marked fields and signatures to vary. These estimates identify an obstruction to a near-invariant character at a given degree while leaving the possibility of a slow binary mark open.

To prove (3), choose a small fixed $\epsilon>0$ with $\epsilon\ln3<\ln2$. At every dyad $[2^n,2^{n+1})$, exclude primes dividing the discriminant of the squarefree part of some nonzero signed polynomial with nonzero endpoints and degree at most $\epsilon n$, taking leading sign positive. There are $O(3^{\epsilon n})$ tests and each squarefree part is monic with Mahler measure at most $\sqrt{n+1}$ by Jensen and Parseval. Its logarithmic discriminant is $O(n\ln(2n))$ by Hadamard on its Vandermonde matrix after row scaling. The exclusion costs $O(3^{\epsilon n}\ln(2n))$ primes. Intersect the remaining density-one set with the exact partition and marked-source theorem. Then the shortest relation $F$ satisfies $\ell\le\lfloor\log_2 K_n\rfloor=o(n)$, by testing a prefix with more binary words than $K_n$. Its marked factor $P$ is its only irreducible factor reducing to zero at $y$, since distinct factors remain coprime. Also $H=\ln M(P)=o(1)$ by the same source theorem. [Mark and full-width binary partition](one-algebraic-factor-controls-every-digit-box-before-its-signed-support-fills-the-prime.md)

For a nontrivial character, put $E=\sum_{j<n}t_j^2$ for its centered phases. If $E<1/(\ell+1)$ all shifted $F$ recurrences in the window vanish exactly by Cauchy–Schwarz and integrality of their values. Extend the phase sequence bilaterally by the monic recurrence $F$ with constant term $\pm1$. Its monic minimal rational recurrence polynomial divides $F$ and is integral by Gauss's lemma. Reducing an initial relation after multiplying the phases by $p$ gives vanishing at $y$, so $P$ divides that minimal recurrence. The $(n-d+1)$ by $d$ matrix $(t_{i+j})$ has rank $d$. Otherwise a rational linear dependence of its columns gives a polynomial of degree below $d$ annihilating at least $n-d+1\ge\ell$ consecutive outputs and hence the whole bilateral sequence by the reversible $F$ recurrence. Any nonzero $d$-row minor has magnitude at least $1/p$: after multiplying all entries by $p$, the integer matrix has rank one modulo $p$, so its determinant is divisible by $p^{d-1}$. The column norms in the minor are at most $\sqrt E$, and Hadamard gives $E\ge p^{-2/d}$. Finally $1-|\widehat\mu|^2\gg\min(1,E)$, proving (3). Earlier work uses the determinant of a pencil of shifted Hankel matrices to retain the measure of the minimal recurrence. [Short signed recurrences at one prime](../../solved-conjectures/research/lehmer-mahler-measure/separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md#the-rank-of-the-observed-recurrence)

There is a stronger local form. On the same primes take **any** signed multiple of the marked $P$ with nonzero ends, degree $l\le\epsilon n$ and $w$ nonzero coefficients. Each disjoint block of $l+d$ sites has energy at least $\min(1/w,p^{-2/d})$. Otherwise the recurrence is exact on that block, by the identical Cauchy–Schwarz argument with coefficient norm $\sqrt w$. The first $d$ Hankel columns cover at least $l$ rows and must be independent by the same unique-factor and bilateral-extension proof. Thus at the original width we have simultaneously

```math
 g\gg\min\!\left(1,\left\lfloor\frac{n}{l+d}\right\rfloor
                  \min\{1/w,p^{-2/d}\}\right).                          \tag{3a}
```

For the shortest witness this gives $g\gg\min(1,n/(\ell+1)^2)$ if $d\ge2\ln p/\ln(\ell+1)$. With $d\ge2\ln p/\ln n$ it always gives $g\gg 1/(\ell+1)$, since both entries of the inner minimum are at least $1/n$ and $d\le\ell=o(n)$.

For the reverse estimate, put $G=\sum_{j<n}v_jv_j^{\mathsf T}$ in the marked integral power basis. We have

```math
  \sqrt{\det G}\le \binom nd^{1/2}d^{d/2}e^{(n-1)H}
                           \le (en)^{d/2} e^{nH}.                        \tag{5}
```

Indeed $G$ is the Gram sum of the coordinate columns. A $d$-column determinant is its conjugate power determinant divided by the power-basis Vandermonde determinant, of absolute value $\sqrt{|\mathop{\mathrm{disc}}P|}\ge1$. At conjugate $\lambda$ the numerator row has Euclidean norm at most $\sqrt d\max(1,|\lambda|)^{n-1}$. Now use Cauchy–Binet. Minkowski's first theorem on $G^{1/2}\Lambda$ gives a nonzero lift with squared norm at most $Cd(\sqrt{\det G}/p)^{2/d}$, with absolute $C$. Under the assumptions of (4) this is $\exp(-(2-o(1))\ln p/d)=o(1)$ by (5). Such a lift is a nontrivial character since the first $d$ sites give the identity basis. Its true wrapped energy is no larger than that squared norm, and $1-|\widehat\mu|^2\le\pi^2 E$. Since also $p^{-2/d}=o(1/n)$, (3) proves (4).

One can retain the height contribution deterministically for *every* fixed $m_0<2$ and all large primes along any sequence of marked monic irreducible nontorsion unit polynomials satisfying $M(P)\le m_0$ and $d=o(\ln p/\ln n)$. The estimate is

```math
        -\ln g=\frac{2(\ln p-nH)}{d}+O_{m_0}(\ln n).                    \tag{6}
```

Here the prime need only admit the specified root; (6) needs no density exclusion. The upper bound on $g$ again follows from (5). For the lower bound use the signed multiple of $P$ of degree $k=O_{m_0}(d\ln(2d))$ constructed in the linked short-recurrence estimate. If $E\le1/[4(k+1)]$, the same estimate shows that the minimal exact recurrence has degree $r\le k$, is divisible by $P$, and satisfies $e^{(n-2r+1)H}\le p(2\sqrt E)^r$. For large $p$ we have $n>2k$ and the relevant base $e^{(n-2r+1)H}/p$ is below one. Since $d\le r$, it follows that $E\ge e^{-O_{m_0}(\ln(2d))}(e^{nH}/p)^{2/d}/4$. Larger $E$ already satisfies this bound because $\ln p-nH\gg_{m_0}\ln p$ and $\ln p/d\gg\ln n$. Applying the energy-to-defect comparison proves (6). The input is the separation of the factors at this very prime, including when the selected signed multiple has repeated factors. [Deterministic separation and determinant bound (5)](../../solved-conjectures/research/lehmer-mahler-measure/separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md#the-rank-of-the-observed-recurrence) · [Earlier fixed positive gap exponents for the power-generator Cayley graph](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md)
