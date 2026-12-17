# The relative coefficient error of a Fricke model for the raw integer scores

For a minimal polynomial $`P`$ of a nontorsion algebraic unit, write $`P^{[n]}`$ for the monic polynomial obtained by raising every root to its $`n`$th power with multiplicity. Put

~~~math
 G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1,\qquad h=\inf_P\ln M(P),
~~~

where the norm sums the absolute coefficients. Let $`F`$ be an integral-weight meromorphic modular form on $`\Gamma_0(N)`$, meromorphic at the cusps and a Fricke eigenform. Write $`a_n`$ for its coefficients in the ordinary Laurent expansion in $`q=e^{2\pi iz}`$ at infinity. Interior poles and complex coefficients are allowed.

**Theorem.** At every integer level $`N\ge1`$,

~~~math
 \limsup_{n\to\infty}\left|\frac{a_n}{G_n}-1\right|<1
 \quad\Longrightarrow\quad h\ge\frac{2\pi}{\sqrt N}.
~~~

In particular, for every $`1\le N\le1497`$ the infimum over these forms of the displayed upper limit is exactly one, attained by the constant form of weight zero. This includes the level 31 of the benchmark parity selector. The obstruction concerns the ordinary integer coefficients before extracting parity or taking logarithms. [Level-31 selector](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Earlier obstruction to exact modularity at every level](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md)

## Coefficient growth and the positive real singularity

For $`d=\deg P`$ and $`H=\ln M(P)`$, the individual score lies between $`2^d e^{nH}`$ and $`4^d e^{nH}`$. Testing each fixed polynomial and taking the infimum gives $`G_n^{1/n}\to e^h`$. We also have $`G_n\ge\exp(c n^{2/3})`$ for some absolute $`c>0`$. Indeed the effective Dobrowolski bound implies $`H\ge c_0/\sqrt d`$ in large degree, and bounded-degree finiteness gives the same inequality after reducing $`c_0>0`$ in small degree. When $`d\ge n^{2/3}`$ the degree penalty suffices. When $`d<n^{2/3}`$ the term $`nH`$ suffices. [Voutier, effective height bound](https://arxiv.org/pdf/1211.3110#page=3)

Under the hypothesis there are constants $`c_1,c_2>0`$ with $`c_1G_n\le\Re a_n\le |a_n|\le c_2G_n`$ for all sufficiently large $`n`$. Thus the series for $`F`$ and the series with coefficients $`\Re a_n`$ both have radius $`R=e^{-h}`$ after their finite principal parts are removed.

If $`h=0`$, then $`F`$ has no pole in the upper half-plane since its Laurent expansion converges throughout the punctured unit disk. A modular form holomorphic there and meromorphic at the finitely many cusps satisfies $`|a_n|\le\exp(O_F(\sqrt n))`$. To see this, reduce $`x+iy`$ to the standard modular fundamental domain using $`\mathrm{SL}_2(\mathbb Z)`$. For $`0<y<1`$ the new height $`v`$ lies between $`\sqrt3/2`$ and $`1/y`$ by the imaginary-part formula. The finitely many slash transforms coming from coset representatives are bounded by $`O_F(e^{C_Fv})`$ on the fundamental domain, by compactness and their cusp expansions. The factor from the weight costs at most a fixed power of $`1/y`$. Integrating for $`a_n`$ at $`y=1/\sqrt n`$ gives the claim. This contradicts $`\Re a_n\ge c_1\exp(c n^{2/3})`$. [Milne, fundamental domains and Fourier expansions](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Hence $`R<1`$. Pringsheim's theorem applied to the eventually positive coefficients $`\Re a_n`$ gives a singularity at the positive real point $`q=R`$. In fact the original form has a pole there. If its Laurent germ $`F(q)`$ were regular at $`R`$, so would $`\overline{F(\bar q)}`$, giving a continuation of their half sum through $`R`$. Meromorphy of the original form in the punctured disk then makes its singularity a pole. Equivalently, $`F`$ has an upper-half-plane pole at $`iy_*`$ for $`y_*=h/(2\pi)`$, and none at any height greater than $`y_*`$.

The Fricke transformation $`z\mapsto-1/(Nz)`$ takes this pole to $`i/(Ny_*)`$. Its weight factor is nonzero at every interior point. Therefore $`1/(Ny_*)\le y_*`$, which proves the theorem. Finally the degree-ten trial has measure below $`1.1763`$, and $`(2\pi/\ln(1.1763))^2>1497`$. This excludes strict relative error below one through the asserted levels. At larger levels the implication gives a positive gap if the relative approximation can be established. [Degree-ten measure](https://doi.org/10.1080/10586458.2008.10128872)

## When an arithmetic model would imply a first drop

Suppose the Laurent coefficients of the model all lie in a number field. A strict upper limit below one now forces

~~~math
                 1\lt e^h\lt M(P_{10}),\qquad e^h\text{ transcendental},
~~~

where $`P_{10}`$ is the degree-ten benchmark. This conclusion applies on every finite-index subgroup with an ordinary Laurent expansion, even without a Fricke symmetry. In addition, some pole on $`|q|=e^{-h}`$ must have order at least two. Thus models with algebraic coefficients in a fixed number field and only simple interior poles have optimal relative error one across all levels.

Indeed the positive real pole used above only requires the finite-index modular and relative approximation hypotheses. For weight $`k`$ and trivial character, $`U=F^{12}/\Delta^k`$ is algebraic over $`\mathbb C(j)`$ by the finite map of compact modular curves. A finite-order character is handled by restriction to its kernel. Since $`U,j`$ have Laurent coefficients in a number field, a nonzero relation $`A(j,U)=0`$ can be taken over that field. To see this, keep the finitely many monomials occurring in a complex relation, expand them at infinity, and choose finitely many rows spanning the coefficient linear system. The resulting kernel already contains a nonzero vector over the coefficient field. The function $`U`$ has a pole at $`R`$ since $`\Delta`$ has no interior zero. Dividing the relation by its highest power of $`U`$ shows that $`j(R)`$ is a root of its nonzero leading coefficient, hence algebraic. The Mahler–Manin theorem says $`j(q)`$ is transcendental at each algebraic nome $`0<|q|<1`$. Therefore $`R`$ and $`e^h`$ are transcendental. Every individual measure here is algebraic by its root product, so the infimum is unattained and strictly smaller than the benchmark. Some unit consequently has measure less than the benchmark. [Mahler–Manin transcendence theorem](https://www.numdam.org/item/JTNB_1999__11_1_73_0/)

Finally, if every pole on $`|q|=R`$ were simple, subtracting their finitely many principal parts gives a Laurent function regular through that circle. Thus $`a_n=O(R^{-n})`$. The relative fit and the score lower bound imply $`2^{d_n}e^{nh}\le G_n=O(e^{nh})`$ for the winning degree $`d_n`$. These winners have bounded degree and bounded measure, so only finitely many of their minimal polynomials occur. A repeated winner along an unbounded subsequence has measure exactly $`e^h`$, contradicting transcendence. No relative approximation meeting the theorem's hypothesis has been established for the raw scores.
