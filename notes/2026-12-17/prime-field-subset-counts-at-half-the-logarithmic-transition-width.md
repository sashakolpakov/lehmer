# Prime-field subset counts at half the logarithmic transition width

For a prime $`p`$, write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Let $`H_P=\ln M(P)`$ and $`d_P=\deg P`$ for the minimal polynomial of a nontorsion algebraic unit. For a failing log threshold $`u`$, meaning that some $`H_P<u`$, put

~~~math
 T=T(u)=\min_{H_P\lt u}\frac{d_P\ln2}{u-H_P},\qquad
 n_0=\frac{(1+\varepsilon)T\ln T}{2\ln2}.
~~~

Fix $`\varepsilon>0`$. For every sufficiently small failing $`u>0`$, choose a minimizing polynomial of degree $`d`$. At every integer $`n\ge n_0`$, set $`X=2^{n-1}`$. At least $`X^{1-O_\varepsilon(u)}`$ distinct primes $`X<p<2X`$ admit a multiplier of order at least $`p^{1/2-O_\varepsilon(u)}`$ with

~~~math
           \frac{\ln Y_n(x)}n\le u+2n\,4^{-n/T}
                    \le u+O_\varepsilon(T^{-\varepsilon}\ln T).           \tag{1}
~~~

At the same multipliers, fewer than $`e^{nu}`$ residues capture a fraction at least $`1-\exp(-c d n^\rho)`$ of all binary words, where $`\rho=\min(\varepsilon,1)/4`$ and $`c>0`$ is absolute. For the **entire** support the strict inequality $`\ln Y_n(x)/n<u`$ holds outside an explicitly bounded set of thresholds. For fixed $`0<\delta<\min(1,\varepsilon)`$ and sufficiently large $`T_0`$, the exceptional set with $`T(u)\ge T_0`$ has Lebesgue measure at most $`(\ln2)T_0^{-\delta}/\delta`$ in $`u`$.

The leading coefficient of $`T\ln T`$ in this width bound is half the one in the earlier uniform strict estimate. The first failed dyadic score width $`D`$ can also be used as a sufficient width parameter because $`T<D`$. Every score at $`m\le T`$ is at least $`e^{mu}`$. The filtered theta period gives $`D=2^{1-v_2(Q(e^u))}`$ exactly. [Earlier strict estimate](ordinary-binary-subset-counts-at-the-width-measured-by-the-ternary-cusp.md#bounds-at-the-ordinary-prime-width) · [Dyadic denominator formula](the-dyadic-denominator-and-two-radii-of-a-threshold-theta-period.md#reading-the-first-failed-dyadic-width)

The resulting small supports also satisfy a restriction entirely in the prime field. Fix $`0<\sigma\le1`$. For all the multipliers in (1), $`Y=Y_n(x)\le\sqrt p`$ when $`u`$ is sufficiently small. Every affine translate of a multiplicative subgroup of order at most $`Y^{2-\sigma}`$ therefore contains at most $`O_\sigma(Y^{1-\sigma^2/32})`$ of their distinct sums. In particular the exceptional primes predicted here under a zero gap already obey this estimate. [Distinct-sum bound for covers by cosets](multiplicative-subgroups-containing-a-fraction-of-the-distinct-binary-sums.md#a-power-saving-for-covers-by-many-cosets)

## The support in characteristic zero

Testing a fixed competitor bounds the degrees and measures in the minimization for $`T`$, so a finite coefficient box supplies a minimizer. For a root $`\alpha`$ of this polynomial write $`H=\ln M(\alpha)`$. Then $`u=H+d\ln2/T`$, and $`n\ge d`$ throughout the indicated range for small $`u`$. Represent the first $`n`$ powers by the columns of an integer matrix $`C`$ in the power basis of $`\mathbb Z[\alpha]`$. The first $`d`$ columns form the identity. Writing $`V=CC^{\mathsf T}`$, the conjugate Vandermonde determinant and the row form of Hadamard's inequality give $`\det(V)^{1/2}\le n^{d/2}e^{(n-1)H}/\sqrt{|\mathop{\mathrm{disc}}P|}`$. The zonotope volume bound for the binary endpoints and $`|\mathop{\mathrm{disc}}P|\ge1`$ yield

~~~math
 Y_n(\alpha)\le2^d\binom nd^{1/2}\det(V)^{1/2}
       \le e^{nH}\left(\frac{2\sqrt e\,n}{\sqrt d}\right)^d .             \tag{2}
~~~

[Volume bound in the integral power basis](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

Put $`z=d/n`$. Subtracting $`u`$ from the normalized log of (2) gives an upper bound of $`(z/2)\ln(4en\,4^{-n/T}/z)`$. The maximum of $`z\ln(a/z)`$ over $`z>0`$ is $`a/e`$. This proves the first inequality in (1). The function $`n4^{-n/T}`$ is decreasing above $`T/\ln4`$. Its value at $`n_0`$ is $`O_\varepsilon(T^{-\varepsilon}\ln T)`$. At a failing sequence $`u\downarrow0`$, the degree bound $`\ln d\gg u^{-1/3}\ln(1/u)`$ and $`T\ge d`$ make this error smaller than every fixed power of $`u`$. [Degree estimate for the minimizing unit](ordinary-binary-subset-counts-at-the-width-measured-by-the-ternary-cusp.md#the-transition-in-the-actual-scores)

## The exceptional thresholds for the strict inequality

Consider $`r(s)=\min_P(H_P+d_P\ln2/s)`$ on $`s>0`$. Only finitely many candidates can minimize on any compact subinterval, since one fixed competitor bounds both their degrees and their measures there. The function is continuous and strictly decreasing, with $`r(T(u))=u`$. Off a locally finite set of crossings the minimizing slope in $`1/s`$ is unique. Writing its degree as $`d(s)`$, one has $`-r'(s)=d(s)\ln2/s^2`$. Crossings contribute zero measure. Hence the set of thresholds for which $`s=T(u)\ge T_0`$ and $`d(s)<s^{1-\delta}`$ has measure at most

~~~math
             \int_{T_0}^\infty\frac{(\ln2)s^{1-\delta}}{s^2}\,ds
                  =\frac{\ln2}{\delta}T_0^{-\delta}.                      \tag{3}
~~~

Elsewhere $`d\ge T^{1-\delta}`$. At $`n_0`$, the logarithm of $`2\sqrt e\,n_0/\sqrt d`$ is at most $`(1+\delta)\ln T/2+O_\varepsilon(\ln\ln T)`$. For large $`T`$ it is strictly less than $`n_0\ln2/T`$. The function $`\ln(2\sqrt e\,n/\sqrt d)/n`$ decreases on the whole range $`n\ge n_0`$. Thus (2) gives $`\ln Y_n(\alpha)/n<H+d\ln2/T=u`$ at all those widths. If the infimum is zero, take $`T_0=T(v)`$ to cover $`0<u\le v`$ in (3). The degree estimate implies the exceptional measure is $`o(v^A)`$ for every fixed $`A>0`$ as $`v\downarrow0`$.

## Concentration of fair binary words and transfer to primes

Let $`\xi`$ have independent fair bits. Each unit projection of $`V^{-1/2}C(\xi-\mathbf1/2)`$ has tail at most $`2e^{-2y^2}`$ at distance $`y`$ because the rows of $`V^{-1/2}C`$ are orthonormal, so the squared coefficients of each projection sum to one in Hoeffding's inequality. A $`1/2`$-net of the unit sphere of cardinality at most $`5^d`$ then puts all but $`\exp(-c d n^\rho)`$ of the words in the ellipsoid of radius $`\sqrt d\,n^{\rho/2}`$ in the $`V^{-1}`$ norm around their mean. Since $`V\ge I`$, centering disjoint unit cubes at its lattice points adds at most $`\sqrt d/2`$ to this radius. The Euclidean unit ball has volume at most $`(C_1/\sqrt d)^d`$. The enlarged ellipsoid therefore contains those cubes with total volume at most $`(C_2 n^{\rho/2})^d\det(V)^{1/2}`$, with absolute constants $`C_1,C_2`$. At $`n_0`$ and thereafter, $`\ln(C_2 n^{(1+\rho)/2})/n<\ln2/T`$ since $`\rho<\varepsilon`$. The bound on $`\det V`$ from (2) proves that fewer than $`e^{nu}`$ endpoints carry the stated probability.

For transfer to primes write $`A_n=(d+1)\ln(2n)`$. The inequalities $`d\le uT/\ln2`$ and $`\ln(2n)/n=O_\varepsilon(1/T)`$ for $`n\ge n_0`$ give $`A_n=O_\varepsilon(un)=o(n)`$ as $`u\downarrow0`$, uniformly in $`n`$. The root field has discriminant at most $`d^d e^{(2d-2)H}`$ and $`H<u`$. The moving-field prime-ideal estimate on this dyad therefore gives $`Xe^{-O(A_n)}`$ distinct primes with a reduced root of order at least $`\sqrt p\,e^{-O(A_n)}`$. Its range condition follows from $`\ln(|\mathop{\mathrm{disc}}\mathbb Q(\alpha)|d^d)\ll A_n=o(n)`$. The estimate allows a possible exceptional real zero and removes small orders by the norms of $`\alpha^i-1`$. Every nonzero native difference of binary endpoints has absolute norm at most $`n^d e^{(n-1)H}`$, whose logarithm is $`O_\varepsilon(un)<\ln X`$ for sufficiently small $`u`$. Thus at these roots the entire partition of words by their sums agrees with the one at $`\alpha`$. This transfers the strict bound, the bound (1), and the concentration statement. [Prime-ideal count with moving discriminant and degree](the-natural-prime-cycle-minimum-at-almost-every-range-of-ordinary-widths.md#an-unconditional-prime-count-for-the-moving-fields) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/abs/1803.02823)
