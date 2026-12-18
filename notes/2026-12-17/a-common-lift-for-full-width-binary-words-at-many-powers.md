# A common lift for full-width binary words at many powers

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`E_n(y)`$ for minus the logarithm of the largest atom of $`\sum_{i=0}^{n-1}\epsilon_i y^i`$, where the digits are independent fair bits. The log number of distinct sums is at least $`E_n(y)`$. All logarithms without a base are natural.

Put

~~~math
 J=\left\lfloor\frac{(\ln n)^{3/2}}{(\ln\ln n)^2}\right\rfloor,
 \qquad s_n=\frac{\ln\ln n}{(\ln n)^{3/2}} .
~~~

**Theorem.** There is an absolute $`c>0`$ such that at every sufficiently large prime, either $`E_n(x)\ge cns_n`$ or

~~~math
 E_n(x^k)\ge cns_n
 \quad\text{for all primes }J/2\le k\le J
 \text{ apart from a set whose product is at most }n .
~~~

Thus the possible exceptions number at most $`\ln n/\ln(J/2)`$, a vanishing fraction of the primes in this interval. Each powered word still has the full $`n`$ independent bits. The exponent $`s_n`$ exceeds the usual degree-bound scale $`(\ln\ln n/\ln n)^3`$ by a factor asymptotic to $`J`$. The theorem provides this improvement at the original multiplier or at almost every indicated power. The exponent still tends to zero.

## A single polynomial on a longer interval

Write $`g=E_n(x)/n`$, $`L=\ln p`$. There are absolute $`a,C>0`$ and $`w_0`$ with the following property. Let $`J\ge1`$ be an integer and choose $`w_0\le w\le L`$ satisfying

~~~math
                Jg\big(w+\ln(2J)\big)\le a .
~~~

There is one nontorsion algebraic unit $`\alpha`$ of degree at most $`\lfloor L/w\rfloor<n`$ with a reduction map $`\mathbb Z[\alpha]\to\mathbb F_p`$ carrying $`\alpha`$ to $`x`$. For any $`m`$-element mask of exponents in $`[0,Jn)`$, each residue of its ordinary binary sums has at most $`\exp(m\varepsilon_w)`$ distinct lifts among its sums at $`\alpha`$, where $`\varepsilon_w=C(1+w)e^{-2w}`$. In particular, simultaneously for all $`1\le k\le J`$,

~~~math
 0\le E_n(\alpha^k)-E_n(x^k)\le n\varepsilon_w .
~~~

The same inequality holds for the difference of the log support sizes. When $`m\varepsilon_w<\ln2`$ even the partitions of the masked words by equality of sums coincide.

To prove the assertion, identify an integer word of length $`t`$ with a polynomial of degree below $`t`$. Let $`\Lambda_t`$ be the kernel lattice of evaluation at $`x`$ modulo $`p`$. It has covolume $`p`$. Choose a primitive sublattice $`M_t`$ of $`\Lambda_t`$ minimizing $`\ln\det M_t-w\,\mathrm{rank}(M_t)`$, with largest rank in case of a tie. Write $`V_t`$ for its rational span, $`b=\lfloor L/w\rfloor`$, and $`k_t=t-\dim V_t`$. Each rank-$`j`$ quotient of $`M_t`$ by a primitive sublattice has determinant at most $`e^{wj}`$ in the orthogonal quotient metric, by comparison with that sublattice. The projected lattice $`\Gamma_t`$ of $`\Lambda_t`$ off $`V_t`$ has every positive rank-$`j`$ sublattice of determinant strictly greater than $`e^{wj}`$, by comparison with the saturated inverse image. Since $`\det M_t\ge1`$ and $`\det M_t\det\Gamma_t=p`$, this gives $`k_t\le b`$. The embeddings of words $`F\mapsto F`$ and $`F\mapsto TF`$ send $`V_t`$ into $`V_{t+1}`$. A nonzero image after projection off $`V_{t+1}`$ would have determinant both greater than $`e^{wj}`$ by the projected bound and at most $`e^{wj}`$ by contraction of the quotient of $`M_t`$. These facts hold at every width for the same cutoff $`w`$. [Scalar filtration and projection bounds](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

We show $`k_t>0`$ throughout $`Jn\le t\le Jn+b+1`$. Take $`w_0`$ large enough that $`b+1\le n`$ at sufficiently large $`p`$, so $`t\le(J+1)n`$. If $`k_t=0`$, every sublattice of the dual of $`e^{-w}\Lambda_t`$ has determinant at least one, by the quotient condition. The Euclidean covering bound gives representatives for all $`p`$ evaluation classes of norm at most $`A e^w\sqrt t`$, hence one-norm at most $`R=Ae^wt`$, with $`A`$ absolute. Indeed one can subtract a lattice point from an integer representative. Translate any fiber of the $`Q`$-digit cube by these representatives. All $`p`$ translates are disjoint by evaluation, and their unit cells lie in the Minkowski sum of a cube of side $`Q`$ and the one-norm ball of radius $`R`$. Dividing its volume by $`Q^t`$ gives $`\sum_{i=0}^t\binom ti(2R/Q)^i/i!\le\exp(2\sqrt{2tR/Q})`$, by summing the outer simplices of the cube. Thus the largest uniform $`Q`$-digit atom is at most $`p^{-1}\exp(2t\sqrt{2Ae^w/Q})`$. [Euclidean covering bound, Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Take the least power of two $`Q=2^u\ge C_0 e^w(J+1)^2`$ for a sufficiently large absolute $`C_0`$. Since $`n/L`$ is bounded, the last atom is at most $`e^{-3L/4}`$, with $`u\ll w+\ln(2J)`$. On the other hand, the $`Q`$-digit word is a sum of $`u`$ independent, scaled binary words. Each splits into at most $`J+1`$ independent blocks of length at most $`n`$. Shortening a block can only increase its largest atom. Choosing a maximizing value in every block gives a $`Q`$-digit atom at least $`\exp[-u(J+1)ng]`$. The hypothesis with small enough $`a`$ contradicts the upper bound. This estimate accounts for the growing ratio $`t/L`$.

For $`t\ge Jn`$, $`V_t\ne0`$ since $`b<n`$. Its top degree gives $`\dim(V_t+TV_t)\ge1+\dim V_t`$, so $`k_{t+1}\le k_t`$. Two consecutive positive codimensions agree at some $`Jn\le t\le Jn+b`$. Equality of dimensions there gives $`V_t=D\,\mathbb Q[T]_{<\dim V_t}`$ for a primitive integral $`D`$ of degree at most $`k_t`$. Indeed when $`\dim V_t>1`$, the subspace $`U=\{F\in V_t:TF\in V_t\}`$ has codimension one and $`U+TU=V_t`$, giving the claim by induction from a line. Every integral point in $`V_t`$ vanishes at $`x`$. Otherwise $`M_t=\Lambda_t\cap V_t`$ has index $`p`$ in the full integer points of $`V_t`$, hence determinant at least $`p`$, contradicting $`\det\Gamma_t>1`$. In particular $`D(x)=0`$.

For a mask of $`m`$ sites, project its cube off $`V_t`$ and let $`U`$ now denote the span of its projected coordinate axes. The projections of a single residue lie in a translate of $`\Gamma_t\cap U`$, of rank at most $`m`$, and within $`\sqrt m/2`$ of the projected cube center. The determinant bound inherited from $`\Gamma_t`$ gives at most $`\exp(mC(1+w)e^{-2w})`$ such points. In detail, majorize the ball indicator by the centered Gaussian at parameter $`s^2=e^{2w}/(4\mathrm e(1+w))`$ times $`\exp(\pi m/(4s^2))`$. The shifted Gaussian sum is bounded by its unshifted sum by Poisson summation, after orthogonal projection of the center onto the affine span. The Gaussian-mass bound for the scaled lattice $`e^{-w}(\Gamma_t\cap U)`$ gives an additional factor at most $`(1-\exp[-e^{2w}/(2\mathrm e s^2)])^{-m}`$. [Masked lattice argument](../2026-12-16/how-late-a-binary-entropy-deficit-must-start-at-small-totient-orders.md#the-same-polynomial-at-every-mask) · [Gaussian bound, Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

On the original $`n`$ positions a largest residue fiber has $`2^n e^{-ng}`$ words, more than $`\exp(n\varepsilon_w)`$ when $`w_0`$ is large and $`a`$ small. Two words in it have identical projections, so $`D`$ divides their nonzero signed difference. The outermost nonzero coefficients of the difference are units. Since $`D(x)=0`$ and $`x\ne0`$, some irreducible factor $`P`$ of $`D`$ vanishing at $`x`$ is a monic unit polynomial after its sign is fixed. Each fiber at each mask has at most $`\exp(m\varepsilon_w)`$ values at a root $`\alpha`$ of $`P`$, since equal projections give differences divisible by $`P`$. Reduction is deterministic in the other direction. The support and largest-atom inequalities follow, the latter by subdividing any largest residue fiber.

If $`\alpha`$ is a root of unity, its order is a multiple of the order of $`x`$, hence at least $`n`$. Its original $`n`$-site largest atom is then at most $`e^{-c_1 n}`$ for some absolute $`c_1>0`$: retain the first $`\lfloor n/B\rfloor`$ sites for a sufficiently large fixed $`B`$ and apply the uniform finite estimate for high-order roots of unity. This contradicts $`E_n(\alpha)\le n(g+\varepsilon_w)`$ on increasing $`w_0`$ and decreasing $`a`$. The positions $`0,k,\ldots,(n-1)k`$ fit inside $`[0,Jn)`$ at every $`k\le J`$, proving the full-width assertion. [Native cyclotomic prefix bound](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

## Amplification at prime strides

Take $`J`$ and $`s_n`$ as in the theorem and $`w=4\ln\ln n`$. If $`g<c s_n`$, then $`Jg(w+\ln(2J))\le a`$ for a small enough absolute $`c`$, and $`\varepsilon_w=o(s_n)`$. Let $`P`$ be the common minimal polynomial, of degree $`d<n`$. For a prime $`k\in[J/2,J]`$ let $`\beta=\alpha^k`$ and $`K=\mathbb Q(\beta)`$. If $`[\mathbb Q(\alpha):K]=k`$ then $`P(T)`$ is the minimal polynomial of $`\beta`$ composed with $`T^k`$, by the degrees and common root. Such primes all divide $`d`$ and their product is at most $`d`$.

For every remaining prime the relative degree $`a_k`$ lies between one and $`k-1`$. The norm $`z=N_{\mathbb Q(\alpha)/K}(\alpha)`$ satisfies $`z^k=\beta^{a_k}`$. Choose integers $`u,v`$ with $`u a_k+vk=1`$. Then $`\gamma=z^u\beta^v\in K`$ satisfies $`\gamma^k=\beta`$. It is a nontorsion algebraic unit and $`\mathbb Q(\gamma)=K`$. Multiplication over embeddings into the complex numbers now gives $`\ln M(\beta)=k\ln M(\gamma)`$. Voutier's theorem gives, uniformly in $`2\le[K:\mathbb Q]\le n`$,

~~~math
 \ln M(\gamma)\gg \ell_n,\qquad
 \ell_n=\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

For degrees at least 16 use the decreasing ratio $`\ln\ln d/\ln d`$, and for bounded degrees use positive separation from one by finiteness at bounded measure. Degree one is impossible for a nontorsion rational unit. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

The native largest-atom inequality gives $`E_n(\beta)/n\ge I(\ln M(\beta))`$, where $`I`$ is increasing with $`I(v)/v\to1`$ as $`v\downarrow0`$. Thus $`E_n(\beta)/n\gg \min(1,k\ell_n)`$. Since $`J\ell_n\sim s_n`$, transfer at the same full width gives $`E_n(x^k)/n\gg s_n`$, as claimed after fixing a common $`c`$ for both alternatives. The prime number theorem gives $`\asymp J/\ln J`$ primes in the indicated interval, whereas $`J/\ln n\to\infty`$. A uniform positive exponent at the original $`x`$ remains open. [Native atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
