# Ordinary subset growth from the rate on one arithmetic progression

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`Y_m(y)`$ for the number of ordinary subset sums of $`1,y,\ldots,y^{m-1}`$. Set $`g=(\ln Y_n(x))/n`$ and

~~~math
 N=2\,600\,000,\qquad \epsilon=10^{-7},\qquad
 K(n)=12\left(\frac{\ln(32n)}{\ln\ln(32n)}\right)^3.
~~~

**One progression.** Take a prime $`K(n)\le k\le n`$ and $`w=\lfloor n/k\rfloor`$. At every eligible input,

~~~math
  0.018183\ \le\ \frac{\ln Y_w(x^k)}w\ \le\ \ln 2-0.01
  \quad\Longrightarrow\quad Y_n(x)>e^{n/55}.
~~~

Thus one intermediate growth rate on a progression suffices. There are also tests on collisions alone. If a row of step $`k`$ inside $`0,\ldots,n-1`$ contains two subsets with the same sum, then $`Y_n(x)>e^{n/55}`$ under any of these conditions

* $`k`$ prime and $`k\ge\max(5000,n/N)`$,
* $`k`$ any positive integer and $`k\ge n/6000`$,
* $`k`$ any positive integer, with the collision confined to at most 1326 consecutive sites of that row.

A mask is a set of positions in the original word. Call a nonempty mask $`J`$ deficient if the negative log of its largest atom for independent fair binary digits is at most $`|J|(\ln 2-0.01)`$. Log support at most that value also suffices. If distinct primes $`k_i\ge K(n)`$ each have a deficient mask contained in one residue class modulo $`k_i`$, then $`\prod_i k_i\ge n/N`$ implies $`Y_n(x)>e^{n/55}`$. The mask in each progression may have arbitrary gaps. [Earlier several-stride test using specified short returns](positive-binary-growth-from-sparse-returns-at-several-prime-strides.md)

## One algebraic unit for every mask

Suppose $`g\le1/55`$. The fixed-scale lift gives a nontorsion algebraic unit $`\alpha`$ marked by evaluation at $`x`$, of degree $`d<n/316`$ and log Mahler measure $`H<3/160`$. Its minimal polynomial divides every modular relation on the first $`n`$ positions whose coefficient two-norm is at most $`e^{12}`$. At the full word, $`n^{-1}\ln Y_n(\alpha)\le s=1/55+\epsilon`$. [Fixed-scale lift and Gaussian bound](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Degree bound for the same unit](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

For every mask of $`m`$ positions, at most $`e^{\epsilon m}`$ distinct native endpoints at $`\alpha`$ reduce to any one modular sum. Indeed in the fixed-scale construction the projected modular fiber lies in one lattice translate in a ball of radius $`\sqrt m/2`$. Intersect its difference lattice with the span of the projected masked axes. The rank is at most $`m`$ and the determinant bound $`e^{12j}`$ remains valid in rank $`j`$. Equal projections give equal native endpoints. The log of the number of projected points, divided by $`m`$, is bounded by

~~~math
 \frac{\pi}{4\cdot 2^{24}}
 -\ln\!\left(1-\exp[-e^{24}/(2e\cdot 2^{24})]\right)<\epsilon .
~~~

The Gaussian on a translated lattice is bounded by its centered sum even if the center of the ball has a perpendicular component. In particular a modular atom is at most $`e^{\epsilon m}`$ times the largest native atom, simultaneously for every mask. [Reduction of the Gaussian estimate to the mask rank](../2026-12-16/how-late-a-binary-entropy-deficit-must-start-at-small-totient-orders.md#the-same-polynomial-at-every-mask)

For a nontorsion unit $`\beta`$ of log measure $`h`$, every mask of $`m`$ distinct nonnegative powers has native peak probability at most $`\exp[-m I(h)]`$, where

~~~math
 z=\sqrt{1-e^{-2h}},\qquad
 I(h)=\tfrac12\big((1+z)\ln(1+z)+(1-z)\ln(1-z)\big).
~~~

Here is why the finite determinant estimate applies with missing sites. Start its Gram matrix at the identity on the power basis of degree $`D=\deg\beta`$. Append the columns for $`\beta^{D+j}`$ at the selected $`j`$ in increasing order. Multiplication by $`\beta^D`$ preserves atom masses. Before column $`v_j`$ the masked Gram matrix is at most the full Gram matrix through site $`j-1`$ in the positive semidefinite ordering. Consequently $`v_j^\mathsf{T}G^{-1}v_j`$ is at least its full-word value $`\rho_{j+1}-1`$. The latter is at least $`e^{2h}-1`$ because $`\sqrt{\rho_{j+1}}`$ is the least coefficient two-norm of a monic multiple of the minimal polynomial at that degree. Jensen's inequality bounds the norm below by its Mahler measure. The Gaussian single-column inequality, monotone in this quadratic form, now gives the stated peak bound. [Gram matrix comparison and the optimized single-column inequality](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md#comparing-the-gaussian-densities)

Taking $`\beta=\alpha^k`$, write $`H_k=\ln M(\alpha^k)`$. A deficient modular mask in one residue class can be shifted to a mask of powers of $`\beta`$ and gives $`I(H_k)\le\ln2-0.01+\epsilon`$. In particular $`H_k<\ln16`$. To check the margin at $`h=\ln16`$, put $`u=(1-\sqrt{255/256})/2<1/1000`$. Then $`\ln2-I(h)\le u(1-\ln u)<(1+\ln1000)/1000<0.008`$.

## The degree lost under any power

For any positive integer $`j`$ set $`a=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]`$, $`e=d/a`$, and $`W=n/a`$. Then

~~~math
             W>N,\qquad WH>26900,\qquad H_j=jH/a .
~~~

For the measure identity, every conjugate of $`\alpha^j`$ is the $`j`$th power of exactly $`a`$ conjugates of $`\alpha`$. In each such fiber the conjugates differ by roots of unity. Their product defines the relative norm $`\gamma=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^j)}(\alpha)`$ at the chosen embedding. It is a root of unity times $`\alpha^a`$, hence a nontorsion unit. Its degree is at most $`e`$ and $`\ln M(\gamma)\le H`$, by multiplying the local bounds on the norm. The signature-uniform height estimate therefore gives $`e>1180`$ and $`H>h_e=0.04914-0.004296\ln e`$. [Height estimate for every unit with log measure at most three over 160](ordinary-binary-subset-growth-through-1200000-positions.md#a-height-estimate-in-every-signature)

The native full-word estimate at $`\alpha`$ with parameters $`u=14`$, $`k=2`$ gives

~~~math
 s\ \ge\ H-0.000072+\frac dn(C-41H),\qquad C=\ln14+\tfrac32\ln2.
~~~

Its width condition $`42d\le n`$ holds. Suppose $`W\le N`$. Since $`C-41H>0`$, replacing $`d/n=e/W`$ by $`e/N`$ decreases the right side. We have $`e<W/316`$ and thus $`1-41e/N>0`$. Substituting $`h_e`$ for $`H`$ now yields $`s>f(e)=h_e-0.000072+(e/N)(C-41h_e)`$. For real $`u>0`$ one has $`f''(u)=0.004296(u^{-2}+41/(Nu))>0`$. Its tangent at $`3413`$ has positive slope and intercept greater than $`s`$, by the rational interval comparisons in the cited proof. This contradicts $`s>f(e)`$ and establishes the degree-index bound at every power. [Native full-word estimate and tangent inequalities](ordinary-binary-subset-growth-through-2600000-positions.md#the-explicit-prime-range)

For $`N<W\le16\,000\,000`$, the bound $`e<W/316`$ gives $`WH>W(0.04914-0.004296\ln(W/316))`$. This concave function exceeds $`27000`$ at both endpoints. At larger $`W`$, let $`u=W/316`$. The degree of $`\gamma`$ exceeds 1180 by the same signature-uniform estimate. Voutier's bound and monotonicity of $`\ln\ln v/\ln v`$ for $`v\ge16`$ give $`WH>(W/4)(\ln\ln u/\ln u)^3`$. This expression exceeds $`42000`$ at $`W=16\,000\,000`$ and increases thereafter, since its logarithmic derivative with respect to $`\ln W`$ is at least $`1-3/\ln u>0`$. These estimates imply the stated common bound. [Voutier's degree bound](https://arxiv.org/pdf/1211.3110#page=3)

## When one progression separates every row

For a prime $`k`$ with a deficient mask, let $`L=\mathbb Q(\alpha^k)`$. If $`\alpha^k=\nu^k`$ in $`L`$, then $`\mathbb Q(\nu)=L`$ and $`\nu`$ is a nontorsion unit with $`\ln M(\nu)=H_k/k`$. For $`k\ge K(n)`$ this contradicts Voutier. In degree $`D\ge16`$ his lower bound is $`\tfrac14(\ln\ln D/\ln D)^3`$, which exceeds $`(\ln16)/K(n)`$ since $`D\le d<32n`$ and $`4\ln16<12`$. In degrees 2 through 15 his alternative bound $`2/\ln^3(3D)`$ exceeds $`(\ln16)/K(n)`$ since $`K(n)\ge12e^3`$. The extension degree $`a_k=[\mathbb Q(\alpha):L]`$ is at most $`k`$. If $`a_k<k`$, the identity $`N_{\mathbb Q(\alpha)/L}(\alpha)^k=(\alpha^k)^{a_k}`$ and Bézout would make $`\alpha^k`$ a $`k`$th power in $`L`$. Thus $`a_k=k`$, and the minimal polynomial of $`\alpha`$ is a polynomial in $`T^k`$. [Prime-stride norm argument](positive-binary-growth-from-sparse-returns-at-several-prime-strides.md#why-the-product-of-the-strides-divides-the-degree)

For several such primes, all occupied exponents in the minimal polynomial are divisible by their product $`b`$. Writing the polynomial as $`Q(T^b)`$ shows that $`Q`$ is the irreducible minimal polynomial of $`\alpha^b`$ and $`a_b=b`$. Hence $`b<n/N`$, proving the several-stride assertion.

The same degree equality controls every modular sum of row endpoints. For any mask $`J`$, let $`A_r`$ consist of its modular subset sums using just the positions congruent to $`r\bmod k`$, with the factors $`x^r`$ included. In the sum map $`\prod_r A_r\to\mathbb F_p`$, every fiber has size at most $`e^{\epsilon |J|}`$. Indeed $`1,\alpha,\ldots,\alpha^{k-1}`$ are independent over $`L`$. A native endpoint determines every native row coordinate and hence every reduced row coordinate. Every modular tuple has a word representative formed by concatenating its row choices. The mask lifting bound on the number of native endpoints per modular value proves the claim. In particular a larger fiber on any mask, or $`\prod_r |A_r|>\exp(n(1/55+\epsilon))`$ on the full word, suffices for $`Y_n(x)>e^{n/55}`$ whenever a deficient mask has been observed at that prime stride.

Apply the tuple bound to the first $`kw`$ positions, with $`w=\lfloor n/k\rfloor`$. Each row has support $`Y_w(x^k)`$. If the upper inequality of the one-progression test holds, one of these rows is deficient. Thus $`k=a_k<n/N`$, $`w\ge N`$, and

~~~math
 \frac{\ln Y_w(x^k)}w
 \le\frac{n}{55kw}+\epsilon
 <\frac{1+1/N}{55}+\epsilon<0.018183 .
~~~

This contradicts the lower inequality in the test.

## Dissociation at large strides

Write $`w=\lceil n/k\rceil`$ for the longest row. A binary collision supplies a nonzero signed difference $`F`$ of degree less than $`w`$ with $`F(x^k)=0`$. A shift to residue zero preserves the equality and $`F(T^k)`$ has degree less than $`n`$. If $`w\le N`$, its two-norm is at most $`\sqrt w<e^{12}`$, so $`F(\alpha^k)=0`$. Consequently $`\deg(\alpha^k)<w`$ and $`H_k\le\ln M(F)\le\tfrac12\ln w`$, the last inequality by Jensen and Parseval.

The same argument applies to any consecutive subinterval of a row, using its length in place of $`w`$ after shifting the first position to zero. If that length is at most 1326, then $`e=\deg(\alpha^k)\le1325`$. The relative norm estimate yields $`H>h_e\ge h_{1325}>0.018255`$. But the native full-word inequality above gives $`H<s+0.000072<0.018254`$, since $`C-41H>0`$. This proves the short-progression assertion at every stride.

For prime $`k\ge\max(5000,n/N)`$ we have $`w\le N`$. Apply the preceding prime-stride norm argument directly in degree $`D<w`$. For $`D\ge16`$ the needed numerical comparison is

~~~math
 4\ln(\sqrt N)\left(\frac{\ln N}{\ln\ln N}\right)^3 <4877<5000 .
~~~

For $`2\le D<16`$, $`2/\ln^3(45)>\ln(\sqrt N)/5000`$. Thus $`a_k=k`$, contradicting $`n/a_k>N`$. For arbitrary integer $`k\ge n/6000`$, a collision would give $`H_k\le\tfrac12\ln6000`$. But the index estimate gives $`H_k=kWH/n\ge26900/6000>\tfrac12\ln6000`$. This proves dissociation of every such row at low total support, independently of the factorization of the stride.

There is an asymptotic version for a collision inside any progression of $`w`$ sites in the first $`n`$ positions. Uniformly over its positive integer stride, as $`w\to\infty`$,

~~~math
 g\ \ge\ (9/4-o(1))\left(\frac{\ln\ln w}{\ln w}\right)^3.
~~~

To check the assertion, a sequence violating it by a fixed amount in the leading constant would have $`g=O((\ln\ln w/\ln w)^3)`$, and hence $`g\ln w\to0`$. The moving-scale lift supplies a marked nontorsion unit with $`H\le g+O(e^{-c/g})`$ and lifts every signed collision of weight at most $`e^{c/g}`$, for some absolute $`c>0`$. In particular it lifts this collision. For $`\beta=\alpha^k`$ we get $`\deg\beta<w`$. The relative norm unit $`\gamma`$ above has degree at most $`\deg\beta`$ and log measure at most $`H`$. Along such a sequence its degree must tend to infinity, since bounded degree and bounded measure leave finitely many possible minimal polynomials and each nontorsion unit has positive log measure. Louboutin's height bound and eventual monotonicity then give $`\ln M(\gamma)\ge(9/4-o(1))(\ln\ln w/\ln w)^3`$. Combining the inequalities contradicts the fixed loss. For a bounded number of consecutive stride sites the same argument rules out $`g\to0`$, with a positive lower bound depending only on the width bound. [Moving lift and signed collisions](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Louboutin's estimate, as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

These implications give no unconditional positive constant on sequences that have no such collisions at bounded row width and whose tested row rates stay on the two allowed sides of the interval.
