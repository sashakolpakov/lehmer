# Predicting cyclotomic endpoints from the covariance of native binary fibers

Let $`U=(U_0,\ldots,U_{n-1})`$ consist of independent fair bits and let $`Z`$ be their ordinary subset-sum endpoint. Write $`Y=|\mathop{\mathrm{supp}}Z|`$. Use any real orthogonal projection $`\Pi`$ for which $`\Pi U`$ is determined by $`Z`$. At a native algebraic number one can take the projection onto the real row space of its power-basis matrix. Its complexification contains the geometric vectors of every conjugate. The same choice works at a prime multiplier whenever every actual binary collision lifts to that number. One can also use the orthogonal complement of the real span of all differences of equal-endpoint words, computed entirely from the finite partition.

For $`q\ge3`$, put $`r_q=\varphi(q)`$, write $`v(w)=(1,w,\ldots,w^{n-1})`$, and define a geometric mean over primitive roots

~~~math
 G_q=\left(\prod_{\mathop{\mathrm{ord}}(w)=q}
                  \|(I-\Pi)v(w)\|_2^2\right)^{1/r_q}.
~~~

The following bounds turn approximate matches to root-of-unity directions into positive ordinary growth. They permit separate matches to different conjugates and disagreement between cyclotomic endpoints for some colliding pairs.

## Decoding one cyclotomic endpoint

Let $`W_q=\sum_j U_j\zeta_q^j`$ for one primitive root $`\zeta_q`$. There is a function of $`Z`$ that recovers $`W_q`$ with probability at least $`1-G_q/2`$. In particular, when $`G_q<2`$,

~~~math
              Y\ge (1-G_q/2)\,2^{\lceil\min(n,q)/20\rceil}.       \tag{1}
~~~

To prove this, resample $`U'`$ independently inside the fiber conditional on the same $`Z`$. Since the global covariance of $`U`$ is $`I/4`$ and $`\Pi U`$ is known, for any complex $`v`$ one has

~~~math
 \mathbb E\mathop{\mathrm{Var}}(v^{\mathsf T}U\mid Z)
            \le \tfrac14\|(I-\Pi)v\|_2^2 .                       \tag{2}
~~~

Indeed use the known linear part and the mean of the remaining part as a trial predictor. The variance uses squared complex modulus. For the actual return $`F(T)=\sum(U_j-U'_j)T^j`$, (2) gives $`\mathbb E|F(w)|^2\le\|(I-\Pi)v(w)\|_2^2/2`$. If $`F(\zeta_q)\ne0`$, its field norm is a nonzero integer. Take the geometric mean of $`|F(w)|^2`$ over the primitive roots, then apply Hölder before inserting (2). This gives $`\Pr\{F(\zeta_q)\ne0\}\le G_q/2`$. In each fiber the best single prediction succeeds at least as often as an independent draw from the conditional distribution. The global probability of any one value of $`W_q`$ is at most $`2^{-\lceil\min(n,q)/20\rceil}`$. Indeed among the first $`\min(n,q)`$ distinct roots this many binary positions have all their sums distinct, by proportional extraction (the binary entropy at $`1/20`$ is less than $`1/5`$). Condition on all other bits. With at most $`Y`$ predictions available this proves (1). [Entropy and proportional extraction for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## An entropy transfer allowing growing residuals and multiple orders

Let $`\mathcal Q`$ be any nonempty finite set of distinct orders at least three, put $`R=\sum_{q\in\mathcal Q}r_q`$, and define

~~~math
 B_q=\frac{r_q}{2}\ln(1+G_q)+\frac12\ln(\pi r_q)+\frac1{6r_q}.
~~~

Then

~~~math
 \ln Y\ge
 \max\left\{\min(n,R)\ln 2,\ \frac{\max_{q\in\mathcal Q}\min(n,q)}5\right\}
                         -\sum_{q\in\mathcal Q} B_q .              \tag{3}
~~~

One can take $`B_q=0`$ whenever $`G_q=0`$. For example, if a single $`q\ge n`$ has $`r_q=o(n)`$ and $`r_q\ln(1+G_q)\le (2/5-2c)n`$ for a fixed $`c>0`$, then $`\ln Y\ge(c-o(1))n`$. The geometric mean may grow to infinity. If $`R\ge n`$, the first term in (3) uses the full $`n\ln2`$ even when all individual orders are smaller than $`n`$.

For the proof use the real conjugate-symmetric embedding space of $`\mathbb Q(\zeta_q)`$, of dimension $`r=r_q`$, with the ordinary Euclidean norm summed over all embeddings. Write $`L_w=\|(I-\Pi)v(w)\|^2`$. Suppose first all $`L_w>0`$. Multiply embedding coordinate $`w`$ by $`\sqrt{G_q/L_w}`$. Conjugate coordinates have equal positive scales, whose product is one. Any two different scaled algebraic integers are now separated by Euclidean distance at least $`\sqrt r`$, by their nonzero integral norm and the arithmetic–geometric mean inequality on squared coordinate lengths. The scaled endpoint has mean square prediction error at most $`rG_q/4`$ by (2).

Add independent uniform noise on the Euclidean ball of radius $`\sqrt r/2`$. Its translates at the possible endpoints have disjoint interiors. Its entropy is the logarithm of the ball volume $`\pi^{r/2}(\sqrt r/2)^r/\Gamma(1+r/2)`$, and its expected squared norm is $`r^2/[4(r+2)]`$. Consequently the increase of conditional differential entropy above this noise entropy is exactly $`H(W_q\mid Z)`$. Bounding differential entropy using the Gaussian of equal mean square error, followed by Jensen over $`Z`$, gives

~~~math
 H(W_q\mid Z)\le
  \frac r2\ln\!\left(\frac{2e}{r}\left(G_q+\frac{r}{r+2}\right)\right)
                  +\ln\Gamma(1+r/2)\le B_q.
~~~

The second inequality uses the upper Stirling bound with remainder $`1/(6r)`$ at $`r/2`$. If any $`L_w=0`$, that embedding of the endpoint is already determined by $`Z`$, and a field embedding is injective. This proves the zero-error convention.

Set $`W=(W_q)_{q\in\mathcal Q}`$. The joint observation is injective on the first $`\min(n,R)`$ bits once the other bits are fixed. Equality would give a nonzero polynomial of degree less than $`R`$ divisible by the product of the distinct cyclotomic polynomials of total degree $`R`$. Thus $`H(W)\ge\min(n,R)\ln2`$. For each individual $`q`$ the distinct-root entropy theorem also gives $`H(W_q)\ge\min(n,q)/5`$, by conditioning on the other bits. Now $`\ln Y\ge H(Z)\ge H(W)-H(W\mid Z)`$, and conditional subadditivity yields (3).

One can also use the covariance of a **single largest native fiber** $`A`$. In $`G_q`$ replace each $`L_w`$ by $`4\mathop{\mathrm{Var}}_A(v(w)^{\mathsf T}U)`$, for $`U`$ uniform in $`A`$, and call the resulting entropy bounds $`B_{A,q}`$. The same spherical-noise calculation within $`A`$ bounds $`H_A(W_q)\le B_{A,q}`$. If $`a_W`$ is the largest unconditional atom of the joint cyclotomic endpoint, each of its fibers contains at most $`2^na_W`$ words. The chain rule gives $`\ln|A|\le H_A(W)+\ln(2^n a_W)`$. Hence

~~~math
 \ln Y\ge -\ln a_W-\sum_q B_{A,q}
 \ge (\ln2)\max\left\{\min(n,R),\ \max_q\lceil\min(n,q)/20\rceil\right\}
                     -\sum_q B_{A,q}.
~~~

For the last inequality condition on the bits outside the first $`\min(n,R)`$ sites, or outside a dissociated set at one order. This version uses signed collision covariances inside the chosen fiber and allows its directions of small conditional variance to differ between embeddings.

For an angular version, suppose a proportion $`\delta`$ of the primitive roots $`w`$ have a conjugate $`\beta_w`$ on the unit circle within angular distance $`\eta`$. Take a projection whose complexified range contains the corresponding conjugate vectors, as the native power-basis projection does. Then

~~~math
       G_q\le n\min\{1,n^2\eta^2/3\}^{\delta} .                  \tag{4}
~~~

Indeed each such squared residual is at most $`\|v(w)-v(\beta_w)\|^2\le\eta^2\sum_{j<n}j^2\le n^3\eta^2/3`$, and every residual is at most $`n`$. For $`q\ge n`$ and fixed $`\delta>0`$, taking $`\eta\le n^{-1-1/(2\delta)}`$ already gives $`G_q\le3^{-\delta}<1`$ and hence the exponential bound (1). The exact projection formula allows off-circle roots, nonuniform distances and linear combinations of conjugate rows.

## One finite calculation that applies at every longer native width

Let $`\alpha`$ be an algebraic unit. List its distinct strictly contracting conjugates $`\beta_1,\ldots,\beta_s`$. Fix a block length $`b`$. For each primitive root $`w`$ used above define

~~~math
 C_{ij}=(1-\overline{\beta_i}\beta_j)^{-1},\qquad
 g_i(w)=\sum_{j=0}^{b-1}(\overline{\beta_i}w)^j,\qquad
 D(w)=b-g(w)^* C^{-1}g(w).
~~~

Take $`D(w)=b`$ for an empty list of contracting conjugates. This squared residual has no limiting operation. It is the distance squared in $`\ell^2(\mathbb N_0)`$ from the vector $`(1,w,\ldots,w^{b-1},0,0,\ldots)`$ to the span of $`(\beta_i^j)_{j\ge0}`$, by the Gram formula. The columns are independent by the Vandermonde determinant on their first $`s`$ sites.

In (3) replace each $`L_w`$ by $`D(w)`$, use block width $`b`$ in the leading term, and call the resulting right side $`J_b`$. Then the number $`Y_n(\alpha)`$ of native endpoints satisfies

~~~math
 \ln Y_n(\alpha)\ge\lfloor n/b\rfloor J_b,\qquad
                       \ln M(\alpha)\ge J_b/b.                    \tag{5}
~~~

Indeed condition on all bits before a particular full block. Those bits are independent of the residual word. Subtract their contributions from the native endpoint and divide by the appropriate power of $`\alpha`$. The resulting observation determines all the truncated contracting conjugate readings of the remaining word, including its tail beyond the block. Truncating the optimal infinite linear approximant to that remaining width can only decrease its squared error against the padded block vector. Thus (2) bounds the mean conditional variance of each cyclotomic statistic of the block by $`D(w)/4`$. Apply the entropy argument of (3) to the mutual information between this block and the native endpoint conditional on the preceding bits. Each full block contributes at least $`J_b`$ and the final partial block contributes nonnegative mutual information. The chain rule proves the first inequality. For fixed $`\alpha`$ of degree $`d`$, elementary packing in its embeddings gives $`Y_n(\alpha)\le (8n)^d M(\alpha)^{n-1}`$. Indeed distinct algebraic integers have nonzero integral norm, and boxes of diameter less than one in each embedding contain at most one endpoint. Let $`n\to\infty`$ to obtain the second inequality. [Native packing estimate](../2026-12-15/how-often-the-two-first-bit-counts-can-be-exactly-equal.md#a-finite-width-comparison-at-an-algebraic-unit)

There is also a decoding form of (5). For a single $`q\ge b`$ let $`G`$ be the geometric mean of the values $`D(w)`$ at its primitive roots. If $`G<2`$, the block mutual information is at least

~~~math
                (1-G/2)\lceil b/20\rceil\ln2-\ln2 .
~~~

To see this, test the event that the best cyclotomic prediction from the residual endpoint is correct. Its probability under the joint law is at least $`1-G/2`$ by the norm argument. Under the independent law of those variables, it is at most $`2^{-\lceil b/20\rceil}`$ by the atom bound. Data processing for relative entropy on this one event gives the claim using the upper bound $`\ln2`$ for binary entropy. Dividing by $`b`$ gives a second lower bound on $`\ln M(\alpha)`$ from one packet of angles.

One good angular direction already gives a stronger height certificate at a fixed residual threshold. For every $`|w|=1`$ and every $`1\le m\le b`$, the same finite matrix distance satisfies

~~~math
      1-M(\alpha)^{-2}\ \ge\ \frac{m-D(w)}{m^2}.                 \tag{6}
~~~

In particular, if $`b\ge4`$ and $`D(w)<2`$ at even one angle, then $`\ln M(\alpha)>\tfrac12\ln(8/7)`$. To prove (6), let $`P_c`$ project onto the contracting sequence space. The norm squared of its zeroth-coordinate evaluation is $`u=1-M(\alpha)^{-2}`$. Indeed the Gram matrix after deleting the first coordinate is both $`C-\mathbf1\mathbf1^*`$ and the conjugation of $`C`$ on its two sides by the diagonal contracting roots and their complex conjugates. The determinant lemma gives $`1-\mathbf1^*C^{-1}\mathbf1=\prod_i|\beta_i|^2=M(\alpha)^{-2}`$. The formula also holds for the empty space. Deleting an initial segment preserves the contracting space and is norm-nonincreasing, so evaluation at every coordinate has norm at most $`\sqrt u`$. A length-$`m`$ unit-phase vector padded by zeros therefore has projection norm at most $`m\sqrt u`$ by the triangle inequality. Its squared residual is at least $`m-m^2u`$. Deleting the first $`b-m`$ coordinates of an optimal length-$`b`$ approximant gives an admissible length-$`m`$ approximant, up to a unit phase, with squared error at most $`D(w)`$. This proves (6). It also gives a uniform lower bound on the squared residual, of order $`\min\{b,1/\ln M(\alpha)\}`$ for small $`\ln M(\alpha)`$, at **every** angle.

## What shared roots alone force in squared lag norm

There is a limitation if one only uses the common factor and positivity of an averaged squared modulus. Let a nonzero rational polynomial $`P`$ have degree $`d<n`$. Let $`J`$ be the rational orthogonal projector onto the coefficient vectors of its multiples of degree less than $`n`$. Multiply the columns of $`J`$ by a common denominator to obtain integer polynomials $`F_i`$ divisible by $`P`$ over the rationals. Since $`JJ^{\mathsf T}=J`$, their total squared modulus has lag coefficients $`C_j`$ satisfying

~~~math
              \frac{\sum_{j>0}|C_j|^2}{C_0^2}\le\frac{d}{2(n-d)}. \tag{7}
~~~

Indeed $`f(\theta)=v(e^{i\theta})^*(I-J)v(e^{i\theta})/n`$ lies between zero and one, and has circle average $`d/n`$. Apart from the common squared denominator, $`C_0=n-d`$, and its nonconstant lag coefficients are those of $`-nf`$. Parseval and $`\int f^2\le\int f`$ give (7). The columns may have coefficients exceeding the binary range. The prediction and transfer bounds instead use the actual word law. [Integer lag energy for actual colliding ordinary words](ternary-rank-and-the-signed-lags-of-actual-ordinary-collisions.md#automatic-mean-cancellation-over-the-integers)

The sufficient cyclotomic residual estimates in (1) and (3) remain unproved for arbitrary slow inputs.
