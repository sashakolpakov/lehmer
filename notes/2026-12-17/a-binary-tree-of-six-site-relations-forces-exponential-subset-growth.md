# A binary tree of six-site relations forces exponential subset growth

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`Y`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. A six-site relation is a choice of six distinct integer exponents with a sign at each site for which the signed powers sum to zero in the field. Its span is the largest exponent minus the smallest. For an integer $`J\ge1`$, form a graph on integer positions by joining any two sites that occur together in a six-site relation of span at most $`J`$.

**Theorem.** There is an absolute $`c_0>0`$ such that, if **one radius-13 ball contains more than 13,131 vertices**, then

~~~math
 \frac{\ln Y}{n}>\min\!\left(c_0,\frac{\ln p}{J+2\ln p}\right).
~~~

In particular a complete binary tree of depth 13 suffices, and hence so does a complete binary tree of depth 15. The tree has distinct vertices, and extra edges between them are allowed. For every fixed $`A>0`$, relations of individual span $`J\le An`$ give an exponent bounded below by a positive constant depending only on $`A`$. The witnesses may be taken anywhere along the orbit. The theorem also applies when only the relations within the original word are available, by taking $`J=n-1`$ and the resulting subgraph.

## Lifting all the edge witnesses

For independent fair bits let $`g`$ be minus the logarithm of the largest endpoint probability divided by $`n`$, so $`g\le (\ln Y)/n`$. Let $`\delta>0`$ be the absolute log-measure threshold in the classification of pairs of six-term relations at the same nontorsion unit. Set $`c_0=\min(1/110000000000,\delta/3)`$. If $`g\le c_0`$, the native-width lifting estimate gives one nontorsion algebraic unit $`\alpha`$ with $`\ln M(\alpha)\le g+3g^2/2<\delta`$. If also $`g\le (\ln p)/(J+2\ln p)`$, then $`J\le(1/g-2)\ln p`$. The norm estimate for this same unit lifts every vanishing polynomial of degree at most $`J`$ and coefficient one-norm at most six. Subtracting the smallest exponent in each witness and normalizing its constant sign therefore gives an actual six-term relation at $`\alpha`$. This uses the lift at width $`n`$ even when the tested spans are longer. [Largest-atom lift and norm estimate](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md) · [Six-term classification at one unit](../2026-12-14/when-two-six-term-collisions-force-exponential-growth.md)

Every normalized word then has the form $`B(T)+\sigma T^m B^*(T)`$, where $`B(T)=1+cT^a+eT^D`$, $`0<a<D<m`$, $`c,e,\sigma\in\{-1,1\}`$, and $`B^*(T)=T^DB(1/T)`$. At most two different normalized words occur. If two occur, their shift $`m`$ is the same, and their two seeds come, up to signs and reversal, from $`1-U+U^3`$ and $`1+U^4+U^5`$ under $`U=T^u`$ for one positive integer $`u`$. These are exactly the support properties needed below. [Single-word factor theorem](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md) · [Two-word classification and the exceptional seeds](../2026-12-14/when-two-six-term-collisions-force-exponential-growth.md)

## Counting vertices reachable in thirteen steps

If there is just one normalized word, its six positions form three opposite pairs about $`C=(m+D)/2`$. They are $`C\pm v_i`$ for $`1\le i\le3`$, taking $`v_1=C`$, $`v_2=C-a`$, and $`v_3=C-D`$. Translations preserve every displacement. A single edge displacement is a difference of two signed steps from this three-element list. A walk of at most $`r`$ edges therefore has displacement $`z_1v_1+z_2v_2+z_3v_3`$, where $`z\in\mathbb Z^3`$, $`\|z\|_1\le2r`$, and $`\|z\|_1`$ is even. The parity follows because each edge contributes two signed unit vectors. Counting representations gives an upper bound even if several represent the same vertex.

For $`k\ge1`$ the number of lattice points of one-norm $`k`$ in three dimensions is $`4k^2+2`$, by counting the cases of one, two, and three nonzero coordinates. The radius-$`r`$ bound is thus

~~~math
 1+\sum_{j=1}^r(16j^2+2)
 =1+2r+\frac83r(r+1)(2r+1).
~~~

In the exceptional two-word case every support is a translate of a subset of $`\{iu+jm:0\le i\le5,\ j\in\{0,1\}\}`$. A radius-$`r`$ ball has at most $`(10r+1)(2r+1)`$ vertices by counting the possible two coefficients of a displacement. With no relations the ball consists only of its center. At $`r=13`$ the single-word and two-word bounds are respectively $`13\,131`$ and $`3\,537`$. A complete binary tree of depth 13 puts $`2^{14}-1=16\,383`$ distinct vertices in this ball. This contradicts every low-rate alternative. A uniform positive growth rate over all eligible multipliers remains open.

## Eigenvalues of the normalized graph Laplacian

Let $`G`$ be any finite connected simple subgraph on $`N\ge2`$ distinct exponent positions. Let $`{\cal N}_G(t)`$ count its normalized Laplacian eigenvalues in $`[0,t]`$, including zero with multiplicity. Put $`v=(\ln Y)/n`$. If $`v\le\min(c_0,\ln p/(J+2\ln p))`$, then for every $`0<t\le2`$,

~~~math
 {\cal N}_G(t)\ge
 \frac{N}{64\lceil12\pi/\sqrt t\rceil^3}.                                \tag{1}
~~~

A violation at one threshold proves the exponential lower bound in the theorem. For each fixed $`t>0`$ a positive fraction of the eigenvalues must lie in $`[0,t]`$ in the low-growth case. When $`N\ge64`$ the spectral gap satisfies

~~~math
 \lambda_2(G)\le
 \left(\frac{12\pi}{\lfloor(N/64)^{1/3}\rfloor}\right)^2.                 \tag{2}
~~~

Write $`q_j=\deg_G(j)/V`$ with $`V=\sum_j\deg_G(j)`$. The normalized Laplacian has the spectrum of $`I-P`$ on vertex functions with inner product weighted by $`q_j`$, where $`P`$ averages over neighbors. The Dirichlet form is $`V^{-1}\sum_{\{i,j\}\in E(G)}|f(i)-f(j)|^2`$. In the single-word case every doubled edge displacement $`2(i-j)`$ is a sum of at most two signed generators from the three integers $`2v_1,2v_2,2v_3`$. There are at most 18 nonzero displacements since the coefficient vector is $`\pm2e_i`$ or $`\pm e_i\pm e_j`$ with $`i\ne j`$. In the two-word case every edge displacement $`i-j`$ is a sum of at most six signed generators from $`u,m`$. Its two coefficients have magnitudes at most five and one, giving at most 32 nonzero displacements. Hence $`\max_jq_j\le32/N`$ in both cases.

For a uniform $`\theta\in[0,1)`$ take $`f_\theta(j)=e^{2\pi i b j\theta}`$ at position $`j`$, with $`b=2`$ in the single-word case and $`b=1`$ in the two-word case. Let $`U_M`$ consist of angles where every generator times $`\theta`$ is within $`1/M`$ of an integer. For each integer $`M\ge1`$ the measure of $`U_M`$ is at least $`M^{-3}`$. In fact two independent angles yield generator coordinates modulo one in the same box of the grid of side $`1/M`$ with probability at least $`M^{-3}`$ by Cauchy–Schwarz. Their difference is uniform and then belongs to $`U_M`$.

On $`U_M`$ a character differs at adjacent vertices by at most $`12\pi/M`$, so its energy is at most $`(12\pi/M)^2/2`$ and its squared norm is one. At $`M=\lceil12\pi/\sqrt t\rceil`$ the squared norm of the projection to eigenvalues at most $`t`$ is at least one half. For every normalized eigenfunction $`\psi`$, orthogonality of the characters at distinct integer positions gives

~~~math
 \int_0^1 |\langle f_\theta,\psi\rangle_q|^2\,d\theta
 =\sum_j q_j^2|\psi(j)|^2\le 32/N .
~~~

Summing over the low eigenfunctions and integrating their projections on $`U_M`$ gives (1). For (2), take $`M=\lfloor(N/64)^{1/3}\rfloor`$, so $`|U_M|\ge64/N`$. The same identity for the constant function gives an angle in $`U_M`$ with squared projection onto the constants at most one half. Subtracting the mean leaves squared norm at least one half and preserves the energy. The variational principle gives (2).
