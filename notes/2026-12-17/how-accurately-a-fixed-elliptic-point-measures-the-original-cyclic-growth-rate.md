# How accurately a fixed elliptic point measures the original cyclic growth rate

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$. Let $`Y`$ count the distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$ and put $`g=n^{-1}\ln Y`$. For an integer $`\ell\ge1`$ take independent integer digits $`V_j`$ in the union of the residue classes $`\pm1\bmod 2\ell`$, with probabilities proportional to $`e^{-2\pi V_j^2}`$. At $`\ell=1`$ the union consists of all odd integers, each counted once. Write $`R_{\ell,s}`$ for the probability of $`\sum_{j<n}V_jx^j=s\bmod p`$ and define

~~~math
 B_\ell=\sum_{s\in\mathbb F_p}\frac{4^n R_{\ell,s}}{1+4^n R_{\ell,s}},
 \qquad b_\ell=\frac1n\ln(2 B_\ell).
~~~

These are coset-theta measurements at $`\tau=i`$. For odd prime $`\ell`$ the two residue classes can be retained by one Fourier mode with $`\ell`$ angles. The factor $`4^n`$ here is the same for all $`\ell`$. [Fixed-point modular functions and the coordinate filter](ordinary-subset-counts-at-one-fixed-elliptic-point.md#applying-the-same-fourier-mode-to-each-digit)

**Theorem.** With an absolute constant $`C`$, at every prime and multiplier one has

~~~math
         0\le b_\ell-g\le C\frac{\ln(2\ell)}{\ell^2}+\frac{\ln4}{n}.       \tag{1}
~~~

At all sufficiently large primes, uniformly for $`\mathop{\mathrm{ord}}_p(x)\ge n`$, one may choose an odd prime $`\ell\asymp(\ln n)^{3/2}`$ independent of $`x`$. Then

~~~math
                  0\le \frac{b_\ell}{g}-1\ll\frac1{(\ln\ln n)^2}.           \tag{2}
~~~

For the unfiltered measurement, let $`P`$ be any monic irreducible integral unit polynomial with $`P(x)=0\bmod p`$, degree $`d\le n`$, $`H=\ln M(P)`$ and $`D=|\mathop{\mathrm{disc}}(P)|`$. Then

~~~math
 b_1\le H+\frac dn\ln\frac{Cn}{d}
          +\frac{d\ln d-\ln D}{2n}+\frac{\ln4}{n}.                       \tag{3}
~~~

In particular, along eligible inputs with $`g\to0`$, let $`v=\ln(1/g)`$. There is a marked nontorsion unit polynomial $`P`$ for which

~~~math
 0\le b_1-g\le O\!\left(\frac{g\ln v}{v}\right)
                    +\frac{(d\ln d-\ln D)_+}{2n},                       \tag{4}
~~~

where $`t_+=\max(t,0)`$. Thus $`(d\ln d-\ln D)_+=o(ng)`$ for these marked polynomials suffices for $`b_1/g\to1`$ along the sequence.

## Counting the corrections to sign digits

The sign words alone represent $`Y`$ residues, since replacing bits by signs translates and doubles their endpoints. In the unfiltered one-digit law the probability of either prescribed sign exceeds $`1/4`$, as $`\sum_{k\ge0}e^{-8\pi k(k+1)}<2`$. Restricting the digit classes keeps both signs and increases their probabilities. Each occupied sign residue therefore contributes at least $`1/2`$ to $`B_\ell`$, giving $`b_\ell\ge g`$.

Let $`N_\ell`$ count the residues of allowed vectors with $`\sum_j V_j^2\le3n`$. Each contributes at most one to $`B_\ell`$, and all other residues together contribute at most $`4^n\Pr(\sum_jV_j^2>3n)`$. In every filtered law $`\mathbb E e^{\pi V_j^2}\le2e^\pi`$, by bounding its numerator by the sum over all odd digits and its denominator below by the weights of the two signs. Independence and Markov's inequality bound the tail contribution by $`(8e^{-2\pi})^n<1`$. In particular $`2B_\ell\le4N_\ell`$.

Write each digit as $`V_j=\sigma_j+2\ell w_j`$ with $`\sigma_j\in\{-1,1\}`$ and $`w_j\in\mathbb Z`$. At $`\ell>1`$ this decomposition is unique. At $`\ell=1`$ use $`\sigma_j=\mathop{\mathrm{sign}}(V_j)`$. Since $`|V_j|\ge(2\ell-1)|w_j|`$, the vectors contributing to $`N_\ell`$ have $`\sum w_j^2\le3n/(2\ell-1)^2`$. For each such correction vector, the sign words provide at most $`Y`$ endpoints. With $`s=2\ln(2\ell)`$ the number of correction vectors is at most

~~~math
    \exp\!\left(\frac{3ns}{(2\ell-1)^2}\right)
    \left(1+2\sum_{k\ge1}e^{-s k^2}\right)^n
    \le \exp\!\left(Cn\,\frac{\ln(2\ell)}{\ell^2}\right).
~~~

The last sum is at most $`e^{-s}/(1-e^{-s})`$. Multiplying by $`Y`$ proves (1).

For (2), the all-prime inverse theorem at sufficiently small $`g`$ gives a marked nontorsion unit of degree $`d\le n`$ with $`H\le Cg`$. Dobrowolski's lower bound, together with the positive minimum at bounded degree, then gives $`g\gg(\ln\ln n/\ln n)^3`$. The same lower bound holds when $`g`$ exceeds the fixed small threshold, by decreasing its constant. Take $`\ell`$ prime between $`\lceil(\ln n)^{3/2}\rceil`$ and twice that integer using Bertrand's postulate. Dividing (1) by this uniform bound for $`g`$ gives (2). [Marked unit and its degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's degree estimate](https://arxiv.org/pdf/1211.3110#page=2)

## Projection onto the archimedean evaluations

Let $`\alpha`$ be a root of $`P`$. Form the $`d\times n`$ evaluation matrix $`V`$ of the powers at all embeddings. Use the real embedding coordinates and $`\sqrt2`$ times the real and imaginary parts for one member of each complex pair, so $`V`$ is real. This change from the full conjugate rows is unitary over $`\mathbb C`$. The absolute determinant of the first $`d`$ columns is $`\sqrt D`$ by the Vandermonde formula. These columns form a basis of $`V\mathbb Z^n`$ since reducing later powers modulo the monic $`P`$ gives integral coordinates in that basis.

Let $`\Lambda`$ be the orthogonal projection of $`\mathbb Z^n`$ onto the orthogonal complement of $`\ker V`$. Restriction of $`V`$ maps $`\Lambda`$ isomorphically onto the preceding lattice and multiplies $`d`$-dimensional volumes by $`\sqrt{\det(VV^{\mathsf T})}`$. Thus $`\Lambda`$ is a lattice and

~~~math
      \frac1{\det\Lambda}=\frac{\sqrt{\det(VV^{\mathsf T})}}{\sqrt D}
          \le \frac{n^{d/2}e^{(n-1)H}}{\sqrt D}.
~~~

For the inequality, apply Hadamard to the Gram matrix in the original complex embedding rows. Each row at a conjugate $`\rho`$ has norm at most $`\sqrt n\max(1,|\rho|)^{n-1}`$.

The covering radius of $`\Lambda`$ is at most $`\sqrt d/2`$. Select $`d`$ linearly independent projected coordinate vectors. Their lengths are at most one. In their Gram–Schmidt order, subtract integer multiples of the vectors starting with the last, rounding the current coefficient in the corresponding orthogonal direction to a nearest integer. Each final orthogonal error has norm at most $`1/2`$. Their integer span already has the claimed covering radius. Consequently the Voronoi cells of the lattice points in a ball of radius $`\sqrt{3n}`$ fit in a ball of radius $`\sqrt{3n}+\sqrt d/2`$. The $`d`$-dimensional unit ball has volume at most $`(C/\sqrt d)^d`$, giving the point bound

~~~math
           \#\bigl(\Lambda\cap B(0,\sqrt{3n})\bigr)
                 \le \frac{(C\sqrt{n/d})^d}{\det\Lambda}.
~~~

Every odd vector counted by $`N_1`$ projects to a point of this ball. Vectors with the same projection have the same evaluation at $`\alpha`$ and hence at $`x`$ after reduction, so the point count bounds $`N_1`$ from above. Inserting the covolume bound in $`2B_1\le4N_1`$ proves (3). [Related discriminant estimate for binary zonotopes](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

For (4) use the marked inverse theorem with exponent three. At sufficiently small $`g`$, its polynomial has $`z=d/n\le Cg/v`$ and $`H+z(v-\ln v-C)\le g+Cg^3`$. Substitution in (3) leaves, apart from the discriminant term and $`\ln4/n`$, at most $`Cg^3+z\ln(C'gv/z)`$. The latter function of $`z`$ is increasing on $`0<z\le Cg/v`$ for large $`v`$, and its value at the upper endpoint is $`O(g\ln v/v)`$. Also $`Y\ge n+1`$ since adding a nonzero digit direction strictly grows the support until it fills the prime cycle. Hence $`1/n=O(g/v)`$ when $`g\to0`$. This proves (4). [Simultaneous cost of the marked degree and measure](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)
