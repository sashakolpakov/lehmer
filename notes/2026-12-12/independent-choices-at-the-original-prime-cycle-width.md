# Independent choices at the original prime-cycle width

Put $`n=\lceil\log_2 p\rceil`$ and $`Q=\ln p`$. An ordinary word of length $`b`$ has binary digits in positions $`0,\ldots,b-1`$. In the prime field let $`h_t`$ be the Shannon entropy in nats of the sum of a uniform word of length $`t`$ evaluated at $`x`$, and put $`g=h_{n+1}-h_n`$. Fix $`\epsilon>0`$ and assume that $`x`$ has multiplicative order greater than $`2n^2`$ and $`h_n\le(1-\epsilon)Q`$.

Consider any sequence for which $`g\ln n\to0`$ and the unit recovered from the one-bit inverse estimate has log Mahler measure $`H=(1+o(1))g`$. This includes every sequence attaining a **finite** lower limiting value of $`(\ln n/\ln\ln n)^3g`$ over these primes and multipliers. For sufficiently large primes set $`\eta=\sqrt{g\ln n}+g^{1/4}`$. Choose the largest integer $`k`$ with $`gnk(k+1)/2\le(1-\eta)Q`$. In the consecutive rows of lengths $`n,2n,\ldots,kn`$ there exist alphabets $`B_j`$ of ordinary words such that

```math
 \ln |B_j|=(1+o(1))jng\quad(1\le j\le k),\qquad
 \prod_{j=1}^k |B_j|=p^{1-o(1)}.
```

The error is uniform over the rows. Choosing **any** one word from each alphabet gives a different residue for every tuple. In particular, the first row starts at width $`n`$ and the construction uses the prescribed row boundaries throughout. The number of rows satisfies $`k\sqrt g\to\sqrt{2\ln2}`$. The exponents still depend on $`g`$. A positive absolute lower bound at the original width is open. [One-bit inverse estimate, extremizers and earlier construction with an adaptive first width](when-one-extra-bit-determines-the-later-prime-cycle-growth.md)

## Keeping the influence of earlier choices small

First work at a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and log Mahler measure $`H>0`$. Let $`r`$ be the number of expanding conjugates with both members of each complex pair counted. On their real embedding space normalize multiplication by $`\alpha^{-1}`$ using its infinite controllability Gramian. This gives a contraction $`A`$ of determinant of absolute value $`e^{-H}`$ and a vector $`w`$ satisfying $`I-AA^{\mathsf T}=ww^{\mathsf T}`$. For a suitable scalar $`0<\gamma\le1`$ and independent fair signs, put

```math
 Z_b=\gamma\sum_{i=0}^{b-1}\varepsilon_i A^i w,\qquad
 D_b=I-A^b(A^b)^{\mathsf T},\qquad
 I(H)=v\,\mathop{\mathrm{arctanh}}(v)-H,\quad v=\sqrt{1-e^{-2H}}.
```

These are the signed row sums after division by the highest power in their row and a fixed invertible linear change of coordinates. Signs and ordinary bits differ by a common translation and a factor of two. If $`G`$ is an independent standard Gaussian with density $`\phi`$, the one-step Gaussian inequality iterated $`b`$ times gives $`\mathrm{density}(Z_b+A^bG)\le e^{b(H-I(H))}\phi`$, with $`I(H)=H+O(H^2)`$ near zero. [Normalization, Gaussian comparison and reversed row sums](../../solved-conjectures/research/lehmer-mahler-measure/independent-ordinary-blocks-from-conjugates-outside-the-unit-circle.md#a-small-ball-estimate-for-one-later-block)

For a row of length $`b`$ choose words subject to two restrictions. First require $`\|D_b^{-1/2} Z_b\|\le2\sqrt r`$, using the inverse on its range. For every embedding $`\sigma`$ put $`z_\sigma=\sigma\alpha`$ and divide the centered signed sum $`\sum_{i<b}\varepsilon_i z_\sigma^i`$ by $`(\sum_{i<b}|z_\sigma|^{2i})^{1/2}`$. Require the vector of these quotients to have norm at most $`2\sqrt d`$, with both complex conjugates counted. Each restriction fails with probability at most $`1/4`$. Indeed $`\mathop{\mathrm{Cov}} Z_b=\gamma^2D_b`$, and the expected squared norm of the second vector equals $`d`$. Thus at least half the fair words are available in every row.

For any tuple of available words in the first $`j-1`$ rows, normalize its sum by its highest power in the expanding embedding space. Write the result as $`\sum_i C_i y_i`$, where $`C_i=A^{s_i}D_{b_i}^{1/2}`$, $`b_i`$ is the length of row $`i`$, and $`s_i`$ counts all positions after that row in the prefix. Each $`\|y_i\|\le2\sqrt r`$. With $`m=\sum_{i<j}b_i`$, telescoping gives $`\sum_i C_iC_i^{\mathsf T}=D_m\preceq I`$. The concatenated matrix has operator norm at most one. Thus every such prefix has norm at most $`2\sqrt{r(j-1)}`$, independently of the number of positions it uses.

For any $`z`$, radius $`R`$, and $`s\ge1`$, the Gaussian inequality gives

```math
 \Pr\big(\|A^{-b}(Z_b-z)\|\le R\big)
 \le e^{-b I(H)}s^{r/2}\exp(R^2/(2s)).
```

Indeed convolving the previous density with the centered Gaussian of covariance $`(s-1)A^b(A^b)^{\mathsf T}`$ preserves its supremum bound. At $`z`$ each center in the stated ellipsoid contributes at least its weight times $`(2\pi)^{-r/2}e^{bH}s^{-r/2}e^{-R^2/(2s)}`$. In row $`j\ge2`$ select an available center and discard those within $`A^{b_j}`$ times the closed ball of radius $`R=4\sqrt{r(j-1)}`$ around it in the corresponding coordinates. Take $`s=16(j-1)`$. Since the available mass was at least half, the logarithm of the number selected satisfies

```math
 \ln |B_j|\ge b_j I(H)-\tfrac r2\ln(16e(j-1))-\ln2.
 \tag{1}
```

In row one the same bound with zero radius costs only $`\ln2`$ beyond $`b_1 I(H)`$. In the highest differing row of two tuples, the normalized contributions of the earlier rows can differ by at most $`R`$ before applying $`A^{b_j}`$. The separation excludes cancellation. This proves injectivity when all rows use the greedy selection, and also when any initial segment of available rows has already been made jointly injective by another construction.

## Filling the first rows at the full rate

Suppose $`H\to0`$ and $`nH\to\infty`$. Set $`L=\ln(1/H)`$, $`D=d/(nH)`$, $`b_j=jn`$, and $`W_j=nj(j+1)/2`$. Fix $`0<\kappa<1/4`$ and let $`J`$ be the greatest nonnegative integer with $`W_J\le\kappa dL/H`$. If $`J\ge1`$, split the first $`W_J`$ positions into $`m=\lceil W_J/d\rceil`$ intervals of length at most $`d`$. For any subset $`U`$ of these positions the probability that two independent uniform binary words on $`U`$ have the same value at $`\alpha`$ is at most

```math
 b_m^{|U|/m},\qquad b_m=4^{-m}\binom{2m}{m}.
```

To see this, integrate the product of the squared cosine factors on the character torus of $`\mathbb Z[\alpha]`$. Hölder with exponent $`m`$ for the intervals reduces the calculation to the $`2m`$-th cosine moment. Within each interval the powers are rationally independent, so its selected phases are jointly Haar uniform. The quantity $`-\ln(b_m)/m`$ decreases with $`m`$ by monotonicity of integral norms. Since $`m\le1+\kappa L/H`$ and $`-\ln b_m=\frac12\ln(\pi m)+O(1/m)`$, it is at least $`(2+c_\kappa)H`$ for some $`c_\kappa>0`$ eventually. [Finite-basis collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-finite-horizon-for-independent-binary-blocks-in-a-repeating-basis.md#a-collision-estimate-with-a-finite-number-of-independent-bases)

In each early row independently sample $`\lceil e^{jnH}\rceil`$ words with replacement from its available fair words. For any nonempty set of changed rows $`T`$ and a specified ordered pair of different labels per changed row, the unconditioned collision bound applies to their union of positions. Conditioning the two words in each changed row on availability costs at most $`4`$ per row. A row has at most $`4e^{2jnH}`$ possible ordered pairs. Thus the probability of any collision, including repeated labels with the same word, is at most

```math
 \prod_{j\ge1}\left(1+16e^{-c_\kappa jnH}\right)-1=o(1).
```

Fix a successful sample and apply (1) to all subsequent rows. Since $`J+1`$ is comparable to $`1+\sqrt{DL}`$, every row has a common rate $`(1-o(1))H`$ provided

```math
 \frac{r}{nH}\frac{\ln(2+\sqrt{DL})}{1+\sqrt{DL}}\longrightarrow0.
 \tag{2}
```

Here $`\ln(2+j)/j`$ decreases with $`j`$. One can trim the alphabets to get $`\ln|B_j|=(1+o(1))jnH`$ uniformly. This holds in particular when $`d=O(nH)`$, and even when $`D=o(L/(\ln L)^2)`$, since $`r\le d`$. For the latter implication, if $`DL\ge1`$ bound (2) by $`O(\sqrt{D/L}\ln(2+\sqrt{DL}))`$. If $`DL<1`$ it is $`O(1/L)`$. A finite list ending at or before $`J`$ requires only the initial sampling argument.

## Reduction at a specified prime

Let $`x`$ be a reduction of $`\alpha`$ modulo $`p`$. Every nonzero signed difference at width $`W`$ has absolute algebraic norm at most $`W^d e^{(W-1)H}`$. If this bound is less than $`p`$, all the native distinctions survive in the prime field.

For the opening assertion, the one-bit inverse gives $`d=O_\epsilon(ng)`$ and $`I(H)\le g`$, whence $`H\le g(1+O(g))`$. The degree bound of Dobrowolski gives $`H\gg(\ln\ln n/\ln n)^3`$, hence $`nH\to\infty`$ and $`\ln(2+Q/H)=O(\ln n)`$. Since $`H/g\to1`$, (2) holds. The chosen $`k`$ has $`W_k g/Q\to1`$ by rounding, and

```math
 W_k H+d\ln W_k
 \le (1-\eta)Q(1+O(g))+O_\epsilon(Qg\ln n)\lt Q
```

eventually. This proves the claimed product and determines its width using the measured increment alone. It also gives an upper bound on the best common rate at that cutoff since any injective tuple map has at most $`p`$ outputs and $`Q/W_k=(1+o(1))g`$. [Inverse hypotheses, degree bound and norm comparison](when-one-extra-bit-determines-the-later-prime-cycle-growth.md#how-the-curve-is-read-from-the-prime)

There is a finer test if only the selected words must stay distinct. Put $`q_\sigma=\min(|z_\sigma|,|z_\sigma|^{-1})`$ and $`V_{n,\sigma}=(\sum_{i<n}q_\sigma^{2i})^{1/2}`$. It suffices that

```math
 (W_k-1)H+\sum_\sigma\ln V_{n,\sigma}
    +d\ln\!\left(4\sum_{j=1}^k\sqrt j\right)\lt Q.
 \tag{3}
```

Indeed $`V_{jn,\sigma}\le\sqrt j\,V_{n,\sigma}`$ by grouping into intervals of length $`n`$. Divide the positioned difference at each embedding by $`\max(1,|z_\sigma|^{W_k-1})V_{n,\sigma}`$. By the second availability restriction the resulting vector has Euclidean norm at most $`4\sqrt d\sum_{j\le k}\sqrt j`$. The triangle inequality sums the row bounds, and the arithmetic-geometric mean inequality applied to the squared moduli bounds the norm of the algebraic integer as claimed. If $`d=O(nH)`$ and $`k\asymp H^{-1/2}`$, the last term is $`o(n)`$. Consequently $`\sum_\sigma\ln V_{n,\sigma}=o(n)`$ suffices to take $`W_kH/Q\to1`$ from below in this regime, with $`n=\lceil\log_2p\rceil`$. A conjugate on the unit circle contributes $`(\ln n)/2`$ to this test. [Embedding variances and typical norm sizes](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#what-counting-typical-differences-saves)

The finite-field Lehmer criterion requires a fixed positive exponent at logarithmic width, with a quantitative exceptional-prime bound. The row construction above establishes that native growth can be encoded by independent choices from the first prescribed row in the stated regime. If $`g\to0`$, reaching $`p^{1-o(1)}`$ this way uses $`(1+o(1))Q/g`$ positions. Ruling out such slow growth at the scale required for Lehmer remains open. [Breuillard and Varjú, Theorem 4(c) and the definition of a bad prime](https://arxiv.org/pdf/1810.13363#page=3)

## A fixed number of rows and the exact Lehmer criterion

For any prescribed fixed integer $`s\ge1`$, Lehmer is equivalent to the following statement about finite sets. There is a number $`c>0`$ such that, for a density-one set of primes, **every** $`x`$ with multiplicative order greater than $`2n^2`$ admits jointly decodable choices of sizes at least $`e^{cjn}`$ on the prescribed rows $`jn`$, $`1\le j\le s`$. Density here is relative to the primes up to $`X`$ as $`X\to\infty`$.

To verify the finite combinatorial step, let $`Y`$ be the ordinary support size on the first $`n`$ sites. Every row has at least $`Y`$ possible values. In row $`j`$ keep exactly $`K_j=\lfloor Y^{j/s^2}\rfloor`$ of them. If earlier tuples give the distinct sum set $`D`$, selecting one new value excludes at most $`|D-D|\le\prod_{i<j}K_i^2`$ candidates for the next choice in the same row. Disjoint translates of $`D`$ therefore exist in the required number, since
$`K_j\prod_{i<j}K_i^2\le Y^{j^2/s^2}\le Y`$. This induction gives one actual product of choices for every finite $`p,x,s`$. Conversely any such product gives $`Y\ge |B_1|`$. Thus a constant positive ordinary support exponent and a constant positive rate in each of the fixed rows imply each other, with constants depending only on $`s`$ and the input rate.

In Theorem 4(c) of Breuillard and Varjú, assuming Lehmer and taking the exceptional-prime exponent $`1/2`$ yields a $`\delta>0`$ and at most $`O(X^{1/2})`$ exceptional primes up to $`X`$. At every remaining sufficiently large prime each eligible $`x`$ has $`Y>p^\delta`$. Its order exceeds their bad-prime threshold, and degree at most $`\lfloor\log_2 p\rfloor`$ means at most $`n`$ sites for odd primes. Apply the finite combinatorial step. In the reverse direction choose $`0<\delta<\min(1,c/\ln2)`$. At a $`(\delta,\varepsilon)`$-very bad prime their witness has order at least $`\sqrt{p/\log_2p}>2n^2`$ eventually and $`Y\le p^\delta`$, since the allowed widths and coefficient bounds include ordinary words on these $`n`$ sites. Hence, for every $`\varepsilon>0`$, very bad primes lie in the density-zero exceptional set from the row statement, up to finitely many primes. Theorem 4(b) implies Lehmer. This establishes the equivalence for the stated order threshold and prime quantifiers. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
