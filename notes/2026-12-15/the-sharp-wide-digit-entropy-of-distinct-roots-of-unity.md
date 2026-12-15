# The sharp wide-digit entropy of distinct roots of unity

Let $`A`$ be any nonempty finite set of distinct complex roots of unity. Give every site an independent uniform digit in $`\{0,\ldots,Q-1\}`$, with integer $`Q\ge2`$, and let $`W_A`$ be the sum of the indicated multiples of the sites. Write $`H_\infty(W_A)=-\log\max_y\Pr(W_A=y)`$ and $`H_0(W_A)=\log|\mathop{\mathrm{supp}}W_A|`$. With $`\gamma`$ Euler's constant,

~~~math
 \lim_{Q\to\infty}\inf_A \frac{H_\infty(W_A)}{|A|}
 =\lim_{Q\to\infty}\inf_A \frac{H_0(W_A)}{|A|}
 =\frac{e^{-\gamma}}{2}.
~~~

The same limits hold if the infimum is replaced by $`\liminf_{n\to\infty}\inf_{|A|=n}`$, and for every intermediate Rényi entropy. The lower bound is uniform in the conductor, the choice of sites and the number of sites. The upper bound uses full sets of roots at primorial conductors. The constant exceeds $`0.28`$.

Restricting the orders of the sites to integers coprime to a fixed $`b\ge1`$ changes the constant to $`(e^{-\gamma}/2)b/\varphi(b)`$. An asymptotically minimizing sequence without this restriction must eventually use orders divisible by every prescribed prime in its least common conductor.

## Retaining the small-prime basis directions

Take any common conductor $`r`$, put $`s=\mathop{\mathrm{rad}}(r)`$ and $`k=r/s`$. The $`k`$ lattices $`\zeta_r^j\mathbb Z[\zeta_s]`$ for $`0\le j<k`$ are in direct sum. Their sum contains all powers, and their ranks add to $`\varphi(r)=k\varphi(s)`$. For squarefree $`s`$ the multiplication map from the tensor product of the prime power-basis lattices $`\mathbb Z[\zeta_\ell]`$, $`\ell\mid s`$, onto $`\mathbb Z[\zeta_s]`$ is surjective by the Chinese remainder theorem and is an isomorphism by rank. Each of the $`\ell`$ roots in one coordinate is a column, and any $`\ell-1`$ columns give an integral basis since their sum is zero. The column tuples indexing the selected sites in each direct summand are distinct.

Fix a cutoff $`P>2`$. At each prime $`\ell\le P`$ dividing $`s`$, omit one column chosen uniformly among its $`\ell`$ columns, independently at different primes. Some choice retains a subset $`A'`$ of size

~~~math
 N\ \ge\ |A|\prod_{\substack{\ell\mid s\\\ell\le P}}(1-1/\ell)
 \ \ge\ |A|\prod_{\ell\le P}(1-1/\ell),
~~~

where all such products are over primes. The retained tuples in the small coordinates belong to a tensor-product basis. Thus separate characters may be assigned for every small-coordinate tuple in every direct summand. In each such slice the remaining directions form a subset of the tensor grid at primes exceeding $`P`$. Extending coefficients by zero treats an arbitrary mask of sites.

For clarity, on this large-prime grid one can prescribe any target phases $`u_j`$ of modulus one and choose a character $`\chi`$ so that $`\sum_{j\in A'}(1-\mathop{\mathrm{Re}}(\chi(j)\bar u_j))\le KN/P`$ for an absolute $`K`$; here $`j`$ denotes the root at a site. The following describes the estimates in the [prime-coordinate interpolation proof](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#choosing-the-phases-on-a-short-interval). Initially every coordinate is fixed, so arbitrary phases can be assigned separately. Release primes in increasing order. At a new prime $`\ell`$, independently chosen child characters extend across that coordinate if their product is trivial. Multiply each of them by $`\exp(iZ/\ell)`$ where $`Z`$ is a random real lift of the inverse product on the previously released grid $`J`$. This makes the extension possible. The lift can have entrywise mean zero and second moments at most

~~~math
  C\prod_{q\in J}\frac{q-1+H_{q-1}}{q},
  \qquad H_j=\sum_{a=1}^j\frac1a .
~~~

Indeed the real phase space is the tensor product of the coordinate sum-zero spaces, with period lattices having basis $`e_i-e_q`$ in each factor (in turns). The tensor basis spans the integer periods by restriction to the first $`q-1`$ sites in every coordinate. For a single factor the leading squared Gram determinants are $`2,3,\ldots,q`$, so the sum of squared orthogonalized basis lengths is $`q-1+H_{q-1}`$. For the lexicographic tensor basis the orthogonalized vectors are tensor products. Round backwards in this basis to either neighboring integer with the correct conditional mean. The orthogonal residual coefficients have zero mean, pairwise zero covariance and variance at most $`1/4`$. Randomly permuting columns in each prime coordinate before lifting makes the entrywise variance bound the squared-length sum divided by the grid size, with an absolute factor for radians. This also applies to the empty grid with one freely chosen phase.

Using $`\mathop{\mathrm{Re}}(ze^{it})\ge \mathop{\mathrm{Re}}z-t\mathop{\mathrm{Im}}z-|z|t^2/2`$ bounds the loss in the weighted alignment at this extension by the displayed product times $`C/\ell^2`$ times the total coefficient mass. The product is bounded by $`C(\ell/P)(\log P/\log\ell)^\beta`$ with $`\beta=\log(3/2)>0`$: use $`H_{q-1}-1\le\log q-\beta`$, $`\log(1+y)\le y`$ and the prime sums $`\sum_{q\le z}(\log q)/q=\log z+O(1)`$ and $`\sum_{q\le z}1/q=\log\log z+C_0+O(1/\log z)`$. The prime sum of the resulting losses is $`O(1/P)`$ by partial summation using $`\pi(z)\ll z/\log z`$. Summing the aligned slices proves the claim. This construction has no interval-length condition on the retained sites. [Summation in the interpolation proof](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#summing-the-losses)

## A Fourier matrix for the digit cube

For each frequency $`a\in(\mathbb Z/Q)^N`$ target the phases $`e^{2\pi i a_j/Q}`$ on the retained sites and choose a character as above. Let $`\delta_j`$ be its phase error at site $`j`$ in centered turns. Then $`\sum_j\delta_j^2\le C N/P`$, since $`\|y\|^2\le(1-\cos(2\pi y))/8`$. On the uniform digit cube let $`f_a`$ be that character evaluated at the weighted sum. It has unit modulus.

In the normalized Fourier basis of this cube the coefficient of $`f_a`$ at $`b`$ is a product. At each mismatched coordinate let $`h_j`$ be the circular integer distance between $`a_j`$ and $`b_j`$. The factor has modulus at most $`\min(1,CQ|\delta_j|/h_j)`$. In fact, when $`|\delta_j|\le h_j/(2Q)`$, the geometric-series numerator has magnitude at most $`2\pi Q|\delta_j|`$ and the normalized denominator is at least a positive constant times $`h_j`$. For larger errors increase the absolute constant and use the trivial bound one.

Let $`T`$ be the matrix with columns the Fourier coefficients of the $`f_a`$. For any particular set of $`l>0`$ mismatches, arithmetic-geometric mean on the errors gives the product bound $`(CQ\sqrt{N/(Pl)})^l\prod_j h_j^{-1}`$ with the product over mismatches. This estimate holds for every ordered pair $`a,b`$ although the errors may depend on $`a`$. For a fixed column, or for a fixed row, summing the distance weights in each mismatched coordinate costs at most $`C\log(2Q)`$. Thus both maximum absolute matrix sums are at most

~~~math
 1+\sum_{l=1}^N\binom{N}{l}
            \left(CQ\log(2Q)\sqrt{\frac{N}{Pl}}\right)^l
 \ \le\ \exp\!\left(C' N\left(\frac{Q\log(2Q)}{\sqrt P}\right)^{2/3}\right).
~~~

For the last step use $`\binom Nl\le(eN/l)^l`$ and $`l!\le l^l`$. With $`z=C' N(Q\log(2Q)/\sqrt P)^{2/3}`$ each term is at most $`(z^l/l!)^{3/2}`$, whose sum is at most $`e^{3z/2}`$. The matrix operator norm is bounded by the geometric mean of the maximum absolute row and column sums.

Let a nonempty endpoint fiber have probability $`w`$ on the retained cube. Its indicator divided by $`\sqrt w`$ is a unit vector having inner product of modulus $`\sqrt w`$ with each $`f_a`$. Applying the adjoint of $`T`$ in Fourier coordinates gives $`Q^N w\le\|T\|^2`$. Taking $`P=Q^2(\log(2Q))^6`$, uniformly in the sites,

~~~math
 H_\infty(W_A)\ \ge\ H_\infty(W_{A'})
       \ \ge\ N\big(\log Q-O((\log(2Q))^{-4/3})\big).
~~~

The first inequality follows by convolution with the independent discarded digits. Mertens' product theorem gives $`\prod_{\ell\le P}(1-1/\ell)=(e^{-\gamma}+o(1))/\log P`$. Since $`\log P=(2+o(1))\log Q`$, the lower bound follows. [Mertens' theorems](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)

## Full primorial cycles attain the constant

Take $`r=\prod_{\ell\le y}\ell`$, $`d=\varphi(r)`$, and take all $`r`$ sites. Let $`B`$ be the integer matrix of their columns in the first $`d`$ powers basis. The matrix multiplying $`B`$ to the $`d`$ rows of conjugate evaluations is Vandermonde, with squared absolute determinant $`|\mathop{\mathrm{disc}}\Phi_r|`$. The conjugate evaluation rows are orthogonal over the full cycle and have squared length $`r`$. Therefore

~~~math
 \frac1r\log\sqrt{\det(BB^{\mathsf T})}
 =\frac{d}{2r}\sum_{\ell\mid r}\frac{\log\ell}{\ell-1}
 \ \longrightarrow\ \frac{e^{-\gamma}}{2}.
~~~

Here the cyclotomic discriminant formula gives the sum, and the two prime estimates above give the limit. For any integral rank-$`d`$ matrix $`B`$ with $`m`$ columns, the number of its digit endpoints is at most

~~~math
 Q^d\sqrt{\binom{m+d}{d}}\,\sqrt{\det(BB^{\mathsf T})}.
~~~

Indeed choose a nonsingular $`d`$-column submatrix $`U`$. Within each coset of $`U\mathbb Z^d`$, translating $`U[0,1)^d`$ to the endpoints gives disjoint interiors in the zonotope generated by $`[(Q-1)B,U]`$. Sum over the at most $`|\det U|`$ cosets. The volume is the sum of the absolute maximal minors. Cauchy–Schwarz and Cauchy–Binet bound it by the right side, since $`(Q-1)^2 BB^{\mathsf T}+UU^{\mathsf T}\le Q^2BB^{\mathsf T}`$. At fixed $`Q`$, $`d/r\to0`$, so the first two factors contribute $`o(r)`$ to the logarithm. This proves sharpness in both stated orders of infimum. [Cyclotomic discriminant](https://warwick.ac.uk/fac/sci/maths/people/staff/sheth/kw.pdf#page=13) · [Integer zonotope argument](an-integer-determinant-test-for-slow-binary-subset-sums-at-one-prime.md)

## Which primes the conductors require

If $`\gcd(r,b)=1`$, the retention fraction improves by $`\prod_{\ell\mid b}(1-1/\ell)^{-1}=b/\varphi(b)`$ once $`P`$ exceeds every prime divisor of $`b`$. For sharpness fix $`Q`$ and let $`r`$ range over the primorials omitting those prime divisors. Then $`d/r\sim (b/\varphi(b))e^{-\gamma}/\log y`$ and $`\sum_{\ell\mid r}(\log\ell)/(\ell-1)=\log y+O_b(1)`$. The same Gram calculation gives the asserted constant for the restricted infima.

More generally, if $`Q\to\infty`$ and any of the normalized Rényi entropies tends to $`e^{-\gamma}/2`$, use $`P=Q^2(\log(2Q))^6`$. The retention bound before discarding the conductor dependence gives

~~~math
 \prod_{\substack{\ell\le P\\\ell\nmid r}}(1-1/\ell)^{-1}=1+o(1),
 \qquad
 \sum_{\substack{\ell\le P\\\ell\nmid r}}\frac1\ell=o(1).
~~~

The products and sums here are over primes. In particular the least common conductor eventually contains every fixed squarefree integer as a divisor. The condition is necessary for approaching the constant.

The constant here pertains to digit entropy on arbitrary masks. The exact uniform lower bound for the *minimum normalized lattice determinant* of cyclotomic relations is $`0.280260955\ldots`$; it is attained at a finite conductor. The wide-digit entropy constant $`e^{-\gamma}/2=0.280729\ldots`$ is strictly larger. [Exact lattice determinant constant](the-exact-minimum-determinant-of-cyclotomic-relations.md)

## Realization in a prime cycle at its original width

Fix $`b\ge1`$. Take $`r`$ to be the product of all primes up to $`y`$ coprime to $`b`$, with $`y\to\infty`$. Take integer $`Q=Q(r)\to\infty`$ so slowly that $`\log Q=o(\log\log r)`$. Let $`c_b=e^{-\gamma}b/(2\varphi(b))`$. The uniform lower bound for this conductor class and the full-cycle volume estimate give $`H_\infty(W_A)/r,H_0(W_A)/r\to c_b`$ for $`A`$ the full cycle. Indeed $`\log\log r\sim\log y`$ by the prime number theorem, so the term $`(d/r)\log Q`$ vanishes.

Take the primes $`2^{r-1}<p<2^r`$ congruent to one modulo $`r`$ and put $`n=\lceil\log_2p\rceil=r`$. For a proportion tending to one of these primes, simultaneously for every multiplier $`x`$ of order $`r`$,

~~~math
  \frac1n H_2\!\left(\sum_{j\lt n}\epsilon_j x^j\right),\qquad
  \frac1n\log\left|\left\{\sum_{j\lt n} a_j x^j:
                                      0\le a_j\lt Q\right\}\right|
       \ \longrightarrow\ \min(c_b,\log 2).
~~~

Here $`H_2`$ is minus the logarithm of collision probability, and the digits $`\epsilon_j`$ are uniform on the same integer alphabet. Every Rényi entropy of order between zero and two satisfies the same limit. For $`b=6`$ the support has size $`p^{1-o(1)}`$. For $`b=1`$ the entire partition of the $`Q`$-ary cube into equal sums is preserved, for all the indicated multipliers at almost every one of the progression primes. This also preserves the binary partition exactly.

To see this, there are $`\exp((\log2+o(1))r)`$ primes in the progression segment by Siegel–Walfisz, since $`r\asymp\log p`$. For a pair of words differing at the native cyclotomic endpoint, the absolute norm of their difference is a positive integer at most $`(rQ)^{\varphi(r)}`$. Any prime at which that pair collides at any primitive reduction divides this norm. The number of such primes in the interval is at most $`O(\varphi(r)\log(rQ)/r)`$, or zero if the norm is one. Take the mean over two independent words. Averaging over the indicated primes, the chance of a nonnative pair colliding at even one of the primitive reductions is at most $`\exp(-(\log 2-o(1))r)`$. By Markov's inequality the same bound, with a possibly larger $`o(1)`$, holds for a proportion tending to one of the primes. Adding the native collision probability gives the claimed lower bound for $`H_2/n`$. The field size and the native support give the matching upper bound for $`H_0/n`$. For $`b=1`$ choose one word per distinct native endpoint and sum the prime bound over all pairs of representatives. This costs at most $`\exp((e^{-\gamma}+o(1))r)`$ primes, negligible since $`e^{-\gamma}<\log2`$. [Siegel–Walfisz theorem](https://mathworld.wolfram.com/Siegel-WalfiszTheorem.html)

## Nearly full binary support at orders without small prime factors

Here $`Q=2`$. If every prime dividing $`r`$ exceeds $`P`$, every site is retained in the interpolation argument. Consequently every distinct subset of the native cycle has

~~~math
 H_\infty(W_A)\ge |A|(\log 2-O(P^{-1/3})).
~~~

In particular this gives almost full binary min-entropy as the smallest prime factor tends to infinity, including on the full cycle and on sets of positive relative size.

Let $`L(p)\to\infty`$ and $`R(p)=p^{o(1)}`$ be any prescribed functions. At a set of primes of natural density one, uniformly over all multipliers $`x`$ such that

~~~math
 n=\lceil\log_2p\rceil\le r=\mathop{\mathrm{ord}}_p(x)\le R(p),
 \qquad \min_{\ell\mid r,\ \ell\ {\rm prime}}\ell\ge L(p),
~~~

the first $`n`$ powers have $`p^{1-o(1)}`$ distinct ordinary binary subset sums. The collision probability of a pair of fair binary words is $`p^{-1+o(1)}`$. The conclusion also holds for any one fixed mask of $`n`$ distinct exponent residues modulo each $`r`$ and each tested width, prescribed before averaging over the primes.

Indeed on a dyad $`(X,2X]`$ there are at most two widths and at most $`X^{o(1)}`$ candidate orders. For each width, order and pair with distinct native endpoints, the nonzero difference norm has logarithm at most $`\varphi(r)\log(2n)`$ since every conjugate of each site has modulus one. Thus it has at most $`X^{o(1)}`$ prime divisors in the dyad. Average over independent words and sum over the candidate widths and orders before averaging over primes. The expected chance summed over those tests of a nonnative collision at any primitive reduction is at most $`X^{-1+o(1)}`$. Markov again gives this bound simultaneously outside a vanishing fraction of dyadic primes. For example choose a threshold with an extra factor $`e^{\sqrt{\log X}}`$ over the mean. On the rough orders the native collision probability is also at most $`X^{-1+o(1)}`$ by the displayed native estimate. Cauchy–Schwarz gives the support assertion. The bounds on all dyads imply density one. This treats rough orders of size comparable to the binary width; the [large order-to-width ratio estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) treats large ratios without any roughness hypothesis.

## The binary rate from a fixed factor of the order

Fix $`b`$. Write $`r=bR`$ with $`\gcd(b,R)=1`$, and assume the smallest prime factor of $`R`$ tends to infinity. In the Chinese remainder coordinates write the $`n`$ distinct selected roots as $`\zeta_b^i\zeta_R^j`$. For each active $`j`$ let $`A_j`$ be the corresponding nonempty subset of the $`b`$th roots. On the same density-one prime set conclusion, with $`n\le r\le p^{o(1)}`$ and the least prime factor of $`R`$ at least a prescribed $`L(p)\to\infty`$, the following formula holds at every multiplier of order $`r`$:

~~~math
 \log Y_n(x)=\sum_j\log\left|\left\{
            \sum_{\alpha\in S}\alpha:S\subseteq A_j\right\}\right|+o(n).
~~~

This allows the original consecutive exponents or a prescribed mask as above. The estimate is uniform with $`b`$ fixed. In the formula for $`H_2`$ of the ordinary binary law, replace each summand by $`H_2`$ of the independent fair binary sum on $`A_j`$. For example take $`n=r`$ and $`b=2`$. Each group is one opposite pair. At almost every prime in the indicated progression dyad its binary support therefore has size $`\exp((n/2)\log 3+o(n))`$, and its collision probability equals $`\exp(-(n/2)\log(8/3)+o(n))`$. The three integers from one pair have probabilities $`1/4,1/2,1/4`$.

Indeed the intermediate outputs $`v_j`$ in the small-coordinate groups lie in a fixed box of integer coordinates in $`\mathbb Z[\zeta_b]`$, since $`b`$ is fixed. Translate this box to nonnegative integer coordinates with a fixed alphabet size $`Q_b`$. Write $`m`$ for the number of active groups, so $`m\le n`$. On these $`m`$ distinct $`R`$-coordinates a full $`Q_b`$-ary word has maximum fiber cardinality $`\exp(o(n))`$ by the Fourier matrix bound with every coordinate retained. The conclusion is also valid for bounded $`m`$ as $`n\to\infty`$. The power basis of the small cyclotomic lattice stays independent over $`\mathbb Q(\zeta_R)`$, by the tensor product decomposition. Thus a given full native output fixes separate outputs on the $`R`$-coordinates for each of the $`\varphi(b)`$ basis coefficients. The number of tuples of group outputs above it is at most $`\exp(o(n))`$, by bounding each coordinate's fiber in the full digit box. This handles both the ordinary input law and the uniform law on tuples of distinct intermediate group outputs. For the former, grouping at most $`\exp(o(n))`$ atoms costs a factor at most $`\exp(o(n))`$ in collision probability by Cauchy–Schwarz. For the latter the collision probability is at most $`\exp(o(n))/\prod_j |\mathop{\mathrm{supp}}v_j|`$.

In the prime-field comparison, use one binary representative per group output to realize the uniform tuple law. Its norm bound is unchanged. Apply the weighted nonnative collision sieve to each of the two input laws. The extra collision probabilities are both at most $`p^{-1+o(1)}`$ at almost every prime. The product of group support sizes is at most $`2^n`$, and the collision probability before merging is at least $`2^{-n}`$. Thus these added terms change the claimed exponents by $`o(n)`$. On the progression dyad for one prescribed $`r`$ the same proof works relative to the primes congruent to one modulo $`r`$, using the prime count in the preceding realization.
