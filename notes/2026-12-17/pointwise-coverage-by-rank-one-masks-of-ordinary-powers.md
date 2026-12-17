# Three rank-one masks of ordinary powers at a slow multiplier

For an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$, $`h=4n`$, and fix $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`Y_n(x)`$ be the number of subset sums of its first $`n`$ powers. Write $`K`$ for the reciprocal collision probability of the fair binary word on the first $`n-1`$ powers. Thus $`Y_n(x)\ge K`$. Consider two independent random sums, with all bits independent and fair,

~~~math
 U=\sum_{i=0}^{n-1}\epsilon_i x^{hi},\qquad
 V=\sum_{j=0}^{n-1}\delta_j x^{hnj}.
~~~

Take independent copies whenever a variable appears with different subscripts. On a set of primes of relative natural density one, for every sufficiently large prime and every such multiplier satisfying

~~~math
 K\le D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},
~~~

both of the following random sums satisfy $`\max_{a\in\mathbb F_p}|p\Pr(W=a)-1|\le p^{-1/2}\exp(C\ln p/\ln\ln p)`$ for an absolute constant $`C`$. The two sums are

~~~math
 W=U_0V_0+xU_1V_1+x^2U_2V_2,\qquad
 W=U_0V_0+xU_1+x^2V_1 .
~~~

In both cases every residue has a representation. Each summand $`x^b U_bV_b`$ is a literal binary word on the $`n^2`$ sites $`h(i+nj)+b`$. Its binary coefficient matrix has entries $`\epsilon_i\delta_j`$ and rank at most one. The offsets $`b=0,1,2`$ keep all sites distinct as integer exponents. The second construction uses one such grid and two lines, with $`4n`$ fair input bits. The two-term sum $`U_0V_0+xU_1`$ by itself misses at most $`\exp(C\ln p/\ln\ln p)`$ residues.

In particular, failure to represent even one prescribed residue in either three-term construction proves $`Y_n(x)>D(p)`$ on these primes. The same conclusion follows from a single relative pointwise error exceeding the displayed bound. The exponent set used for the test reaches $`4n(n^2-1)+2`$. The support estimated by $`D(p)`$ is the ordinary width-$`n`$ support at the original multiplier.

## Collision estimates for the two rows

On a dyad $`X=2^{n-1}\lt p\lt 2X`$ write $`L=\ln X`$. The square-root inverse theorem and the exclusion of cyclotomic marks provide the following input outside $`o(X/L)`$ primes. Every eligible $`x`$ with $`K\le D(p)`$ is a reduction of a nontorsion algebraic unit $`\alpha`$ of degree $`d\lt n`$ and bounded $`\ln M(\alpha)`$. Across the dyad the possible minimal polynomials number at most $`\exp(C_0 L/\ln L)`$ for an absolute $`C_0`$. [Square-root catalogue and order exclusion](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

At some conjugate $`z`$ of $`\alpha`$ we have $`|z|\ge 2^{1/(4d)}`$. Apply Dimitrov's bound to the reverse of the monic minimal polynomial, which has constant term one. For either $`k=h`$ or $`k=hn`$ we have $`|z|^k\ge2`$. Thus two different binary words of width $`n`$ in $`\alpha^k`$ have different values. At the largest differing index the term has magnitude greater than the sum at all preceding sites, even at radix magnitude two. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

For a fixed catalogue polynomial, fix two different binary words and take the difference of their values at $`\alpha^k`$. It is a nonzero algebraic integer of log absolute norm at most $`d\ln n+k(n-1)\ln M(\alpha)=O(n^3)`$. A collision at a reduction root above $`p`$ forces $`p`$ to divide this norm. Hence for this pair the sum of $`\ln p`$ over such primes is $`O(n^3)`$, counting each prime once over all roots. Average this inequality over pairs of independent fair words, retaining only pairs of different words. For any fixed prime the probability of a collision at some root is at least the excess collision probability above $`2^{-n}`$ at each individual root. Summing over the catalogue and the two choices of $`k`$ bounds the prime-weighted sum of the maximum excess by $`O(n^3)\exp(C_0 L/\ln L)`$. Markov's inequality removes $`o(X/L)`$ further primes, leaving, with an absolute $`C_1`$ and $`E=\exp(C_1\ln p/\ln\ln p)`$,

~~~math
 \mathop{\mathrm{cp}}(U)\le E/p,\qquad \mathop{\mathrm{cp}}(V)\le E/p .
~~~

Here $`\mathop{\mathrm{cp}}(T)=\sum_a\Pr(T=a)^2`$. Indeed one can use threshold $`X^{-1}\exp((C_0+2)L/\ln L)`$ for the excess, and $`2^{-n}\le1/p`$. Summing the dyadic exceptional counts gives relative natural density one. This argument only needs the catalogue to supply a root. It imposes no lifting condition on the endpoint set of the original word.

## Multiplying two rows and adding independent words

Write $`\widehat T(\xi)=\mathbb E\exp(2\pi i\xi T/p)`$. For independent $`U,V`$ and any $`\xi\ne0`$, Cauchy–Schwarz applied to $`\sum_a\Pr(U=a)\widehat V(\xi a)`$ followed by Parseval gives

~~~math
 |\widehat{UV}(\xi)|\le
 \sqrt{p\,\mathop{\mathrm{cp}}(U)\mathop{\mathrm{cp}}(V)}\le E/\sqrt p .
~~~

Three independent products multiply these Fourier bounds. Summing over nonzero frequencies bounds the relative pointwise error after inversion by $`E^3/\sqrt p`$. For a product and two independent lines use the same bound on the product transform and Cauchy–Schwarz on the two line transforms. Each has sum of squared magnitudes at most $`E`$, so the relative error is at most $`E^2/\sqrt p`$. Nonzero scalar offsets permute the frequencies in these bounds.

For the two-term sum $`Z=U_0V_0+xU_1`$, Parseval gives

~~~math
 p\sum_a\big(\Pr(Z=a)-1/p\big)^2
 =\sum_{\xi\ne0}|\widehat{U_0V_0}(\xi)\widehat U_1(x\xi)|^2
 \le E^3/p .
~~~

Each missed residue contributes $`1/p`$ on the left, giving at most $`E^3`$ misses. These estimates prove the assertions.

## Multiplicative characters and one rectangular box

For any of the three row strides $`k=h,hn,hn^2`$, let $`T`$ be the fair row of length $`n`$. On the same type of density-one prime set, uniformly in all invertible fractional linear maps $`g`$ of the projective line and all nonprincipal multiplicative characters $`\chi`$ of $`\mathbb F_p^\times`$,

~~~math
                |\mathbb E\,\chi(g(T))|\ll p^{-1/16}.
~~~

Set character values at zero and infinity to zero. In particular every such image hits every coset of each subgroup of index $`o(p^{1/16})`$. The bound also gives a covering by the binary powers on a single three-dimensional box. Take independent rows $`T_0,T_1,T_2`$ at the three respective strides. Uniformly for $`a\ne0`$,

~~~math
           (p-1)\Pr(T_0T_1T_2=a)=1+O\big(p^{-1/16}E\big).
~~~

Their product uses the rank-one binary mask $`\epsilon_i\delta_j\gamma_\ell`$ on the distinct sites $`h(i+nj+n^2\ell)`$, with $`0\le i,j,\ell\lt n`$. Thus all nonzero residues occur, and the empty mask supplies zero. A miss in this box again certifies $`Y_n(x)>D(p)`$.

To prove the character estimate, write $`T=A+B`$ where $`B`$ uses the last $`\lfloor n/4\rfloor`$ bits. Apply the row sieve also to these two segments and the third full row. There are constantly many extra laws, their log norm costs are $`O(n^4)`$, and a segment of length $`m`$ has diagonal collision contribution $`2^{-m}`$. Enlarging the absolute constant in $`E`$ gives collision probability at most $`2^{-m}+E/p`$. Consequently $`\mathop{\mathrm{cp}}(A)\ll p^{-3/4}`$, $`\mathop{\mathrm{cp}}(B)\ll p^{-1/4}`$, and each full row satisfies $`\mathop{\mathrm{cp}}(T)\le E/p`$ after enlarging $`E`$ again.

Put $`f(z)=\mathbb E_B\chi(g(z+B))`$. Expand the unweighted fourth moment of $`f`$ using four independent copies $`b_1,\ldots,b_4`$ of $`B`$ and signs $`+,+,-,-`$. Suppose one $`b_i`$ occurs just once. If $`s`$ is the order of $`\chi`$, the signed multiplicity function of the four shifts is nonzero modulo $`s`$. The divisor of the product of the four shifted rational functions with these signs has some finite multiplicity nonzero modulo $`s`$. Indeed, if the zero or pole of $`g`$ is at infinity, the finite part is just a translate of the signed multiplicities up to sign. If both are finite, the finite part is the difference of two distinct translates. Equality of these translates modulo $`s`$ would make the multiplicity function constant on the prime field. Its support has size at most four and it takes a nonzero value. This is impossible for $`p>4`$.

The Weil bound on complete multiplicative character sums thus bounds the sum over $`z`$ by $`O(\sqrt p)`$ for each tuple with a singleton. There are at most eight zero or pole locations, and resetting values there to zero costs $`O(1)`$. The remaining tuples are covered by the three pairings, of total probability at most $`3\mathop{\mathrm{cp}}(B)^2`$. Therefore $`\sum_z |f(z)|^4\ll\sqrt p+p\mathop{\mathrm{cp}}(B)^2\ll\sqrt p`$. Hölder's inequality bounds $`|\mathbb E f(A)|`$ by $`(\mathop{\mathrm{cp}}(A)\sum_z|f(z)|^4)^{1/4}`$, using interpolation between the one-norm and two-norm of the law of $`A`$. This gives $`O(p^{-1/16})`$. Character orthogonality on a quotient gives the coset statement since $`g(T)`$ has mass $`O(\sqrt{E/p})`$ at zero and infinity together. [Karatsuba's estimate for unweighted linear sums, Lemma 4](https://arxiv.org/pdf/1104.3909#page=6)

Finally, restrict each full row law to the nonzero residues, keeping its original masses. Its total mass is $`1-O(\sqrt{E/p})`$ and the sum of the squares of its multiplicative Fourier coefficients is at most $`(p-1)\mathop{\mathrm{cp}}(T)\le E`$ by character orthogonality. Inverting the product distribution, the principal character gives the product of the three masses. Bound one of the other transforms in supremum norm by the character estimate and apply Cauchy–Schwarz to the remaining two. This gives the displayed pointwise formula.

The earlier three-product estimate treats products of endpoints of the original word for a fixed algebraic source. The prescribed grid here works uniformly over all eligible multipliers meeting the collision threshold and uses disjoint integer sites. A positive lower bound for $`n^{-1}\ln Y_n(x)`$ at all eligible multipliers where these masks cover the whole field remains open. [Products for a fixed source](../2026-12-15/three-sums-of-products-of-ordinary-endpoints-are-pointwise-uniform.md)
