# Short subset sums on a multiplicative coset at the original prime

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order $`r\ge n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$, including zero, and $`g=\ln Y_n(x)/n`$.

Consider the nonzero sums over arithmetic progressions of sites in $`[0,n-1]`$, with arbitrary start, length and stride, including a single site. Let $`\mathcal R`$ consist of all quotients of two such nonzero sums. At **every** eligible prime, either $`Y_n(x)>e^{n/55}`$ or the following hold for every $`y\ne0`$.

* No more than $`(2n-1)/(22n-1)<1/11`$ of the elements of $`y\langle x\rangle`$ belong to $`\mathcal R`$.
* Among any $`20n+1`$ consecutive exponents, all hits $`yx^j\in\mathcal R`$ lie in a single interval of at most $`2n-1`$ sites.

There is a more precise obstruction at each pair of hits. Outside a set of primes of relative density zero the local interval can be increased to $`\lfloor p^{9/20}\rfloor+1`$ exponents, even for ratios of products of arbitrarily many progression sums whose total exponent span and shift fit the original width. A separate result below treats sparse ratios without reflection symmetry.

## Comparing two hits by their centers

A progression polynomial in the original window is a monomial or

~~~math
 S(T)=T^a(1+T^s+\cdots+T^{(l-1)s}),\qquad
 0\le a,\quad l\ge2,\quad s\ge1,\quad a+(l-1)s\lt n .
~~~

Its center in doubled coordinates is $`c(S)=2a+(l-1)s`$. More generally let $`S`$ be a nonzero integer polynomial supported in $`[0,n-1]`$ with $`S(T^{-1})=\epsilon_S T^{-c(S)} S(T)`$ for $`\epsilon_S\in\{-1,1\}`$. Here $`c(S)`$ is the sum of its smallest and largest exponents. For a ratio $`W=S_1/S_2`$ put $`c(W)=c(S_1)-c(S_2)`$ and $`\epsilon_W=\epsilon_{S_1}\epsilon_{S_2}`$. In particular $`|c(W)|\le2n-2`$.

Suppose $`g\le1/55`$. The fixed-scale inverse theorem gives a monic irreducible reciprocal polynomial $`P`$, with a nontorsion unit root $`\alpha`$, satisfying

~~~math
 P(x)=0\bmod p,\qquad d=\deg P\le(\ln p)/12,\qquad H=\ln M(P)<3/160,
 \qquad n^{-1}\ln Y_n(\alpha)\le g+10^{-7}.                            \tag{1}
~~~

The elementary small-width bound handles $`n\le255`$ before using (1). If an integral polynomial $`F`$ vanishes at $`x`$ and $`d\ln\|F\|_1+(\deg F)H<\ln p`$, it vanishes at $`\alpha`$. Otherwise its resultant with $`P`$ is a nonzero integer divisible by $`p`$ and its absolute value is at most $`\|F\|_1^d e^{(\deg F)H}`$. The zero polynomial already vanishes. [Fixed-scale inverse and resultant bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Bound on the native word count](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

Write $`W_i(x)=yx^{j_i}`$ at two hits $`j_2=j_1+\Delta`$, $`\Delta\ge1`$. Each progression ratio $`W_i=A_i/B_i`$ has an integer polynomial representation with both degrees below $`3n`$ and both coefficient one-norms at most four. Indeed use $`T^a(1-T^{ls})/(1-T^s)`$ for each nontrivial progression. The strides are strictly below $`r`$, so the factors used to clear denominators do not vanish at $`x`$. They also do not vanish at $`\alpha`$.

The polynomial $`F=T^\Delta A_1 B_2-A_2 B_1`$ has norm at most $`32`$ and degree at most $`26n`$ when $`\Delta\le20n`$. For $`n\ge256`$ one has $`(\ln p)/n>11/16`$. Also $`(\ln32)/12+26(3/160)(16/11)<1`$. Thus (1) lifts the equality to $`W_2(\alpha)=\alpha^\Delta W_1(\alpha)`$. The original numerator and denominator values at $`\alpha`$ are nonzero since their reductions at $`x`$ are nonzero.

The automorphism $`\alpha\mapsto\alpha^{-1}`$ now gives $`\alpha^{2\Delta-c(W_2)+c(W_1)}=\epsilon_{W_1}/\epsilon_{W_2}`$. Nontorsion forces

~~~math
               2(j_2-j_1)=c(W_2)-c(W_1),\qquad
               \epsilon_{W_1}=\epsilon_{W_2}.                          \tag{2}
~~~

In particular the largest and smallest hits in the tested interval differ by at most $`2n-2`$. For the full coset choose the representations periodically modulo $`r`$. Group consecutive hits on the integer line by joining successive hits at distance at most $`20n`$. Such joins cannot continue all the way around the cycle since $`2j-c(W_j)`$ is constant on a chain and would increase by $`2r`$ after a full turn. Each chain occupies at most $`2n-1`$ sites and is followed by at least $`20n`$ missing sites. This proves the opening fraction. Two representations violating (2), even at distance less than $`2n-1`$, already certify $`Y_n(x)>e^{n/55}`$.

For instance, at a root of $`T^l=1+T+\cdots+T^{l-1}`$, $`l\ge2`$, take the hits $`1`$ and $`x^l`$ with representatives $`1`$ and the sum on $`[0,l-1]`$. Their doubled centers differ by $`l-1`$, which violates (2). These tests with arbitrarily many summands occur at eligible primes. For each fixed $`l`$ the equation has a real algebraic unit root $`\beta\in(1,2)`$. The completely splitting primes in its splitting field have positive density. Among primes up to $`X`$, a reduction of order at most $`\lceil\log_2 X\rceil`$ implies divisibility of one of the nonzero norms of $`\beta^s-1`$ up to that exponent. Their product has log size $`O_\beta(\ln^2 X)`$, so discarding these primes still leaves infinitely many with $`n>l`$. Related bounds for general binary palindromes treat the least width needed to represent a specified power and permit arbitrarily many runs at a fixed algebraic source. [Least width for ordinary palindromes](first-representation-of-a-power-as-a-ratio-of-two-ordinary-palindromes.md)

## Products of arbitrarily many progression sums

Consider all polynomials of the form

~~~math
         S(T)=T^a\prod_{i=1}^h(1+T^{s_i}+\cdots+T^{(l_i-1)s_i}),
 \qquad a+\sum_i(l_i-1)s_i\lt n,
~~~

where $`a\ge0`$, $`s_i\ge1`$ and $`l_i\ge2`$. Their centers are $`2a+\sum_i(l_i-1)s_i`$. When the site sums are distinct this encodes an ordinary subset of sites. The test allows repetitions as well. At almost every prime, uniformly in the number of factors and for all ratios of two nonzero values, (2) holds for $`1\le\Delta\le p^{9/20}`$ whenever $`g\le1/55`$. Consequently all hits in any interval of $`\lfloor p^{9/20}\rfloor+1`$ exponents are confined to $`2n-1`$ consecutive sites. The full-orbit occupied fraction is at most $`(2n-1)/(\lfloor p^{9/20}\rfloor+2n-1)`$.

Fix $`X=2^{n-1}`$ and consider $`X<p\le2X`$. There are $`\exp(o(n))`$ possible products. For factors of span $`(l_i-1)s_i\le n^{1/3}`$ there are $`O(n^{1/3}\ln(2n))`$ types by the divisor sum and at most $`n+1`$ choices for each multiplicity. At most $`n^{2/3}`$ factors have larger span, each from at most $`n^2`$ types. The shift has at most $`n`$ choices. This bounds the logarithm of the number of products by $`O(n^{2/3}\ln(2n))`$. Each polynomial has degree below $`n`$ and norm at most $`2^n`$ since $`l_i\le2^{l_i-1}`$.

Any $`P`$ from (1) divides a nonzero signed difference of two native binary words of length $`b=\lceil n/32\rceil`$, because $`Y_b(\alpha)\le Y_n(\alpha)<2^b`$. Hence there are at most $`b3^b`$ possible such $`P`$ throughout the dyadic interval. For every choice of four products and every $`\Delta\le (2X)^{9/20}`$, form $`F=T^\Delta S_1 S_2-S_3 S_4`$. If $`\mathrm{Res}(P,F)\ne0`$, at most $`O((X^{9/20}+n^2)/\ln X)`$ primes of the dyad divide it. This follows from $`\deg F\le(2X)^{9/20}+2n`$, $`\|F\|_1\le2^{2n+1}`$ and (1). Throw away those primes for all the choices together. Their number is at most

~~~math
              X^{9/10+(\log_2 3)/32+o(1)}=o(X/\ln X).
~~~

At every remaining slow input each equality lifts before applying the reciprocal automorphism. This proves (2) on the longer interval and gives a density-one set by dyadic summation. The signed-word count here bounds the number of possible $`P`$. The tested progression products can have arbitrary coefficient weights.

## Sparse ratios without reflection symmetry

Let $`1\le m\le Cn`$ for fixed $`C`$, and let $`\mathcal S`$ contain exactly the nonzero ratios $`A(x)/B(x)`$ with integer polynomials of degrees below $`m`$ and one-norms at most $`k`$. Only nonzero denominators are allowed. Fix $`0<\epsilon<\ln2`$. Along any sequence of eligible primes with $`g\to0`$, set $`L=\lfloor(\ln2-\epsilon)n/g\rfloor`$. For fixed $`k`$, or more generally for $`g\ln(2k)=o(\ln(1/g))`$, the fraction of each coset in $`\mathcal S`$ is eventually at most

~~~math
 \frac{(2m-1)U_k}{L+(2m-1)U_k},\qquad U_k=\exp(C_0 k^5\ln(2k)),       \tag{3}
~~~

for an absolute constant $`C_0`$. In particular, a fixed positive fraction for fixed $`k,C`$ certifies a uniform positive original growth exponent. Even for $`k\le c(\ln(1/g)/\ln\ln(1/g))^{1/5}`$ the fraction is $`O_C(\sqrt g)`$ if $`c>0`$ is sufficiently small.

The varying-scale inverse gives $`H\le g+O(g^3)`$ and $`d=O(ng/\ln(1/g))`$ for a common marked unit. For hits at distance $`\Delta\le L`$, cross multiplication costs one-norm at most $`2k^2`$ and degree at most $`2m+\Delta`$. Thus the log bound on a nonzero resultant is at most $`(\ln2-\epsilon+o(1))n<\ln p`$. All these equalities lift simultaneously, irrespective of the size of the coset. On each chain of successive hits joined at separation at most $`L`$, the lifted value $`u=\alpha^{-j}A_j(\alpha)/B_j(\alpha)`$ is constant and nonzero. A periodic choice of representatives shows that a chain cannot wrap the cycle. [Simultaneous degree and measure estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Expand the coefficients into at most $`k`$ signed monomials on each side of $`\alpha^{-j}A_j(\alpha)=uB_j(\alpha)`$. Partition the resulting zero sum into minimal vanishing subsums. At least one subsum uses both sides because the numerator side has nonzero sum. Normalize this mixed subsum by one denominator term $`u(\pm\alpha^f)`$. The other terms give a nondegenerate unit equation with target one and at most $`2k-1`$ variables. Their coefficients belong to $`\{\pm1,\pm1/u\}`$ and the tuples of powers belong to a group of rank at most $`2k-1`$. For each fixed choice of coefficients, the Amoroso–Viada bound on nondegenerate solutions is at most $`\exp(O(k^5\ln(2k)))`$. Summing over coefficient choices and choices of a numerator term preserves this bound. The case of one variable has at most one solution. Since $`\alpha`$ has infinite multiplicative order, the exponent $`e-j-f`$ of that numerator term belongs to a list of at most $`U_k`$ integers for the entire chain. Both $`e`$ and $`f`$ lie in $`[0,m-1]`$. Hence the hit indices of the chain lie in the union of at most $`U_k`$ intervals of length $`2m-1`$. There are at least $`L`$ missing sites between successive chains. This proves (3). [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

The reciprocal-center argument removes the factor $`U_k`$ when the two polynomials are reciprocal up to sign. More generally a product of $`h`$ progression factors in the original width has a rational representation of numerator degree below $`2n`$, denominator degree below $`n`$ and both norms at most $`2^h`$. Indeed the total stride in the denominator is bounded by the sum of the spans. For ratios of two such products both degrees are below $`3n`$ and both norms at most $`2^{2h}`$. Thus if $`gh=o(\ln(1/g))`$, the same lifting argument at distance $`L`$ works at **every** eligible prime along the slow sequence. Equation (2) then bounds the coset fraction by $`(2n-1)/(L+2n-1)=O_\epsilon(g)`$ independently of $`h`$.

The tests prove exponential growth when the indicated subset sums occupy enough of one multiplicative coset, or when just two hits violate the exact center condition. A high-order multiplier may avoid both conditions. In the published formulation a $`\delta`$-bad prime has a multiplier of order at least $`(\log_2 p)\log_2\log_2\log_2 p`$ with at most $`p^\delta`$ sums at every polynomial degree through $`\log_2 p`$. The sets are nested, so for odd primes the largest tested binary word has exactly $`n`$ positions. Theorem 4(c) asks for $`O_\epsilon(X^\epsilon)`$ bad primes through $`X`$ for every $`\epsilon>0`$ with a suitable $`\delta>0`$. The present bounds apply at the stated multipliers. Their hypotheses have yet to be established or bypassed for the unrestricted problem. [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
