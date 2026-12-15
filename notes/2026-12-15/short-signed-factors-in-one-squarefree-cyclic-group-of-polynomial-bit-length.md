# Short signed factors in one squarefree cyclic group of polynomial bit length

Fix $`C>0`$. Let $`2\le k\le C\log n`$, and let $`\mathcal Q_k`$ be the monic irreducible factors, other than $`X`$ and cyclotomic polynomials, of all nonzero signed integer polynomials of degree at most $`k`$. Signed coefficients belong to $`\{-1,0,1\}`$. Set $`B=4^{kn}`$. For all sufficiently large $`n`$ one can choose distinct primes $`p_Q`$ and residues $`a_Q`$ for every $`Q\in\mathcal Q_k`$ such that, writing $`d=\deg Q`$,

~~~math
 B\lt p_Q\le B^{9d},\qquad Q(a_Q)=0\pmod{p_Q},\qquad
 \mathop{\mathrm{ord}}_{p_Q}(a_Q)>n^2 .
~~~

Take $`N=\prod_Q p_Q`$ and the least nonnegative $`T`$ congruent to $`a_Q`$ at each component. Both integers have bit length $`O(n k^3 3^k)`$, polynomial in $`n`$ for every fixed $`C`$. For **every** integer polynomial $`W`$ of degree below $`n`$ with coefficient magnitudes at most two, one has the exact formula

~~~math
                       \gcd(N,W(T))=\prod_{Q\mid W}p_Q ,
~~~

where the product runs over the short-factor list. Thus pairwise equalities among signed words, including all ordinary binary words, are retained at every listed component. The gcd of one integer evaluation identifies all components at which the difference vanishes. This supplies bounded-size integers for the companion counting criterion. Breuillard and Varjú's finite-field comparison uses irreducible factors of signed words and their resultants to identify equality partitions. [Counting criterion in one cyclic group](one-cyclic-group-where-nonunit-binary-differences-detect-the-full-rate.md) · [Breuillard and Varjú, Section 2, Claim 1](https://arxiv.org/pdf/1810.13363#page=5) · [Published paper](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields)

## Finding a new prime for one factor

Trim the initial monomial from a signed word divisible by $`Q`$. The remaining leading and constant coefficients are units. Hence $`Q(0)=\pm1`$, all its roots have modulus below two by the geometric series bound on a signed monic word, and $`M(Q)\le\sqrt{k+1}`$ by multiplicativity, Jensen and Parseval. The absolute discriminant $`D`$ is a positive integer with $`D\le4^{d(d-1)}`$, by the product of squared root differences. The number of polynomials on the list is at most $`k3^{k+1}`$.

Choose the primes in any fixed order. In addition to previously used primes, forbid every prime divisor of

~~~math
                  \prod_{j=1}^{n^2}
                          |\mathop{\mathrm{Res}}(Q,X^j-1)|.
~~~

This positive integer has logarithm at most $`n^2 d\log2+\tfrac12 n^2(n^2+1)\log M(Q)`$, by multiplying $`2^d M(Q)^j`$ over $`j`$. Thus the number $`h`$ of forbidden primes is polynomial in $`n`$, uniformly in the list at fixed $`C`$.

Put $`X_0=B^8`$. The $`X_0`$ integers $`Q(Dt)`$ for $`X_0<t\le2X_0`$ have magnitudes between $`(DX_0-2)^d`$ and $`U=(3DX_0)^d\le B^{9d}`$. Here $`3D\le B`$ for all sufficiently large $`n`$ since $`d\le k\le C\log n`$. Their product has log absolute value at least $`(8-o(1))dX_0\log B`$. No prime dividing $`D`$ occurs since $`Q(0)=\pm1`$.

For $`p\nmid D`$, the polynomial $`Q`$ has at most $`d`$ simple roots modulo $`p`$, each lifting uniquely modulo every $`p^j`$. Multiplication by $`D`$ permutes the residues there. At most $`d(X_0/p^j+1)`$ values of $`t`$ give $`p^j\mid Q(Dt)`$. Summing up to $`p^j\le U`$, the contribution of $`p`$ to the log product is at most

~~~math
                  dX_0\frac{\log p}{p-1}+d\log U .
~~~

For the small primes use $`\sum_{p\le B}\log p/(p-1)\le4\log B`$. Indeed $`\lfloor B/p\rfloor\ge B/(2p)`$ and $`\sum_{p\le B}\lfloor B/p\rfloor\log p\le\log(B!)`$. Their total contribution is at most $`4dX_0\log B+dB\log U`$. For the forbidden primes larger than $`B`$ it is at most $`dhX_0\log B/(B-1)+dh\log U`$, since $`\log u/(u-1)`$ decreases. The latter contribution and $`dB\log U`$ are $`o(dX_0\log B)`$. A prime larger than $`B`$ outside the forbidden set must therefore divide some $`Q(Dt)`$. Its residue $`a_Q=Dt\bmod p_Q`$ is nonzero, and the resultant exclusions give its stated order.

## Exact equality tests

If $`Q\nmid W`$, then $`0<|\mathop{\mathrm{Res}}(Q,W)|\le (2n)^d M(Q)^{n-1}<B`$. The last bound follows from $`d\le k`$, $`M(Q)\le\sqrt{k+1}`$, and $`k+1\le2^k`$. A common root of the reductions at $`p_Q`$ would make $`p_Q`$ divide this resultant. Conversely $`Q\mid W`$ forces $`W(a_Q)=0\bmod p_Q`$. Squarefreeness of $`N`$ gives the gcd formula, including $`W=0`$. Finally $`\log_2 N\le9k^2 3^{k+1}\log_2 B`$, by the list and prime-size bounds. These estimates also give a finite search by enumerating the primes in the displayed interval and testing their roots and orders. The polynomial bound concerns the size of the output.

For example at $`n=5`$, $`k=2`$, the factors $`X^2-X-1`$ and $`X^2+X-1`$ admit the respective pairs $`(1048589,33103)`$ and $`(1048601,488979)`$. They give $`T=326681644519`$ modulo $`N=1099551473989`$. Testing all $`5^5`$ difference polynomials with digits from $`-2`$ to $`2`$ gives the displayed gcd formula in this example.
