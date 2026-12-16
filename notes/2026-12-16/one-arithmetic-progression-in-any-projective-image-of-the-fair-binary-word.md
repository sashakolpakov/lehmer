# One arithmetic progression in any projective image of the fair binary word

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$. Take independent fair bits $`e_0,\ldots,e_{n-1}`$ and put $`Z=\sum_{i=0}^{n-1} e_ix^i`$. Let $`\mu`$ denote its law, $`S`$ the set of its distinct endpoints and $`g=(\ln|S|)/n`$.

If $`x`$ has order greater than two, every non-affine fractional linear map $`\psi`$ over $`\mathbb F_p`$ and every arithmetic progression $`I`$ of $`M`$ residues with nonzero step satisfy

~~~math
                       \Pr(\psi(Z)\in I)\ll \sqrt g+M/p^{1/10}.
~~~

In particular, if one such image puts a fraction $`\eta`$ of the fair words in a progression of length at most $`p^{1/10}/\sqrt n`$, then $`|S|\ge\exp(c\eta^2 n)`$ for an absolute constant $`c>0`$. An affine projectivity allows length $`\sqrt{p/n}`$, so this also gives a criterion directly on the original word. The projectivity, progression, and multiplier can all depend on the prime. The proof recovers a rational geometric progression from the modular incidences and applies at every odd prime. When the map is $`u/(Z-a)`$ and $`u`$ is a single signed original power, the interval length can be as large as $`p^{1/3}/\sqrt n`$ with unit step.

## Every original power is an approximate translation of the fair law

For probability laws $`P,Q`$ write $`d(P,Q)=\|\sqrt P-\sqrt Q\|_2`$ and $`B(P,Q)=\sum_z\sqrt{P(z)Q(z)}`$. Let $`h_j`$ be the entropy of the endpoint formed from the first $`j`$ fair digits, with $`h_0=0`$, and $`\Delta_j=h_j-h_{j-1}`$. This increment equals the mutual information between the first bit and the endpoint at width $`j`$, since the endpoint formed by the remaining bits has entropy $`h_{j-1}`$ after scaling. Adding the last independent bit at the next width can only decrease that information, so $`\Delta_j\le h_j/j`$. Put $`s=x^i`$. The information between bit $`i`$ and the full endpoint is at most $`\min(\Delta_{i+1},\Delta_{n-i})`$. Indeed one can start with either contiguous side including bit $`i`$, on which it is an end bit, and then add the rest as independent noise. The final-bit increment on the left side also equals its $`\Delta`$ by removing that bit. The longer side has length at least $`n/2`$ and $`h_j\le\ln|S|`$, so this information is at most $`2g`$.

Let $`P`$ be the endpoint law with bit $`i`$ omitted and $`T_s P`$ its translate by $`s`$. Then $`\mu=(P+T_sP)/2`$. The information just bounded equals $`[D(P\Vert\mu)+D(T_sP\Vert\mu)]/2`$, where $`D`$ is relative entropy. The inequality $`D(P\Vert Q)\ge-2\ln B(P,Q)\ge d(P,Q)^2`$ follows from Jensen's inequality. The triangle inequality gives $`d(P,T_sP)^2\le8g`$. Adding an independent bit contracts $`d`$, by Cauchy–Schwarz on each output fiber. Thus $`d(\mu,T_s\mu)\le\sqrt{8g}`$, and the same bound holds for $`-s`$. By the triangle inequality, translation by any sum of at most $`r`$ signed original powers has distance at most $`r\sqrt{8g}`$.

## One interval tested on one ordinary word

For any nonzero $`u`$ that is a sum of at most $`r`$ signed original powers, any $`a\in\mathbb F_p`$ and any interval $`I`$ of $`M\ge1`$ consecutive residues, the fair word satisfies

~~~math
   \Pr\!\left(Z\ne a,\ \frac{u}{Z-a}\in I\right)
                 \ll r\sqrt g+\frac M{p^{1/3}} .                        \tag{1}
~~~

In particular if $`M\le p^{1/3}/\sqrt n`$, capturing a fraction $`\eta`$ of the words this way implies $`|S|\ge\exp(c\eta^2 n/r^2)`$. One may take $`u=x^i`$ at any original position with $`r=1`$.

The spacing estimate behind (1) holds for arbitrary $`z_0,w_0\in\mathbb F_p`$. Among $`0\le i<L`$, $`0\le k<M`$ at most five pairs satisfy $`(z_0+i)(w_0+k)=1`$ if $`LM<c_1p^{1/3}`$ for an absolute $`c_1>0`$. Indeed any three such points are noncollinear modulo $`p`$. Solve the three equations $`ik=A i+B k+C`$ over $`\mathbb Q`$. In each of the following determinants the three observations index the rows and the displayed expressions are the columns. Cramer's rule gives

~~~math
\begin{gathered}
 D=\det(i,k,1),\qquad DA=\det(ik,k,1),\qquad DB=\det(i,ik,1),\qquad DC=\det(i,k,ik),\\[2pt]
 0<|D|\ll LM,\qquad |DA|\ll LM^2,\qquad |DB|\ll L^2M,\qquad |DC|\ll L^2M^2 .
\end{gathered}
~~~

Reduction at $`p`$ gives $`A=-w_0`$, $`B=-z_0`$ and $`C=1-z_0w_0`$ there. Hence $`D^2(C+AB-1)`$ is an integer divisible by $`p`$ of size $`O((LM)^3)<p`$. Each remaining modular solution likewise satisfies $`D(ik-Ai-Bk-C)=0`$ over $`\mathbb Q`$, since this integer has size $`O((LM)^2)<p`$. All the observed pairs consequently satisfy $`(i-B)(k-A)=1`$ over the reals. At most three integer inputs have $`|i-B|\le1`$. The others have $`k-A`$ in $`(-1,1)`$, which contains at most two members of one integer coset. Each output has only one preimage.

For (1), take $`L=\lfloor c_1p^{1/3}/(3M)\rfloor`$. If this is below two the second term already gives the bound with a larger constant. Partition $`\{0,\ldots,p-1\}`$ into contiguous blocks of lengths from $`L`$ to $`2L`$ by merging a final short remainder into its predecessor. In the coordinate $`(Z-a)/u`$, each block has at most five inputs whose reciprocals belong to $`I`$. For any mass function on a block, its maximum is at most the block mean plus the sum of the absolute successive differences there. Summing over blocks bounds the probability by $`5/L+5\|T_u\mu-\mu\|_1`$. The latter norm is at most $`2d(T_u\mu,\mu)\ll r\sqrt g`$ by Cauchy–Schwarz and the translation result. This proves (1). The final implication uses $`g\ge(\ln2)/n`$.

## Any non-affine projectivity of the ordinary endpoint

Suppose $`x`$ has order greater than two. For every non-affine fractional linear map $`\psi`$ over $`\mathbb F_p`$ and every arithmetic progression $`I`$ in $`\mathbb F_p`$ of length $`1\le M\le p`$ with nonzero step,

~~~math
                  \Pr(\psi(Z)\in I)\ll \sqrt g+M/p^{1/10}.              \tag{2}
~~~

The pole maps to infinity, outside $`I`$. Thus for $`M\le p^{1/10}/\sqrt n`$, a fraction $`\eta`$ of fair words captured by **any** such progression and projectivity implies $`|S|\ge\exp(c\eta^2 n)`$. Both may be chosen after observing the multiplier. The proof uses consecutive original powers in every possible input direction.

An affine change of output reduces the event to $`t/(Z-a)\in w_0+[0,M)`$ for some $`a,w_0\in\mathbb F_p`$ and arbitrary $`t\ne0`$. Put $`L=\lfloor c_2 p^{1/10}/M\rfloor`$, with $`c_2>0`$ an absolute constant chosen below. Again the case $`L<2`$ is immediate. In the input coordinate $`(Z-a)/x^i`$, for each $`0\le i<n`$, partition the residues into blocks of lengths from $`L`$ to $`2L`$. If for even one $`i`$ every block gives at most two hits of the event, the block-variation argument for (1) proves (2), since the translation distance at each $`x^i`$ is $`O(\sqrt g)`$.

It remains to rule out three hits in some block for **each** $`i`$. The pairs of integer coordinates $`0\le j<2L`$, $`0\le k<M`$ of any three such hits satisfy $`(z_0+j)(w_0+k)=t/x^i`$ for that block's $`z_0`$. They are noncollinear modulo $`p`$ because the product is nonzero. Solve $`jk=A j+B k+C`$ over $`\mathbb Q`$ with the same Cramer determinants. Modulo $`p`$ the three coefficients are $`A=-w_0`$, $`B=-z_0`$ and $`C=t/x^i-z_0w_0`$. Thus $`R_i=C+AB=((DC)D+(DA)(DB))/D^2`$ satisfies

~~~math
    R_i\equiv t/x^i\pmod p,\qquad
    |\mathop{\mathrm{num}}(R_i)|\ll(LM)^3,\qquad
    \mathop{\mathrm{den}}(R_i)\ll(LM)^2 .
~~~

These rationals are nonzero and all denominators are prime to $`p`$. For $`1\le i\le n-2`$, subtract $`R_i^2`$ from $`R_{i-1}R_{i+1}`$ and clear denominators. The resulting integer is divisible by $`p`$ and has size $`O((LM)^{10})<p`$ with the chosen $`c_2`$. Thus all the $`R_i`$ form a rational geometric progression with a common nonzero ratio $`q`$ reducing to $`x^{-1}`$. For the ordinary rational height $`H(u/v)=\max(|u|,v)`$ in lowest terms,

~~~math
             H(q)^{n-1}=H(R_{n-1}/R_0)
                  \le H(R_{n-1})H(R_0)\ll (LM)^6\ll p^{3/5} .
~~~

Since $`2^{n-1}\ge p/2`$, every sufficiently large prime forces $`H(q)=1`$, hence $`q=\pm1`$. This contradicts the order assumption. Finitely many smaller primes are absorbed by the absolute constant in (2).

## The ordinary word in an arbitrary arithmetic progression

Under the same order hypothesis, every arithmetic progression $`I`$ with nonzero step and length $`1\le M\le p`$ satisfies

~~~math
                      \Pr(Z\in I)\ll \sqrt g+M/\sqrt p .                \tag{3}
~~~

This includes arbitrary affine images, since the inverse image of an arithmetic progression under an invertible affine map is another such progression. Normalize the event to $`tZ+b\in[0,M)`$ for some $`t\ne0`$. Put $`L=\lfloor\sqrt p/(10M)\rfloor`$ and again assume $`L\ge2`$. For each $`i`$, partition the input coordinate $`Z/x^i`$ into the same blocks as above. If some $`i`$ has at most one hit per block, its block-variation estimate proves (3).

Otherwise two hits for each $`i`$ give distinct offsets $`j_1,j_2`$ in a block of length at most $`2L`$ and distinct output offsets $`k_1,k_2\in[0,M)`$. The nonzero rational $`R_i=(k_2-k_1)/(j_2-j_1)`$ reduces to $`t x^i`$, and has absolute numerator at most $`M`$ and denominator at most $`2L`$. Clearing the consecutive-product relations now costs at most $`8M^2L^2<p`$, so $`R_i=R_0 q^i`$ for a rational $`q`$ reducing to $`x`$. Both $`M`$ and $`2L`$ are at most $`\sqrt p/5`$ since $`L\ge2`$. Therefore $`H(q)^{n-1}\le\max(M,2L)^2<p/2\le 2^{n-1}`$, forcing $`q=\pm1`$. This proves (3). When $`M\le\sqrt{p/n}`$, any mass $`\eta`$ gives $`|S|\ge\exp(c\eta^2 n)`$ as claimed. A proof that every eligible multiplier admits a test with mass bounded below by an absolute constant remains open.
