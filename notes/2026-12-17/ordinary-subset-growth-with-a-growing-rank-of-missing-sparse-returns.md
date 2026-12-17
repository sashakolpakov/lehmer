# Ordinary subset growth with a growing rank of missing sparse returns

Let $`x\ne0`$ in a prime field and let $`I\subseteq\{0,\ldots,N-1\}`$ have $`m\ge1`$ sites. Independently include each $`x^i`$ for $`i\in I`$ with probability one half. Write $`a_x(I)`$ for the largest probability of any sum. The reciprocal is a lower bound for the number of distinct sums. Adding independent digits can only decrease the largest probability.

A return is a polynomial supported on $`I`$ with coefficients in $`\{-1,0,1\}`$ that vanishes at $`x`$ in the prime field. Fix a squarefree monic integer polynomial $`Q`$ of positive degree with constant term $`\pm1`$. Let $`k`$ be the rational dimension of the span of the images of all returns in $`\mathbb Q[T]/Q`$. For any given $`s`$, if $`Q`$ divides all returns with at most $`s`$ terms, one can use $`r(I)-r_s(I)`$ as an upper bound for $`k`$, where $`r,r_s`$ are the ranks over the rationals of all returns and their sparse subset. The criterion permits this difference to grow. [Earlier bounded-rank theorem](ordinary-subset-growth-from-the-rank-of-sparse-returns-after-erasures.md)

## Masked positions and the largest probability

Let $`H=\ln M(Q)`$, where $`M`$ is the Mahler measure. Take the maximum over the monic rational irreducible factors and set

~~~math
 \mu=\max_{P\mid Q}\frac{\ln M(P)}{\deg P},\qquad
 q=\big\lfloor m\exp((N-1)\mu)\big\rfloor+1.
~~~

Let $`\rho_N=\Delta_N(Q)/\Delta_{N-1}(Q)`$ be the ratio of successive Gram determinants of the coefficient shifts of $`Q`$, with $`\Delta_0=1`$. Put $`\psi(b)=((1+b)\ln(1+b)+(1-b)\ln(1-b))/2`$ with $`0\ln0=0`$. Then

~~~math
 -\ln a_x(I) \ge
 m\,\psi\!\left(\sqrt{1-\rho_N^{-1}}\right)-k\ln q
 \ \ge\ m\frac{1-e^{-2H}}2
             -k\big(\ln(2m)+(N-1)\mu\big).                           \tag{1}
~~~

For example, take $`N=n=\lceil\log_2p\rceil`$, let $`m\ge\delta n`$ for fixed $`\delta>0`$, and suppose the short returns have a common squarefree monic unit divisor with $`H\ge h_0>0`$. Even if $`r-r_s\to\infty`$, the full ordinary support grows exponentially provided $`(r-r_s)\ln n=o(n)`$ and $`\limsup(r-r_s)\mu<\delta(1-e^{-2h_0})/2`$. The bound applies to the probability of each individual residue as well.

To prove (1), first form the binary sum in $`R=\mathbb Z[T]/Q`$. Its largest atom on the masked sites is at most $`\exp[-m\psi(\sqrt{1-1/\rho_N})]`$. In the finite Gram proof start with the identity Gram matrix in the power basis of degree $`d=\deg Q`$. Append only the columns representing $`T^{d+i}`$ for the chosen $`i`$, in increasing order. Multiplication by $`T^d`$ preserves the partition. Before each append, the Gram matrix is at most the full-history matrix in positive semidefinite order. Its inverse is at least the full-history inverse. Consequently the leverage of the retained column at $`i`$ is at least $`\rho_{i+1}-1\ge\rho_N-1`$. The Gaussian inequality for arbitrary ordered columns, with the same parameter optimized for $`\rho_N-1`$ at every step, proves the masked estimate. Also $`\rho_N\ge M(Q)^2`$ by the least-norm monic polynomial characterization and Jensen's inequality, and $`\psi(b)\ge b^2/2`$. [Gaussian inequality (2) and its optimization](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md#all-the-determinant-increments-in-one-estimate)

Passing to $`R/qR`$ preserves all distinct native binary sums on $`I`$. Indeed a difference $`U`$ nonzero in $`R`$ fails to vanish at a root $`\alpha`$ of some irreducible factor $`P`$ by squarefreeness. If it vanishes modulo $`qR`$, then $`U(\alpha)\in q\mathbb Z[\alpha]`$. Its nonzero field norm has absolute value at least $`q^{\deg P}`$. But the triangle inequality at each conjugate bounds this norm by $`m^{\deg P}M(P)^{N-1}<q^{\deg P}`$. The integer $`q`$ can be composite.

Let $`W`$ be the rational image of the return span in the power basis. The lattice $`W\cap R`$ has rank $`k`$. All words summing to a fixed prime residue have images in a single coset of this lattice. Its image in $`R/qR`$ has cardinality at most $`q^k`$, since the homomorphism factors through its quotient by $`q(W\cap R)`$. Thus at most $`q^k`$ native atoms can contribute to one prime atom. Combining the bounds gives (1).

## A degree bound for the discarded factor on a full interval

When $`I=\{0,\ldots,N-1\}`$ and $`k<N`$, there is a separate bound requiring neither squarefreeness nor an auxiliary modulus. Let $`Q`$ now be any monic unit polynomial and set

~~~math
 H(k)=\max_{\substack{D\mid Q,\ D\ {\rm monic}\\\deg D\le k}}\ln M(D).
~~~

Then

~~~math
 -\ln a_x(I) \ge
 (N-k)\frac{1-\exp(-2(H-H(k)))}2 .                                   \tag{2}
~~~

Indeed let $`G`$ be the gcd of $`Q`$ and all returns in the first $`N-k`$ sites. If there is no nonzero such return, these bits are dissociated and the claim follows. Otherwise a rational linear combination $`U`$ of the prefix returns satisfies $`\gcd(Q,U)=G`$. After division by $`G`$, avoid the proper divisibility subspace for each irreducible factor of $`Q/G`$. The $`k+1`$ shifts $`T^jU`$, $`0\le j\le k`$, belong to the full return span since all constituent shifts fit. Their images modulo $`Q`$ are dependent, so $`Q\mid CU`$ for some nonzero $`C`$ of degree at most $`k`$. Hence $`\deg(Q/G)\le k`$ and $`\ln M(G)\ge H-H(k)`$. Each prime fiber in the prefix lies in a single native fiber modulo $`G`$. The native atom bound and convolution with the remaining bits prove (2), including the trivial bound when $`G=1`$. A family with $`k\le(1-\eta)N`$ and $`H-H(k)\ge h_0>0`$ therefore has a uniform rate depending only on $`\eta,h_0`$.

## How many independent returns are visible at a root of unity?

Fix any integer $`t\ge2`$ and let $`\zeta`$ be a primitive complex $`t`$th root. Take any sites with $`M`$ distinct residues modulo $`t`$, keeping one representative per residue. Let $`k`$ be the dimension over $`\mathbb Q`$ of the span of the values $`U(\zeta)`$ of all prime returns on these representatives. An upper bound on the same dimension using every site suffices. This reading requires no relation between $`x`$ and $`\zeta`$. Put $`d=\varphi(t)`$, $`H_j=\sum_{i=1}^j1/i`$, let $`\omega(t)`$ count distinct prime divisors, and define

~~~math
 B(t)=\prod_{\ell\mid t,\ \ell\ {\rm prime}}
                 \left(1+\frac{H_{\ell-1}}{\ell-1}\right).
~~~

The Shannon entropy of the ordinary sum on the representatives, hence the logarithm of the support on all the sites, is at least

~~~math
 \frac M5-
 \min\left\{
   k\ln(1+\min(M,2^{\omega(t)})),
   \frac{k}{2}\ln\!\left(2\pi e\left(\frac1{12}
                            +\frac{d B(t)}{4k}\right)\right)
 \right\}.                                                            \tag{3}
~~~

At $`k=0`$ the loss is zero. In particular for fixed $`C,\delta>0`$, if $`t\le Cn`$, $`M\ge\delta n`$ and $`k\le c_{\delta,C}n/\ln\ln(3n)`$ for a sufficiently small constant, (3) gives a positive exponential rate. Thus on any sequence of vanishing full-width growth, the rank of returns evaluated at **every** such cyclotomic order is at least a positive constant times $`n/\ln\ln(3n)`$, uniformly over the choice of representatives. If the sparse returns vanish at this root of unity, the same lower bound applies to $`r-r_s`$.

To prove (3), write $`Z=\sum_i\varepsilon_i\zeta^i`$ and $`X=\sum_i\varepsilon_i x^i`$ on the representative sites. The fair bits are independent. The entropy theorem for distinct roots of unity gives $`H(Z)\ge M/5`$, and $`H(X)\ge H(Z)-H(Z\mid X)`$. For each value of $`X`$, the possible $`Z`$ lie in a translate of the same $`k`$-dimensional rational subspace $`W`$. [Entropy of distinct roots of unity and the complete-orbit covariance](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#the-entropy-lost-on-adjoining-one-prime)

Use the power basis at each prime power $`\ell^v\parallel t`$, and the tensor product of those bases at $`t`$. For each $`0\le b<\ell^{v-1}`$ the block consists of $`\zeta_{\ell^v}^{b+j\ell^{v-1}}`$ for $`0\le j<\ell-1`$. The last phase in the block is minus the sum of its basis phases. Each basis coordinate therefore occurs in exactly two phase columns with coefficients of absolute value one. By the Chinese remainder theorem each tensor coordinate occurs in exactly $`2^{\omega(t)}`$ complete-orbit columns. The range of this integer coordinate on the native binary sums contains at most $`1+\min(M,2^{\omega(t)})`$ integers. At most $`k`$ coordinates distinguish every point of an affine translate of $`W`$ by row reduction, giving the first loss in (3).

Use the Euclidean norm from the field trace divided by $`d`$ with complex conjugation. In the prime-power basis the blocks for different $`b`$ are orthogonal, since the sum over primitive characters vanishes unless the exponent difference is divisible by $`\ell^{v-1}`$. Within each block the Gram matrix has diagonal one and off-diagonal $`-1/(\ell-1)`$. The consecutive squared Gram–Schmidt lengths are $`\ell j/((\ell-1)(j+1))`$ with $`j=\ell-1,\ldots,1`$. For the tensor basis in lexicographic order the squared lengths multiply. Thus for a uniformly chosen coordinate $`i`$ of length $`L_i`$, the ratio $`t/(dL_i^2)`$ is the product of independent $`1+1/j_\ell`$, with $`j_\ell`$ uniform on $`1,\ldots,\ell-1`$. Its mean is $`B(t)`$. [Cyclotomic basis lengths and the tensor product calculation](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#the-lengths-in-a-cyclotomic-basis)

Reveal the integer coefficients of $`Z`$ in reverse basis order, conditioning also on $`X`$. A coordinate is determined by this information unless $`W`$ gains dimension at its index in the increasing coordinate flag. There are exactly $`k`$ such indices. At each of these, the projection on the unit Gram–Schmidt direction equals $`L_i`$ times the coefficient plus a known function of higher coordinates. The covariance operator of the masked sum is bounded above by $`t/(4d)`$ times the identity. Indeed the contributions of independent bits are positive semidefinite, and the complete-orbit outer-product sum is $`(t/d)I`$ by character orthogonality. The expected conditional variance of the integer coefficient is therefore at most $`t/(4dL_i^2)`$. Adding independent uniform noise on $`[-1/2,1/2]`$, applying the Gaussian maximum-entropy bound and averaging gives at most $`\tfrac12\ln(2\pi e(1/12+t/(4dL_i^2)))`$ for its conditional entropy. Jensen's inequality over the $`k`$ indices bounds the mean of $`t/(dL_i^2)`$ there by $`dB(t)/k`$ using positivity and the full mean computed above. This proves the second loss.

Finally $`\ln B(t)\le\sum_{\ell\mid t}(1+\ln\ell)/(\ell-1)=O(\ln\ln(3t))`$, summing over prime divisors. Up to $`\ln t`$ use dyadic intervals. The product of primes in $`(u,2u]`$ divides the central binomial coefficient $`\binom{2u}{u}\le4^u`$ at integer $`u`$, giving a bounded weighted sum per interval. The larger prime divisors contribute $`O(1)`$ since $`\sum_{\ell\mid t}\ln\ell\le\ln t`$. For $`t\le Cn`$ one also has $`d\le Cn`$. In the claimed rank range, $`k\ln(1+Cn/k)=o(n)`$ uniformly, and $`k\ln B(t)=O(c_{\delta,C}n)`$. Choosing the constant small enough proves the consequence.

## Growing observed rank difference in prime fields

For an integer $`a\ge2`$ let $`Q=T^{2a}-T^a-1`$ and $`\phi=(1+\sqrt5)/2`$. This polynomial is irreducible with $`M(Q)=\phi`$. For each fixed $`a`$ take arbitrarily large primes admitting a root $`x`$. At sufficiently large such primes the entire binary partition through $`n=\lceil\log_2p\rceil`$ agrees with the partition at the positive real root $`\alpha=\phi^{1/a}`$, and $`x`$ has order at least $`n`$. Indeed $`n^{2a}\phi^{n-1}<p`$ eventually at fixed $`a`$. [Irreducibility, primes and the resultant bound](ordinary-subset-growth-from-the-rank-of-sparse-returns-after-erasures.md#an-example-with-arbitrarily-large-primitive-supports)

Put $`b=\lfloor\sqrt a\rfloor`$. In $`a-b`$ residue classes of the exponents modulo $`a`$, keep all sites. In each remaining class $`u`$ keep only $`u+aj`$ for $`j\in\{0,1,3,4\}`$. The $`a`$ rows are independent over $`\mathbb Q(\phi)`$ since $`1,\alpha,\ldots,\alpha^{a-1}`$ form a basis. On each complete row the shifts of $`T^2-T-1`$ in the row variable span all returns. On a four-site row the coefficient columns in the basis $`1,\phi`$ are $`(1,0),(0,1),(1,2),(2,3)`$. Directly solving the two equations with coefficients in $`\{-1,0,1\}`$ gives just the zero return and the two signs of $`\phi^4=1+\phi+\phi^3`$. The return spaces decompose row by row because any return projects to a signed return on every row. Thus the measured difference is exactly $`r(I)-r_3(I)=b`$.

Here $`\mu=\ln\phi/(2a)`$. Choose the successive primes large enough that $`n\ge a^3`$ and the partition is preserved. Then $`m/n\to1`$, $`b\ln n/n\to0`$ and $`b\mu\to0`$. Even using the observed rank difference $`b`$ as the loss in (1) yields $`-\ln a_x(I)\ge((1-\phi^{-2})/2-o(1))n`$. The uniform problem still requires a positive rate when the common divisors and ranks give no positive margin in either estimate.
