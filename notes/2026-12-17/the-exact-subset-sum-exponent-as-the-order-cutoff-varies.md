# The exact subset-sum exponent as the order cutoff varies

For $`2^{n-1}<p<2^n`$ prime, let $`S_n(x)`$ consist of the sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. The sum of $`K`$ copies of this set is the support of words with digits in $`[0,K]`$. Put $`K_n=\lceil\ln\ln(n+3)\rceil`$, $`h=\inf_\alpha\ln M(\alpha)`$ over nontorsion algebraic units, and $`\rho_0=e^{-\gamma}/2`$, with $`\gamma`$ Euler's constant.

**Theorem.** For every fixed $`\lambda>0`$ the minimum in each prime interval has the limit

~~~math
 \lim_{n\to\infty}\ \min_{\substack{2^{n-1}\lt p\lt 2^n
        \\ x\in\mathbb F_p^\times,\ {\rm ord}_p(x)\ge\lambda n}}
 \frac{\ln|K_n S_n(x)|}{n}=\min\{h,\lambda\rho_0\}.                     \tag{1}
~~~

This holds for any integer $`K_n\to\infty`$ with $`\ln K_n=o(\ln\ln n)`$. In particular the rate is $`h`$ already for the cutoff $`3n/5`$, since $`\rho_0>0.28`$ and the degree-ten polynomial gives $`h<\ln(1.1763)<0.163`$. The limit is over successive widths with the prime also minimized. The construction attaining the term $`\lambda\rho_0`$ uses primes in a prescribed progression. [Benchmark bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation) · [Cyclotomic entropy constant](../2026-12-11/the-sharp-large-alphabet-rate-of-cyclotomic-digit-sums.md)

## A lower bound at each individual prime

Let $`h_D`$ be the least log measure of a nontorsion unit of degree at most $`D`$. For any fixed $`0<\rho<\rho_0`$, some $`c_\rho>0`$ gives, for all sufficiently large widths and digit caps $`K`$, simultaneously at every nonzero multiplier of order $`r`$,

~~~math
 \ln |K S_n(x)|\ \ge
 \min\{n h_{\lfloor n/2\rfloor},\,\rho\min(n,r)\}-8n e^{-c_\rho K}.
                                                                            \tag{2}
~~~

For $`\rho=1/5`$ the proof uses just fair binary digits in the entropy comparison. This also gives ordinary exponential growth throughout the cyclotomic case in the proof whenever $`r\ge\lambda n`$ with $`\lambda>0`$ fixed.

Here are the precise inputs from the Gaussian estimate for the congruence lattice. For a width $`t\le n`$ its integer lattice consists of the coefficient vectors evaluating to zero at $`x`$. In its stable filtration take the real subspace $`U`$ up to the last slope at most $`w`$, write $`k=t-\dim U`$ and let $`d_0`$ be the covolume of the lattice in $`U`$. With $`C_0=(1-e^{-1/(2e)})^{-1}`$, for any fixed sufficiently large $`w`$ the estimate gives

~~~math
 \ln |K S_n(x)|\ge\ln d_0+(w-\ln C_0)k-8n e^{-c_w K}.
                                                                            \tag{3}
~~~

It holds by padding a prefix by zeros. If some $`k=0`$, its covolume is $`p`$ and this proves (2). Otherwise use the last pair of consecutive prefixes with equal codimension as in the cited proof. Its shorter width $`t`$ satisfies $`n-t\le k<n/2`$. The integer points of $`U`$ are exactly the integral shifts and their integer combinations of one primitive polynomial $`P`$, with $`\deg P\le k`$ and $`P(x)=0\bmod p`$. The lattice there is saturated in $`\mathbb Z^t`$ and $`d_0\ge M(P)^{t-k}`$. These steps use $`w>2\ln(p)/n`$. The order condition in the previous application entered only after this choice of prefix. [Gaussian estimate (3)](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber) · [Last equal pair, saturation and determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Choose a primitive irreducible factor of $`P`$ vanishing at $`x`$. If it is noncyclotomic, its measure is at least $`\exp(h_{\lfloor n/2\rfloor})`$. Indeed a nonunit of nonzero constant coefficient has measure at least two. A factor $`T`$ cannot be marked. All other factors have measure at least one. Thus $`\ln d_0\ge(n-2k)h_{\lfloor n/2\rfloor}`$, and (3) suffices once $`w-\ln C_0\ge2\ln2`$.

If the factor is cyclotomic, take a complex root $`\zeta`$ of order $`b`$. Then $`r\mid b`$ and at least $`\min(t,r)`$ of $`1,\zeta,\ldots,\zeta^{t-1}`$ are distinct. Choose a fixed digit cap $`J`$ so independent uniform digits from $`0`$ through $`J`$ on any finite set of distinct roots of unity give Shannon entropy at least $`\rho`$ per site. This is (2) of the cyclotomic entropy theorem. Use $`J=1`$ at $`\rho=1/5`$ by the binary estimate. Let $`X`$ be the $`t`$ independent uniform digits and let $`\pi`$ project orthogonally onto $`U^\perp`$. The value at $`\zeta`$ is a function of $`\pi X`$, since $`U`$ consists of real multiples of $`P`$ in the specified degree range. Conditioning on the remaining digits therefore gives

~~~math
 H(\pi X)\ge\rho\min(t,r).
~~~

The lattice $`\Gamma=\pi\mathbb Z^t`$ has covolume $`1/d_0`$. To see this, extend a basis of the saturated lattice in $`U`$ to an integral basis of $`\mathbb Z^t`$ and factor the volume by orthogonal projection. The covering radius of $`\Gamma`$ is at most $`\sqrt{k}/2`$. Choose $`k`$ independent projected coordinate vectors, each of length at most one. In their real basis, round each coefficient independently to adjacent integers preserving its mean. The expected square error is at most $`k/4`$, so some lattice point attains this bound. An independent uniform vector in the centered Voronoi cell consequently adds at most $`k/4`$ to the covariance trace of $`\pi X`$. The latter trace is $`kJ(J+2)/12`$. The translated cells have disjoint interiors. The differential entropy after adding this uniform vector is $`H(\pi X)-\ln d_0`$. The Gaussian entropy bound at a fixed covariance trace yields

~~~math
 H(\pi X)\le\ln d_0+k c_J,\qquad
 c_J=\tfrac12\ln\!\left(2\pi e\left(\tfrac{J(J+2)}{12}+\tfrac14\right)\right).
~~~

Choose $`w`$ also so that $`w-\ln C_0-c_J\ge\rho`$. Since $`\min(n,r)-\min(t,r)\le k`$, (3) now pays the entire missing prefix. This proves the cyclotomic bound $`\rho\min(n,r)-8ne^{-c_w K}`$. For fixed $`\lambda>0`$ one can choose $`K`$ fixed so the error is below half this main term when $`r\ge\lambda n`$. Binary expansion of the digits gives $`|K S_n(x)|\le |S_n(x)|^{\lceil\log_2(K+1)\rceil}`$, proving the stated ordinary growth in this case. [Uniform entropy on distinct roots of unity](../2026-12-11/the-sharp-large-alphabet-rate-of-cyclotomic-digit-sums.md) · [Fair binary estimate](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

Since $`h_D\downarrow h`$, first sending $`n\to\infty`$ in (2) and then $`\rho\uparrow\rho_0`$ gives the lower side of (1). Here $`h<\rho_0`$, so truncating $`\lambda`$ at one in the cyclotomic term does not change the minimum.

## Both upper bounds in every sufficiently large prime interval

Fix a nontorsion unit $`\alpha`$ of degree $`d`$ and log measure $`H`$. At every sufficiently large dyad a positive proportion of primes split in its fixed normal closure. Remove primes dividing any nonzero norm of $`\alpha^j-1`$ for $`1\le j\le\lceil\lambda n\rceil`$. The product of these norms has log absolute value $`O_{\alpha,\lambda}(n^2)`$, so this removes a negligible fraction. A remaining prime has a reduction of order at least $`\lambda n`$. The native support is at most $`(1+2nK_n)^d e^{(n-1)H}`$ by packing endpoints in the conjugate embeddings. Reduction can only decrease this count. Its log divided by $`n`$ is at most $`H+o(1)`$, and taking the infimum over fixed units gives $`h`$. [Fixed-source packing and split primes](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

For the second upper bound set $`y=(\ln n)/2`$, let $`Q`$ be the product of the primes up to $`y`$, and put $`r=Q\lceil\lambda n/Q\rceil`$. The prime number theorem gives $`Q=n^{1/2+o(1)}`$, hence $`r=(\lambda+o(1))n`$. Siegel–Walfisz at the two ends of the dyad gives a prime $`p\equiv1\bmod r`$ in it, since $`r=O_\lambda(\ln p)`$. Choose $`x`$ of exact order $`r`$. Each position modulo $`r`$ is used at most $`\lceil n/r\rceil`$ times. Enlarge its digit cap to $`J_n=\lceil n/r\rceil K_n`$. The $`r`$ powers split into $`r/Q`$ cosets of the order-$`Q`$ subgroup. In each coset the number of possible sums is bounded above by the native digit support on all complex $`Q`$th roots of unity at cap $`J_n`$, because reduction sends a primitive complex $`Q`$th root to one of order $`Q`$ modulo $`p`$. Multiplying the sizes bounds the full support, whether or not these cosets have independent sums. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

The primorial estimate (1) of the cyclotomic entropy theorem gives a log count per site of $`\rho_0+(\varphi(Q)/Q)\ln(J_n+1)+o(1)`$. By Mertens' product formula $`\varphi(Q)/Q\asymp1/\ln y`$ and $`\ln J_n=o(\ln y)`$, so this is $`\rho_0+o(1)`$. Multiplication over cosets gives $`\ln|K_n S_n(x)|\le(\rho_0+o(1))r`$. This proves (1). Determining whether the horizontal value $`h`$ is positive remains open. [Primorial support asymptotic](../2026-12-11/the-sharp-large-alphabet-rate-of-cyclotomic-digit-sums.md)

## An unconditional positive exponent on an interval of orders

Fix any positive integer $`s`$ dividing the order $`r`$ and put $`D_s=s/\varphi(s)`$. At each sufficiently large prime the following strengthens (2), with $`D=\lfloor n/2\rfloor`$ and a constant depending only on $`\rho,s`$.

~~~math
 \frac{\ln|K S_n(x)|}{n}\ge
 \min\!\left\{\rho\min(1,r/n),\ \max\!\left(h_D,\frac{2D_s\ln p}{r}\right)\right\}
              -8 e^{-c_{\rho,s}K}.                                        \tag{4}
~~~

Take a marked noncyclotomic irreducible factor $`Q`$ as above, with $`d=\deg Q\le k`$, $`H=\ln M(Q)`$. If $`H\ge\rho`$, (3) pays the claimed main term by choosing $`w-\ln C_0\ge2\rho`$. In the remaining case $`Q`$ is a unit polynomial, and it is reciprocal by Smyth's bound. Indeed the log of the plastic number exceeds $`0.281`$, while $`\rho_0<0.281`$. When $`r\le n`$, the nonzero resultant with $`T^r-1`$ is divisible by $`p`$ and is bounded in modulus by $`2^d e^{rH}`$. This gives $`H\ge(\ln p-k\ln2)/n>(\ln2)/2-o(1)>\rho`$, disposing of that case. [Smyth's nonreciprocal bound, (15)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

When $`r>n`$ the two distinct points $`x,x^{-1}`$ are common roots of $`Q`$ and $`B(T)=\Phi_s(T^{r/s})`$ modulo $`p`$. Here $`\Phi_s`$ denotes the cyclotomic polynomial of order $`s`$. The integer matrix of multiplication by $`B`$ modulo the monic $`Q`$ has determinant $`\mathrm{Res}(Q,B)\ne0`$, since the complex roots of $`B`$ are roots of unity. Its cokernel modulo $`p`$ maps onto the two independent residue evaluations, so at least two Smith factors are divisible by $`p`$. Bounding $`B`$ at each complex root of $`Q`$ gives

~~~math
 2\ln p\le (r/D_s)H+k\ln\|\Phi_s\|_1.
~~~

Put $`A=\min\{\rho,\max(h_D,2D_s(\ln p)/r)\}`$. Then $`H\ge A-(k/r)D_s\ln\|\Phi_s\|_1`$. Since $`n-2k\le t-k\le n<r`$, the lower bound $`(t-k)H`$ for $`\ln d_0`$ falls short of $`nA`$ by at most $`(2\rho+D_s\ln\|\Phi_s\|_1)k`$. Choose $`w-\ln C_0`$ at least this coefficient. The cyclotomic and full-low cases already give (4). Taking $`s=1`$ imposes no divisibility condition. [Order-divisor resultant and the two evaluations](small-prime-divisors-of-the-order-in-ordinary-binary-subset-growth.md#the-cost-of-forcing-a-divisor-of-the-order)

For every fixed $`0<a<b<\infty`$, all primes and multipliers with $`an\le r\le bn`$ therefore have exponentially many **ordinary** binary sums. The ordinary support and its min-entropy also satisfy a previously proved order bound. [Binary bound at every order](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

For a direct constant from (4) take $`s=1`$, choose $`0<\rho<\rho_0`$, put $`\mu=\min\{\rho\min(a,1),(\ln2)/(2b)\}>0`$, and fix a sufficiently large $`K`$ so that $`8e^{-c_{\rho,1}K}\le\mu/2`$. Binary expansion gives $`\ln|S_n(x)|/n\ge\mu/(2\lceil\log_2(K+1)\rceil)`$.

For the growing cap in (1), if

~~~math
 0\lt a\le1,\qquad a\lt b\le\frac{2D_s\ln2}{a\rho_0},
~~~

the minimum on this closed order interval with $`s\mid r`$ tends to **exactly $`a\rho_0`$**, irrespective of $`h`$. Indeed (4) gives the lower limit after $`\rho\uparrow\rho_0`$. In the rounded primorial construction with $`\lambda=a`$, round upward to a multiple of $`\mathrm{lcm}(s,Q)`$, which is at most $`sQ`$. This gives $`an\le r=an+o(n)\le bn`$ and the matching upper limit. For any fixed $`b>a`$ one can arrange the displayed inequality by taking $`s`$ to be a sufficiently large fixed primorial. The same proof works on the shrinking relative window $`[an,an+n^{2/3}]`$ for $`0<a\le1`$, since $`r-an<sQ=n^{1/2+o(1)}`$. In particular on $`n\le r\le4n`$, without any restriction on order divisors, the sharp rate equals $`e^{-\gamma}/2`$.

## The same limit for uniform random digits

At a fixed prime and multiplier choose each digit independently and uniformly from $`[0,K_n]`$. The minimum in (1) has the same limit when log support is replaced by any Rényi entropy of the resulting residue, uniformly over orders from zero through infinity. In particular it applies to minus the log probability of the most likely residue.

Indeed fix an auxiliary cap $`B`$. Choose one representing vector in $`[0,B]^n`$ for each endpoint in $`B S_n(x)`$. Translate a largest fiber in $`[0,K_n]^n`$ by these vectors. The translated fibers are disjoint because their residues differ. All lie in $`[0,K_n+B]^n`$, giving

~~~math
 H_\infty\ge\ln|B S_n(x)|-n\ln\left(1+\frac B{K_n+1}\right).
~~~

For fixed $`\rho<\rho_0`$ use (2) at $`B`$ for the lower cutoff, or (4) for the closed interval, take $`n\to\infty`$, then $`B\to\infty`$ and $`\rho\uparrow\rho_0`$. This gives the lower side for min-entropy. Every Rényi entropy is between min-entropy and log support, and the constructions above bound the latter.
