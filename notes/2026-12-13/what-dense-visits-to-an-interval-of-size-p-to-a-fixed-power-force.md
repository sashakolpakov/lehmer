# Dense visits to intervals of size a fixed power of the prime

Let $`n=\lceil\log_2p\rceil`$, let $`x\in\mathbb F_p^\times`$ have order greater than $`2n`$, and fix $`0<\theta,\eta<1`$ and $`\epsilon>0`$. Outside at most $`X^\epsilon`$ primes on each sufficiently large dyad $`X<p\le2X`$, the following holds at once for every such $`x`$, every nonzero $`s`$ and every translated interval $`I`$ of diameter $`p^\theta`$. If
```math
                J=\{0\le j\lt n:sx^j\in I\},\qquad |J|\ge\eta n,
```
then $`J`$ contains at least $`c_{\theta,\eta,\epsilon}n`$ sites whose binary sums are all different in $`\mathbb F_p`$. In particular the number of distinct subset sums on the visits themselves is exponential in $`n`$.

Thus on a relative-density-one set of primes a sequence of high-order multipliers with subexponential binary support has $`o(n)`$ visits to every arithmetic progression of diameter $`p^\theta`$ in its own step units, simultaneously for every fixed $`\theta<1`$. Diagonalization over a countable sequence of densities and exponents gives this formulation. At the square-root scale equal-cardinality sums on the entire visiting set are distinct on typical primes, and at every larger fixed scale there are explicit quadratic counterexamples to that stronger statement. [Square-root theorem](dense-visits-to-a-square-root-interval-force-distinct-binary-sums.md)

## A bounded-degree polynomial on one stride

Write $`t=\lceil1/(1-\theta)\rceil`$ and $`r=t-1`$. For each sufficiently large fixed $`K`$, depending first on $`t`$, there is a constant $`D=D(\theta,\eta,K)`$ with the following property at every sufficiently large prime satisfying the visit hypothesis. Some stride $`1\le d\le D`$ and primitive irreducible integer polynomial $`Q`$ satisfy
```math
       Q(x^d)=0\pmod p,\qquad 1\le\deg Q\le r,\qquad
       M(Q)\le p^{10r/K},                                               \tag{1}
```
where $`M`$ is multiplicative Mahler measure.

Partition the target interval into a bounded number of pieces of diameter at most $`p^\theta/(2t!)`$. Retain the visits to a densest piece. Partition the exponent window into fixed blocks of length $`D`$ and discard the last incomplete block. Some block retains a density bounded below in terms of $`t,\eta`$. The finite density theorem for arithmetic progressions supplies $`K+1`$ visiting indices $`j_0,j_0+d,\ldots,j_0+Kd`$ there when $`D`$ is sufficiently large. Represent their scaled values by integers in one interval of the indicated diameter. The consecutive differences $`w_0,\ldots,w_{K-1}`$ obey
```math
         |w_i|\le p^\theta/(2t!),\qquad
         w_i\equiv C y^i\pmod p,\qquad y=x^d,\quad C\ne0.               \tag{2}
```
The order condition ensures that the original visit values are distinct. [Szemerédi's density theorem](https://doi.org/10.4064/aa-27-1-199-245)

For $`1\le l\le K`$ form the integer matrix with $`l`$ columns and $`K-l+1`$ rows, whose entry at zero-based indices $`i,j`$ is $`w_{i+j}`$. Its reduction has rank one. Every $`t`$-rowed minor is divisible by $`p^{t-1}`$, by subtracting suitable multiples of one row from the others modulo $`p`$. Its absolute value is at most $`t![p^\theta/(2t!)]^t<p^{t-1}`$, since $`\theta t\le t-1`$. All these matrices have rational rank at most $`r`$. Subdivision of the target interval makes the strict bound valid at the endpoint $`\theta=1-1/t`$.

With $`l=r+1`$, choose any nonzero rational kernel vector, interpreted as a polynomial $`T^aG(T)`$ of degree at most $`r`$ with $`G(0)\ne0`$. Put $`g=\deg G`$. The case $`g=0`$ would give a zero entry in the middle of (2). On the shifts where the matrix gives its relation, $`G`$ is a bilateral recurrence with nonzero coefficients at both ends. Extend the $`g`$ starting readings at positions $`a,\ldots,a+g-1`$ to a bilateral rational sequence by this recurrence. It agrees with $`w`$ through position $`a+K-r-1+g`$, hence throughout $`[r,K-r-1]`$ for $`K`$ sufficiently large. Let $`P`$ be the primitive integral normalization of the minimal annihilator of this bilateral sequence. It is a divisor of $`G`$ over the rationals, has degree at most $`r`$, and satisfies $`P(y)=0`$ modulo $`p`$ by evaluating its recurrence on a shift wholly inside that middle window.

Take $`l=\lfloor K/2\rfloor`$ in the same construction of a rectangular matrix, and choose at most $`r`$ rows spanning the rest. For integer column coefficients in $`[0,B]`$ the outputs on these rows take at most $`(2lBp+1)^r`$ different values. Taking $`B=\lceil p^{3r/(l-r)}\rceil`$ makes this less than $`(B+1)^l`$ for every sufficiently large $`p`$. Subtract a repeated pair to obtain an integer polynomial $`F`$ of degree at most $`l-1`$ and sup norm at most $`B`$ annihilating every shift recorded by the matrix. On the bilateral sequence filtered by $`F`$ this gives at least $`K-2r-l+1\ge g`$ consecutive zeros, by restricting to the common middle window. The filtered sequence still obeys $`G`$ and is therefore identically zero. Thus $`P\mid F`$ in $`\mathbb Q[T]`$. Choose any primitive irreducible factor $`Q`$ of $`P`$ vanishing at $`y`$ modulo $`p`$. By Gauss's lemma and Jensen's inequality,
```math
       M(Q)\le M(F)\le \sqrt l\, B\le p^{10r/K}
```
for $`K\ge 20(r+1)`$ and $`p`$ sufficiently large. This proves (1).

## Transferring every sparse relation on the original powers

A degree-$`r`$ integer polynomial of Mahler measure $`B_0`$ has all coefficients bounded by $`2^r B_0`$. Consequently the list of possible $`Q`$ in (1), over the entire dyad, has size at most $`X^{10r(r+1)/K+o(1)}`$. Choose $`K`$ large compared with $`r(r+1)/\epsilon`$. Enumerate the primitive irreducible factors $`P`$ of every $`Q(T^d)`$ for $`d\le D`$. This increases the count by a bounded factor depending on $`D,r`$. Every such $`P`$ has degree at most $`rD`$ and $`M(P)\le M(Q(T^d))=M(Q)`$.

Put $`N=\lceil\log_2(2X)\rceil`$. Enumerate all signed polynomials of degree below $`N`$ and weight at most $`\rho N`$, choosing $`0<\rho<1/2`$ in terms of $`\epsilon`$ so that $`[-\rho\ln\rho-(1-\rho)\ln(1-\rho)+\rho\ln2]/\ln2<\epsilon/4`$. The signed list has at most $`X^{\epsilon/4+o(1)}`$ elements by summing $`2^j\binom Nj`$. For all $`P`$ and nonzero signed $`F_1`$ in the two lists, discard the dyadic prime divisors of their nonzero resultants. There are at most $`X^{\epsilon/2+o(1)}`$ resultant choices after increasing $`K`$. Each nonzero resultant has logarithmic magnitude $`O_{\theta,\eta,\epsilon}((\ln X)^2)`$ by the elementary bound
```math
     |\mathop{\mathrm{Res}}(P,F_1)|
                  \le 2^{\deg P\deg F_1} M(P)^{\deg F_1} M(F_1)^{\deg P}.
```
It contributes $`O_{\theta,\eta,\epsilon}(\ln X)`$ prime divisors in the dyad.

At each remaining prime, choose any $`P`$ vanishing at the original multiplier $`x`$ from the factors of its $`Q(T^d)`$. All signed zero relations through weight $`\lfloor\rho n\rfloor`$ in the original $`n`$ sites are exactly those for a complex root $`\alpha`$ of $`P`$. Its $`d`$-th power $`\beta=\alpha^d`$ has degree at most $`r`$ and infinite order. Indeed there are finitely many cyclotomic polynomials of degree at most $`r`$, all with bounded root orders in every reduction, whereas $`\mathop{\mathrm{ord}}_p(x^d)\ge\mathop{\mathrm{ord}}_p(x)/D\to\infty`$.

## A fixed fraction of every mask, independent of the stride

For any finite set of exponents $`S`$ and any nontorsion algebraic number $`\alpha`$ with $`[\mathbb Q(\alpha^d):\mathbb Q]\le r`$ for some $`d\ge1`$, the powers on $`S`$ contain a dissociated subfamily of size at least $`|S|/m_r`$ for an integer $`m_r`$ depending only on $`r`$. A dissociated subfamily has no nonempty zero-sum signed word. The proof keeps the constant independent of the arbitrary radical exponent $`d`$.

If $`\alpha`$ is not an algebraic unit, no nonzero signed polynomial vanishes there, since removing zero end coefficients gives a polynomial with leading and constant coefficients of absolute value one. In the unit case write $`K_0=\mathbb Q(\alpha^d)`$, $`F_0=K_0(\mu_d)`$ and $`k=[F_0(\alpha):F_0]`$, where $`\mu_d`$ denotes the $`d`$-th roots of unity. The last extension is Galois with its Galois group mapped injectively and homomorphically into $`\mu_d`$ by $`\sigma\mapsto\sigma\alpha/\alpha`$. Its image has order $`k`$. Hence $`k\mid d`$ and $`z=\alpha^k\in F_0`$ has $`z^h\in K_0`$ for $`h=d/k`$.

There is an integer $`g\le C_r`$ and $`\xi\in\mu_h`$ such that $`z^g/\xi\in K_0`$. For $`h=1`$ take $`g=1`$. Otherwise $`G=\mathop{\mathrm{Gal}}(F_0/K_0)`$ is abelian, and its image on $`\mu_h`$ has index at most $`r`$ in $`(\mathbb Z/h\mathbb Z)^\times`$ by restriction to the cyclotomic subfield. Thus this image contains every $`r!`$-th power in the unit group. It contains some $`a`$ with $`g=\gcd(a-1,h)\le C_r`$, as follows. Prescribe a base $`b`$ independently at the prime powers dividing $`h`$ and take $`a=b^{r!}`$ modulo $`h`$. At a prime $`l`$ with $`l-1\nmid r!`$ choose a primitive root modulo $`l`$, so $`a-1`$ is invertible there. At the remaining odd primes choose $`b=1+l`$, giving valuation $`1+v_l(r!)`$ of $`b^{r!}-1`$ by the binomial formula or lifting the exponent. At two choose $`b=5`$, giving valuation $`2+v_2(r!)`$. The Chinese remainder theorem combines these choices. Only primes $`l\le r!+1`$ can enter $`g`$, with bounded exponents as just calculated.

Choose $`\sigma\in G`$ acting on $`\mu_h`$ by $`a`$. For $`\tau\in G`$ write $`\kappa_\tau=\tau z/z\in\mu_h`$ and let $`\chi(\tau)`$ be its exponent of action on $`\mu_h`$. Commutativity of $`\tau,\sigma`$ acting on $`z`$ gives
```math
        \kappa_\tau^{a-1}=\kappa_\sigma^{\chi(\tau)-1}.
```
Choose $`v`$ with $`v(a-1)\equiv g\pmod h`$. Then $`z^g/\kappa_\sigma^v`$ is fixed by every $`\tau`$, as asserted. This element of $`K_0`$ is still a nontorsion unit. Every nontorsion algebraic unit of degree at most $`r`$ has a conjugate of modulus at least $`1+\kappa_r`$ for some $`\kappa_r>0`$. Indeed monic polynomials of bounded degree with all roots of modulus at most two form a finite list, and Kronecker's theorem excludes maximum modulus one for these nontorsion units. Extending an embedding exhibiting this modulus shows that $`z`$ has a conjugate of modulus at least $`(1+\kappa_r)^{1/C_r}`$.

Fix $`m_r`$ with $`(1+\kappa_r)^{m_r/C_r}\ge2`$. Partition $`S`$ by the residue class of $`\lfloor j/k\rfloor`$ modulo $`m_r`$. Each part is dissociated. Indeed in each lane $`j\equiv j_0\pmod k`$ its binary signed differences are $`\alpha^{j_0}`$ times signed sums of powers of $`z`$, spaced in exponents by at least $`m_r`$. In the expanding conjugate, the largest term strictly dominates the sum of all smaller moduli. Across lanes the basis $`1,\alpha,\ldots,\alpha^{k-1}`$ is linearly independent over $`F_0`$, which contains the coefficients in $`z`$. A most occupied part proves the native bound.

For every mark passing the dense-visit test and the sieve, apply this result to its native root and any mask $`S\subseteq[0,n)`$, and truncate the subfamily to $`\lfloor\rho n\rfloor`$ sites if necessary. This proves the stronger finite conclusion
```math
  \max\{|B|:B\subseteq S,\ (x^j)_{j\in B}\text{ dissociated}\}
       \ge\min\{\lceil |S|/m_r\rceil,\ \lfloor\rho n\rfloor\}.          \tag{3}
```
The fraction that can be retained depends only on $`\theta,\epsilon`$. The density of visits affects the exceptional set and the starting size of the dyad. In particular the full orbit has a positive support exponent uniform in every fixed positive visiting density.

## Which dense visits can coexist with a sparse signed return?

At every prime the number of high-order multipliers admitting a dense visit in the theorem is $`p^{o(1)}`$ for fixed $`\theta,\eta`$. Indeed (1) holds without a sieve, and gives at most $`O_{r,D}(p^{10r(r+1)/K+o(1)})`$ distinct roots of the listed $`Q(T^d)`$. Choose $`K`$ arbitrarily large before letting $`p`$ tend to infinity.

Outside the sieved exceptional primes, the number of such marked multipliers having even one nonempty signed return through weight $`\rho n`$ is bounded independently of $`p`$. The native $`\alpha`$ then satisfies that same signed relation. It is an algebraic unit, and all its conjugates have modulus strictly below two by domination of the leading term. Its degree is at most $`rD`$, so only a fixed finite list of monic polynomials is possible.

For $`\theta\le1/2`$ that second list is empty. Here $`r=1`$ and a nontorsion unit cannot have a rational unit as a power. For $`1/2<\theta\le2/3`$ it suffices to retain the factors of
```math
                         T^{2a}\pm T^a-1,\qquad 1\le a\le rD.
```
Indeed now $`r=2`$ and the nontorsion unit $`\alpha^d`$ generates a real quadratic field. A nonreal quadratic unit would have absolute value one at both conjugates and be torsion. The classification of colliding radicals over the totally real and CM fields therefore puts $`\alpha`$ in the displayed list. Its exponent $`a`$ in that classification is a relative degree at most $`[\mathbb Q(\alpha):\mathbb Q]`$. Conversely, for each fixed $`a`$ the reduction of any root of either displayed polynomial has a signed three-site return as soon as $`n>2a`$, and the interval construction below gives a positive density of visits for every $`\theta>1/2`$. The density in this converse can depend on $`a`$ and $`\theta`$. [Classification of the Fibonacci radicals](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md)

## The exact interval exponent for a fixed algebraic unit

Suppose now $`\alpha`$ is a fixed nontorsion algebraic unit. Write
```math
           m=\min_{e\ge1}[\mathbb Q(\alpha^e):\mathbb Q].
```
Consider its reductions $`x\in\mathbb F_p`$, including every choice of a degree-one prime of its number field. The following transition holds uniformly over all sufficiently large reduction primes. When $`0<\theta\le1-1/m`$, the maximal visit fraction in a translated interval of diameter $`p^\theta`$ tends to zero. For $`1-1/m<\theta<1`$, at every sufficiently large reduction prime there is a dilation putting a positive fraction of the first $`n`$ powers into one such interval. Here the order cutoff is unnecessary for this fixed-source statement. The orders tend uniformly to infinity, since each fixed nonzero $`\alpha^j-1`$ has a fixed nonzero integer norm. This suffices for (2) on the bounded exponent block.

For the upper bound suppose a fixed positive fraction visits on a sequence of primes. Choose $`K`$ so large that $`10r[\mathbb Q(\alpha):\mathbb Q]/K<1/2`$ and apply (1). For each of the finitely many $`d\le D`$ let $`P_d`$ be the minimal polynomial of $`\alpha^d`$. The resultant bound above gives $`|\mathop{\mathrm{Res}}(P_d,Q)|<p`$ for all large $`p`$, because $`\deg P_d\le[\mathbb Q(\alpha):\mathbb Q]`$ and the largest of the finitely many $`M(P_d)`$ is constant. The reduction at $`y=x^d`$ forces the resultant to be zero, giving $`P_d=\pm Q`$. But $`r=\lceil1/(1-\theta)\rceil-1\lt m`$, a contradiction.

For the lower bound choose $`e`$ attaining $`m`$, let $`\beta=\alpha^e`$, $`y=x^e`$ and denote the conjugates by $`\beta_i`$. The integer lattice of $`(w_0,\ldots,w_{m-1})`$ for which $`w_j\equiv w_0y^j\pmod p`$ has determinant $`p^{m-1}`$. Extend a lattice point as a sequence using the monic minimal polynomial of $`\beta`$, so $`w_j\equiv w_0y^j`$ for all subsequent indices. In real coordinates given by the Vandermonde map $`w_j=\sum_i a_i\beta_i^j`$, where the coefficients respect complex conjugation, take the symmetric convex body
```math
        |a_i|\le \frac{p^\theta}{4m}\max(1,|\beta_i|)^{-L}.
```
Its volume in the integer-coordinate space is a fixed positive constant times $`p^{m\theta}M(\beta)^{-L}`$. A complex pair contributes the area of one disk, accounting for both conjugates. Minkowski's convex body theorem gives a nonzero lattice point as soon as this quantity exceeds $`2^m p^{m-1}`$ with the fixed volume constant included. One may take
```math
 L=\min\left(\left\lfloor\frac{n-1}e\right\rfloor,
             \left\lfloor\frac{(m\theta-m+1)\ln p}{\ln M(\beta)}
                                      \right\rfloor-C_\alpha\right)
```
with $`C_\alpha`$ sufficiently large. For large $`p`$ this grows linearly in $`n`$. The corresponding integers satisfy $`|w_j|\le p^\theta/4`$ for $`0\le j\le L`$. The starting value $`w_0`$ is nonzero modulo $`p`$, since otherwise all first $`m`$ coordinates would be multiples of $`p`$ of magnitude less than $`p`$, contradicting the nonzero lattice point. Taking $`s=w_0`$ proves the claim on indices $`ej`$.

## Why equal-cardinality independence ends at the square root

Take $`\varphi=(1+\sqrt5)/2`$. For every fixed $`\theta>1/2`$ the construction puts at least
```math
   \min\{n,\ (2\theta-1)\ln p/\ln\varphi\}-O(1)
```
consecutive initial powers of a reduction of $`\varphi`$ inside one dilated interval of diameter $`p^\theta`$. The six initial positions already give equal sums on the distinct triples $`\{2,3,4\}`$ and $`\{0,1,5\}`$, since $`\varphi^2=\varphi+1`$. This happens on a positive proportion of primes even after requiring order greater than $`p^{1/3}`$. The splitting primes are the progressions $`p\equiv\pm1\pmod5`$ apart from the ramified prime. Those with order at most $`p^{1/3}`$ divide the product of the norms of $`\varphi^j-1`$ for $`1\le j\le(2X)^{1/3}`$ on a dyad. The logarithm of the absolute product is $`O(X^{2/3})`$ by the fixed conjugates, which gives relative density zero.

For $`\theta>1/(2-\log_2\varphi)`$ this lower visit fraction exceeds $`\theta`$. If $`\theta>(1+\log_2\varphi)/2`$, every site fits for all sufficiently large split primes, by the strict exponent surplus in the volume test. At $`p=10000019`$, the root $`x=4566994`$ and dilation $`s=65148`$ put all of the first seventeen powers inside $`[-88914,88914]`$. The centered readings at exponents zero through five are $`65148,-40195,24953,-15242,9711,-5531`$, and both triple sums are $`19422`$.

This proof leaves open whether dispersion at every fixed polynomial scale forces the exponential lower bound for arbitrary high-order multipliers.
