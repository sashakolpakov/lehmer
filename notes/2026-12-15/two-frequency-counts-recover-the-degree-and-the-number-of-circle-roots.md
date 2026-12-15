# Two frequency counts recover the degree and the number of circle roots

For a prime $`p`$, a multiplier $`x\ne0,1`$ in the prime field and $`j\ge2`$, put

~~~math
 N_j(a)=\#\left\{\xi\in\mathbb F_p:
     \left|\frac1j\sum_{i=0}^{j-1}\exp(2\pi i\xi x^i/p)\right|\ge1-a\right\}.
~~~

Suppose $`x`$ is a root modulo $`p`$ of the minimal polynomial $`P`$ of a nontorsion algebraic unit $`\alpha`$. Write $`d=\deg P`$, $`H=\log M(P)`$ and $`u=\#\{z:P(z)=0,\ |z|=1\}`$. Let $`n=\lceil\log_2p\rceil`$, $`m=\lfloor n/2\rfloor`$. Use the thresholds and the two measured counts given by

~~~math
 q_j=\lceil\log_2j\rceil^2,\qquad
 N_j=N_j(4^{-q_j}/j),\qquad B=\log(pN_{2m}/N_m^2).
~~~

Fix $`\eta>0`$. As $`p\to\infty`$, assume $`H\le\log2-\eta`$ and $`d^2=o(\log n)`$. Both integers below are recovered exactly at every sufficiently large prime along such a sequence, uniformly in the choice of scalar root. The recovery formulas are

~~~math
 T=(2q_m-q_{2m})\log2,\qquad
 d=\mathop{\mathrm{round}}(B/T),\qquad
 u=\mathop{\mathrm{round}}\left(\frac{2(B-dT)}{\log(m/2)}\right).
~~~

Then the same observations give

~~~math
 mH=\log(N_m/N_{2m})-\tfrac u2\log2
                    -d(q_{2m}-q_m)\log2+O(d^2).
~~~

At fixed $`P`$ the last error improves to $`O_P(1/m)`$. In the reciprocal case $`(d-u)/2`$ counts the expanding conjugates. The hypothesis allows growing degrees. Every fixed unit with $`H<\log2`$ meets it along its sufficiently large scalar reduction primes.

There is also a fixed-source asymptotic at the threshold where the earlier estimate gives $`p^{o(1)}`$. Put $`a_*=p^{-2(1-H/\log2)/d}`$. For $`0<H<\log2`$ and a positive explicit $`C(P)`$ given below,

~~~math
 N_n(a_*)\sim C(P)\exp[-(n-\log_2p)H]\,n^{(d-u)/2}.
~~~

Thus the count at this threshold tends to infinity, including for Salem inputs where it has order $`n`$. [Earlier transition exponent and finite-lattice bounds](the-last-nonzero-frequency-in-a-near-maximal-power-sum.md)

## Counting short centered traces

Let $`v_i`$ be the coefficient column of $`X^i\bmod P`$ in the power basis, and set $`V_j=(v_0,\ldots,v_{j-1})`$. Let $`\Pi_j`$ denote the orthogonal projection off the constant vector in $`\mathbb R^j`$. We use the rank-$`d`$ lattice

~~~math
 \Gamma=\mathbb Z^d+\tfrac1p(1,x,\ldots,x^{d-1})^{\mathsf T}\mathbb Z.
~~~

It has covolume $`1/p`$. For $`t\in\Gamma`$ form $`y_i=v_i^{\mathsf T}t`$ for $`i<j-1`$, $`b_0=0`$, $`b_i=\sum_{k<i}y_k`$ and $`B_jt=\Pi_j b`$. The rank of $`B_j`$ is $`d`$ for $`j\ge d+1`$, since differences recover all first $`d`$ coordinates of $`t`$.

Put $`r=\sqrt{ja}`$, $`R=r/(\sqrt2\,\pi)`$ and $`L=\|P\|_1`$. For $`Lr`$ less than a sufficiently small absolute constant, $`N_j(a)`$ lies between the lattice point counts of $`B_j\Gamma`$ in balls of radii $`R(1-Cr^2)`$ and $`R(1+Cr^2)`$, for an absolute $`C`$. Indeed, if a frequency qualifies, the sum of squared chord distances of its $`j`$ phases to their mean direction is at most $`2ja`$. All phases lie on one arc of angular length $`O(r)`$. Lift them relative to the first phase with $`b_0=0`$ and $`|b_i|=O(r)`$ in turns. The adjacent differences $`y_i`$ reduce to $`(x-1)\xi x^i/p`$ modulo one. Each shifted recurrence with coefficients from $`P`$ evaluates to an integer of magnitude $`O(Lr)<1`$. Hence it vanishes, so every $`y_i`$ is determined by the first $`d`$ entries $`t\in\Gamma`$. In the other direction every such lattice point gives increments modulo one of this form since $`x-1`$ is invertible modulo $`p`$. If $`\|B_jt\|\le2R`$, all $`b_i-b_k`$ are $`O(r)`$, and $`|y_i|<1/2`$. Two such points associated to the same frequency have identical first $`d`$ entries. Taylor expansion of the cosine in the double sum for the squared modulus gives, on either small ball or on the qualifying arc,

~~~math
 1-\left|j^{-1}\sum_i e^{2\pi i b_i}\right|
             =\frac{2\pi^2}{j}\|B_jt\|^2(1+O(r^2)).
~~~

Here $`\sum_{i,k}(b_i-b_k)^2=2j\|B_jt\|^2`$. This proves both inclusions and counts each frequency once, including zero.

Let $`C_\alpha`$ be multiplication by $`\alpha`$ in the power basis. Since $`\alpha\ne1`$, the coefficient column of $`1+\cdots+\alpha^{i-1}`$ is $`(C_\alpha-I)^{-1}(v_i-v_0)`$. Centering kills the constant term. It follows that the lattice covolume in its real span is $`\sqrt{D_j}/p`$, where

~~~math
 D_j=\det(B_j^{\mathsf T}B_j)=
          \frac{\det(V_j\Pi_j V_j^{\mathsf T})}{|P(1)|^2}.
~~~

## Uniform bounds in the degree

Take $`j\ge2d+2`$, $`H\le\log2`$ and $`Lr`$ sufficiently small. With $`[s]_+=\max(0,s)`$, we claim

~~~math
 \log N_j(a)=
 \left[\log p-jH-\tfrac u2\log j+\tfrac d2\log(ja)\right]_++O(d^2) . \tag{1}
~~~

First, $`\sqrt{D_j}\le e^{C d^2} e^{jH}j^{u/2}`$ for an absolute $`C`$. Centering only decreases the Gram matrix and $`|P(1)|\ge1`$. Change to exponential columns $`(z^i)_{i<j}`$ indexed by the roots of $`P`$. The absolute determinant of the basis change is $`\sqrt{|\mathop{\mathrm{disc}}P|}\ge1`$. Hadamard bounds the norm product by $`e^{jH}j^{u/2}\prod_{|z|\ne1}|1-|z|^2|^{-1/2}`$. To bound the last factor, form the monic integer polynomial of all $`d^2`$ ordered products of two roots and remove all its factors $`T-1`$. Its value at one is a nonzero integer. The desired product uses a submultiset of those factors, one for each ordered pair $`(z,\bar z)`$ with $`|z|\ne1`$. The product of the absolute values of all remaining factors at one is at most $`2^{d^2}e^{2dH}`$. This proves the covolume bound.

For the shortest nonzero vector of $`B_j\Gamma`$, write $`y_i=\mathop{\mathrm{Tr}}(\beta\alpha^i)`$ with $`\beta\in\mathbb Q(\alpha)`$, using the nondegenerate trace pairing at the first $`d`$ entries. The recurrence extends it to all $`i`$. The integer matrix with entries $`p\mathop{\mathrm{Tr}}(\beta\alpha^{k+l})`$ for $`0\le k,l<d`$ has rank at most one modulo $`p`$, by its geometric progression of residues. Its nonzero determinant is $`p^d\mathop{\mathrm{disc}}(P)\mathop{\mathrm{Norm}}(\beta)`$. Divisibility by $`p^{d-1}`$ gives $`|\mathop{\mathrm{disc}}(P)\mathop{\mathrm{Norm}}(\beta)|\ge1/p`$. This includes $`t\in\mathbb Z^d\setminus\{0\}`$.

For each conjugate $`z`$, the coefficients of $`P(T)/(T-z)`$ isolate the value $`P'(z)\beta_z z^h`$ from the block $`y_h,\ldots,y_{h+d-1}`$. Their one-norm is at most $`dL`$, by synthetic division from the leading end when $`|z|\le1`$ and from the constant end otherwise. Use the last block at an expanding root and the first block at a contracting root. At each neutral root apply the bound on all $`\lfloor(j-1)/d\rfloor`$ disjoint blocks and sum the squares. Since the difference operator has norm at most two, $`\|y\|_2\le2\|B_jt\|_2`$. Multiplication and $`\prod_z|P'(z)|=|\mathop{\mathrm{disc}}P|`$ give

~~~math
 \|B_jt\|_2\ge
 \frac{p^{-1/d}}{2dL}e^{(j-1-d)H/d}
               \lfloor(j-1)/d\rfloor^{u/(2d)} .                     \tag{2}
~~~

Pack balls of half this radius for the upper point count. Since $`L\le 2^d e^H`$, this gives the upper bound in (1). For the lower bound, some translate of a ball of half the desired radius contains at least its volume divided by the lattice covolume, by averaging. Subtraction of one such point puts that many points into the centered ball of the desired radius. The log of the reciprocal unit ball volume is $`O(d\log(2d))`$, using the inscribed cube. Together with the zero point and the covolume inequality this proves (1).

For both specified widths the expression inside the brackets is positive and of order $`n`$ under the stated hypotheses. Indeed the gap $`\eta`$ leaves a linear margin and $`d q_j=o(n)`$. Also $`Lr\to0`$. Thus

~~~math
 B=dT+\tfrac u2\log(m/2)+O(d^2).
~~~

Since $`T\asymp(\log m)^2`$, $`u\le d`$, and $`d^2=o(\log n)`$, the successive rounding errors tend to zero. Taking the difference between the two estimates in (1) proves the assertion for $`H`$. The counts involve only rational thresholds and roots of unity, so both comparisons can be performed by real algebraic arithmetic. The rounded logarithms can be computed by interval refinement once their distance from a half integer is positive.

## The constant at the critical scale

Fix $`P`$ and write $`K`$ for the block diagonal matrix whose blocks are $`((1-\bar z w)^{-1})`$ for the contracting roots, $`((\bar z w-1)^{-1})`$ for the expanding roots and the identity for the neutral roots. The first two are positive definite Gram matrices of distinct geometric sequences (on indices $`0,1,\ldots`$ and $`-1,-2,\ldots`$, respectively). In the centered exponential matrix, scale each expanding column by $`z^{-j}`$ and each neutral column by $`j^{-1/2}`$. The Gram determinant becomes $`\det K(1+O_P(1/j))`$. For the diagonal blocks the geometric series yield errors $`O_P(1/j)`$ or smaller. The interaction between a contracting and expanding column is $`O_P(j\theta^j)`$ with some $`\theta<1`$. Interactions between neutral and other blocks are $`O_P(j^{-1/2})`$. The sums down each scaled column are bounded because no root equals one, so centering changes each entry by $`O_P(1/j)`$. The $`O_P(j^{-1/2})`$ off-block entries enter the determinant only in products of two or more off-block entries. Undoing the scalings yields

~~~math
 \sqrt{D_j}=e^{jH}j^{u/2}
     \frac{\sqrt{\det K}}{|P(1)|\sqrt{|\mathop{\mathrm{disc}}P|}}
                      (1+O_P(1/j)).
~~~

Put $`W=p e^{-jH}j^{-u/2}(ja)^{d/2}`$. For $`j\to\infty`$, $`ja\to0`$ and $`W\to\infty`$, the ball count gives

~~~math
 N_j(a)= C(P) W\left(1+O_P\left(ja+j^{-1}+W^{-1/d}\right)\right),\qquad
 C(P)=\frac{\kappa_d |P(1)|\sqrt{|\mathop{\mathrm{disc}}P|}}
                 {(2\pi^2)^{d/2}\sqrt{\det K}},
~~~

where $`\kappa_d`$ is the volume of the unit ball. To obtain relative errors, put $`b=(e^{jH}j^{u/2}/p)^{1/d}`$. The lattice has covolume $`O_P(b^d)`$ and shortest length at least $`c_P b`$ by (2). Minkowski's second theorem bounds its last successive minimum by $`O_P(b)`$. Independent vectors of those lengths span a sublattice of covering radius $`O_P(b)`$, giving the same upper bound for the original lattice. Its Voronoi cells compare counts in a ball to volumes in balls with radii changed by $`O_P(b)`$. The relative error is $`O_P(b/R)=O_P(W^{-1/d})`$. The two radii from the phase comparison add $`O_P(ja)`$ to the relative error. [Minkowski's second theorem](https://mathweb.ucsd.edu/~jverstra/minkowski.pdf#page=3)

For the two measured counts, $`W`$ grows exponentially at fixed $`P`$ and $`ja=4^{-q_j}=o(1/j)`$. In the difference of their logarithms the constant cancels, giving the asserted $`O_P(1/m)`$ error in $`mH`$. At $`j=n`$ and $`a=a_*`$ the main term $`W`$ is $`e^{-(n-\log_2p)H}n^{(d-u)/2}`$. The exponent is strictly positive by Kronecker's theorem. This proves the critical-scale formula.

## A single narrow frequency test for binary growth

Let $`A`$ consist of the ordinary sums of subsets of $`1,x,\ldots,x^{n-2}`$, without multiplicities. At every qualifying frequency for $`N_n(a)`$ the adjacent phases satisfy $`\sum_{i<n-1}|e((x-1)\xi x^i/p)-1|^2\le 8na`$, where $`e(t)=\exp(2\pi it)`$. Telescoping a product over any subset and then using Cauchy–Schwarz bounds the chord distance of $`e((x-1)\xi s/p)`$ from one by $`\sqrt{8}n\sqrt a`$ at every $`s\in A`$. The real part of the Fourier transform of the uniform measure on $`A`$ is at least $`1-4n^2a`$ there. Plancherel and the frequency permutation $`\xi\mapsto(x-1)\xi`$ give

~~~math
             N_n(a)(1-4n^2a)^2\le p/|A|\qquad(4n^2a<1).
~~~

Consequently uniform exponential binary growth gives a bound $`N_n\le p^{1-c}`$ for some $`c>0`$ at all sufficiently large eligible marks, where eligibility means order at least $`n`$. Removing the last site costs at most a factor two in support. Conversely, every fixed unit of sufficiently small $`H`$ supplies large scalar primes with $`\log(p/N_n)/\log p\to H/\log2`$ by (1). It has infinitely many scalar reduction primes by the elementary prime-divisor construction, and at all sufficiently large ones its order is at least $`n`$ because $`0<|\mathop{\mathrm{Norm}}(\alpha^h-1)|\le2^d e^{hH}<p`$ for $`1\le h<n`$. Thus the stated power saving on this one shrinking frequency window would imply a uniform gap, and hence the original cyclic growth statement by the all-prime inverse theorem. The estimates here leave this power saving open. [Scalar-prime construction](the-last-nonzero-frequency-in-a-near-maximal-power-sum.md) · [All-prime inverse for the ordinary binary count](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#why-the-test-contains-witnesses-of-a-failure)
