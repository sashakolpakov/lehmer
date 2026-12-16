# How many positions a parabolic orbit misses in the ordinary cyclic subset sums

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`S`$ for the subset sums of its first $`n`$ powers, $`Y=|S|`$, and $`g=(\log Y)/n`$. Use natural logarithms in all rates. Consider any nonconstant orbit of a projective transformation over $`\mathbb F_p`$ having exactly one fixed point, with that point finite. On choosing a starting index its terms have the form

~~~math
                  e_j=a+c/(b+j),\qquad j=1,\ldots,n,\quad c\ne0 .
~~~

A zero denominator gives the point at infinity, which counts as a miss. All $`n`$ terms are distinct for large $`p`$. Write $`Q`$ for the number of missed indices, those with $`e_j\notin S`$, and put $`\kappa=Q\log n/n`$.

**Theorem.** On a set of primes of relative density one, at every sufficiently large prime and every sufficiently small $`g`$, each such orbit satisfies

~~~math
           1+\frac{Q\log n}{n}\ \gg\ g^{-1/3}\log(1/g).                \tag{1}
~~~

In particular, for any fixed $`K\ge0`$, at most $`K n/\log n`$ misses imply $`Y\ge\exp(c_K n)`$ with $`c_K\gg(\log(3+K)/(1+K))^3`$. This follows by inverting $`u\log u\ll1+K`$ for $`u=g^{-1/3}`$ in the small-rate range. There is also an every-prime version. Count a term as a hit only if it has a representation using at most $`w`$ sites for a fixed $`w`$. Then (1) holds at every sufficiently large prime, with the implied constant and the small-rate threshold allowed to depend on $`w`$. The estimates permit all the misses to occur at indices chosen after seeing the orbit.

## Divided differences at the observed indices

Suppose $`F`$ is a number field of degree $`d`$. For $`j\in J\subseteq[1,n]`$ suppose $`U_j=a+c/(b+j)`$ is an algebraic integer in $`F`$, with fixed $`a,b,c\in F`$, $`c\ne0`$, and all observed denominators nonzero. Write $`Q=n-|J|`$ and $`\kappa=Q\log n/n`$. For each embedding let $`M_\sigma\ge1`$ bound all the $`|\sigma U_j|`$ and put $`B=d^{-1}\sum_\sigma\log M_\sigma`$. There are absolute constants giving

~~~math
                  1+B\gg n\exp[-128(1+\kappa)] .                    \tag{2}
~~~

Take $`h=\lfloor n\exp[-128(1+\kappa)]\rfloor`$. If $`h<16`$, (2) is immediate. Otherwise $`Q/n<1/128`$. Partition the first quarter and the last quarter of $`[1,n]`$ separately into disjoint integer intervals of $`h+1`$ sites, discarding one remainder in each quarter. Each quarter has at least $`n/(8(h+1))`$ complete intervals. Choose in each quarter a block with at most $`16hQ/n`$ missing sites. For either chosen block let $`I`$ be its observed indices and $`r=h+1-|I|`$. Thus $`r\le h/8`$. Form

~~~math
                  L_I=\sum_{i\in I}\frac{h!\,U_i}{\prod_{j\in I,\ j\ne i}(i-j)}
                     =\frac{(-1)^{|I|-1}h!\,c}{\prod_{i\in I}(b+i)} .
~~~

The first expression is an algebraic integer. At position $`s+t`$ in a block starting at $`s`$, the absolute denominator divides $`t!(h-t)!`$. The identity follows from partial fractions for $`1/\prod_{i\in I}(z+i)`$ and from the vanishing of the divided difference of the constant $`a`$ when $`|I|\ge2`$. In particular $`L_I\ne0`$.

At each embedding the first expression gives $`|\sigma L_I|\le M_\sigma 2^h h^r`$. Indeed filling the $`r`$ holes in its denominator introduces at most $`h^r`$ per coefficient after extracting the binomial coefficient. At least one of the two blocks has $`|\sigma b+i|\ge n/8`$ throughout, since the blocks are separated by more than $`n/4`$. In this block choose the first and last observed indices $`i,i'`$. They differ by at least $`h-r\ge h/2`$. The identity

~~~math
         \frac{|\sigma c|}{|\sigma b+i|\,|\sigma b+i'|}
            =\frac{|\sigma U_i-\sigma U_{i'}|}{|i-i'|}\le 4M_\sigma/h
~~~

bounds this block's contribution by $`4M_\sigma(8h/n)^{h-1}(n/8)^r`$, using $`h!\le h^h`$. If $`I_1,I_2`$ denote the two observed index sets, it follows that

~~~math
 |\sigma(L_{I_1}L_{I_2})|
      \le 8M_\sigma^2(16h/n)^{h-1}n^{r_1+r_2}
      \le M_\sigma^2 e^{-h} .
~~~

For the last inequality, $`(r_1+r_2)\log n\le32h\kappa`$, $`h/n\le e^{-128(1+\kappa)}`$, and $`h\ge16`$. The absolute field norm of the product is at least one. Therefore $`2B\ge h`$, proving (2). The two blocks are chosen before the embedding, which allows the better block to vary from one embedding to the next.

## Transferring the scattered orbit

At a sufficiently small rate the full-width inverse supplies a nontorsion unit $`\alpha`$ reducing to $`x`$, of degree $`d<n`$ and log Mahler measure $`H`$ with $`H\ll g`$ and $`d\ll ng/\log(1/g)`$. For a word of weight at most $`w`$ the value $`U=W(\alpha)`$ satisfies $`|\sigma U|\le w\max(1,|\sigma\alpha|)^{n-1}`$ at each embedding. Thus in (2) one can take $`B\le\log(2w)+nH/d`$. [Small-rate inverse, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

To impose the orbit, interpolate the fractional linear map from $`j`$ to $`e_j`$, using any three hits. Its native matrix comes from the signed cofactors of the three rows $`(j,1,-jU_j,-U_j)`$. Its reduction is invertible since the three source indices and their three targets are distinct. Its lower-left entry is nonzero modulo $`p`$ since $`j\mapsto a+c/(b+j)`$ has a finite pole. For each further hit the four-row determinant vanishes on reduction. If all these determinants vanish natively, the invertible matrix gives one non-affine fractional linear map on every observed index. Polynomial division then gives the exact form for $`U_j`$ in (2). No assumption on the arithmetic size of its pole is needed. Cases with fewer than three hits have $`\kappa\gg\log n`$ and require no interpolation below.

In a determinant on four rows every term uses exactly two endpoint values and two indices. Its absolute field norm, if nonzero, has logarithm at most

~~~math
                 d\log(24n^2w^2)+2(n-1)H.                            \tag{3}
~~~

For the density-one assertion take $`w=n`$. On $`X=2^{n-1}<p<2X`$, use the endpoint stopping sieve with cutoff $`X^{1/8}`$ and at most $`X^{1/16}`$ candidate labels described in the consecutive-orbit proof. From each label's stopped set take any four endpoints and any four indices through $`n`$. Delete the dyadic prime divisors of the nonzero determinants, as well as those of nonzero endpoint differences used for injectivity. By (3) the number of deletions is at most $`X^{1/16}(2X^{1/8})^4 n^{O(1)}=o(X/\log X)`$. At a retained slow mark with $`Y\le X^{1/8}`$ the native set could not have crossed the cutoff. Every required determinant therefore lifts. [Catalogue, stopping and the consecutive-orbit estimate](unipotent-projective-orbits-in-ordinary-cyclic-subset-sums.md#lifting-the-orbit-and-its-finite-fixed-point)

Whenever this lifting holds, $`\log(2d)\ll1+\kappa`$. Indeed for $`128(1+\kappa)\ge(\log n)/2`$ use $`d\le n`$. Otherwise the right side of (2) is at least a constant times $`\sqrt n`$, and $`1+\log(2w)\le 1+\log(2n)`$ is negligible there. It follows that $`d\ll H e^{128(1+\kappa)}`$, giving the claim. Dobrowolski's bound $`H\gg(\log\log(4+d)/\log(4+d))^3`$ and $`H\ll g`$ imply $`\log(2d)\gg g^{-1/3}\log(1/g)`$ for sufficiently small $`g`$. For example writing $`u=\log(4+d)`$ first gives $`u\gg g^{-1/3}`$ and then $`u\gg g^{-1/3}\log u`$. This proves (1) on the retained primes. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

For the all-prime assertion fix $`w`$. If $`d\log n\le c_1 n`$ with $`c_1`$ sufficiently small, the bound (3) is below $`\log p`$ at every sufficiently small $`g`$ and sufficiently large $`n`$. Every observed determinant lifts directly. If $`d\log n>c_1n`$, work on a longest run of consecutive hits. For $`Q<n/2`$ this run has length at least $`n/(2(Q+1))`$. The all-prime consecutive-orbit bound applies since the site counts are bounded and $`g`$ is sufficiently small. It gives

~~~math
              n/(Q+1)\ll 1+\log(2w)+nH/d\ll_w 1+g\log n .
~~~

The constant here includes short runs where no interpolation is needed. Hence $`1+\kappa\gg_w\min(\log n,1/g)`$. Both entries of this minimum dominate $`g^{-1/3}\log(1/g)`$, the first by $`n\ge d`$ and the height bound. For $`Q\ge n/2`$ the same conclusion follows immediately from the first entry. [Consecutive-orbit bound (8)](unipotent-projective-orbits-in-ordinary-cyclic-subset-sums.md#applying-the-bound-to-binary-words)

There is also a strong exceptional-prime count for unrestricted words. For fixed $`K\ge0`$ and $`\epsilon>0`$ there is $`\delta>0`$ such that at most $`O_{K,\epsilon}(X^\epsilon)`$ primes up to $`X`$ have an eligible $`x`$ with $`Y\le p^\delta`$ and an orbit with $`Q\le K n/\log n`$. For $`0<\epsilon<1`$ choose the fixed measure cutoff in the dyadic catalogue sufficiently close to one that its size is at most $`X^{\epsilon/4}`$ on $`(X,2X)`$. This is possible by the Dubickas–Konyagin count. Stop at $`(2X)^\delta`$. For $`\delta`$ sufficiently small the required source is in the catalogue since $`H\ll g`$, and both norm sieves together delete at most $`X^{\epsilon/4}(2(2X)^\delta)^4 n^{O(1)}\ll X^{3\epsilon/4}`$ primes. On the retained small marks (2) and the height lower bound imply (1). Reducing $`\delta`$ further in terms of $`K`$ excludes such a mark. Summing over dyads proves the count. [Exceptional-prime quantifiers of the finite-group formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The size of the deficit at a fixed Salem number

Fix a Salem number $`1<\beta<\sqrt2`$ of degree $`d`$, and write $`H=\log\beta`$. Let $`p`$ run through the primes admitting a scalar reduction $`x`$ of $`\beta`$. For every such reduction at every sufficiently large $`p`$, let $`Q_{p,x}`$ be the *minimum* number of missed indices over all nonconstant $`n`$-position orbits with one finite fixed point. With absolute comparison constants and a prime threshold allowed to depend on $`\beta`$,

~~~math
                Q_{p,x}\,\frac{\log n}{n}\ \asymp\ 1+\log(d/H).       \tag{4}
~~~

For the lower bound use this fixed native source in (3) with $`w=n`$. Since $`2H<\log2`$, the norm bound is strictly less than $`\log p`$ at every sufficiently large prime. Each observed determinant lifts, including for the minimizing orbit. Formula (2) with $`B=\log n+(n-1)H/d`$ shows $`1+\kappa\gg1+\log(d/H)`$. If there are fewer than three hits the claimed lower bound already holds.

A more precise choice of the two blocks gives a strictly positive absolute lower bound for $`\kappa`$ itself. It suffices to consider sequences on which $`\kappa`$ is bounded, so $`Q=o(n)`$. Take the first and last blocks of $`h+1`$ indices with $`h=\lfloor n/8\rfloor`$. At each embedding the farther block has every observed index at distance at least $`3h-O(1)`$ from $`-\sigma b`$, by the separation of the two blocks. The first and last hits there are separated by $`h-o(n)`$. Retain $`h!`$ in the good-block estimate before applying Stirling's formula. In log absolute value the good block contributes at most $`\log M_\sigma-h(1+\log 3)+r_{\rm good}\log n+O(\log n)`$ and the other contributes at most $`\log M_\sigma+h\log2+r_{\rm other}\log n`$. Indeed the good bound is $`4M_\sigma(h!/h)(3h-O(1))^{-(h-1-r_{\rm good})}`$ for all large $`n`$. Using $`r_1+r_2\le Q`$ and taking the nonzero integer norm gives

~~~math
 \liminf_{p\to\infty} Q_{p,x}\frac{\log n}{n}
 \ \ge\ \frac{1+\log(3/2)}8-\frac{2H}{d}
 \ \ge\ \frac{1+\log(3/2)}8-\frac{\log2}{4}>0 .
~~~

The last step uses $`d\ge4`$ and $`H<(\log2)/2`$. Combining this absolute positive lower bound with (2) proves the lower half of (4).

For the upper bound, the native ordinary endpoints contain an arithmetic progression of at least $`\exp(nH/(2d))`$ terms for large $`n`$, by the fixed-Salem progression theorem. Its reduction at the prime width has the same number of distinct terms for sufficiently large $`p`$. The cited theorem uses $`\lfloor\log_2p\rfloor=n-1`$ sites, which are available here, and its asymptotic length is a positive constant times $`(\beta^{n-1}(n-1)^{d-2})^{1/d}`$. Write the progression as $`u+v t`$ from $`t=0`$ with $`v\ne0`$. [Length and prime-field transfer of the affine progression](../2026-12-11/the-longest-arithmetic-progression-in-the-binary-sums-at-a-fixed-small-salem-number.md)

Set $`\lambda=H/(4d)`$, $`L=\lfloor\lambda n\rfloor`$ and $`D=\operatorname{lcm}(1,\ldots,L)`$. The prime number theorem gives $`\log D=(1+o(1))\lambda n`$, so $`D`$ is below the progression length minus one and $`D<p`$ for large $`n`$. Use the orbit $`e_j=u+vD/j`$, $`1\le j\le n`$. It is conjugate to the translation $`j\mapsto j+1`$ by the displayed fractional linear map and has the single finite fixed point $`u`$. Each $`j\mid D`$ gives an endpoint since $`D/j`$ is an ordinary integer in the progression range.

Every $`j\le n`$ not dividing $`D`$ is divisible by a prime power in $`(L,n]`$. Proper powers account for $`O_\lambda(\sqrt n\log n)`$ positions, since there are at most $`O(\sqrt n\log n)`$ such powers and each has $`O_\lambda(1)`$ multiples. For primes, partial summation of the prime number theorem on the fixed proportional interval gives $`\sum_{L<\ell\le n,\ \ell\ {\rm prime}}1/\ell=(\log(1/\lambda)+o_\lambda(1))/\log n`$. Therefore

~~~math
        Q_{p,x}\le \big(\log(4d/H)+o_\beta(1)\big)\,n/\log n.
~~~

This proves (4). In particular this scale of missing indices occurs in the original binary sums, even though a consecutive run of the same length obeys a different bound. The unrestricted theorem would still require control for multipliers at which no orbit achieves the required coverage. [Prime number theorem in Chebyshev form](https://dlmf.nist.gov/25.16)
