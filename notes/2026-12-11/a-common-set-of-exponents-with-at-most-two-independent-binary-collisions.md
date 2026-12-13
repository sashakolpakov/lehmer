# A common choice of positions with sharp seven-eighths binary support at high-order multipliers

For every sufficiently large width $`n`$ one can choose the same $`m`$ positions for all primes $`2^n\le p<2^{n+1}`$ and all multipliers $`y`$ of order greater than $`2n^2`$, such that
```math
        m\ge\frac{\ln n-O(\ln\ln n)}{\ln9},\qquad
        |S_J(y)|\ge(7/8)2^m .
```
Here $`S_J(y)`$ is the set of ordinary binary sums on the selected powers. All signed collisions there, if any, are multiples of one vector. The bound is attained by a high-order mark on a positive density of primes for this same choice of masks. The construction can use a single infinite sequence of positions and truncate it at $`W=\lfloor n/(8\ln(2n))\rfloor`$. 

## Constructing the sharp set

Begin with $`0,1,3`$. They admit only one independent signed relation at any fixed nonzero nontorsion complex number, as follows also from the stronger height-two seed check below. Extend this seed in increasing order. If adding position $`i`$ creates two independent signed rows at such a number, eliminate that position. The result is a nonzero polynomial on the old positions of coefficient magnitude at most two. Enumerating both original rows costs $`O(9^k)`$ choices at stage $`k`$ and simultaneously specifies the target for the new power. At degree at most $`L`$ each eliminant has $`O(\ln(2k)(\ln(2L))^3)`$ nontorsion irreducible factors by the argument below. At each factor one representative root rules out at most one integer exponent, regardless of the range being searched.

For example take search intervals $`[N_k,2N_k)`$ with $`N_k=\lceil C9^k(k+1)^6\rceil`$ and a sufficiently large absolute $`C`$. Old exponents have degree at most $`N_k`$ and the total exclusions are smaller than $`N_k`$. Equivalently one can simply take the least larger exponent preserving the invariant; the interval argument bounds it by $`2N_k`$ inductively. The invariant can be tested by polynomial gcds and cyclotomic factor tests, so the sequence is computable. Taking a prefix of the indicated logarithmic size inside $`[0,W)`$ gives the stated count. One may cap its size at $`O(\ln n)`$.

At a high-order prime-field mark, two independent returning signed rows $`F,G`$ would have a marked noncyclotomic factor $`P`$ of the first one. No common nontorsion root of the two rows exists in characteristic zero. After trimming initial zeros, the nonzero resultant satisfies
```math
        \ln|\mathop{\mathrm{Res}}(P,G)|\le W\ln m+W\ln\sqrt m<\ln p .
```
This contradicts divisibility by $`p`$. Cyclotomic factors of degree at most $`W`$ have index at most $`2W^2`$. Thus the rank-one conclusion holds at every prime in the dyad. One pattern of weight $`w\ge3`$ identifies exactly $`2^{m-w}`$ pairs, giving the claimed bound. At the real root of $`X^3-X-1`$ the three planted sites do identify such pairs, with $`w=3`$. The split-prime argument at the end gives equality on a positive density of high-order reductions, with no exceptional-prime sieve needed here.

The lower bound can also be distributed over nearly the entire original exponent interval. If $`L=\max J`$, dilate all selected exponents by $`q=\lfloor(n-1)/L\rfloor`$. Their span is at least $`n-1-L`$. The order of $`y^q`$ is at least $`\mathop{\mathrm{ord}}(y)/q>2L^2`$, and the resultant argument uses degrees at most $`L`$ and the same prime $`p`$. This gives the same lower bound on the spread-out set. The positive-density equality statement above concerns the unscaled selection containing the three fixed sites.

As a small exact example, the first seven exponents of the least-choice construction are $`0,1,3,4,10,12,17`$. One can verify this by factoring every signed polynomial on each candidate set after fixing its last nonzero coefficient to one and removing its initial monomial. No noncyclotomic factor may appear for two different rows. At $`p=4516005263313067242832005169153`$ (width 101), the cubic root $`y=976999068201588981809688709305`$ has order $`376333771942755603569333764096`$. Enumerating the binary sums on those seven positions gives exactly $`112`$ different residues out of $`128`$ words.

## A rank-two bound allowing the construction throughout the full interval

Let $`n`$ be large. There exists a single, computably selectable $`m`$-set $`J\subset[0,n)`$, containing $`0,1,3`$, with
```math
                    m\ge\frac{\ln n-O(\ln\ln n)}{\ln27}.
```
At every prime $`2^n\le p<2^{n+1}`$ and every $`y`$ of order greater than $`2n^2`$, the rational linear span of all signed word differences on $`J`$ vanishing at $`y`$ has dimension at most two. Consequently at least $`(3/4)2^m`$ of the possible binary sums are distinct, in the sense that the support size is at least this quantity. Outside a set of at most $`n^{O(1)}`$ primes in the dyad, that span has dimension at most one simultaneously at every such mark, and the support size is at least $`(7/8)2^m`$. At a positive density of primes one eligible multiplier has exactly $`(7/8)2^m`$ sums on these same positions. The constants $`3/4`$ and $`7/8`$ come from counting actual equivalence classes of binary words.

The construction also works for characteristic zero: for every nonzero nontorsion complex $`z`$, the rational span of all relations on $`J`$ with integer coefficients in $`[-2,2]`$ has dimension at most one. These are small prescribed sets of positions. The uniform exponential lower bound on the full width remains open.

## Constructing positions without shortening the allowed exponent interval

Maintain both dimension bounds while growing $`J`$. On the seed $`0,1,3`$ two rationally independent vectors of coefficients $`[-2,2]`$ annihilating $`(1,z,z^3)`$ would force $`z`$ rational by the cross product. A rational root of a nonzero polynomial with these coefficients, after trimming, can only be $`\pm1,\pm2,\pm1/2`$ if nonzero. At $`\pm2`$ all such relations have zero cubic coefficient, because $`8>2(1+2)`$. At $`\pm1/2`$ the same conclusion follows upon clearing denominators modulo four. This proves the native seed bound. Three independent signed relations in the finite field could not all vanish on the seed: the nonzero determinant of a three-row signed matrix has absolute value at most $`3^{3/2}<p`$.

Suppose $`k`$ positions have been chosen. A new violation of the native bound yields two independent height-two equations, at least one using the new site. Eliminating that site gives a nonzero polynomial on the old sites with coefficients of magnitude at most eight. Enumerate the original two height-two rows before eliminating. Their new coefficients cost only an absolute factor and their old entries have at most $`25^k`$ specifications. Each fixes both its eliminant and a row using the new exponent. The number of possible nontorsion irreducible factors of the eliminant is $`O(\ln(2k)(\ln(2n))^3)`$. Indeed the trimmed polynomial has Mahler measure at most $`8\sqrt k`$; any nontorsion unit factor of degree at most $`n`$ has log measure $`\gg1/(\ln(2n))^3`$ by Dobrowolski, and every nonunit factor with nonzero constant term has measure at least two. At one representative root for each factor the pivot row specifies the new power completely. Nontorsion makes at most one exponent possible, and conjugates give the same exclusions. The total cost is $`O(25^k\ln(2k)(\ln(2n))^3)`$. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

A violation of the modular bound yields three rationally independent signed rows. Eliminate the new coordinate using a row with coefficient $`\pm1`$. The other two resulting rows give independent height-two polynomials $`F,G`$ on the old sites vanishing at the mark. All initial monomials may be ignored for marking nonzero roots, but independence and the native dimension test refer to the original, untranslated rows. By the native invariant, two such independent original rows have no common nontorsion root. Ignore cyclotomic factors of $`F`$, since $`\varphi(h)\le n`$ implies $`h\le2n^2`$ and their reduced roots do not have the requisite order. For every remaining primitive irreducible factor $`P`$ of the trimmed $`F`$, the resultant with $`G`$ is nonzero. Its logarithmic absolute value is at most
```math
         (\deg P)\ln(2k)+(\deg G)\ln M(P).
```
For a prime in the dyad the number of distinct common marked roots of $`P,G`$ is at most the $`p`$-adic valuation of that resultant: the Sylvester matrix has nullity at least the number of distinct common roots modulo $`p`$, and Smith normal form bounds that nullity by the valuation. Leading coefficients are units modulo these large primes. Sum the bound over factors using $`\sum\deg P\le n`$ and $`M(F)\le2\sqrt k`$. Thus across every prime in the dyad each pair $`F,G`$ gives only $`O(\ln(2k))`$ incidences of possible prime and multiplier. Enumerate all three original signed rows jointly. There are $`O(27^k)`$ specifications including the new entries. Each determines the two eliminants and the pivot row; the latter fixes one new power per incidence. Each value occurs at most once on $`[0,n)`$ by the order bound. The modular exclusions cost $`O(27^k\ln(2k))`$ further sites.

As long as these two budgets and the old sites together number less than $`n`$, at least one choice remains. Taking the first available exponent makes a finite algorithm based on factorization, resultants and checking bounded integer rows. It yields the claimed size, and one may stop at the stated logarithmic size. Finally, apply the same pair-of-resultants count on this completed set to two independent signed rows. At most $`O(9^m\ln(2m))=n^{O(1)}`$ primes admit a high-order mark with two such rows. This proves the stronger bound off the stated exceptional set.

## Counting the binary equivalence classes in dimension at most two

Let $`V`$ be the rational span of the signed differences at a mark. A single nonzero signed direction of weight $`w`$ accounts for exactly $`2^{m-w}`$ unordered equal pairs of words. The high order ensures all nonzero signed differences have weight at least three. If $`\dim V\le1`$ there is at most one direction up to overall sign, giving at least $`(7/8)2^m`$ sums.

If $`\dim V=2`$, choose two coordinate positions giving an invertible projection of $`V`$ onto $`\mathbb Q^2`$. The determinant for two independent signed rows has magnitude one or two. Since $`p`$ is odd, every signed integer vector in $`V`$ vanishes at the same mark, by solving in those two coordinates modulo $`p`$. Signed vectors can project only onto the two axes or the two diagonals, so there are at most four nonzero directions. If at most two occur, counting unordered equal pairs already bounds the loss by $`2\cdot2^{m-3}`$ words.

If all four occur, take the two axis patterns $`F,G`$. Both $`F+G`$ and $`F-G`$ are signed, so their supports $`\mathrm{supp}\,F,\mathrm{supp}\,G`$ must be disjoint. The number of distinct sums is exactly $`2^m(1-2^{-|\mathrm{supp}\,F|})(1-2^{-|\mathrm{supp}\,G|})\ge(49/64)2^m`$. If exactly three occur, they cannot be both diagonals and one axis. Indeed orient the two diagonal lifts so that their average is the axis lift. Its integrality forces their half-difference to be another signed vector on the missing axis. Thus the three are $`F,G,F+G`$ after possibly changing signs. Partition their nonzero coordinates into sites only in $`F`$, sites only in $`G`$, and common sites; on common sites the signs are opposite. All three groups are nonempty, since disjointness would give the fourth direction.

After complementing fixed binary coordinates, the three signed moves swap the uniform zero and uniform one states of any two of these groups. Let their sizes be $`a,b,c`$ and set $`x=2^{-a},v=2^{-b},w=2^{-c}`$. The lost fraction is
```math
                       xv+xw+vw-2xvw .
```
The first three terms count unordered equal pairs. There are also two classes of three words on the three groups (exactly one or exactly two groups in state one, the rest zero); each such class was overcounted by one. Other words on the groups yield classes of size at most two, and untouched coordinates are free. This proves the formula. Each pair of group sizes totals at least three. Thus at most one variable can exceed $`1/4`$, and all are at most $`1/2`$. The loss is increasing in each variable and at most its value $`1/4`$ at $`(1/2,1/4,1/4)`$. This proves the claimed all-prime bound.

## Attainment of the one-direction bound

Take the real root of $`X^3-X-1`$. Its marked reductions retain the signed relation on the three planted sites. A positive density of primes splits in its normal closure. Excluding primes at which any reduction has order at most $`p^{1/3}`$ costs a density-zero set by counting prime divisors of the norms of $`\alpha^j-1`$ for $`j\le (2X)^{1/3}`$ on $`[X,2X)`$. The polynomially many dyadic exceptions above also have relative density zero. At every remaining split prime the planted relation is the only signed direction, so exactly $`(7/8)2^m`$ sums remain. [Split-prime and order argument, Lemma 6](https://arxiv.org/pdf/1810.13363#page=4)
