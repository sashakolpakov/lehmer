# A single short polynomial on two prescribed readings of the prime word

At every sufficiently large prime $`p`$, put $`n=\lceil\log_2p\rceil`$ and $`D=\lfloor\sqrt n/3\rfloor`$. Let $`h,k`$ be the largest two distinct primes at most $`(n-1)/(2D)`$. Both are $`(1+o(1))n/(2D)`$ by the prime number theorem. Both exceed $`2D+1`$ for sufficiently large $`p`$.

For $`x\in\mathbb F_p^\times`$ of order at least $`n`$, let $`\lambda(p,x)`$ be the least coefficient maximum norm of a **single** nonzero integer polynomial $`A`$ of degree at most $`2D`$ such that

~~~math
                        A(x^h)=A(x^k)=0\pmod p .
~~~

Equivalently reduce the polynomial modulo the one quadratic $`(T-x^h)(T-x^k)`$ over $`\mathbb F_p`$. Its roots are distinct by the order bound. For an integer $`B\ge1`$, the condition $`\lambda>B`$ means that all $`(B+1)^{2D+1}`$ digit vectors in $`\{0,\ldots,B\}^{2D+1}`$ give distinct ordered pairs of sums on the two prescribed arithmetic progressions of exponents. Both progressions fit inside $`0,\ldots,n-1`$. The readings use the same digits in both components.

**The positive-gap problem is equivalent to finding one $`0<b<1/2`$ such that at a density-one set of primes every eligible $`x`$ satisfies $`\lambda(p,x)>p^{b/D}`$.** The dimension grows at the prescribed rate above. There is no further quantifier over dimensions or choices of strides.

More precisely, let $`s`$ be the infimum of $`\log_2 M(P)`$ over minimal polynomials of nontorsion algebraic units. For fixed $`0<b<1/2`$ the following hold.

* If $`b<s`$, at most $`X^{2b+o(1)}`$ primes in $`[X,2X]`$ have any eligible $`x`$ with $`\lambda(p,x)\le p^{b/D}`$.
* If $`b>s`$, a set of primes of positive lower density has such an $`x`$. A single fixed nontorsion polynomial gives these witnesses. They can have order at least $`\sqrt{p/\log_2 p}`$.
* Without assuming a lower bound on $`s`$, outside $`X^{2b+o(1)}`$ primes in the dyad, **every** such collision identifies a unit polynomial $`P`$ at the observed $`x`$ with
  $`\deg P\le D`$ and $`\log_2 M(P)\le b+o(1)`$. The partition of all ordinary $`n`$-bit words into equal sums at $`x`$ is exactly their partition at a complex root of $`P`$. In particular their number of distinct sums at $`x`$ is at most $`p^{b+o(1)}`$.

All errors are uniform over the eligible multipliers at fixed $`b`$. In particular $`s`$ itself is the infimum of the $`b\in(0,1/2)`$ for which the collision primes have positive lower density. This interval contains $`s`$ from above: the real root of $`T^3-T-1`$ is less than $`\sqrt2`$ and its two nonreal conjugates have modulus below one. At $`s=0`$ the same infimum convention gives zero. The equality case $`b=s`$ is unnecessary. [Original finite-field formulation, Theorem 4 and Lemma 6](https://arxiv.org/pdf/1810.13363#page=3) · [Earlier fixed-dimensional test at all primes](sparse-strides-that-detect-every-small-measure-polynomial-of-bounded-degree.md)

## One exceptional integer per candidate

On $`[X,2X]`$ there are at most two relevant widths apart from the immaterial dyadic endpoint; dividing the interval at powers of two makes $`n,D,h,k`$ constant on each part. Bound the coefficients by $`B=\lfloor(2X)^{b/D}\rfloor`$. The number of nonzero $`A`$ to consider at a width is at most

~~~math
              (2B+1)^{2D+1}=X^{2b+o(1)}.
~~~

Take $`A`$ primitive by dividing out its content, which is prime to $`p`$ as $`B<p`$. Form the primitive gcd $`G`$ of $`A(T^h)`$ and $`A(T^k)`$ over $`\mathbb Q`$. Gauss's lemma gives integral coprime cofactors after removing $`G`$. Delete the prime divisors in the dyad of the nonzero resultant of these cofactors. A constant cofactor of absolute value one costs no primes. Every surviving shared modular root is a root of $`G`$ modulo $`p`$: otherwise both cofactors would vanish there.

The two degrees before division are below $`n`$ and their Mahler measures equal $`M(A)\le\sqrt{2D+1}B`$. For a primitive integer divisor or cofactor these measures can only decrease. The product of root differences bounds the log absolute cofactor resultant by $`O(n^2+n\log(\sqrt{2D+1}B))=O((\log X)^2)`$. Thus it has at most $`O(\log X)`$ distinct prime divisors in the dyad. Summing over $`A`$ proves the exception estimate. Gcd removal matters here because a genuine common factor can coexist with an unrelated common root after reduction.

## Why a common factor has degree at most half the tested width

Let $`P`$ be a primitive irreducible factor of $`G`$ vanishing at $`x`$ modulo $`p`$, and $`\alpha`$ a root. It is nonzero since $`x\ne0`$. Both $`\alpha^h`$ and $`\alpha^k`$ are roots of $`A`$, hence have degree at most $`2D`$. We show that both generate $`\mathbb Q(\alpha)`$.

First take any nonzero algebraic number $`\gamma`$ and a prime $`\ell`$ such that $`e=[\mathbb Q(\gamma):\mathbb Q(\gamma^\ell)]>1`$. Then $`\ell\le [\mathbb Q(\gamma):\mathbb Q]+1`$. Indeed $`e\le\ell`$. If $`e=\ell`$ the bound follows immediately. Otherwise let $`u`$ be the relative norm of $`\gamma`$, so $`u^\ell=(\gamma^\ell)^e`$. Since $`e`$ is prime to $`\ell`$, Bézout gives an $`\ell`$th root of $`\gamma^\ell`$ in $`\mathbb Q(\gamma^\ell)`$. Its ratio with $`\gamma`$ is a nontrivial $`\ell`$th root of unity in $`\mathbb Q(\gamma)`$, proving the bound.

If two distinct conjugates of $`\alpha`$ have equal $`h`$th powers, their ratio is a primitive $`h`$th root of unity. Their $`k`$th powers remain distinct because $`h,k`$ are coprime. They are conjugates of $`\gamma=\alpha^k`$ with equal $`h`$th powers. The preceding paragraph forces $`h\le2D+1`$, contrary to the choice of $`h`$. Interchanging the primes gives the claim for $`k`$. In particular $`d=\deg P\le2D`$ already at this stage. If $`P`$ were cyclotomic, the residue order $`r\ge n`$ would divide its root order $`m`$, giving $`d=\varphi(m)\ge\varphi(r)\ge\sqrt{r/2}>2D`$. The elementary totient estimate follows by multiplying $`\varphi(\ell^a)^2/\ell^a`$ over prime powers; only $`2^1`$ can contribute less than one.

Now $`\alpha`$ is nontorsion. Its two powers have different positive absolute logarithmic Weil heights and cannot be conjugate. Their two primitive minimal polynomials are distinct factors of $`A`$, each of degree $`d`$. The height formula, with the fields preserved, therefore gives

~~~math
          2d\le 2D,\qquad M(P)^{h+k}\le M(A)\le \sqrt{2D+1}B .
~~~

Since $`(h+k)D=(1+o(1))n`$, this proves the claimed bound on $`\log_2 M(P)`$. It is less than one for all sufficiently large $`p`$, so the leading and constant coefficients of $`P`$ have absolute value one. This is the asserted unit.

For any difference $`F`$ of two original binary words, a nonzero resultant with this monic $`P`$ has absolute value at most $`n^d M(P)^{n-1}=p^{b+o(1)}<p`$. It cannot vanish only after reduction at the marked $`x`$. Divisibility by $`P`$ gives the converse equality of words. Finally scale each conjugate coordinate by $`\max(1,|\alpha_i|)^{-(n-1)}`$. The distinct native endpoints have distance at least $`M(P)^{-(n-1)/d}`$ in the maximum of the real and complex absolute values, by their nonzero integer difference norm. They fit in a ball of radius $`n`$ in real dimension $`d`$. Volume packing bounds their number by $`(1+2n)^d M(P)^{n-1}=p^{b+o(1)}`$ since $`D\log n=o(n)`$.

## Realization at a positive proportion of primes

If $`b>s`$, fix a nontorsion unit $`\alpha`$ of degree $`d`$ with $`\log_2 M(P)<b`$. At every splitting prime consider a reduced root $`x`$. The monic product of the two minimal polynomials of $`\alpha^h,\alpha^k`$ vanishes at both readings modulo $`p`$ and has degree at most $`2d\le2D`$ eventually. Its coefficient maximum norm is at most $`2^{2d}M(P)^{h+k}\le p^{b/D}`$ for large $`p`$, using the strict margin and $`n/D\to\infty`$. The norm of $`\alpha^r-1`$ gives $`p\le2^d M(P)^r`$, so the order of every reduced root is at least $`n`$ for large $`p`$. Splitting primes have positive density. Removing primes having a reduced root of order below $`\sqrt{p/\log_2p}`$ costs density zero by summing the log norms of $`\alpha^j-1`$ for $`j\le\sqrt{2X/\log_2 X}`$ on a dyad. This proves the converse and the threshold formula.

## Why keeping just the first reading loses the test

At a density-one set of primes there is an eligible $`x`$ whose first reading satisfies $`x^h=2`$. Indeed, for fixed width on a dyad, Brun–Titchmarsh bounds the primes $`p\equiv1\pmod h`$ there by $`O(X/(h\log X))`$, since $`h\asymp\sqrt{\log X}`$. At all other odd primes exponentiation by $`h`$ permutes the nonzero residues. The preimage of two has order equal to the order of two, which is at least $`n`$ because $`2^r-1\ge p`$. The polynomial $`T-2`$ then gives a single-reading relation of height two, independently of $`b`$. Thus a one-reading analogue of the minimum in this construction always has rescaled lower rate zero. [Lenstra and Pomerance, Lemma 10.1](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30)

The unproved assertion is that the two-reading map is injective at the indicated digit scale for some absolute $`b>0`$ on a density-one set of primes and all eligible multipliers.

## Two scalar lists of binary subset sums

Keep $`n,D`$ and the infimum $`s`$ as above. Let $`u,v`$ be the two largest distinct primes at most $`(n-1)/D`$. For fixed $`0<b<1/2`$, put $`m=\lfloor b\log_2 p/D\rfloor`$. At each of the two strides $`w\in\{u,v\}`$ form the indexed list in the additive group of $`\mathbb F_p`$,

~~~math
             (2^j x^{iw})_{0\le i\le D,\ 0\le j\lt m}.
~~~

Call a list dissociated if all its binary subset sums are distinct. **A positive gap is equivalent to the existence of one $`b`$ for which every eligible $`x`$ has at least one dissociated list at a density-one set of primes.** The threshold is $`s`$: if $`b<s`$, at most $`X^{2b+o(1)}`$ primes in $`[X,2X]`$ admit an eligible $`x`$ with both lists failing. If $`b>s`$, both lists fail for some eligible $`x`$ at a set of primes of positive lower density. Each dissociated list gives exactly $`2^{m(D+1)}=p^{b+o(1)}`$ distinct sums of its displayed entries.

For each $`i`$, its $`m`$ binary digits give each integer from $`0`$ through $`2^m-1`$ exactly once. Consequently failure at $`w`$ is equivalent to a nonzero integer polynomial $`A_w`$ of degree at most $`D`$ and coefficient maximum norm at most $`2^m-1`$ vanishing at $`x^w`$. Failure of both lists permits different witnesses $`A_u,A_v`$. At a width on the dyad the number of ordered witness pairs is at most

~~~math
       \bigl(2\lfloor(2X)^{b/D}\rfloor+1\bigr)^{2(D+1)}
                     =X^{2b+o(1)} .
~~~

Remove the common rational polynomial factor of $`A_u(T^u)`$ and $`A_v(T^v)`$ and discard the prime divisors of the cofactor resultant, as above. At a cost of $`X^{2b+o(1)}`$ exceptional primes, every remaining double failure gives a common irreducible factor $`P`$ with $`P(x)=0\bmod p`$. At a root $`\alpha`$, both powers have degree at most $`D`$. Since $`u,v>D+1`$ are distinct primes, the field-preservation argument above yields $`d=\deg P\le D`$ and $`\mathbb Q(\alpha^u)=\mathbb Q(\alpha^v)=\mathbb Q(\alpha)`$. The order condition again excludes torsion. For either stride,

~~~math
        M(P)^w\le M(A_w)\le\sqrt{D+1}\,(2^m-1).
~~~

Here $`wD=(1+o(1))n`$, so $`\log_2 M(P)\le b+o(1)`$, and $`P`$ is a unit polynomial for large $`p`$. This rules out double failure outside the exception set when $`b<s`$.

Conversely, for $`b>s`$ choose a fixed nontorsion unit with $`\log_2 M(P)<b`$. At splitting primes the two powered minimal polynomials give separate witnesses. Each has degree at most $`d`$ and coefficient maximum norm at most $`2^d M(P)^w`$. The strict margin and $`n/D\to\infty`$ put this below $`2^m-1`$ at both strides for every sufficiently large $`p`$. The reduced roots meet the order condition as above. The threshold statement requires no conclusion at equality $`b=s`$.
