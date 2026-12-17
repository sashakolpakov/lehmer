# Sparse strides that detect every small-measure polynomial of bounded degree

Fix an integer $`D\ge1`$ and a real $`0<b<1/3`$. At a prime $`p`$ put $`n=\lceil\log_2p\rceil`$, $`L=\lfloor(n-1)/D\rfloor`$, and $`B=\lceil2^D p^{b/D}\rceil`$. All tests use positions among the original first $`n`$ powers. There is a list $`\mathcal H\subseteq[1,L]`$ of at most $`2\lfloor\log_2 L\rfloor+3`$ strides, determined by $`p,D`$ alone, with the following exact property for every sufficiently large $`p`$ and every $`x\in\mathbb F_p^\times`$.

* At every listed stride $`h`$, two distinct vectors in $`\{0,\ldots,B\}^{D+1}`$ give the same sum $`\sum_{i=0}^{D}a_i x^{ih}`$.
* Some monic irreducible integer polynomial $`P`$ of degree at most $`D`$, with nonzero constant term and Mahler measure $`M(P)\le 2^b`$, vanishes at $`x`$ modulo $`p`$.

**These statements are equivalent, including equality at the measure cutoff.** The possible polynomials form a finite list depending only on $`D,b`$. All have constant term $`\pm1`$. If $`x`$ is outside their reductions, a single listed stride gives exactly $`(B+1)^{D+1}`$ distinct sums. Each test is just the shortest nonzero integral relation on $`1,x^h,\ldots,x^{Dh}`$ in the maximum norm. A collision is equivalent to such a relation of norm at most $`B`$, by separating its positive and negative coefficients.

This yields a finite-group version of the positive-gap problem. It suffices, and is necessary, to find **one** $`b\in(0,1/3)`$ such that for every fixed $`D`$, at all sufficiently large primes every $`x`$ of order at least $`n`$ has an injective test on this list. The prime threshold can depend on $`D,b`$. A density-one set of primes for each $`D`$ also suffices. This formulation tests complete injectivity of boxes on $`D+1`$ sites. Only $`O(\log\log p)`$ strides are used, even though they reach across the original logarithmic width.

## Choosing the strides

Let $`T`$ be the least common multiple of the positive integers $`t`$ with $`\varphi(t)\le D^2`$. It is finite, for example from $`\varphi(t)\ge\sqrt{t/2}`$. Put $`f(k)=1+T\lfloor(k-1)/T\rfloor`$ for positive $`k`$. Include the following strides, dropping repetitions:

~~~math
    2^j,\quad f(2^j)\quad(0\le j\le J=\lfloor\log_2 L\rfloor),
                  \qquad f(L).
~~~

The first sequence supplies a bounded-height algebraic number. The second keeps its field degree constant as the stride grows. Indeed if $`\alpha`$ has degree at most $`D`$, the quotient of any two conjugates belongs to a field of degree at most $`D^2`$. If the quotient is a root of unity, its order divides $`T`$. Consequently no distinct conjugates coalesce under any power $`h\equiv1\pmod T`$. If $`P_h`$ is the primitive minimal polynomial of $`\alpha^h`$ with positive leading coefficient, the absolute height formula gives

~~~math
       M(P_h)=M(P)^{h\deg(P_h)/\deg(P)}.
~~~

In particular $`M(P_h)=M(P)^h`$ on the second sequence, also for nonintegral $`\alpha`$. The last stride differs from $`L`$ by less than $`T`$.

## Joining modular relations at successive squares

Suppose every test has a collision. At each stride choose a nonzero integer polynomial $`A_h`$ of degree at most $`D`$, coefficient norm at most $`B`$, vanishing at $`x^h`$ modulo $`p`$. Its content is prime to $`p`$ for large $`p`$. Select a primitive irreducible factor $`Q_h`$ vanishing there. By multiplicativity of measure and Jensen's inequality,

~~~math
            M(Q_h)\le M(A_h)\le\|A_h\|_2\le Z:=\sqrt{D+1}\,B .
~~~

For two successive dyadic strides the polynomial with roots the squares of the roots of $`Q_h`$ and leading coefficient the square of its leading coefficient is integral, by a resultant with $`T^2-X`$. It has measure $`M(Q_h)^2`$ and vanishes at $`x^{2h}`$ modulo $`p`$. Its resultant with $`Q_{2h}`$ is divisible by $`p`$ and has absolute value at most $`2^{D^2}Z^{3D}\lt p`$ for large $`p`$. Here we used $`|u-v|\le2\max(1,|u|)\max(1,|v|)`$ in the product of root differences, and $`3b<1`$. Hence the two polynomials have a common complex root. The distinct squared conjugates form one conjugacy class, so $`Q_{2h}`$ is the minimal polynomial of the square of any root of $`Q_h`$.

Starting with a root $`\alpha`$ of $`P=Q_1`$, this identifies $`Q_{2^J}`$ as the minimal polynomial of $`\alpha^{2^J}`$. If $`h_{\rm W}`$ denotes the absolute logarithmic Weil height, then

~~~math
 h_{\rm W}(\alpha)\le 2^{-J}\log Z=O_{D,b}(1).
~~~

Indeed $`2^J>L/2`$ and $`L\sim(\log_2p)/D`$. Thus $`P`$ belongs to a fixed finite list even before using the second sequence. This follows directly by bounding its measure and then its coefficients by the elementary symmetric functions.

## Recovering the measure without losing a degree factor

Write $`H=\log M(P)`$ and $`d=\deg P`$. Both are bounded in terms of $`D,b`$. Suppose a stride $`h`$ in the second sequence has already given $`hH\le\log Z`$, starting at $`h=1`$. The next stride $`s`$, including the terminal $`f(L)`$, satisfies $`s\le2h+2T`$. Since $`P(x)=A_s(x^s)=0`$ modulo $`p`$, their resultant satisfies

~~~math
   p\mid\mathop{\mathrm{Res}}(P,A_s(X^s)),\qquad
   |\mathop{\mathrm{Res}}(P,A_s(X^s))|
        \le ((D+1)B)^d M(P)^{Ds}.
~~~

This upper bound follows by evaluating $`A_s`$ at the powers of the roots of $`P`$ and including the leading coefficient of $`P`$. Its logarithm is at most $`(d+2D)\log B+O_{D,b}(1)`$, which is less than $`\log p`$ for large $`p`$. The resultant vanishes. Thus $`A_s(\alpha^s)=0`$, whence $`M(P_s)\le Z`$. Since $`s\equiv1\pmod T`$, this is exactly $`sH\le\log Z`$. Induction to $`s=f(L)`$ gives

~~~math
                H\le\frac{\log Z}{f(L)}
                      =b\log2+O_{D,b}(1/\log p).
~~~

The preliminary list of $`P`$ is finite, so for all sufficiently large primes the error can introduce no value above $`b\log2`$. Its surviving polynomials have measure below two. An integer polynomial of this measure with nonzero leading and constant coefficients must have both of absolute value one.

Conversely, take any polynomial in the stated list. For every stride $`h\le L`$, the polynomial $`P_h`$ of its powered roots has coefficients bounded by $`2^D M(P)^h\le 2^D p^{b/D}`$. It vanishes at $`x^h`$ modulo $`p`$ whenever $`P(x)=0`$ modulo $`p`$: the integral polynomial with all powered conjugates as roots is a power of $`P_h`$. It provides a collision at every tested stride, including at $`M(P)=2^b`$. This proves the equivalence.

## A test using only symmetric pairs of powers

Assume now that $`x`$ has order at least $`n`$ and that $`p`$ is sufficiently large for $`D,b`$. Simultaneous failure of the box tests is equivalent to the following condition on the same short list. For every listed stride, set $`y=x^h`$ and $`t_j=y^j+y^{-j}`$. There must be some $`1\le k\le\lfloor D/2\rfloor`$ for which

~~~math
      -t_k=a_0+\sum_{j=1}^{k-1}a_j t_j\pmod p,
                     \qquad |a_j|\le B .
~~~

Indeed the bounded orders of the cyclotomic survivors exclude them for large $`p`$. The remaining units are reciprocal, since Smyth's lower bound for nonreciprocal units is the real root of $`X^3-X-1`$, strictly larger than $`2^{1/3}`$. Every power of a nontorsion reciprocal unit has its inverse as a distinct conjugate. Its monic minimal polynomial is therefore reciprocal of even degree $`2k`$ with constant term one. The coefficient bound in the converse proof applies to this polynomial at every stride $`h\le L`$. Dividing its evaluation by $`y^k`$ gives precisely the displayed relation. Conversely, multiplying the relation by $`y^k`$ gives a permissible nonzero polynomial, with endpoint coefficients one, on the original sites. Thus an arbitrary collision at each tested stride forces a symmetric one at every stride through $`L`$. [Smyth's nonreciprocal measure bound, Section 5](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf)

## Three sites with at least a constant times the square root of the field size

For $`D=2`$ there is an absolute $`c>0`$ such that at every sufficiently large prime and every $`x`$ of order at least $`n`$, **at least one listed triple** $`1,x^h,x^{2h}`$ admits every digit vector of maximum coordinate $`B=\lfloor c p^{1/6}\rfloor`$ with distinct sums. In particular it supplies at least $`c^3\sqrt p`$ values.

To reach this endpoint keep $`b=1/3`$ in the forward proof and choose the prefactor $`c`$ sufficiently small. More precisely, for any fixed $`D`$ use $`B=\lfloor c_D p^{1/(3D)}\rfloor`$. The bound $`2^{D^2}Z^{3D}/p`$ is at most $`2^{D^2}(\sqrt{D+1}c_D)^{3D}`$. Make this less than one. The preliminary finite list for $`P`$ can now be bounded independently of any further decrease of $`c_D\le1`$, using $`Z\le\sqrt{D+1}p^{1/(3D)}`$ in the height estimate. At a staircase step, the resultant bound is at most $`((D+1)B)^d Z^{2D}\exp(2DTH)`$, with $`d\le D`$ and $`H`$ bounded by that preliminary list. After decreasing $`c_D`$ once more this too is less than $`p`$ uniformly. Induction and finiteness force $`M(P)\le2^{1/3}`$ if all tests fail.

At degree at most two no nontorsion unit has so small a measure. A quadratic with norm $`-1`$ and nonzero integral trace has measure at least $`(1+\sqrt5)/2`$, and trace zero gives roots $`\pm1`$. At norm $`+1`$, traces of absolute value at most two give roots of unity, and larger traces give measure at least $`(3+\sqrt5)/2`$. Rational units are $`\pm1`$. This proves the assertion since the orders of the cyclotomic roots of degree at most two are bounded. The digit allowance here grows with the prime. The only binary choices on the triple itself give eight words.

## The remaining uniform statement

For fixed $`D`$, cyclotomic polynomials in the list have bounded root orders, hence cannot contribute at order at least $`n`$ once $`p`$ is large. A positive gap permits a choice of $`b`$ strictly below every nontorsion log measure in base two. Conversely, if a nontorsion unit has $`M(P)\le2^b`$, the primes splitting completely in its normal closure have positive relative density. Any reduced root of order $`r`$ there satisfies $`p\le|\mathop{\mathrm{Res}}(P,X^r-1)|\le2^d M(P)^r`$. Thus $`r\ge n`$ at all sufficiently large such primes since $`b<1`$. Taking $`D=d`$ violates the proposed injectivity conclusion on this positive-density set. At the higher order $`\sqrt{p/\log_2 p}`$ the same conclusion holds after omitting a density-zero subset of the splitting primes by the usual product of these resultants. [Split primes, large orders and the original finite-field equivalence, Theorem 4 and Lemma 6](https://arxiv.org/pdf/1810.13363#page=3)

For each fixed $`D`$ the classification is unconditional. The needed bound is uniform as $`D`$ increases. Injectivity at a given stride with this growing alphabet does not itself give $`(B+1)^{D+1}`$ ordinary binary sums.
