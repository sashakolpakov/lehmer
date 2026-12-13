# A polynomial-time count of slow subset-sum families in a prime cycle

Write $`L=\lfloor\log_2p\rfloor+1`$ for the bit length of a prime and $`m=\lfloor\log_2 L\rfloor`$. For $`x\in\mathbb F_p^\times`$ let $`S_j(x)`$ consist of the binary subset sums of $`1,x,\ldots,x^{j-1}`$. Fix an integer $`b\ge16`$. Form the vertex set and exponent cutoff

```math
 V_b(p)=\{x:\mathop{\mathrm{ord}}_p(x)\ge L^2,\quad |S_m(x)|^b\le2^m\},
 \qquad T=m^2 .
```

Join two vertices when $`x^a=y^{\pm c}`$ for some $`1\le a,c\le T`$. Let $`R_b(p)`$ count the connected components, with value zero for the empty set. Then **Lehmer's conjecture is equivalent to**

```math
 \exists\, b\ge16:\qquad
 \liminf_{X\to\infty}
 \frac{\sum_{X\lt p\le 2X} R_b(p)}{\#\{p:X\lt p\le2X\}}<\infty .             \tag{1}
```

At every sufficiently large prime, each component is a clique on precisely one multiplicative line of algebraic units. Every vertex already satisfies the original longer test $`|S_{\lceil\log p\rceil}(x)|\le p^{(\log2)/b}`$, with natural logarithms here. The short test retains enough of these multipliers for (1). Computing $`R_b(p)`$ takes deterministic time polynomial in $`L`$ at fixed $`b`$. The calculation uses polynomial gcds and the nullity of an explicit matrix over $`\mathbb F_p`$. A uniform bound for the average in (1) is open.

## Why the shorter test suffices at every prime

A vertex gives a nonzero signed polynomial $`F`$ of degree less than $`m`$ vanishing at $`x`$, because $`|S_m(x)|<2^m`$. Trim powers of the variable and normalize the leading coefficient. The first and last coefficients are units. At one fixed place of $`\overline{\mathbb Q}`$ over $`p`$, some root $`\alpha`$ of $`F`$ reduces to $`x`$. It is an algebraic unit of degree $`d\lt m`$ and logarithmic Mahler measure $`H\le\tfrac12\log m`$ by the coefficient norm bound. For any signed difference $`W`$ of width $`j`$ with $`W(\alpha)\ne0`$, multiplication over the embeddings gives

```math
 \log\big|N_{\mathbb Q(\alpha)/\mathbb Q}W(\alpha)\big|
       \le d\log j+(j-1)H .                                             \tag{2}
```

For $`j=m`$ this is $`o(\log p)`$. A nonzero such value therefore cannot reduce to zero. Thus the words have exactly the same equalities at $`x`$ and at $`\alpha`$. A root of unity of degree $`d`$ has order at most $`2d^2`$ by $`\varphi(k)\ge\sqrt{k/2}`$, and reduction can only decrease that order. Eligibility therefore makes $`\alpha`$ nontorsion.

Every dissociated subset of the $`m`$ native powers, meaning a subset with all of its binary sums distinct, has at most $`m/b`$ sites. The finite dissociation inequality for a nontorsion unit gives a dissociated fraction at least $`\tfrac12\min\{1,H/(2\log4)\}`$. Consequently $`H\le4\log(4)/b<1/2`$. Substituting $`j=n=\lceil\log p\rceil`$ in (2) now lifts **every** binary word equality and inequality on the original full window as well. [Finite dissociation inequality (2)](an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#the-linear-lower-bound-at-small-measure)

There is also a direct bound on the full-window cardinality. Write $`s_j=|S_j(x)|`$ and $`n-1=k(m-1)+r`$ with $`0\le r\lt m-1`$. The shared-digit inequality $`s_{a+c-1}\le s_a s_c/2`$ applied $`k`$ times gives $`s_n\le(s_m/2)^k2^{r+1}`$. With $`\gamma=(\log2)/b`$ this yields

```math
           \log s_n\le n\gamma+(r+1-k)(\log2-\gamma).
```

Here $`k-r\to\infty`$ since $`m^2=o(n)`$, so the gain pays for rounding $`n`$ up. This proves $`s_n\le p^\gamma`$ at every sufficiently large prime. [Shared-position inequality in the prime field](one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut)

For two candidate units, of degrees $`d_1,d_2`$ and logarithmic measures $`H_1,H_2`$, take all their ordered pairs of conjugates. The product of the nonzero values of $`\alpha^a-\beta^{\pm c}`$ on these pairs is a nonzero rational integer by Galois invariance. Its log absolute value is at most

```math
                 d_1 d_2\log2+a d_2 H_1+c d_1 H_2 .
```

This bound follows by majorizing each included factor by twice the product of the two conjugate moduli truncated below at one. Inverting a unit preserves its Mahler measure. Through $`a,c\le m^2`$ this bound is $`O(m^3)=o(\log p)`$. It applies even with $`H_i\le\tfrac12\log m`$ at a cost of a factor $`O(\log m)`$. Thus every ordered modular power equality through the cutoff already holds for the chosen lifts. In particular each vertex has a unique lift among all roots of the short signed relations at this place, by taking $`a=c=1`$. Two nontorsion units on one multiplicative line have equal nonzero powers, and the bounded-measure relation-length theorem supplies such exponents of magnitude at most $`K m`$ here for an absolute $`K`$. For large $`m`$ these fit the cutoff $`m^2`$. This proves the clique assertion simultaneously for all vertices, at every sufficiently large prime. [Relation-length bound](the-logarithmic-cutoff-for-power-relations-among-slow-binary-multipliers.md#relations-on-one-algebraic-line)

## The prime average

A positive Mahler gap bounds $`H`$ below away from zero for all nontorsion units. Choosing $`b`$ so that $`4\log(4)/b`$ lies below that gap makes $`V_b(p)`$ empty at every sufficiently large prime. Nonunits and nonmonic primitive polynomials have Mahler measure at least two after removing a zero root.

Conversely, suppose the gap fails and fix $`b`$ and any positive integer $`s`$. There are $`s`$ distinct Galois orbits of multiplicative lines with primitive units $`u`$ satisfying $`0<\log M(u)<\min(\gamma,\log\vartheta)`$, where $`\vartheta`$ is the real root of $`Z^3-Z-1`$. On each line the primitive generator realizes both the least degree and the least positive logarithmic measure. The binary support of each fixed such unit is at most $`(1+2m)^{\deg u} M(u)^{m-1}<2^{m/b}`$ for large $`m`$. All reduced roots in the prime field therefore pass the support test, and a density-one set of primes also passes the order test for every root in this fixed collection. For the latter assertion, prime divisors of the nonzero norms of $`u^j-1`$ through $`j\le(\log_2(2X)+1)^2`$ contribute only polynomially many in $`\log X`$ per dyad.

For a primitive unit in this range its conjugates on its own line are just $`u,u^{-1}`$. The orbit has $`\deg(u)/2`$ lines, each with probability $`1/\deg(u)`$ of a fixed root under Frobenius. Chebotarev therefore gives a dyadic mean of $`1/2`$ visible lines per orbit. All these lines are different components of the actual graph, including in the presence of other vertices, by the all-prime correspondence above. Hence $`\liminf_X\mathbb E_X R_b(p)\ge s/2`$. Since $`s`$ was arbitrary, the averages tend to infinity for every $`b`$. The argument survives deleting any density-zero set of primes before averaging. [Primitive generators, Frobenius weights and norm sieve](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#roots-visible-at-a-prime)

The direct collision count gives an unconditional upper bound on the same statistic. Draw two independent fair binary words of length $`m`$. Their difference is the zero polynomial with probability $`2^{-m}`$. Every other difference has at most $`m-1`$ roots in the field. At each vertex the probability of equal values is at least $`1/|S_m(x)|\ge2^{-m/b}`$ by Cauchy–Schwarz. Summing over the vertices gives

```math
 R_b(p)\le |V_b(p)|\le
       \frac{(m-1)(1-2^{-m})}{2^{-m/b}-2^{-m}}
       =O_b\big((\log L)L^{1/b}\big).
```

This bounds the dimension in (3) at every prime for which $`m\ge1`$. A bound independent of $`L`$ on average for a single $`b`$ would suffice.

## Computing the dimension using only the prime field

First encode $`V_b(p)`$ by the squarefree monic polynomial $`G(Z)=\prod_{x\in V_b(p)}(Z-x)`$. The following construction obtains $`G`$ without finding individual roots. Multiply the at most $`3^m-1`$ nonzero signed word differences of width $`m`$. Take the gcd of their product with $`Z^p-Z`$ by modular powering. Remove the factor $`Z`$ and the roots of $`Z^j-1`$ for $`1\le j\lt L^2`$ by gcds. Partition the resulting squarefree polynomial into pairwise coprime factors by splitting each against each signed difference, retaining its gcd and the complementary quotient when nonconstant. On the roots of each final factor every signed difference vanishes either everywhere or nowhere. Hence the number of distinct residues of the $`2^m`$ binary polynomials modulo that factor is exactly the support size at each of its roots. Multiply the factors passing the integer test $`|S_m|^b\le2^m`$ to obtain $`G`$. The empty product gives $`G=1`$ and $`R_b(p)=0`$.

For nonempty $`V_b(p)`$ write $`A=\mathbb F_p[Z]/G`$ and put $`u_a=Z^a+Z^{-a}\in A`$ for $`1\le a\le T`$. Let $`D(Y)`$ be the squarefree monic polynomial whose roots are all the values $`u_a(x)`$. It is the lcm, over $`a`$, of the gcds of $`Y^p-Y`$ with $`\mathop{\mathrm{Res}}_Z(G(Z),Y-u_a(Z))`$, using polynomial representatives of the $`u_a`$. Then at every prime

```math
 R_b(p)=\dim_{\mathbb F_p}\ker\!\left(
 \mathbb F_p[Y]_{<\deg D}\longrightarrow A^{T-1},\qquad
 f\longmapsto \big(f(u_a)-f(u_1)\big)_{2\le a\le T}\right).             \tag{3}
```

Indeed $`z+z^{-1}=w+w^{-1}`$ for nonzero residues precisely when $`z=w`$ or $`z=w^{-1}`$. In a bipartite graph join each $`x`$ to all its values $`u_a(x)`$. Two original vertices have a common value exactly when their signed powers meet. Every value is used. A function on the values satisfies (3)'s kernel equations exactly when it is constant on each component. Polynomial interpolation gives all functions on the values and yields (3). For example with the supplied vertex set $`\{2,4,16\}`$ at $`p=107,T=2`$, the common-power graph is a path. Here $`D=Y^4+10Y^3+89Y^2+31Y+47`$ and the map has rank three, giving one component. This finite example checks the formula on a graph containing a path of length two with nonadjacent endpoints.

All polynomial degrees in constructing $`G`$ are at most $`m3^m`$ before the order tests, which can use modular powering. There are at most this many nontrivial cells at any step. The degree of $`D`$ is at most $`T\deg G`$. The inequalities $`2^m\le L`$ and $`3^m\le L^{\log_2 3}`$ put every list, polynomial degree and matrix dimension within a fixed power of the input bit length. Modular powering, gcds, resultants and Gaussian elimination therefore give the deterministic polynomial bit-time claim. The stronger input-size bound concerns the computation at one prime. The uniform estimate on (3) as the prime varies is precisely the outstanding step in (1).

## A near-linear allowance when the width is fixed first

There is a version in which a growing upper bound would already prove the gap. Fix $`m`$ first and use the same graph and the same $`T=m^2`$ at arbitrarily large primes. Keep the order threshold $`L^2`$, with $`L`$ still the bit length of the prime. Write $`U_b(m)`$ for the limit superior of its component count as $`p\to\infty`$. Then failure of Lehmer would force, for every $`b\ge16`$,

```math
     \limsup_{m\to\infty}\frac{\log m}{m}\,U_b(m)
                \ \ge\ \frac{\log2}{b}.                                \tag{4}
```

Thus an upper coefficient strictly smaller than $`(\log2)/b`$ in (4), for even one fixed $`b`$, is equivalent to a Mahler gap. In particular an $`o(m/\log m)`$ bound would suffice. The order of limits matters for this criterion.

For each fixed sufficiently large $`m`$, $`U_b(m)`$ equals the number of multiplicative lines among the nontorsion complex roots of signed polynomials of width $`m`$ with $`|S_m|^b\le2^m`$. There are finitely many candidates. At all sufficiently large primes the norm and power tests above hold for this fixed list, so the full collection of lines bounds the number that can appear. On a positive density of primes the entire list splits, and the fixed-list order sieve loses density zero. Every line is then represented. Alternatively one can compute this number by (3) over $`\mathbb Q`$. Begin with the squarefree part of the signed polynomial product and remove zero and all cyclotomic roots by gcds with $`Z^j-1`$ through $`j=2m^2`$. Use the same word partition. For $`D`$ take squarefree parts of the resultants in characteristic zero. Extending scalars to $`\overline{\mathbb Q}`$ preserves the nullity and gives precisely the incidence graph on all complex roots. Along dyadic widths this geometric count is eventually nondecreasing, since $`|S_{2m}|\le |S_m|^2`$ and its classes are the actual lines.

As an exact check on this rational nullity formula, supply $`G(Z)=P(Z)P(Z^2)`$ for Lehmer’s degree-ten polynomial $`P`$. This tests the grouping on a specified set of 30 roots. At $`T=1`$ the trace polynomial $`D`$ has degree 15 and the nullity is 15. At $`T=2`$ it has degree 20, the map has rank 15 and the nullity is five. Each square root joins its square through one allowed power. At $`T=3,4`$ the pairs consisting of the degree of $`D`$ and the rank are respectively $`(35,30)`$ and $`(40,35)`$. [Lehmer polynomial and its reciprocal pairs](the-exact-digit-cutoff-from-lehmers-degree-ten-polynomial.md#the-logarithmic-correction-and-the-density)

If the gap fails, take primitive generators with $`H=\log M(u)\to0`$ and stable degrees $`d\to\infty`$. Reciprocity and power stability give $`d/2`$ distinct lines among the conjugates of each such generator. For $`m\ge d`$, the power-basis volume bound gives

```math
 \log |S_m(u)|\le (m-1)H+d\log\big(e(1+m/d)\big)+\tfrac12 d\log d .
```

Indeed adding a power-basis fundamental cell to the binary zonotope bounds the count by its enlarged volume divided by the covolume. Hadamard's inequality for its minors yields the displayed inequality, retaining only $`|\mathop{\mathrm{disc}}(u)|\ge1`$ from the discriminant factor. [Binary zonotope bound (5)](the-discriminant-in-the-loss-between-binary-word-lengths.md#the-first-width-at-which-the-count-approaches-the-mahler-rate)

Fix $`c>1/(2\gamma)`$ and take $`m=\lceil c d\log d\rceil`$ along this sequence of units, where $`\gamma=(\log2)/b`$. The displayed upper bound divided by $`m`$ is at most $`1/(2c)+o(1)<\gamma`$. Hence all $`d`$ conjugates pass the finite binary test. They are roots of signed polynomials of width $`m`$ by pigeonholing. Consequently $`U_b(m)\ge d/2`$, yielding a limit superior in (4) of at least $`1/(2c)`$. Taking $`c\downarrow1/(2\gamma)`$ proves (4). Conversely under Lehmer one choice of $`b`$ makes every one of these geometric sets empty by the finite dissociation inequality. The unconditional collision-count upper bound still grows exponentially in $`m`$.

## Realizing the near-linear count at the prime's own width

Suppose Lehmer fails. For every fixed $`b\ge16`$ and $`0<\kappa<\gamma=(\log2)/b`$, there are arbitrarily large dyads $`X<p\le2X`$ on which a proportion at least $`(\log X)^{-\kappa/\log2-o(1)}`$ of the primes satisfy

```math
                      R_b(p)\ge\kappa\,\frac{m(p)}{\log m(p)},
              \qquad m(p)=\lfloor\log_2(\lfloor\log_2p\rfloor+1)\rfloor .
```

In particular the limit superior in (4) is still at least $`\gamma`$ when taken over primes with their prescribed widths and with $`R_b(p)`$ in place of $`U_b(m)`$.

Use the same sequence of reciprocal, power-stable units $`u`$ as in (4), with degree $`d\to\infty`$ and $`H\to0`$. Take $`c=1/(2\kappa)`$, $`m=\lceil c d\log d\rceil`$ and $`X=2^{(5/4)2^m}`$. The entire dyad has width $`m(p)=m`$. The zonotope bound above makes all conjugates pass the binary test since $`1/(2c)=\kappa<\gamma`$. Also $`d\log m/(2m)\ge\kappa`$ for all sufficiently large $`d`$, since $`\log m=\log d+\log\log d+O_\kappa(1)`$. It suffices to realize the $`d/2`$ lines at enough primes in this particular dyad.

Let $`P`$ be the minimal polynomial of $`u`$, let $`F`$ be its splitting field, $`N=[F:\mathbb Q]`$ and $`\Delta_F`$ its absolute discriminant. The permutation action on the $`d/2`$ reciprocal pairs gives the first bound below. The discriminant inequality for $`P`$ gives the second.

```math
       N\le 2^{d/2}(d/2)!\le(\log X)^{\kappa/\log2+o(1)},
       \qquad |\mathrm{disc}(P)|\le d^d e^{2(d-1)H}
              \le(\log X)^{2\kappa/\log2+o(1)} .
```

Adjoin the $`d`$ conjugates in succession. At each step the relative field different divides the ideal generated by $`P'`$ at the new root, since its monic relative minimal polynomial divides $`P`$. That derivative has absolute norm $`|\mathrm{disc}(P)|`$ from its degree-$`d`$ field. The tower formula thus gives $`\log\Delta_F\le N\log|\mathrm{disc}(P)|`$ and all ramified primes divide $`\mathrm{disc}(P)`$.

Apply Thorner and Zaman's Theorem 1.1 to the identity conjugacy class of $`F/\mathbb Q`$. At both $`X`$ and $`2X`$ its relative error tends to zero, since $`\log(\Delta_F N^N)\le(\log X)^{\kappa/\log2+o(1)}`$ and $`\kappa/\log2<1/b`$. Its possible exceptional zero $`\beta`$ satisfies $`(1-\beta)\log X\to\infty`$. Indeed this holds at once if $`1-\beta>1/(16\log\Delta_F)`$. Otherwise Stark's Lemma 10 for the normal field $`F`$ places the zero in a quadratic subfield, whose absolute discriminant $`q`$ is at most $`8\,\mathrm{rad}(|\mathrm{disc}(P)|)`$ by ramification. The effective quadratic bound $`1-\beta\gg(\sqrt q+\log(2q))^{-1}`$ now suffices. Consequently the exceptional logarithmic integral at either endpoint is $`o(\mathrm{Li}(X))`$. Subtraction gives proportion $`(1+o(1))/N`$ of split primes in this dyad. [Thorner and Zaman, Theorem 1.1 and quadratic specialization of (1.4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=2) · [Stark, Lemma 10](https://doi.org/10.1007/BF01405166)

To enforce eligibility, remove the prime divisors of $`N_{\mathbb Q(u)/\mathbb Q}(u^j-1)`$ for $`1\le j\le(\log_2(2X)+1)^2`$. Each nonzero norm has logarithm at most $`d\log2+jH`$. The number of deleted primes is polynomial in $`\log X`$, hence $`o(X/(N\log X))`$. The remaining split primes retain proportion $`(1+o(1))/N`$. At each of them all $`d/2`$ lines occur as distinct components of the full graph, proving the claim.
