# Counting slow multipliers at logarithmic exponent bounds

## A criterion with just three exponent choices

Use an $n$-bit prime $p$, $X=2^n$, $L=\ln n$, $J=\ln L$ and a sufficiently small fixed constant $s>0$. Consider lists of multipliers $`x_i\in\mathbb F_p^\times`$ of order at least $n$ with

~~~math
        S_n(x_i)\le sn,\qquad
        S_n(x)=\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|.
~~~

Join two indices when $`x_i^u=x_j^v`$ for some $`1\le |u|,|v|\le n^8`$ and require the graph to be connected. Consider two tests at an integer $B\ge1$.

* For $I$, require that the products with exponent vectors in $`\{0,\ldots,B\}^k`$ be distinct, where $k$ is the size of the list.
* For $G$, at every $`z=\prod_i x_i^{c_i}`$ with $`|c_i|\le B`$ and at least two nonzero integer exponents require

~~~math
       S_n(z)\ge n(\ln2-s),\qquad
       S_m(z)=m\ln2,\qquad
       m=\lfloor n(\ln2-s)/\ln3\rfloor .
~~~

At each prime maximize the size under the chosen test, allowing zero. Take the $\lceil X/n^2\rceil$-th largest maximum, padding by zeros. Denote the results by $`I_{n,B}(s)`$ and $`G_{n,B}(s)`$. For $`B<n`$, test $G$ implies test $I$ by applying it to the difference of two exponent vectors and using the order bound for a single changed entry.

**Theorem.** For $J^{50}\le B\le L$ put

~~~math
                        A(B)=1+\ln\frac{J}{\ln B}.
~~~

For either $R=I$ or $R=G$ and any such sequence of bounds,

~~~math
    \boxed{\displaystyle
         R_{n,B}(s)=(\lambda(s)+o(1)) A(B)\,\frac nL ,}              \tag{1}
~~~

where $\lambda(s)$ is the [length in (4a)](the-buchstab-factor-in-counting-slow-multipliers.md#the-constant-and-the-open-question). Thus for $B=\lfloor(\ln n)^a\rfloor$ with $`0<a\le1`$ fixed the leading coefficient is $(1+\ln(1/a))\lambda(s)$. The earlier [formula (3)](the-buchstab-factor-in-counting-slow-multipliers.md#a-test-with-only-two-indices) gives just $\lambda(s)$ above this range through $B=o(n)$.

For every fixed $B\ge1$ we obtain

~~~math
 \boxed{\displaystyle
    (\lambda(s)-o(1))\frac{n\ln J}{L}
        \le G_{n,B}(s)\le I_{n,B}(s)\ll\frac{nJ}L .}                 \tag{2}
~~~

The first inequality follows from (1) at $B=\lceil J^{50}\rceil$ by monotonicity, since $A(\lceil J^{50}\rceil)\sim\ln J$. In particular a bound $`G_{n,1}(s)=o(n\ln J/L)`$ for just one fixed small $s>0$ would prove uniform exponential growth, because $\lambda(s)>0$ at every such $s$ under failure. Even $O(n/L)$ would suffice. At $B=1$ the mixed products in test $G$ use only exponents $-1,0,1$. The upper bound in (2) leaves this criterion open.

## Controlling the indices for one large prime divisor

We give upper bounds for $I$, so there is no assumption on orders of mixed products. Use the [common line construction (6)–(7)](the-buchstab-factor-in-counting-slow-multipliers.md#one-line-at-a-prime) outside $X^{o(1)}$ primes. Thus we have lifts $`z_i`$ at one place, a common unit $\alpha$, positive integers $`f_i,t_i,d`$, roots of unity $`\zeta_i`$ and nonzero integers $`u_i`$ satisfying

~~~math
      z_i^{f_i}=\zeta_i\alpha^{u_i},\qquad
      d f_i=\deg z_i\le n/4,\qquad
      t_i\mid f_i,\qquad
      |u_i|,\ \mathop{\rm ord}\zeta_i,\ f_i/t_i\le W=C\ln^6(2d).
                                                                         \tag{3}
~~~

Every divisor of $`t_i`$ is an available row count in [the identity (11)](the-buchstab-factor-in-counting-slow-multipliers.md#why-small-prime-factors-disappear). For the upper estimates we assume $1\le B\le L$.

Discard indices for which all prime factors of $`f_i`$ are at most $n/L$. By [the product count (13)](the-buchstab-factor-in-counting-slow-multipliers.md#the-square-root-and-all-mixed-products) there are $O(n/(L\ln(B+1)))$ of these. In fact the common multiple used there has logarithm $O(n/L+\sqrt n\ln n+W)=O(n/L)$. Each other index has $`f_i=q h_i`$ with a unique prime $q>n/L$. The same argument there discards $q\mid p-1$ at cost $o(n/L)$ indices outside $o(X/n^2)$ primes, using $L=\ln n$ as the cutoff. Explicitly fewer than $\lceil n^{1/4}\rceil$ such $q$ occur outside that exceptional set, and for each we may use $q$ times the least common multiples through $L$ and $W$ in the product count. Here $d\le L$ so $W\ll J^6$.

For a remaining $q$ put $D=n/q\le L$, so $d\le D$ and $`h_i\le D/d`$ in this group. Raising all the products to $q$ preserves injectivity modulo $p$. If $k'$ of these indices have $`h_i\mathop{\rm ord}\zeta_i\mid M`$, their lifted products after taking $q$-th powers become powers of $\alpha$ upon raising to $M$. The exponents have absolute value at most $k'BWM$, and each value has at most $M$ preimages under the last powering. Hence

~~~math
       (B+1)^{k'}\le M(1+2k'BWM),\qquad
       k'\ll 1+\frac{\ln M+\ln(2W)}{\ln(B+1)} .                       \tag{4}
~~~

For the second inequality absorb $\ln k'$ into $\tfrac12 k'\ln(B+1)+O(1)$.

Taking $M$ equal to the product of the least common multiples through $D$ and $W$ gives $\ln M\ll D+W\ll D$. Summing $O(D)$ over $`n/L<q\le n`$ gives $O(nJ/L)$ by the prime number theorem in dyadic intervals. This proves the upper bound in (2).

## Removing repeated small quotients across all groups

Now assume $J^{50}\le B\le L$. For all remaining $q$ simultaneously we can arrange that for every integer $g\ge1$ there is at most one index of the form

~~~math
                   h_i=g a_i,\qquad 1\le a_i\le B/W^3                \tag{5}
~~~

within that group. Only $O(L)$ deletions are needed. Indeed a violating pair gives

~~~math
       (x_i^{a_i u_j w}/x_j^{a_j u_i w})^{qg}=1,
               \qquad w=(\mathop{\rm ord}\zeta_i)(\mathop{\rm ord}\zeta_j)
~~~

by (3). The two signed exponents inside have magnitude at most $B$. Since $q\nmid p-1$, the order of the quotient divides $g\le L$. Take a maximal matching of violating pairs over the whole list. From each edge choose either the positive or negative part of its signed vector and add these disjointly supported vectors. For a matching of size $m'$ we obtain $2^{m'}$ distinct choices in the box. Their images are distinct by $I$, but every ratio of two images has order dividing the least common multiple through $L$. Its logarithm is $O(L)$, so $m'\ll L$ by cyclicity. Deleting the endpoints proves (5). This step allows even the small prime divisors of $p-1$ to vary without restriction.

### A second prime divisor

Keep separately the indices $`h_i\le B/W^3`$, of which there is at most one per $q$. For all other indices $`D\ge h_i>B/W^3\gg J^{32}`$. Discard in each group the $`h_i`$ with no prime factor above $D/J^2$. Use (4) with the least common multiple of prime powers at most $D$ supported on those primes, times the least common multiple through $W$. Then

~~~math
               \ln M\ll D/J^2+\sqrt D\ln D+W\ll D/J^2 .
~~~

The additive one in (4) is absorbed into $D/(J^2\ln B)$ since $D\gg J^{32}$ and $\ln B\le J$. Summing over $q$ costs $O(n/(LJ\ln B))=o(n/L)$.

Every remaining $`h_i>B/W^3`$ has a prime divisor $r>D/J^2$, with

~~~math
          r>B/J^{21},\qquad r\le L,\qquad h_i/r\le J^2 .
~~~

Here we used $W\ll J^6$. The prime $r$ is unique since $D>J^4$. By (5) there is at most one index for each pair $q,r$. By (3) both $q$ and $r$ exceed $W$, so $`qr\mid t_i`$. For the separate indices with $`h_i\le B/W^3`$, set $r=1$ and again $`qr\mid t_i`$.

## Summing over the two prime divisors

For a fixed finite union $E$ of intervals and points in $[0,1]$, and $1\le r\le L$, the number of primes $q$ with $qr/n\in E$ is

~~~math
                        (|E|+o(1))\frac{n}{r L}
~~~

uniformly in $r$, by the prime number theorem at the finitely many positive endpoints. We use $`|E|`$ for length. The weight of $r=1$ together with all the upper candidates for $r$ is

~~~math
      1+\sum_{B/J^{21}\lt r\le L,\ r\ {\rm prime}}\frac1r
                                    =(1+o(1))A(B).                   \tag{6}
~~~

Indeed partial summation of the prime number theorem from $Y$ to $Z$ gives $\ln(\ln Z/\ln Y)$ with error $o(1+\ln(\ln Z/\ln Y))$ for $Z\ge Y\to\infty$. Replacing $\ln B$ in $A(B)$ by $\ln B-21\ln J$ changes the answer by $O(1)$, and by $o(1)$ when $A(B)$ is bounded. The same asymptotic (6) holds for the lower candidates $`B<r\le L/4`$, with an empty sum allowed. Changing the upper endpoint from $L$ to $L/4$ costs $o(1)$.

For the upper bound we may therefore discard $`qr<\epsilon n`$ at cost at most $(\epsilon+o(1))A(B)n/L$. By the [comparison at the original prime](the-buchstab-factor-in-counting-slow-multipliers.md#the-upper-count), outside another $o(X/n^2)$ primes we have

~~~math
          D_{\beta_i}(qr/n)\le s+\xi,\qquad \beta_i=z_i^{qr}
~~~

for any fixed $`0<\xi\le s`$, since $`qr\mid t_i`$. All $`\beta_i`$ are on one line and those with $qr\ge\epsilon n$ belong to a fixed finite list. Sum over $q$ on the corresponding union of sublevel sets, then over $r$ by (6). Take the maximum over the finitely many lines in the list. Letting $\xi\downarrow0$ then $\epsilon\downarrow0$ proves the upper bound in (1).

## Realizing all the mixed products

Fix a line, a positive $\epsilon$ and the finite list of its units $\beta$ contributing to the sublevel sets $`D_\beta(\theta)\le s`$ on $[\epsilon,1]$. Write $E$ for the union there. Assume $`|E|>0`$. Take every pair $q,r$ with $q$ prime, $r=1$ or prime in $(B,L/4]$, and $qr/n\in E$. For each pair choose a unit $`\beta_{qr}`$ witnessing membership. Take a fixed field $F$ containing the finite list. By (6) the count of pairs is $`(|E|+o(1))A(B)n/L`$. We have $q\ge\epsilon n/L>L$. At a fixed $q$ the choice $r=1$ cannot coexist with another choice since $B>1/\epsilon$ eventually.

Take primes $p$ admitting a simultaneous reduction into the prime field. There are $`\gg_F X/n`$ choices. Omit pairs with $qr$ not coprime to $p-1$. As in the [Brun–Titchmarsh estimate for the first construction](the-buchstab-factor-in-counting-slow-multipliers.md#realizing-the-lower-count), the average number omitted on these primes is at most a constant times

~~~math
         \sum_{q,r}\frac1{q-1}
           +\sum_{q,r:\ r>1}\frac1{r-1}
                         \ll_\epsilon A(B)+\frac n{LB}
                         =o(A(B)n/L).
~~~

The first bound uses $q\ge\epsilon n/L$ and the second uses $O(n/(rL))$ choices at each $r$. Thus $`\gg_F X/n`$ primes retain all but $o(A(B)n/L)$ pairs. At each retained pair take the unique $`x_{qr}`$ satisfying $`x_{qr}^{qr}=\bar\beta_{qr}`$. Its log count is at most $ns$ by grouping the rows. As in the first construction, the graph is complete and excluding polynomially many primes suffices for the individual orders.

### A degree larger than the word length

Consider any coefficient vector before omissions, allowing zeros for omitted entries, with at least two nonzero entries and $`|c_{qr}|\le B`$. Let $v$ be the least common multiple of the $qr$ in its support and put

~~~math
                     \rho=\prod_{q,r}\beta_{qr}^{c_{qr}v/(qr)}
                              \in F
~~~

with the product over the support. In the unit lattice of $F$ modulo torsion, write the finitely many classes as nonzero integer multiples $`u_\beta`$ of a primitive vector on their line. Put $`e=\sum_{q,r}u_{\beta_{qr}}c_{qr}v/(qr)`$. If $w^v=\rho$, the relative norm shows $v\mid e[F(w):F]$, by taking the coordinate of that primitive vector in a basis. Here $w$ is a unit.

Every participating $q$ divides $[F(w):F]$. To see this take the product $`P_q`$ of the participating $r>1$ at this $q$, using one for an empty product. Modulo $q$ the integer $e$ is the following integer times the invertible factor $`v/(qP_q)`$,

~~~math
               b_q=\sum_r u_{\beta_{qr}}c_{qr}\frac{P_q}{r}.
~~~

For $r=1$ alone this is nonzero. Otherwise reducing modulo any participating $r$ proves it is nonzero, since $r>B$ and $r$ exceeds all the fixed absolute multipliers for large $n$. Moreover $`P_q\le\exp((1/4+o(1))L)`$ by the prime number theorem, so $`|b_q|\ll_F L^2 P_q<q`$ eventually. Thus $q\nmid e$ as asserted.

Two participating $q$ already give degree at least $(\epsilon n/L)^2>n$. With only one $q$ there are at least two different primes $`r_1,r_2`$ in use. Their respective terms are the only ones nonzero modulo those primes in $e$. The degree is therefore at least $`qr_1r_2\ge\epsilon n r_2>n`$ again.

### Excluding collisions after reduction

For sufficiently small $s$ every participating $qr\le sn/100$ by [the bound on admissible row parameters](the-buchstab-factor-in-counting-slow-multipliers.md#a-lower-bound-with-every-mixed-product-tested). Thus

~~~math
         \ln v\le (s/100+o(1))n,\qquad
         \ln\#\{\text{coefficient vectors}\}
                      \ll A(B)n\ln(2B+1)/L=o(n).
~~~

The log height $h(\rho)$ is $`O_F(n^2v)`$ with a constant depending on the fixed units. All roots of $`\prod_{\sigma:F\hookrightarrow\mathbb C}(Z^v-\sigma\rho)`$ have degree above $n$ by the preceding argument. Every mixed product solves this polynomial modulo $p$. For each fixed nonzero signed word of width at most $n$ the corresponding resultant is nonzero with log modulus $`O_F(n^3v)`$. Summing over the coefficient vectors costs at most $e^{sn/20}$ primes per word. The [prefix exclusion and binary collision average](the-buchstab-factor-in-counting-slow-multipliers.md#a-lower-bound-with-every-mixed-product-tested) now give test $G$ simultaneously outside $o(X/n)$ primes. There remain more than $\lceil X/n^2\rceil$ primes. Maximizing over lines and sending $\epsilon$ to zero proves the lower bound in (1).
