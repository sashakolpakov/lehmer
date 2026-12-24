# Three and four multipliers at the cube root cutoff

## The change between three and four tests

Use the [connected lists of slow multipliers](the-buchstab-factor-in-counting-slow-multipliers.md#a-test-with-only-two-indices). Explicitly, fix a sufficiently small constant $s>0$ and an $n$-bit prime $p$. Require each $`x_i`$ to have order at least $n$ and at most $e^{sn}$ distinct subset sums of $`1,x_i,\ldots,x_i^{n-1}`$. Join $i,j$ if $`x_i^u=x_j^v`$ for some $`1\le |u|,|v|\le n^8`$, and require a connected graph.

For an integer $l\ge2$ impose just the following order test on products,

~~~math
        \mathop{\rm ord}_p\left(\prod_i x_i^{c_i}\right)\ge n
        \qquad\left(
        \begin{array}{l}
           c_i\in\mathbb Z,\quad |c_i|\le B,
           \\ 2\le\#\{i:c_i\ne0\}\le l
        \end{array}\right).
~~~

Maximize the list size at each prime, allowing zero. Write $`R^{(l)}_{n,B}(s)`$ for the $\lceil2^n/n^2\rceil$-th largest maximum among these primes, padding with zeros. Write $R^{(\infty)}$ when there is no upper limit on the number of nonzero entries.

**Theorem.** At $B=\lfloor n^{1/3}\rfloor$, with $\lambda(s)$ defined by the [same length formula](the-buchstab-factor-in-counting-slow-multipliers.md#the-constant-and-the-open-question),

~~~math
 \boxed{\displaystyle
   \lim_{n\to\infty}\frac{\ln n}n R^{(l)}_{n,B}(s)
     =
      \begin{cases}
          (1+\ln 2)\lambda(s), & l=2,3,
          \\ \lambda(s), & 4\le l\le\infty .
      \end{cases}}                                                   \tag{1}
~~~

The same holds at $B=\lfloor n^a\rfloor$ for fixed $1/3\le a\le1/2$, with $1+\ln(1/a-1)$ in place of $1+\ln 2$. More generally the [Buchstab formula (2)](the-buchstab-factor-in-counting-slow-multipliers.md#a-test-with-only-two-indices) still holds for triples whenever $B=o(n)$ and $\ln B/\sqrt{\ln n}\to\infty$.

In particular the conjecture is equivalent to **equality of the limits for three and four at the cube root**. The equality of the pair and triple limits alone is unconditional. The extra term for triples comes from products of two distinct primes. The four-index test detects rectangles in the graph of these products.

## Triples leave the pair count unchanged

We only have to give the lower construction, since pairs already give the upper bound. Fix $\epsilon>0$. In the [construction for pairs](the-buchstab-factor-in-counting-slow-multipliers.md#realizing-the-lower-count) the indices are distinct squarefree $r\in[\epsilon n,n]$ whose prime divisors all exceed $B$. Each generator satisfies $`x_r^r=\bar\beta_r`$ with $`\beta_r`$ from a fixed finite list of units on one line. In particular their classes modulo torsion are fixed nonzero integer multiples of one class. All the reductions use a single place.

We will arrange that among every three indices at least one prime divides just one of them. Suppose there is no such prime for three distinct indices. By squarefreeness we have

~~~math
                 r_1=wab,\qquad r_2=wac,\qquad r_3=wbc ,
~~~

where $w$ is the common gcd and $a,b,c$ are pairwise coprime and prime to $w$. The ratios among $a,b,c$ are between $\epsilon$ and $1/\epsilon$. None is one for large $n$, since otherwise all would be one by the restriction on prime divisors. In particular $a,b>B$ and both are at most $\sqrt{n/(\epsilon w)}$.

Remove all candidate indices of the form $wab$ with those restrictions. For each $w$, the number of choices of $a,b$ is $`O_\epsilon(n/(w\ln^2 B))`$ by the [upper bound for rough integers](https://arxiv.org/pdf/2306.03347#page=2), applied when the upper endpoint is at least $B$. The sum of $1/w$ over eligible $w\le n$ is $O(\ln n/\ln B)$ by partial summation of the same bound, including the term $w=1$. Hence we remove at most

~~~math
               O_\epsilon\left(\frac{n\ln n}{\ln^3 B}\right)
                              =o(n/\ln B).
~~~

Consider a remaining triple and $`1\le |c_i|\le B`$. If its product has order $`h<n`$, raising the equation to the power $`v=r_1r_2r_3`$ gives

~~~math
                         \prod_{i=1}^3\bar\beta_{r_i}^{h c_i v/r_i}=1 .
~~~

This equation fails in characteristic zero. Pass to classes modulo torsion, cancel $h$, and take a prime dividing exactly one index. It divides the coefficients of the other two terms and cannot divide that term since it exceeds $B$ and all the fixed multipliers of the common class. The nonzero difference from one has log absolute norm $O(n^4)$ in a fixed field, with constant depending only on the fixed units. Excluding the prime divisors over polynomially many choices of the indices, exponents and $h$ costs polynomially many primes, negligible against the $\gg 2^n/n$ available. Thus the lower bound still holds for triples.

## Four indices exclude the extra term

Take $B=\lfloor n^a\rfloor$ with $1/3\le a\le1/2$. Use the [reduction (9)–(11)](the-buchstab-factor-in-counting-slow-multipliers.md#why-small-prime-factors-disappear) and [prime exclusions](the-buchstab-factor-in-counting-slow-multipliers.md#the-upper-count) for the pair upper bound. After discarding at most $(\epsilon+o(1))n\omega(\ln n/\ln B)/\ln B$ indices we have distinct integers $`r_i\in[\epsilon n,n]`$ with every prime factor greater than $y=B/(\ln B)^4$. Each $`x_i^{r_i}`$ is the reduction of a unit $`\beta_i`$ on the common line, with

~~~math
                    D_{\beta_i}(r_i/n)\le s+\xi
                     \qquad (0<\xi\le s).
~~~

There are only finitely many such units for fixed $\epsilon,s$, and by [the degree bound (4)](the-buchstab-factor-in-counting-slow-multipliers.md#the-constant-and-the-open-question) all $`r_i\le n/10`$ for small $s$. All the units are reduced at the same place.

We can discard all $`r_i`$ with a prime factor in $(y,B]$ at cost $o(n/\ln n)$. Indeed (12) of the same proof counts the integers through $n$ with no prime factors up to $y$ or up to $B$ with the same leading term. Squares of primes above $B$ cost $O(n/B)$ as well. Since $(B+1)^3>n$, the remaining integers are primes or products of two distinct primes.

We may suppose each remaining $`r_i`$ is coprime to $p-1$. Outside $o(2^n/n^2)$ exceptional primes there are fewer than $\lceil n^{1/6}\rceil$ prime divisors of $p-1$ in $(B,n]$. Indeed the count of exceptional primes is at most $2^n(1+\ln n)^j/j!$ for $j=\lceil n^{1/6}\rceil$ by counting multiples of products of $j$ distinct primes. Thus the cost in indices is at most $j n/B=o(n/\ln n)$.

### A rectangle gives a relation

For each fixed value of $`\beta_i`$ form a bipartite graph with an edge $(u,v)$ for each remaining $`r_i=uv`$ with primes $`u<v`$. The left vertices are at most $\sqrt n$ and the right vertices at most $n/(B+1)\le n^{2/3}$. Suppose a rectangle has all four edges $`r_{ij}=u_i v_j`$, $i,j=1,2$, and put $`V=u_1u_2v_1v_2`$. Consider the integer sums

~~~math
               \sum_{i,j=1}^2 c_{ij}\frac{V}{r_{ij}},
                      \qquad 0\le c_{ij}\le B .
~~~

Each $`V/r_{ij}`$ is the opposite edge and is at most $n/10$. Hence there are at most $1+4Bn/10$ possible sums. But there are $(B+1)^4>(B+1)n$ coefficient choices, **including at the cube root cutoff**. Subtraction gives a nonzero relation with coefficients in $[-B,B]$ supported on at least two edges since each summand has a positive weight.

Let $z$ be the product of the four corresponding multipliers to the signed exponents in this relation. All four edges carry the same $\beta$, so $z^V=1$. Since $V$ is coprime to $p-1$, we get $z=1$, contradicting the order test.

If the two vertex counts are $A,C$ and the edge count is $E$, absence of rectangles gives $`\sum_v\binom{\deg v}2\le\binom A2`$ over the right vertices. By Cauchy–Schwarz $E^2\le C(E+A^2)$, so $E\le C+A\sqrt C=O(n^{5/6})$. Summing over the fixed finite list of units still gives $o(n/\ln n)$. Only prime indices remain at leading order. Applying the prime number theorem on the finite unions of intervals as in the pair upper bound and letting $\xi,\epsilon$ decrease to zero gives the second upper bound in (1).

## An order bound for all products at once

Use the [lower construction with prime indices](the-buchstab-factor-in-counting-slow-multipliers.md#a-lower-bound-with-every-mixed-product-tested). It shows that for any fixed nonzero signed word of length at most $n$, the number of primes at which it vanishes at **any** mixed product is at most $e^{sn/20}$, including all choices of the exponent vector. Apply this to $T^h-1$ for each $`1\le h<n`$. This excludes at most $ne^{sn/20}=o(2^n/n)$ primes and gives order at least $n$ for every mixed product. This proves the lower bound even for $l=\infty$ and finishes (1).
