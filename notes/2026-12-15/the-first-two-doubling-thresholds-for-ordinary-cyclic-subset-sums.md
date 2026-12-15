# The first two growth rates under a bound on the sumset ratio

Fix an integer $s\ge2$. At an odd prime $p$, let $n=\lceil\log_2 p\rceil$ and let $A_x$ consist of the distinct binary sums of the first $n$ powers of $x$. Define

~~~math
  G_s(K)=\liminf_{p\to\infty}
  \min_{\substack{x\in\mathbb F_p^\times,\ \mathrm{ord}_p(x)\ge n
                   \\ |sA_x|\le K|A_x|}}
           \frac{\log |A_x|}{n} \qquad (K\ge1).
~~~

The minimum is always over a nonempty set. Indeed $x=2$ covers the whole field with binary digits, and $2^{\mathrm{ord}_p(2)}\ge p+1$. Write $\phi=(1+\sqrt5)/2$. Then

~~~math
 G_s(K)=
 \begin{cases}
    \log2, &1\le K\lt s^2,
    \\ \log\phi,&s^2\le K\lt s^3.
 \end{cases}                                                         \tag{1}
~~~

In particular for ordinary doubling the limiting minimum drops from $\log 2$ to $\log\phi$ **at a doubling ratio of four**. This exact result permits the multiplier and prime to vary together. For each fixed $K<s^2$ there is a $c(s,K)>0$ for which every sufficiently large eligible mark has $|A_x|\ge c(s,K)p$ as soon as $|sA_x|\le K|A_x|$. For fixed $s^2\le K<s^3$, the same conclusion holds except at roots of $X^2-X-1$ or $X^2+X-1$. At these roots the exact count is $F_{n+3}-1$, as shown below. [Positive density or a finite list, equation (10)](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md#positive-density-or-one-of-finitely-many-algebraic-sources)

The finite-degree theorem for a bounded ratio gives the lower bounds. For any fixed $1<T<2$, a sequence satisfying $|A_x|<T^n$ and $|sA_x|\le K|A_x|$ at unbounded primes would give a nontorsion algebraic unit of degree $d\le\lfloor\log_s K\rfloor$ and measure strictly below $T$. In brief, the small doubling and $T<2$ make a sufficiently large fixed power of $p$ in the digit cap miss a residue. This lifts the ordinary and $s$-digit sets to one fixed unit on a subsequence. Its binary exponential rate equals its log measure, by filling a native coefficient box with a fixed larger alphabet and applying Plünnecke's inequality. Each disjoint block of $d$ powers is a lattice basis, so the native sets eventually require arbitrarily many parallel hyperplanes to cover them. The discrete Brunn–Minkowski theorem then gives a lower limit of $s^d$ for their observed ratio. [Finite-degree theorem and its hypotheses](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md) · [Van Hintum, Keevash and Tiba, Theorem 1.2](https://arxiv.org/abs/2306.13225)

For $K<s^2$ the cutoff is at most one, and the only rational units are torsion. The lower rate is at least $\log T$ for every $T<2$. For $K<s^3$ the cutoff is at most two. A quadratic unit has minimal polynomial $X^2-tX+u$ with $u=\pm1$. At $u=1$, nonreal conjugates have measure one, and a nontorsion real pair has $|t|\ge3$ and measure at least $(3+\sqrt5)/2$. At $u=-1$, a nontorsion unit has $|t|\ge1$ and its measure is at least $\phi$. Taking $T=\phi$ gives $|A_x|\ge\phi^n$ for every sufficiently large eligible prime and multiplier in this range.

## A cyclic example that reaches the second rate already at the boundary

Let $F_0=0,F_1=1$ and $F_{j+2}=F_{j+1}+F_j$. For $k\ge1$ let $a_n(k)$ be the number of native sums of $1,\phi,\ldots,\phi^{n-1}$ with digits $0,\ldots,k$. At every width,

~~~math
 a_n(k)=1+kn+k^2\sum_{j=1}^{n-1}(n-j)F_j
       =1+kn+k^2(F_{n+3}-n-2).                                     \tag{2}
~~~

In the integral basis $1,\phi$, the coordinate vectors $v_i$ of $\phi^i$ satisfy $v_0=(1,0)$, $v_1=(0,1)$ and $v_{i+2}=v_{i+1}+v_i$. Each is primitive, since consecutive vectors have determinant $\pm1$. In fact $|\det(v_i,v_j)|=F_{j-i}$ when $j>i$, by the same recurrence or by applying the unimodular multiplication matrix to both vectors.

We prove the digit sums fill every integer point in $Z_n(k)=\sum_{i<n}[0,k]v_i$. This holds at $n=1$. Project $Z_n(k)$ along the next direction by $z\mapsto\det(v_n,z)$. On lattice points this is an integer coordinate; every integer fiber is a translate of $\mathbb Z v_n$. On the old digit sums the projected weights have absolute values $F_1,F_2,\ldots,F_n$. The signs only translate the set of projected sums. These digits attain every integer in their projected interval, since $F_1=1$ and $F_j\le1+\sum_{i<j}F_i$. Thus each integral fiber meeting $Z_n(k)$ already contains a lattice point of it. Within that fiber the old points are consecutive by the induction hypothesis. Adding $0,v_n,\ldots,kv_n$ fills the extended fiber and adds exactly $k$ lattice points there. There are $1+k\sum_{j=1}^n F_j$ such fibers. Starting with $a_1(k)=1+k$ gives the first equality in (2). Summing the Fibonacci recurrence gives the second.

It follows that $a_n(1)=F_{n+3}-1$ and, for every $s\ge2$,

~~~math
      s^2 a_n(1)-a_n(s)=(s^2-1)+(s^2-s)n>0.
~~~

For fixed $s$, these counts transfer simultaneously to **every** sufficiently large prime with $x^2-x-1=0\pmod p$. Indeed any nonzero native difference at cap $s$ has absolute norm at most $(sn)^2\phi^{n-1}<p$. There are a positive density of split primes, and those with a reduction of order less than $n$ have density zero by the product of the norms of $\phi^i-1$ through $i=O(\log p)$ in a dyadic interval. Along the remaining primes $|sA_x|/|A_x|<s^2$ approaches $s^2$ and $(\log |A_x|)/n\to\log\phi$. At any fixed $K<s^2$ this sequence eventually exceeds the cutoff; at $K=s^2$ all its sufficiently large members pass. This proves the upper bounds in (1), using $|A_x|\le2^n$ for the first range.

Replacing $x$ by $-x$ translates each set of endpoints. Complement the digits at the odd positions to obtain the translation at every cap. The formulas therefore hold at the roots of $X^2+X-1$ as well. Both polynomials occur at infinitely many eligible primes because the low-order norm argument applies to their four algebraic roots.

## The exact degree and width generating functions

Count a monic irreducible integer polynomial $P$ once if there is a sequence of primes tending to infinity with roots $x$ of $P$ satisfying the order condition, $|sA_x|\le K|A_x|$, and $|A_x|/p\to0$. The degree generating function of these sources is

~~~math
 \sum_{P} z^{\deg P}=
 \begin{cases}
  0,&1\le K\lt s^2,
  \\ 2z^2,&s^2\le K\lt s^3.
 \end{cases}
~~~

Indeed the finite-degree theorem forces some member of its fixed catalogue to occur on infinitely many of the same primes. Distinct monic irreducible polynomials have a nonzero integer resultant, so can share a modular root at only finitely many primes. Thus the polynomials counted here are precisely the ones just classified. At higher fixed $K$ the same argument cuts off the degree of this series at $\lfloor\log_s K\rfloor$. Testing the finite coefficient boxes suffices for the lower bound in equation (8) of the finite-degree theorem. Whether every member of a general box occurs as a sparse source is a separate question.

For the two quadratic sources, (2) gives a rational generating function in the word width. Set $a_0(s)=1$. Then

~~~math
 \sum_{n\ge0} a_n(s)z^n =
 \frac{s^2}{(1-z)(1-z-z^2)}
 -\frac{s^2-1}{1-z}
 -\frac{(s^2-s)z}{(1-z)^2}.
~~~

The simple pole at $1/\phi$ gives $a_n(s)\sim s^2\phi^{n+3}/\sqrt5$ for fixed $s$. The linear term of (2) fixes the side from which the ratio approaches $s^2$ and hence decides inclusion at the boundary.

## An effective degree cutoff at the single determinant width

There is also a finite test entirely over the integers. For each candidate monic polynomial $P$ of degree $d$ in the determinant reduction, let $A$ consist of the residues of the binary polynomials of width $n=d^2$ in $\mathbb Z[X]/(P)$. For any fixed $s\ge2$ and $K\ge1$, the condition $|sA|\le K|A|$ implies

~~~math
                   d\le\left\lfloor\frac{\log K}{\log((s+1)/2)}\right\rfloor .
~~~

To see this for any width $n\ge d$, use the first $d$ powers as the integral basis. For each $e$ in the $d$-dimensional cube of residues modulo $s$, fix digit $e_i$ at the basis sites where $e_i$ is nonzero, and allow digits zero and $s$ at all other sites. Distinct $e$ give disjoint parts of $sA$ modulo the lattice multiplied by $s$. Deleting $j$ basis sites from a binary sum leaves at least $2^{-j}|A|$ partial sums, since each yields at most $2^j$ full endpoints when the deleted bits are restored. Summing over $e$ gives $|sA|\ge |A|(1+(s-1)/2)^d$.

Thus the original finite coefficient boxes through this displayed degree bound suffice for the whole class at this single width. The sharper exponent $\lfloor\log_s K\rfloor$ above concerns sparse reductions at arbitrarily large primes. Neither cutoff bounds an unrestricted ratio $K$. [Polynomial boxes and determinant index](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## The least binary rate when the observed cap varies in the cubic range

For $s^3<K<s^4$, consider all sequences of eligible multipliers at primes tending to infinity with positive integer caps $t$ satisfying $|stA|\le K|tA|$ and $|tA|/p\to0$. The minimum possible lower limit of $n^{-1}\log |A|$ over these sequences is exactly $\log \rho$, where $\rho$ is the real root of $X^3-X-1$. Here $A$ still uses only binary digits. The cap $t$ enters just in the sparsity and ratio tests. [The finite cubic catalogue and its realization at growing caps](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md#a-degree-cutoff-at-any-sparse-digit-scale)

Indeed take a subsequence approaching the lower limit. Further extraction from the finite catalogue gives exact binary lifting to a quadratic or cubic unit. Sign and inversion preserve the size of each digit support by complementing odd sites or reversing the word and multiplying by a nonzero scalar. Thus the relevant sources have a real root $1<\beta<2$ with all other conjugates of modulus less than one. The quadratic choice is $\phi$. Among the four normalized cubics the least such $\beta$ is $\rho$. Substituting $\rho^3=\rho+1$ gives the strictly negative values $-\rho^2$, $\rho-\rho^2$ and $2\rho(1-\rho)$ for the other three cubics, each of which has just one real root. Also $\rho<\phi$.

For any $1<\beta<2$, the real binary endpoints on the first $n$ powers, each extended to the right by one, cover the interval from zero to $L_n=1+\sum_{i<n}\beta^i$. Induct from $n=0$ by adjoining the previous interval translated by $\beta^n$, using $L_n\ge\beta^n$. Thus the number of native endpoints is at least $\beta^n$. For the fixed source $\rho$ the upper bound $(1+2n)^3\rho^{n-1}$ follows by the embedding norm bound, since its measure is $\rho$. Its split-prime reductions at $t=n$ have vanishing density and limiting cap ratio $s^3<K$, by the finite catalogue theorem. This attains the claimed minimum. At ordinary doubling this conclusion applies on the open interval $8<K<16$ when the sparse cap may vary.
