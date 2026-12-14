# Reading a degree cutoff from a determinant count

There is a degree generating function whose normalized limit equals the sum of the degrees of *all* exceptional polynomials. A proved upper bound of 50 for that limit, for example, would leave only degrees through 50 to check. A second test tolerates polynomial growth and still gives a uniform determinant margin. Both tests use the integer Gram determinants at the degree being counted.

## A limit that gives the last degree to check

The admissible inputs are monic irreducible reciprocal integer polynomials of even degree $d\ge8$, coefficients of magnitude at most $2^{d+1}$, constant coefficient one, and no root-of-unity quotient between distinct roots. [Determinant reduction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

For a monic polynomial $F$, let $\Delta_k(F)$ be the Gram determinant of the coefficient vectors of $F,XF,\ldots,X^{k-1}F$, and put $R_k(F)=\Delta_k(F)/\Delta_{k-1}(F)$, with $\Delta_0=1$. Its Mahler measure $M(F)$ is the product of $\max(1,|\alpha|)$ over its roots with multiplicity.

Fix a rational $T>1$. At counting degree $N$ take each listed $P$ of degree $d<N$ and form the squarefree degree-$`N`$ polynomial
```math
F_{P,N}(X)=(1+X^{N-d})P(X).
```
Count $P$ with weight $d$ when $R_{N^2}(F_{P,N})<T^2$. Write $w_N(T)$ for the sum of these weights and $W_T(z)=\sum_{N\ge1}w_N(T)z^N$. Then, with infinity allowed,
```math
\lim_{N\to\infty} w_N(T)
=\lim_{r\uparrow1}(1-r)W_T(r)
=\sum_{P:\,M(P)\lt T}\deg P.                                      \tag{1}
```
The sum is over the admissible list in all degrees. In particular, an upper bound $K$ on even the lower limit of $w_N(T)$ along any unbounded sequence gives the cutoff $D=\lfloor K\rfloor$. The same holds for an upper bound on the normalized series along any sequence $r\uparrow1$. Every listed $P$ of degree above $D$ then satisfies $R_{d^2}(P)\ge T^2$. Taking the minimum of $T^2$ and the finitely many ratios through $D$ gives a margin valid in every degree. The constant $K$ need not come with a rate of convergence or a starting index.

To prove (1), for every monic squarefree $F$ of degree $N$ use the coefficient-shift bound
```math
0\le\tfrac12\log R_{N^2}(F)-\log M(F)
\le \frac{(N-1)\log M(F)+(N/2)\log(N^2+N)}{N^2}.                \tag{2}
```
The upper bound follows by applying Hadamard's inequality to the Vandermonde columns of the $N$ distinct roots and using that the nonzero integral discriminant has magnitude at least one. The lower bound follows by minimizing the coefficient norm of a monic multiple and applying Jensen's inequality. These arguments apply to reducible squarefree inputs as well. [Full Gram and complementary-minor proof](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

The binomial has simple roots of unity and is coprime to $P$, so $M(F_{P,N})=M(P)$. If $M(P)\ge T$, the input contributes zero at every $N$. If $M(P)<T$, (2) puts it in the count at *every* sufficiently large $N$. For finitely many exceptional $P$, all their contributions therefore stabilize simultaneously. With infinitely many, any finite subsum is eventually a lower bound. This proves the ordinary limit. For each $r<1$ with $r\ge0$, the series converges by the subexponential count of bounded-measure polynomials, since every contributor has $M(P)<T$. Abel averaging gives the same limit, also for divergence to positive infinity by nonnegativity. [Bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## A polynomial upper bound would also suffice

Here the objects being counted are squarefree, monic, cyclotomic-free integer polynomials $G$ with $G(0)\ne0$. Let $a_n$ count those of degree $n\ge1$ passing the single integer comparison
```math
                  25\Delta_{n^2}(G)<36\Delta_{n^2-1}(G).
```
Put $A(z)=1+\sum_{n\ge1}a_nz^n$. At each degree the count is finite and computable because (2) bounds $M(G)$ by $6/5$ for passing inputs, hence each coefficient of index $i$ has magnitude at most $(6/5)\binom ni$. The same subexponential estimate gives convergence throughout the open unit disk.

Suppose there is an unbounded sequence of integers $N$ on which $\sum_{n\le N}a_n=O(N^B)$ for some explicit $B\ge0$. Set $k=\lfloor B\rfloor+1$. Then every admissible $P$ satisfies
```math
                      R_{d^2}(P)\ge (6/5)^{2/k}.                    \tag{3}
```
An upper bound $A(r)=O((1-r)^{-B})$ along any sequence of real $r\uparrow1$ gives the same conclusion. Either estimate proves a margin directly. If the count is restricted to $G$ for which every irreducible factor has stable degree above a specified $D$, (3) covers all admissible $d>D$, leaving a literal finite list through $D$. Here the stable degree of a root $\alpha$ is $\min_{j\ge1}[\mathbb Q(\alpha^j):\mathbb Q]$. It is computable by merging conjugates with a root-of-unity quotient, using the finite root-order tests in the admissible list.

For the proof, fix $P$ of degree $d$ with $M(P)^k<6/5$. For each $1\le j_1<\cdots<j_k$, take
```math
                     G(X)=\prod_{i=1}^k P(X^{j_i}).
```
Each factor is squarefree and has no root of unity. Two distinct substitutions are coprime. Indeed if $\gamma^i$ and $\gamma^j$ are both conjugates of a root of $P$, their houses are equal. The house is the maximum modulus of the conjugates, and the house of $\gamma^i$ is the $`i`$th power of the house of $\gamma$. This last house is greater than one, so $i=j$. Unique factorization now recovers the set of indices. Every product has measure $M(P)^k$. By (2) all these products pass the Gram comparison once their total degree is sufficiently large, uniformly in the indices. For the restricted test, every root $\gamma$ of a substituted factor satisfies $\gamma^j=\alpha$ for a conjugate of $P$. For each $m\ge1$ the field $\mathbb Q(\gamma^m)$ contains $\mathbb Q(\alpha^m)$, of degree $d$ by admissibility. At $m=j$ equality holds. Hence its stable degree is exactly $d$.

The degree series for these products is
```math
                 \frac{z^{dk(k+1)/2}}{\prod_{i=1}^k(1-z^{di})}.       \tag{4}
```
Subtract $1,2,\ldots,k$ from the increasing indices and take successive differences to obtain (4). Its cumulative coefficients grow at least as fast as $\binom{\lfloor N/(dk)\rfloor}{k}$, by choosing distinct indices from this range. Its order of growth on the positive radius is $(1-r)^{-k}$. Omitting the finitely many initial degrees affects neither conclusion. Since $k>B$, either proposed upper estimate excludes such a $P$. Inequality (2) now gives (3).

In particular, a proved rational expression for $A$ gives a finite numerical certificate by taking $B$ equal to its pole order at one, or zero when it is regular there. If a polynomial-coefficient linear differential equation is proved for $A$, the Pólya–Carlson theorem also gives rationality. Indeed an infinite series here has radius one by integrality and subexponential growth, and the differential equation allows continuation through every ordinary point on that circle. A polynomial series is already rational. No such identity or polynomial upper bound is established for the full count. [Pólya–Carlson theorem and proof](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

One can read an effective $B$ from the differential equation itself. Write it as $\sum_i p_i(z)A^{(i)}(z)=0$, omitting zero coefficients. Write $p_i(1-u)=b_i u^{v_i}+O(u^{v_i+1})$ and set $v=\min_i(v_i-i)$. If $A$ has pole order $h>0$ at one, comparison of the lowest Laurent coefficients gives
```math
             \sum_{v_i-i=v} b_i\,h(h+1)\cdots(h+i-1)=0,
```
with empty product one. This polynomial in $h$ is nonzero because its terms have distinct degrees. Take $B$ to be its largest positive integer root, or zero if there is none. This supplies the exponent in (3) by a finite calculation from a proved equation.

There is an exact-degree version that works on any prescribed unbounded sequence, such as the powers of two. At degree $N$ count squarefree passing polynomials whose full cyclotomic part is either one or a single $1+X^m$ for some $m\ge1$. Apply any stable-degree restriction only to their noncyclotomic factors. A bound $O(N^B)$ on that sequence gives precisely (3). For each product $G$ in (4) of degree $h<N$, append $1+X^{N-h}$. For $h=N$ use $G$ itself. Removing the cyclotomic factors recovers $G$, and (2) at the common degree $N$ makes all these inputs pass simultaneously for sufficiently large $N$. Thus one hypothetical $P$ forces at least $\binom{\lfloor N/(dk)\rfloor}{k}$ passing inputs at every such $N$. This avoids summing all preceding counts or estimating the number of general cyclotomic products.

## An exact evaluation on an infinite family

Take the distinct noncyclotomic irreducible factors $P$ of $`X^sQ\pm Q^*`$ for all shifts $s\ge3$ and all Pisot minimal polynomials $Q$, with $`Q^*(X)=X^{\deg Q}Q(1/X)`$. At $T=6/5$ the right side of (1) is exactly $10+18=28$ for this family. The largest exceptional degree is 18. The exhaustive result through $61/50$ gives five candidates, each with exactly one positive exterior root. Sturm counts on $[1,6/5]$ select just the degree-ten Lehmer polynomial $L$ and the degree-18 polynomial $S$ with exterior root $1.188368\ldots$. [Exhaustive family and the two polynomials](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

In fact $w_N(6/5)=28$ for every $N\ge1024$ in this family. Sturm's theorem places both exterior roots below $119/100$. For either source the error on the right of (2) is less than $(\log N+1)/N$, which decreases for $N>1$. At 1024 it is less than $8/1024<1/120\le\log(120/119)$. Thus the two padded inputs already pass and the others are excluded by the lower bound in (2).

There is also an exact rational answer to the unpadded Gram count restricted to the individual substitutions $P(X^j)$ of members of this family, $j\ge1$. It is
```math
                         \frac{z^{20}}{1-z^{10}}+
                         \frac{z^{54}}{1-z^{18}}.                     \tag{5}
```
Indeed all sources of measure at least $6/5$ are excluded for every $j$. For a remaining source of degree $d$, group the Gram columns by exponent modulo $j$. At $n=dj$ and shift count $n^2$, this gives $j$ blocks of size $jd^2$. Removing the last shift shortens one block by one, hence $R_{n^2}(P(X^j))=R_{jd^2}(P)$. These ratios decrease in the shift count. The first passing indices are $j=2$ for $L$ and $j=3$ for $S$. Both base polynomials have a nonzero linear term, so the smallest positive exponent in a substitution recovers $j$ and the two sources give disjoint sets. In particular at $j=1$ every original source has $R_{d^2}>36/25$, including both sources with measure below $6/5$. Formula (5) counts distinct substitutions. The verifier checks the two Sturm survivors and the signs of the five threshold comparisons by exact integer minors. [PARI/GP verifier](verify_pisot_shift_minimum.gp) · [Companion-matrix formula for the minors](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

For the unrestricted list the missing estimate is a finite upper bound for the normalized limit in (1) at some $T>1$, or the weaker polynomial estimate leading to (3). The first gives a last degree at its stated threshold. The second can give a smaller uniform margin even if there are infinitely many exceptions at that threshold.
