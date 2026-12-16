# Ordinary binary growth from a one-sided average of powers

For a prime $p$ and $x\in\mathbb F_p^\times$ put $n=\lceil\log_2p\rceil$. Let $Y_m(x)$ count sums of subsets of $1,x,\ldots,x^{m-1}$ and put $g=\ln Y_n(x)/n$. Consider a congruence
~~~math
                   b=\sum_{i=1}^k c_i x^{e_i},\qquad
       1\le e_1<\cdots<e_k\le V,\qquad \sum_i |c_i|\le b.              \tag{1}
~~~
The coefficients $b>0,c_i\ne0$ are integers. Normalize their common gcd to one before testing (1). The nondegeneracy condition is that either $\sum|c_i|<b$ or $x^{e_i}\ne\operatorname{sgn}(c_i)$ for at least one $i$. The same results hold with all exponents negative, since reversal identifies the binary counts at $x$ and $x^{-1}$. Multiplying by any power permits an arbitrary common shift in (1).

**At every prime**, a nondegenerate equation (1) makes all $2^m$ binary words distinct whenever
~~~math
                     V\ln m+(m-1)\ln b<\ln p.                           \tag{2}
~~~
For fixed $b\ge2$ and $V=o(n/\ln n)$ this gives $Y_n(x)\ge p^{\ln2/\ln b-o(1)}$. In particular any nondegenerate midpoint equation $2=x^a+x^b$ with positive $a,b=o(n/\ln n)$ gives $p^{1-o(1)}$ distinct ordinary sums at the original width. These conclusions hold without an order condition.

At order at least $n$, the conclusion $Y_n(x)>e^{n/55}$ holds at **every** prime under the larger joint range
~~~math
          \frac{\ln(2b)}{12}+\frac{3V}{160\ln p}\le1.                   \tag{3}
~~~
This holds, for example, for $b\le1000$ and $V\le13n$ at all sufficiently large primes. More generally a uniform positive rate suffices for any fixed $b$ and $V=O(n)$; a quantitative version below also applies to systems with arbitrarily many rows. Earlier estimates for averages with exponents on either side of the target impose a short input interval. Here all the exponents lie on one side and can be arbitrarily far apart within the displayed ranges. [Rational convex combinations of short blocks](../2026-12-15/rational-convex-combinations-of-short-power-blocks-at-slow-multipliers.md)

## The integer that detects a repeated word

The nonzero polynomial $R(T)=b-\sum c_iT^{e_i}$ has no roots in the open unit disk by the strict triangle inequality there. A nontorsion algebraic unit has at least one conjugate in that disk by the product formula and Kronecker's theorem. Thus every root of $R$ that is a unit is a root of unity. At a torsion root $\zeta$, equality forces $\sum|c_i|=b$ and $\zeta^{e_i}=\operatorname{sgn}(c_i)$ at each occupied index. If $\Phi_s$ is its minimal polynomial, it divides every $T^{e_i}-\operatorname{sgn}(c_i)$ in $\mathbb Z[T]$. This last divisibility also holds after reduction at primes dividing $s$.

Remove all cyclotomic factors from the primitive $R$ to obtain $R_0\in\mathbb Z[T]$ up to sign. At a nondegenerate solution $R_0(x)=0\bmod p$. The Mahler measure is $M(R_0)=M(R)=b$, by the constant-coefficient formula with no roots inside the disk. Every nonzero difference $W$ of two length-$m$ words, trimmed of an initial monomial, has leading and constant coefficients of magnitude one. Thus its roots are algebraic units. It follows that $\mathrm{Res}(R_0,W)$ is a nonzero integer. If $W(x)=0$ then $p$ divides it. Its size satisfies
~~~math
  \ln|\mathrm{Res}(R_0,W)|\le(\deg R_0)\ln\|W\|_1+(\deg W)\ln M(R_0)
                             \le V\ln m+(m-1)\ln b .
~~~
This follows from the resultant product over the roots of $R_0$, including its leading coefficient. Congruence divisibility holds even at a prime where a leading coefficient vanishes, by the integral Bézout identity for the resultant. This proves (2).

To see (3), at any eligible mark with $g\le1/55$ there is a monic irreducible nontorsion unit polynomial $P$ that vanishes at $x$, with degree $d\le(\ln p)/12$ and $H=\ln M(P)<3/160$. A root $\alpha$ of $P$ satisfies $R(\alpha)\ne0$ by the contracting conjugate. Hence $p$ divides the nonzero norm of $R(\alpha)$ and
~~~math
                         \ln p\le d\ln(2b)+VH .
~~~
This contradicts (3). For this argument the nondegeneracy assumption can even be omitted because it uses the nontorsion polynomial at an eligible slow mark. [Fixed-scale lift and constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Near-maximal support simultaneously throughout a collection of witnesses

Fix a dyad $X<p\le2X$ with $X$ a power of two. Prescribe a collection of $N$ primitive polynomials of type (1), each of span at most $V$ with $b\le B$. For the odd primes in the dyad the natural length $n$ is constant. For any common length $1\le m\le n$, let $C_m(x)$ be the probability of equality between two independent fair binary words evaluated at $x$. At any prime admitting a nondegenerate solution of a listed equation, set $E_p$ equal to the largest $C_m(x)-2^{-m}$ over all such solutions, putting $E_p=0$ at the other primes. Then
~~~math
   \sum_{X<p\le2X}E_p\ \le\
           N\,\frac{V\ln m+(m-1)\ln B}{\ln X}.                         \tag{4}
~~~
Indeed the excess over $2^{-m}$ counts collisions of distinct words. For each fixed pair of distinct words and each listed polynomial any collision at one of its nondegenerate roots puts $p$ among the divisors of the same nonzero resultant from (2). This costs at most the displayed logarithmic quotient per witness before averaging over the sampled words. Summing a union bound over witnesses proves (4).

In particular take $m=n$. For fixed $0<\delta<1$, every nondegenerate solution has $Y_n(x)>p^\delta$ outside at most
~~~math
             O_\delta\!\left(X^\delta N
                    \frac{V\ln n+n\ln B}{\ln X}\right)
~~~
primes in the dyad. Indeed $Y_n\le p^\delta$ implies $C_n\ge p^{-\delta}$ by Cauchy–Schwarz, and $2^{-n}$ is negligible compared with this threshold. At any prefix $m=\lfloor\kappa n\rfloor$, $0<\kappa<1$, (4) also gives $Y_m\ge(1-o(1))2^m$ outside $X^{\kappa+o(1)}$ primes if $N(1+V+\ln B)=X^{o(1)}$. Apply Markov's inequality with excess threshold $2^{-m}/\ln X$ and then Cauchy–Schwarz. The same relative estimate holds at every earlier prefix because appending the same suffix to two words gives $2^{m'}C_{m'}-1\le2^m C_m-1$ for $m'\le m$.

For fixed $k$, coefficients bounded by a prescribed $p^{o(1)}$, and $V\le p^\theta$ for fixed $\theta\ge0$, the exceptional count for $Y_n>p^\delta$ is at most $X^{\delta+(k+1)\theta+o(1)}$. There are at most $X^{k\theta+o(1)}$ possible witnesses (including the choices of $b$), and the remaining $X^\theta$ comes from their degrees. For prescribed subpower exponents and coefficients the bound is $X^{\delta+o(1)}$. This also yields $Y_n>p^{1-\eta}$ for each fixed $\eta>0$ on a density-one set of primes. A dense family gives another example. Take all nonempty unsigned masks in $[1,\lfloor\gamma\log_2 X\rfloor]$ with $b$ the number of sites, for fixed $\gamma>0$. Then the exceptional count is $X^{\delta+\gamma+o(1)}$ for all their nondegenerate mean relations. The number of selected sites can grow proportionally to $n$.

## Systems with many independent fixed vectors

Take an $s$ by $s$ polynomial matrix
~~~math
         C_{ij}(T)=b_i\mathbf1_{i=j}-\sum_{e=1}^{V_i}c_{ije}T^e,
         \qquad b_i\in\mathbb Z_{>0},\qquad
                       \sum_{j,e}|c_{ije}|\le b_i .
~~~
The matrix has integer coefficients. Let $q$ be the dimension of the kernel of $C(x)$ over $\mathbb F_p$. Assume $q>0$ and put $V_*=\sum_i V_i/q$ and $B_*=\sum_i\ln(2b_i)/q$.

At a slow eligible mark with the fixed-scale lift just used, the following bound holds independently of $s$:
~~~math
                         \ln p\le d B_*+H V_* .                         \tag{5}
~~~
Indeed choose a contracting embedding of the unit $\alpha$. The absolute row sums of the nonconstant part divided by $b_i$ are strictly below one there. A coordinate of maximal modulus rules out a nonzero kernel vector. Hence $\det C(\alpha)\ne0$. Acting on the free abelian group $\mathbb Z[\alpha]^s$, the matrix $C(\alpha)$ has integer determinant $N_{\mathbb Q(\alpha)/\mathbb Q}(\det C(\alpha))$. The evaluation $\alpha\mapsto x$ induces a surjection of its cokernel onto the cokernel of $C(x)$, which has $p^q$ elements. The absolute integer determinant is therefore at least $p^q$. At each complex embedding Hadamard's inequality bounds the determinant by the product over rows of $2b_i\max(1,|\sigma\alpha|)^{V_i}$. This proves (5). In particular (3) with $\ln(2b)$ and $V$ replaced by $B_*$ and $V_*$ gives the same strict growth whenever $V_*>0$. If $V_*=0$, only a diagonal matrix is possible and the determinant divisibility itself rules out $dB_*<\ln p$.

The same estimate covers integer Laurent exponents that go backwards on individual edges. Suppose every directed cycle of the finite graph of nonzero terms has strictly positive sum of exponents, counting parallel terms separately. There exist real numbers $u_i$ so that $e'=e+u_i-u_j>0$ on every edge from $i$ to $j$. To see this, choose $a>0$ less than the minimum mean displacement over the simple directed cycles (any positive $a$ works in an acyclic graph). Assign edge length $e-a$ and introduce a source with zero-length edges to all vertices. Shortest-path distances $u_j$ are finite because there is no negative cycle, and $u_j\le u_i+e-a$. Set $V_i$ to the largest shifted exponent in row $i$, or zero in an empty row. At every embedding of absolute value $r=|\sigma\alpha|$, conjugating the evaluated matrix by the real diagonal with entries $r^{u_i}$ on the left and its inverse on the right leaves the determinant fixed and makes all term magnitudes equal to $|c_{ije}|r^{e'}$. Thus the same contracting-embedding and row bounds prove (5). The original Laurent entries are in $\mathbb Z[\alpha]$ because $\alpha$ is a unit with monic minimal polynomial and constant term of magnitude one. The cokernel argument is unchanged. One may reverse all exponents for negative cycle displacements.

For a sequence of eligible marks with $g\to0$, (5) for the varying-scale lift implies
~~~math
      \max\!\left\{\frac{gV_*}{n},\frac{g B_*}{\ln(1/g)}\right\}
                               \ge\ln2-o(1).                            \tag{6}
~~~
In fact the proof of (5) holds for every marked nontorsion unit factor. There is such a factor satisfying $H+(d/n)(\ln(1/g)-\ln\ln(1/g)-O(1))\le g+O(g^2)$. Apply this inequality to bound $(d B_*+H V_*)/n$ by $(g+O(g^2))$ times the larger of $V_*/n$ and $B_*/(\ln(1/g)-\ln\ln(1/g)-O(1))$. Now $\ln p/n\to\ln2$. This proves (6), and in particular excludes $g\to0$ whenever $V_*=O(n)$ and $B_*=O(1)$. For any fixed bounds of these types the conclusion is a positive uniform lower bound on $g$. [Joint bound on degree and log measure](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

The estimates apply to multipliers admitting the stated relations. Producing such certificates, or proving comparable growth otherwise, for every multiplier in the finite cyclic conjecture remains open.
