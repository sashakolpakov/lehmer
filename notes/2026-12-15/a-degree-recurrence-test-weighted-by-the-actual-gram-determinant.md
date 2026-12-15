# A degree recurrence test weighted by the actual Gram determinant

Fix a positive rational $\epsilon$. For each admissible polynomial $P$ of degree $d$ let $\Delta_k(P)$ be the Gram determinant of $P,TP,\ldots,T^{k-1}P$ in the coefficient inner product, with $\Delta_0=1$. Admissible polynomials are monic irreducible reciprocal noncyclotomic integer polynomials of even degree $d\ge8$, coefficient magnitudes at most $2^{d+1}$, with no root-of-unity quotient between distinct roots. Form the finite counting polynomial

~~~math
 F_d(w)=\sum_{\substack{P\ {\rm admissible},\ \deg P=d
        \\ \Delta_{d^2}(P)\le(1+\epsilon)\Delta_{d^2-1}(P)}}
                w^{\Delta_{d^2-1}(P)} .
~~~

Use zero at empty degrees. A single proved $q$-holonomic recurrence for these polynomials, with $w$ as the formal $q$, would cut off the unbounded degree search. Its trailing coefficient gives an explicit last degree. Such a recurrence for a fixed positive margin on the full admissible list remains unknown. [Gram ratio and reduction at the square of the degree](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## An elementary sharp lower bound for the weight

For every integer monic polynomial of degree $d\ge1$ with constant term $\pm1$, write $k+d=qd+b$, $0\le b<d$. For all $k\ge0$ one has

~~~math
                  \Delta_k(P)\ge q^{d-b}(q+1)^b .
~~~

The bound is attained at every index by $P=T^d-1$. In particular every nonzero $F_d$ vanishes at $w=0$ to order at least $d(d+1)^{d-1}$.

To prove it, let $A$ be the $(k+d)$ by $k$ matrix of the coefficient-shift columns. Let row $i$ of $V$ be the coefficient vector of $T^i\bmod P$ in the power basis for $0\le i<k+d$. Then $A^{\mathsf T}V=0$. The bottom $k$ rows of $A$ form a triangular matrix of determinant one and the top $d$ rows of $V$ are the identity. Thus the complementary maximal minors of $A$ and $V$ have equal absolute values. Orthogonality identifies the exterior products of the columns up to the Hodge star and a scalar. This pair of minors fixes the absolute scalar at one. Cauchy–Binet now gives $\Delta_k=\det(V^{\mathsf T}V)$, the sum of squares of the $d$-row minors of $V$. This argument uses no assumption about the roots. [Complementary minors in the determinant reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Multiplication by $T$ is unimodular in the power basis. The rows of $V$ thus give $q$ disjoint bases, followed by $b$ independent rows. Fix any $i$ of the latter. At rank $j$ each full basis offers at least $d-j$ possible rows outside the current span. Adding successive rows from the full bases gives at least $q^{d-i}(d-i)!$ ordered completions, hence at least $q^{d-i}$ different sets of completing rows. Each resulting minor is a nonzero integer. Summing over subsets of the final $b$ rows gives $\sum_i\binom bi q^{d-i}=q^{d-b}(q+1)^b$. For $P=T^d-1$ the rows cycle through the standard basis, so the Gram matrix $V^{\mathsf T}V$ is diagonal with $b$ entries $q+1$ and the rest $q$. At the index $k=d^2-1$ we have $q=d$ and $b=d-1$.

## A cutoff from a single generating-function value

Let $`b_d=F'_d(1)`$, the sum of the denominator determinants of all failures in degree $`d`$. Since the summands are positive, any degree with a failure has $`b_d\ge d(d+1)^{d-1}\ge d^d`$. Therefore the ordinary generating function $`B(z)=\sum_{d\ge0}b_d z^d`$ is either a polynomial or has radius of convergence zero. If failures occur at arbitrarily large degrees, then at every $`z>0`$ individual terms in those degrees are at least $`(dz)^d`$.

In particular a certified bound $B(1/2)\le L$ with $L>0$ implies $(d/2)^d\le L$ at each exceptional degree. For $d\ge4$ this gives the explicit cutoff $d\le\lfloor\log_2 L\rfloor$. A bound on the full sum is required for this conclusion. Finite partial sums give lower bounds on $B(1/2)$. No upper bound on that sum has been established here.

## Reading an explicit cutoff from a telescoper

Suppose a recurrence, for instance one obtained by creative telescoping, has been proved for every integer $d\ge N$:

~~~math
       \sum_{j=0}^r C_j(d,w,w^d)F_{d+j}(w)=0,\qquad
       C_j\in\mathbb Q[D,W,V],\qquad C_0\ne 0 .
~~~

Ordinary polynomial-coefficient and standard $q$-polynomial-coefficient recurrences are included. Put $`Z=\{d\ge N:C_0(d,w,w^d)\equiv0\}`$. This set is effectively finite. Expand $C_0=\sum_{i,h}c_{ih}(D)W^i V^h$. For $d>\deg_W C_0$ the exponents $i+hd$ attached to distinct pairs are different. Thus above that bound all the nonzero coefficient polynomials $c_{ih}$ must vanish at a member of $Z$. The integer roots of any one nonzero $c_{ih}$, together with the degrees through $\deg_W C_0$, form a finite candidate list to check by substitution.

The last exceptional degree is at most $`\max(\{N-1\}\cup Z)`$. Indeed if a nonzero $F_d$ occurred beyond that maximum, the recurrence would require some $1\le j\le r$ with $C_j(d,w,w^d)F_{d+j}\ne0$ and

~~~math
  \mathop{\rm ord}_w F_{d+j}
   \le \mathop{\rm ord}_w F_d+\deg_W C_0+d\deg_V C_0 .
~~~

Otherwise every term on the right of $C_0 F_d=-\sum_{j\ge1}C_jF_{d+j}$ would vanish to strictly higher order. Iteration gives arbitrarily large indices $m$ with finite order $O(m^2)$, since the index increases at every step. The proven lower bound $m(m+1)^{m-1}$ rules this out. At recurrence order zero the vanishing follows immediately. A recurrence indexed by $d/2$ instead gives twice the analogous cutoff in that index. The remaining degrees have finite coefficient lists and each remaining ratio is strictly larger than one. Inspecting them gives a uniform positive margin.

There is a scalar version for ordinary Wilf–Zeilberger recurrences. If $b_d$ is nonzero, then it satisfies $\ln b_d>4(d^2-1)/(\ln(3d))^3$, where $M(P)$ denotes Mahler measure. Indeed each successive Gram ratio is at least $M(P)^2$ and Voutier gives $\ln M(P)>2/(\ln(3d))^3$. A sequence satisfying a nonzero linear recurrence in $d$ with polynomial coefficients is bounded above in absolute value by $C^d(d!)^s$ for fixed $C,s$; after the last zero of the leading shift coefficient this follows by forward induction, since normalized coefficients grow at most polynomially. The displayed lower bound dominates every such factorial bound. Hence a proved scalar recurrence forces finite support here too, and its trailing coefficient vanishes at the last nonzero index if the recurrence applies there. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Gram lower bound](../2026-12-14/what-is-finite-in-the-determinant-gap.md)

To see what can happen when the recurrence variable changes, observe that although every fixed $P=T^d-1$ has a rational generating function in $k$, its diagonal values $a_d=\Delta_{d^2-1}=d(d+1)^{d-1}$ have no linear recurrence with polynomial coefficients in $d$ over $\mathbb Q$. For each fixed $j$, $a_{d+j}/(a_d d^j)\to e^j$. In a purported recurrence $\sum_j p_j(d)a_{d+j}=0$, divide by $a_d d^L$ with $L=\max_j(\deg p_j+j)$. Passing to the limit gives a nonzero polynomial with rational coefficients vanishing at $e$. This example uses cyclotomic roots and shows why fixed-input rationality alone cannot provide a degree telescoper. [Fixed-input generating function](../2026-12-14/what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)
