# The first switch in the prime-stride minimum

Let $\rho$ be the positive root of $T^3-T-1$ and let $\lambda$ be the positive root greater than one of

~~~math
T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
~~~

**Theorem.** The limiting two-dilate minimum at every prime stride from 5 through 199 is

~~~math
L_q=\begin{cases}
(1+\rho^q)(1+\rho^{-q/2})^2,& 5\le q\le43,
\\ 256(2+\lambda^q+\lambda^{-q}),&47\le q\le199.
\end{cases}
~~~

In particular an exact computation at stride 43 extrapolates incorrectly to the very next prime. At every prime $q\ge211$, any strict improvement on the second formula requires a reciprocal algebraic unit of even degree at least 56. At $q=211$ it requires degree exactly 56 and Mahler measure strictly below $263/250=1.052$.

## The cost of the conjugate radii

For a nonzero algebraic number $u$ with primitive minimal polynomial of positive leading coefficient $a$ and conjugates $u_i$, set $D(u)=a\prod_i(1+|u_i|)$ and $M(u)=a\prod_i\max(1,|u_i|)$. At prime stride $q$, $L_q$ is the minimum of $\max(D(u),D(u^q))$ over nontorsion $u$ with $D(u)\le1+2^q$. It equals the limit inferior, over field primes $p$, of the optimum of the two prime-field dilate ratios at $x$ and $x^q$. Every minimizer for $q\ge5$ has degree $d<q-1$, so raising to the $`q`$th power preserves its degree and $M(u^q)=M(u)^q$. [Finite-field definition, minimization and degree proof](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md)

A nonunit has cost at least $2^q$. For a unit, put $t_i=\log|u_i|$, so $\sum_i t_i=0$. Define $Z_u(q)=\prod_i(1+e^{qt_i})$. The unit norm gives

~~~math
Z_u(q)=\prod_i 2\cosh(qt_i/2).
~~~

This increases with $q>0$ and equals the two-dilate cost whenever the $`q`$th power preserves degree. Equality with the stated trial costs follows from the conjugate moduli. The plastic unit has radii $\rho,\rho^{-1/2},\rho^{-1/2}$. The Salem unit has radii $\lambda,\lambda^{-1}$ and eight ones. Their powers preserve degree for every positive integer. For either unit, a torsion quotient of distinct conjugates would give one involving its unique exterior root by transitivity. Its partner would have the same modulus, which is impossible. A trial unit used below has cost below $2^q$, hence belongs to the finite catalogue at that stride.

There are two useful lower bounds. First, every unit of degree at least three satisfies

~~~math
Z_u(q)\ \ge\ (1+M(u)^q)(1+M(u)^{-q/2})^2.                          \tag{1}
~~~

Split the logs into two nonempty lists, one nonnegative and one nonpositive, allocating zero logs arbitrarily. Their absolute sums are both $H=\log M(u)$. If their sizes are $m,n$, Jensen's inequality for $s\mapsto\log(1+e^{-s})$ bounds the product from below by $M(u)^q(1+e^{-qH/m})^m(1+e^{-qH/n})^n$. The factor $(1+e^{-qH/j})^j$ increases with $j$ and $\max(m,n)\ge2$. This gives (1). Its right side increases with $M\ge1$, as is also seen from the hyperbolic cosine product for the three logs $H,-H/2,-H/2$. Thus every unit of degree at least three and measure at least $\rho$ costs at least the plastic unit at every degree-preserving stride. By Smyth's theorem this covers all nonreciprocal units of those degrees. A nontorsion quadratic unit has measure at least the golden ratio, as follows from its integral trace and norm $\pm1$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Second, Jensen applied to $\log(2\cosh s)$ at the $d$ arguments $q|t_i|/2$ gives

~~~math
Z_u(q)\ \ge\ \big(M(u)^{q/d}+M(u)^{-q/d}\big)^d.                  \tag{2}
~~~

For fixed $M\ge1,q>0$, the right side increases with $d$, since it equals $M^q(1+M^{-2q/d})^d$. This allows a single inequality to exclude all degrees above a threshold.

We may discard a reciprocal candidate with minimal polynomial of the form $F_0(T^k)$ for $k>1$. The roots above each root $b$ of $F_0$ all have modulus $|b|^{1/k}$, so their contribution at $j=1,q$ is $(1+|b|^{j/k})^k>1+|b|^j$. The irreducible $F_0$ is nontorsion and its degree is smaller than $q-1$. Its trial cost is strictly smaller. This explains why the catalogues below use primitive polynomials in the sense of excluding power substitutions. A reciprocal irreducible nontorsion unit has even degree.

## The finite catalogue comparisons

Write $A_q=(1+\rho^q)(1+\rho^{-q/2})^2$ and $B_q=256(2+\lambda^q+\lambda^{-q})$. The minimizing expression uses $A_q$ at 5 and 7 by the existing degree-three calculation. For the remaining primes $11\le q\le199$, use $U_q=\min(A_q,B_q)$. We have $A_q<B_q$ through 43 and $B_q<A_q$ starting at 47 in this range. Also $U_q<(8/5)^q$, eliminating nonunits and quadratic units. For every $q\ge47$ we even have $B_q<\rho^q$, since $B_{47}<\rho^{47}$ and all exponential terms in $B_q/\rho^q$ decrease. By (1) it remains to test reciprocal units with $M<\rho$. [Degree-three calculation](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#the-first-plastic-number-minima) · [Exact rational comparisons](verify_first_two_stride_minima.py)

For $11\le q\le53$, first consider $13/10\le M<\rho$. In degree at least 12, (2) bounds the cost below by $((13/10)^{q/12}+(13/10)^{-q/12})^{12}>U_q$ at each of these primes. In degrees at most ten Boyd's exhaustive Table 1 has a single row in this measure interval up to reflection, with half-coefficients $(1,1,0,-1,0,0)$ and six unit-circle roots. Two circle roots already give $Z_u(q)\ge4(13/10)^q>U_q$. At every $q\ge59$, the bound $B_q<(13/10)^q$ eliminates the entire interval because $B_q^{1/q}$ decreases. Indeed it is the product of the decreasing $q$-norms of the pairs $(1,|\lambda_i|)$ over the ten conjugates. [Boyd, Table 1, pp. 1373–1374](https://doi.org/10.1090/S0025-5718-1980-0583514-9)

For $M<13/10$, Mossinghoff, Rhin and Wu's exhaustive catalogue has 944 rows through degree 44, up to reflection and power substitution. In 941 rows at least eight roots are on the unit circle. Every row other than the degree-ten Salem trial has $M>\lambda$. The other three rows have at least six roots on the unit circle, have $M>5/4$, and have half-coefficients

~~~math
(1,0,0,1,-1),\qquad(1,0,1,1,0,1),\qquad(1,1,0,0,0,-1).
~~~

The verifier recomputes the inequalities from the integer coefficients. For the circle count it certifies sign changes of the trace polynomial at rational points in $[-2,2]$. For strict comparisons of measures it squares all roots repeatedly. If a coefficient at position $i$ of the monic power polynomial exceeds $\binom di C^{2^j}$ in absolute value after $j$ squarings, then the original measure exceeds $C$. The input data are pinned by commit and checksum. [Completeness theorem](https://doi.org/10.1080/10586458.2008.10128872) · [Author's catalogue](https://github.com/mossinghoff/Mahler-Measure-Database/tree/598fbc5ba96de6094a67e9a928a6f48f4055e02c) · [Finite verification](verify_first_two_stride_minima.py)

For a reciprocal unit with $c$ circle roots and exterior radii $r_1,\ldots,r_\nu$, reciprocal pairing gives

~~~math
Z_u(q)=2^c M^q\prod_{j=1}^{\nu}(1+r_j^{-q})^2
       \ \ge\ 2^c(M^q+2+M^{-q}).                                    \tag{3}
~~~

Thus the 941 rows cost at least $B_q$ for every $q$. Each of the other three costs at least $64(5/4)^q>U_q$ throughout the stated interval, and $64(5/4)^q>B_q$ continues for every $q\ge59$, since $B_q/(5/4)^q$ decreases.

Finally $2^d\le Z_u(q)\le U_q\le B_q$ for a minimizer. Up to stride 131, $B_q\le B_{131}<2^{46}$. From 131 onward, $B_q^{1/q}\le B_{131}^{1/131}<123/100$. In degrees $46,48,50,52,54$ the proved minimum measures each exceed $123/100$. This last comparison is verified from the five extremal polynomials in Table 1 of Mossinghoff, Rhin and Wu. Up to stride 199, $B_q\le B_{199}<2^{56}$. These bounds exhaust every possible even degree and establish both branches. [Degree minima, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872)

## What a later switch would require

The exclusions through degree 54 persist at every $q\ge211$. Any strict improvement must have $d\ge56$. At $q=211$, $B_{211}<2^{58}$ forces $d=56$. Moreover

~~~math
\big((263/250)^{211/56}+(263/250)^{-211/56}\big)^{56}>B_{211}.
~~~

Inequality (2) now gives $M<263/250$. This is appreciably below the direct estimate $M<B_{211}^{1/211}$, which only gives $M<1.208$.

At any later stride, if a strictly better minimizer has $M\ge\lambda$, (3) forces $c\le6$ and

~~~math
0\le\log(M/\lambda)<
\frac{(8-c)\log 2+2\log(1+\lambda^{-q})}{q}.
~~~

Thus a later improvement with at least eight circle roots would already produce a smaller Mahler measure. Conversely, any fixed nontorsion unit with $M<\lambda$ eventually beats $B_q$, since for all sufficiently large primes its degree is preserved and $Z_u(q)\le2^dM^q$. The computation through 199 gives a finite initial segment. The degree bound $2^d\le B_q$ grows with $q$ and leaves the uniform tail open.
