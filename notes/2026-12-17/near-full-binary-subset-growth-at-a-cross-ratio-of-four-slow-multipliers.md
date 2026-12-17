# Near-full binary subset growth at a cross ratio of four slow multipliers

For a prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$ and let $`B_p=\{x\in\mathbb F_p^\times:Y_n(x)\le e^{n/55}\}`$. For four distinct $`a,b,c,d\in B_p`$ take their cross ratio $`z=(a-c)(b-d)/((a-d)(b-c))`$. Its six values under reordering are

~~~math
 \mathcal A(z)=
 \left\{z,\frac1z,1-z,\frac1{1-z},\frac{z}{z-1},\frac{z-1}{z}\right\}.
~~~

**Theorem.** For each fixed $`b_0>0`$ there is a constant $`C>0`$ such that, outside $`O(Xe^{-b_0\ln X/\ln\ln X})`$ primes in every sufficiently large dyad $`X<p\le2X`$, all such quadruples satisfy simultaneously

~~~math
            \max_{w\in\mathcal A(z)}Y_n(w)
                \ge p\exp\!\left(-C\frac{\ln p}{\ln\ln p}\right).
 \tag{1}
~~~

Both members of an inverse pair realize the same bound, since reversing the digits identifies their supports up to multiplication by a scalar. For fixed $`0<\epsilon<1`$, the bound $`p^{1-\epsilon}`$ holds off $`X^{1-\epsilon+o(1)}`$ primes in a dyad. The four input multipliers are nonzero, and distinctness makes every displayed quotient finite and nonzero. No order restriction is needed.

## A native cross ratio with every binary word distinct

Take distinct algebraic units $`u_1,u_2,u_3,u_4`$ of absolute logarithmic Weil height at most $`1/50000`$. Define $`N=(u_1-u_3)(u_2-u_4)`$, $`D=(u_1-u_4)(u_2-u_3)`$ and $`\lambda=N/D`$. At least one member of $`\mathcal A(\lambda)`$ satisfies no nonzero polynomial relation with coefficients in $`\{-1,0,1\}`$.

Suppose each member satisfies such a relation. Removing any initial zero coefficients and changing the overall sign gives a monic integral polynomial with constant coefficient $`\pm1`$. Its roots all have modulus strictly below two, since at modulus at least two the leading power exceeds the sum of all preceding powers. In particular $`\lambda`$ is an algebraic unit, and at each embedding of the joint field all six moduli are below two.

Put $`F(Z)=(Z+1)(Z-2)(2Z-1)`$. At each embedded value $`z=t+iy`$ we claim that $`|F(z)|\le27|y|`$. Indeed $`|z|,|1-z|\ge 1/2`$, $`|z|,|1-z|\le2`$ and $`|z-1|\ge|z|/2`$. If $`0\le t\le1`$, then $`t+|y|\ge1/2`$ and $`1-t+|y|\ge1/2`$. Hence $`|2z-1|\le2\sqrt2|y|`$, and the other two factors are each at most three. If $`t\ge1`$, then $`t\le2`$ and $`t-1+|y|\ge|z-1|\ge t/2`$, giving $`|z-2|\le\sqrt5|y|`$. The other factors are at most three and four. For $`t\le0`$ apply the preceding case to $`1-z`$, whose six values form the same set and whose value of $`F`$ differs only by a sign.

At a complex embedding write $`z_i`$ for the four units, $`l_i=\ln|z_i|`$ and $`T=\sum_i|l_i|`$. Bars denote ordinary complex conjugation. Expansion gives the absolute-value identity

~~~math
 |N\bar D-\bar N D|
  =\left|\det\big[(1,z_i,\bar z_i,|z_i|^2)_{i=1}^4\big]\right|.
~~~

Subtract the first column from the last. The cofactor in row $`i`$ has magnitude at most $`6e^{T-|l_i|}`$, since each of its six terms uses two distinct remaining rows. Also $`||z_i|^2-1|\le2|l_i|e^{2|l_i|}`$. Thus the determinant has magnitude at most $`12T e^{2T}`$. Since $`|D|^2|\mathop{\mathrm{Im}}\lambda|=|N\bar D-\bar N D|/2`$, we obtain

~~~math
                 |F(\lambda)D^2|\le162T e^{2T}.                       \tag{2}
~~~

Let $`\mathbb E`$ denote the uniform average over all complex embeddings of the joint number field. The unit product formula gives $`\mathbb E|l_i|=2h(u_i)`$, and hence $`\mathbb E T\le8/50000`$. If the algebraic integer $`F(\lambda)D^2`$ were nonzero, its mean log modulus would be nonnegative. In that case (2) also makes $`T`$ positive at every embedding. Jensen's inequality instead bounds the mean by $`2\mathbb E T+\ln(162\mathbb E T)<0`$. Therefore $`\lambda\in\{-1,1/2,2\}`$. This orbit contains two, where binary expansions are unique, contradicting the assumed relations. The native assertion follows.

## Transferring the native words at all four inputs

For each $`x\in B_p`$ of order at least $`n`$, the numerical inverse theorem supplies a nontorsion algebraic unit reducing to $`x`$, with degree at most $`(\ln p)/12`$, log Mahler measure less than $`3/160`$, and absolute logarithmic height less than $`1/50000`$. For order $`r<n`$, lift $`x`$ to a primitive $`r`$th root of unity of degree at most $`n`$. Choose the four algebraic conjugates at one fixed place above $`p`$. Distinct reductions give distinct units, and all denominators of the six reorderings are nonzero at that place. [Degree and height of the slow inputs](nine-points-on-a-conic-force-exponential-ordinary-subset-growth.md#a-determinant-that-survives-coordinate-inversion)

In a dyad list every root of every monic irreducible integral unit polynomial of degree at most $`\lceil\log_2(2X)\rceil`$ and Mahler measure at most two. The list has $`\exp(O(\ln X/\ln\ln X))`$ entries. Take all ordered quadruples of distinct entries of height at most $`1/50000`$. Choose for each one a signed-relation-free reordering in characteristic zero, before using any prime in the dyad. Denote the associated numerator and denominator again by $`N,D`$. The number of choices of the quadruple remains $`\exp(O(\ln X/\ln\ln X))`$. There are at most two widths $`n`$ in the dyad. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For a fixed quadruple, width and two distinct binary words with difference polynomial $`V`$, the algebraic integer $`D^n V(N/D)`$ is nonzero. The joint field has degree $`O(n^4)`$. Every conjugate of the source units has modulus at most two, so $`|N|,|D|\le16`$ and every conjugate of the integer has modulus at most $`n16^n`$. The absolute norm therefore has log $`O(n^5)`$. A collision at any permitted reduction over $`p`$ forces $`p`$ to divide that norm.

For a listed choice and prime let $`q_p`$ be the probability that two independent uniform words are distinct and that the prime divides this integer norm for their difference. Summing $`q_p`$ over the dyad costs $`O(n^5)`$ per choice, by averaging the norm-divisor count over the word pairs. At every permitted reduction the actual collision probability is at most $`2^{-n}+q_p`$. Thus, writing $`Q_p`$ for the sum of these probabilities $`q_p`$ over the catalogue and widths, we have for some absolute $`K`$

~~~math
                 \sum_{X\lt p\le2X}Q_p\le e^{K\ln X/\ln\ln X}.
~~~

Exclude $`Q_p>X^{-1}\exp((K+b_0)\ln X/\ln\ln X)`$. Markov's inequality gives the exceptional count in (1), and $`2^{-n}\le1/p`$. Cauchy–Schwarz bounds the size of each retained native output's modular support below by the reciprocal of its actual collision probability. Increasing $`C`$ absorbs the dyadic comparison with $`p`$ and proves (1). For the fixed $`\epsilon`$ statement instead exclude $`Q_p> \tfrac14 X^{-1+\epsilon}`$. Then $`2^{-n}+Q_p\le p^{-1+\epsilon}`$ for sufficiently large $`X`$, and Markov gives the stated bound. The argument counts prime divisors of norms, so all choices of reduction above a retained prime are covered together.

One can use the same exceptional primes for all six orderings and compare their modular collision probabilities to their respective native ones. Include every ordering in the list, and in each expectation count only differences $`V`$ with $`V(N/D)\ne0`$. Their norms satisfy the same bound; differences already zero in characteristic zero contribute precisely the native collision probability. The list size increases by at most six. Thus at each retained prime every ordering has collision probability at most its native probability plus $`p^{-1}\exp(O(\ln p/\ln\ln p))`$. This gives an individual bound at the explicit threshold and a classification at a smaller absolute threshold. [Individual orderings and their exact exceptional counts](the-ordered-cross-ratios-with-exceptional-binary-subset-growth.md)

## Four other reorderings can have a fixed loss

Let $`\zeta=e^{2\pi i/5}`$ and take $`1,\zeta,\zeta^2,\zeta^3`$ in their circular order. Their cross ratio is real and positive, and its modulus is the diagonal-to-side ratio $`|1-\zeta^2|/|1-\zeta|=2\cos(\pi/5)=\phi`$, where $`\phi=(1+\sqrt5)/2`$. Its six transforms are

~~~math
             \{\phi,-\phi,\phi^{-1},-\phi^{-1},\phi^2,\phi^{-2}\}.
~~~

At each prime $`p\equiv1\pmod5`$ the four inputs reduce to distinct fifth roots, each with $`Y_n\le(n+1)^5`$, so they belong to $`B_p`$ for all sufficiently large such primes. Native support sizes agree under inverse and sign. Indeed reversing the word handles the inverse, and complementing all bits on odd sites handles the sign up to translation. At $`\phi`$ the native support has size $`O(\phi^n)`$. The value is $`O(\phi^n)`$ in the real embedding and is bounded in the conjugate embedding because $`|\phi'|<1`$. The embedded ring $`\mathbb Z[\phi]`$ is a fixed lattice in $`\mathbb R^2`$, and a rectangle of these dimensions contains $`O(\phi^n)`$ of its points. Reduction can only decrease support. Hence the four directions $`\pm\phi,\pm\phi^{-1}`$ satisfy $`Y_n\ll p^{\log_2\phi}`$ at these primes. Only the single inverse pair in (1) can be guaranteed uniformly.
