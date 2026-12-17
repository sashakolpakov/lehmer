# Ordinary binary choices between a pair sum and its reversal

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and suppose $`\mathrm{ord}_p(x)\ge n`$. Write $`Y_n(x)`$ for the number of ordinary subset sums of the first $`n`$ powers and $`g=\log Y_n(x)/n`$. Fix $`C>0`$, choose any $`0\le a<b\le Cn`$, and form

~~~math
        u=x^a+x^b,\qquad v=x^{-a}+x^{-b}.
~~~

One can also take a minus sign between the terms in both definitions. Fix a length $`m`$. Independently at each position $`i=1,\ldots,m`$, choose either $`u^i`$ or $`v^i`$ as the weight of an ordinary binary digit. If **any** choice admits two different words with the same sum, then $`Y_n(x)\ge e^{c(C,m)n}`$ at every sufficiently large eligible prime, for some $`c(C,m)>0`$.

In fact the weights can be chosen adaptively, using the already chosen higher bits to select the weight for the next bit. On a slow sequence, for all lengths in the collision-free range below, every such binary tree gives $`2^m`$ distinct sums. The choices only have to agree on the branching rule, so two words can use entirely different weights after their first disagreement.

## A quantitative obstruction

If a collision occurs, subtract its two word polynomials to get $`W(U,V)=A(U)+B(V)`$ of degree $`\ell\le m`$. In the nonadaptive case the degree supports of $`A,B`$ are disjoint. For an adaptive tree start at the largest index where the bits disagree. The same weight was offered to both words at this index, so the leading homogeneous form of $`W`$ is just $`\pm U^\ell`$ or $`\pm V^\ell`$. Lower coefficients may use both variables. The coefficients of $`A`$ and $`B`$ have magnitude at most one.

Along any sequence with $`g\to0`$, every such collision satisfies

~~~math
       \ell g\max\left\{\frac{2b}{n},
                   \frac{\log2}{\log(1/g)}\right\}\ge\log2-o(1).
~~~

In particular for $`b\le Cn`$ all these choices are collision-free through every length less than $`(\log2-\epsilon)/(2Cg)`$, for each fixed $`\epsilon>0`$ and all sufficiently late marks.

Take a reciprocal source $`\alpha`$ at $`x`$ with degree $`d`$ and log measure $`H`$. With $`s=\log(1/g)`$ the all-prime inverse gives $`H+(d/n)(s-\log s-O(1))\le g+O(g^3)`$. Set $`U=\alpha^a\pm\alpha^b`$, $`V=\alpha^{-a}\pm\alpha^{-b}`$. If $`W(U,V)=0`$, inversion gives $`W(V,U)=0`$ as well. The highest homogeneous parts are pure powers of different variables. A common nonconstant factor of the two polynomials would give a common nonconstant factor of these highest parts. Hence they cut out at most $`\ell^2`$ points over the algebraic closure by Bézout, and the joint degree of $`(U,V)`$ is at most $`\ell^2`$. Since

~~~math
           UV=2\pm(\alpha^{b-a}+\alpha^{a-b}),
~~~

we get $`[\mathbb Q(\alpha^{b-a}):\mathbb Q]\le2\ell^2`$. Let $`\gamma`$ be the relative norm of $`\alpha`$ down to this last field. It is a nontorsion unit, since $`\gamma^{b-a}`$ is a positive power of $`\alpha^{b-a}`$. Multiplying the archimedean factors in the norm gives $`\log M(\gamma)\le H`$. Voutier's degree bound therefore gives $`H\gg1/\log^3(3\ell)`$. A violation of the displayed inequality by a fixed margin would have $`\ell=O(s/g)`$ and $`H=O(g)`$, contradicting this lower bound as $`g\to0`$. [Simultaneous all-prime estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's bound](https://doi.org/10.4064/aa-74-1-81-95)

Otherwise $`W(U,V)`$ is a nonzero algebraic integer divisible by a prime ideal over $`p`$. As a Laurent polynomial at $`\alpha`$ it has span at most $`2b\ell`$ and coefficient norm at most $`2\ell\,2^\ell`$. Removing a monomial gives

~~~math
                \log p\le d(\ell\log2+\log(2\ell))+2b\ell H .
~~~

For bounded $`\ell`$ the right side is $`o(n)`$, an impossibility. For $`\ell\to\infty`$, use $`\log(2\ell)=o(\ell)`$, the simultaneous bound on $`H,d/n`$, and $`(\log p)/n\to\log2`$. This proves the quantitative inequality, and hence the positive rate for the original multiplier whenever a collision is observed at a fixed width.

## More than two choices per site

For a fixed integer $`D\ge1`$ one may instead use letters $`(i,j)`$ in $`[0,D]^2`$, contributing $`i u^k+j v^k`$ at position $`k`$. At each node require any two distinct letters to have different sums $`i+j`$ and different differences $`i-j`$. The same conclusions hold, including the leading constant in the quantitative bound. At the highest differing position the leading forms of $`W`$ and its transpose are $`cU^\ell+d'V^\ell`$ and $`d'U^\ell+cV^\ell`$, with $`c^2\ne(d')^2`$. These have no common projective zero, so the same Bézout argument applies. The norm bound costs only an extra $`\log D`$ inside the factor multiplied by $`d`$. Each node can use $`2D`$ letters by taking all $`(i,0)`$, $`0\le i\le D`$, and all $`(i,D)`$, $`1\le i<D`$. Thus one gets $`(2D)^m`$ distinct mixed sums in the guaranteed range. This statement concerns the specified pair of endpoint readings. Excluding a collision there at a growing length does not yet give a uniform positive exponent for $`Y_n(x)`$ itself.
