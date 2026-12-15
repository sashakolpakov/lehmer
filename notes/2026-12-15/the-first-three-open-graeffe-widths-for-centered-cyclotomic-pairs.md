# The first three open Graeffe widths for centered pairs of cyclotomic polynomials

Consider every polynomial

```math
F_{a,b,\pm}(X)=\Phi_a(X)\pm X^{(\varphi(a)-\varphi(b))/2}\Phi_b(X),
\qquad a,b\ge 3,\quad 56\le\varphi(a)\le102,\quad \varphi(b)<\varphi(a).
```

There are 27,642 signed polynomials indexed by these parameters, counting each parameter choice. Among all their monic reciprocal irreducible factors of degree at least 56 whose roots remain distinct under every positive power, the same degree-60 polynomial attains the minimum at widths 512, 1024 and 2048. It is

```math
P_*(X)=\frac{X^{64}+X^{59}+X^{32}+X^5+1}{X^4-X^2+1}.
```

It occurs for $`(a,b,+)=(128,81,+)`$. Write $`S_w(P)=2^{\deg P}\,L(P^{[w]})`$, where $`P^{[w]}`$ is monic with roots the $`w`$th powers of the roots of $`P`$, counted with multiplicity, and $`L`$ is the sum of the absolute coefficients. The restricted minimum at 512 exceeds the degree-ten benchmark $`25153118460299486779910222583251224179712`$ by a factor greater than $`4.99\times10^{33}`$. The exact restricted minima, in order at 512, 1024 and 2048, are

```
125699698163776811147726161627177944963774234471867767057078012309005139968
15885060160445209028863853346346817361165973831270518832771255284567890773004800004926512938652754070157990305663700776393900032
10501487846807476676011683299420887513442930099446774908059168152624224824329969686980469327589285266923895462417867961671750480770495270931377008163774143258271282759549179738895220450315648853020787514445931257274775696089629061021696
```

Every eligible factor in this search has Mahler measure greater than $`11763/10000`$. It therefore scores above the degree-ten Lehmer polynomial $`P_0`$ at **every positive width**. Indeed $`M(P_0)<11763/10000`$, and $`2^{20}M(P_0)^w`$ is an upper bound for $`S_w(P_0)`$, whereas $`2^{56}M(P)^w`$ is a lower bound for each competitor. The unrestricted minimum at width 512 still depends on factors outside these hosts. [Unrestricted integer score and benchmark](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Exact enumeration

For $`j\ge3`$, put $`\Phi_j(X)=X^{\varphi(j)/2}C_j(X+X^{-1})`$. The inequality $`\varphi(j)^2\ge j/2`$ follows by multiplying the bounds at prime powers. The local factor $`\varphi(p^e)^2/p^e`$ is at least one at odd primes and at least $`1/2`$ at two. A sieve through $`2\cdot102^2`$ therefore finds every order in the specified family. For each pair and sign we factor $`C_a\pm C_b`$ exactly over the integers. For each irreducible trace factor $`g`$ of degree $`h\ge28`$, we form $`P=X^h g(X+X^{-1})`$. If the lift splits, its two irreducible factors are mutual reciprocals. Indeed for a root $`u`$ of $`g`$, the two lifts solve $`X^2-uX+1`$, and a split over $`\mathbb Q(u)`$ gives disjoint reciprocal orbits. Thus taking whole lifts covers every reciprocal irreducible factor in the stated degree range.

The factorization produced 22,451 large trace-factor occurrences. We identify duplicates and reflections $`X\mapsto-X`$, which preserve these scores. Among the resulting lifts there are 28 cyclotomic polynomials and 2,403 further polynomials in $`X^k`$ for some $`k>1`$. An irreducible lift in the latter class has distinct roots with coincident $`k`$th powers. This leaves 9,831 lifts, including any remaining split lifts as extra competitors.

For $`f=A(X^2)+XB(X^2)`$, its square-power polynomial is $`(-1)^{\deg f}(A(X)^2-XB(X)^2)`$. Repeating this identity gives exact integer one-norms. At a dyadic $`q\le w`$ dividing $`w`$, set $`L_q=L(P^{[q]})`$. The inequalities $`M(P)^q\le L_q\le2^{\deg P}M(P)^q`$ imply

```math
S_w(P)\ge 2^{\deg P}\left(\frac{L_q}{2^{\deg P}}\right)^{w/q}.
```

A candidate can stop competing at $`w`$ when this lower bound exceeds the smallest exact score already found. Separately, every one of the 9,831 lifts satisfies $`L_q>2^{\deg P}(11763/10000)^q`$ for some dyadic $`q\le1024`$. Both comparisons use integer arithmetic.

Finally, $`P_*`$ is irreducible and its roots remain distinct under every positive power. A quotient of distinct roots of a degree-$`d`$ polynomial has at most $`d(d-1)`$ conjugates. If the quotient has finite order $`k`$, then $`\varphi(k)\le d(d-1)`$. Let $`E`$ be the product, over primes $`\ell\le d(d-1)+1`$, of the largest power $`\ell^j`$ with $`\varphi(\ell^j)\le d(d-1)`$. Then every such $`k`$ divides $`E`$. In $`\mathbb F_{1000000007}[X]/(P_*)`$, the coefficient rows of $`1,X^E,\ldots,X^{59E}`$ have rank 60. Their determinant is consequently nonzero over $`\mathbb Q`$. If two roots had the same $`E`$th power, evaluation at the 60 distinct complex roots would give a singular Vandermonde matrix. This certifies eligibility of the polynomial attaining all three minima. [Executable census and rank check](verify_centered_cyclotomic_graeffe_candidates.py)
