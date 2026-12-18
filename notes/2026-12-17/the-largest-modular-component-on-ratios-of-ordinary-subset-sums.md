# The largest modular component on ratios of ordinary subset sums

At an odd prime $`p`$, let $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`A`$ for the distinct subset sums on $`1,x,\ldots,x^{n-1}`$, $`Y=|A|`$, and $`g=(\ln Y)/n`$. Use all projective directions

~~~math
                  \mathcal V=\{[u:v]:u,v\in A,\ (u,v)\ne(0,0)\}.
~~~

An integral matrix $`M`$ of determinant one acts by its usual fractional linear map. Let $`R(M)`$ be its largest absolute entry. Fix $`0\le a<1/2`$. The graph on $`\mathcal V`$ keeps every edge $`z\leftrightarrow Mz`$ with both endpoints in $`\mathcal V`$ and $`R(M)\le p^a`$. At $`a=0`$ one may instead take any fixed height ceiling, or a prescribed ceiling $`p^{o(1)}`$. This includes the graph of translation by one and negative inversion.

**Theorem.** For every $`\epsilon>0`$, outside $`O_{a,\epsilon}(X^{2a+\epsilon})`$ primes up to $`X`$, the following holds simultaneously for all sufficiently slow $`x`$, meaning $`g\le g_0(a,\epsilon)`$ for an absolute choice once those parameters are fixed. There is an absolute $`c>0`$ such that the largest component $`C`$ satisfies

~~~math
           \frac{\ln(2+|C|)}{\ln Y}
             \ll \exp\!\left(-c g^{-1/3}\ln(1/g)\right).                  \tag{1}
~~~

The estimate applies anywhere in the graph, including components disjoint from both zero and $`x`$. In particular for each fixed $`\eta>0`$, any component with at least $`Y^\eta`$ vertices proves $`Y\ge\exp(c_{a,\epsilon,\eta}n)`$ at the retained primes. The exceptional set has density zero on taking $`\epsilon<1-2a`$. Two independent uniform elements of $`A`$, embedded as $`[u:1]`$, have probability at most $`|C|/Y`$ of lying in the same component.

There is a one-edge version. If $`Mx\in\mathcal V`$ for some matrix with $`Y^\eta\le R(M)\le p^a`$, then the same positive lower bound holds, uniformly over all such matrices. This only requires the image to be one ratio of two ordinary sums. [Earlier modular path and word-count bounds](how-many-ordinary-words-distinguish-a-multiplier-from-its-inverse.md#a-graph-test-with-eight-words) · [Earlier growth of subset sums at the transformed multiplier](ordinary-subset-sums-in-the-modular-group-orbit-of-a-slow-multiplier.md)

## Simultaneously lifting the graph

Use the inverse theorem valid at every eligible prime for sufficiently small $`g`$. It gives a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d=O(n)`$, with $`H=\ln M(\alpha)=O(g)`$ and at most $`\exp(n(g+O(e^{-c_1/g})))`$ distinct native binary endpoints. Its minimal polynomial belongs to a list of size $`X_0^{o(1)}`$ on a dyad $`X_0=2^{n-1}<p<2X_0`$, since its degree is $`O(n)`$ and its measure bounded. Take $`g_0`$ small enough that all native support sizes used here are at most $`X_0^{\epsilon/12}`$. [All-prime inverse and fiber bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

There are $`O(R^2)`$ unimodular matrices with entry bound $`R\ge1`$. A primitive first row of maximum entry magnitude $`m`$ has $`O(m)`$ choices. The second rows lie in one coset of the multiples of that row, with at most $`O(1+R/m)`$ choices in the box. Sum over $`m\le R`$.

For every native label, remove primes dividing the norm of any nonzero native endpoint, and those dividing the norm of any nonzero determinant formed from the two columns

~~~math
                 (u',v')^t,\qquad M(u,v)^t
~~~

for native endpoints $`u,v,u',v'`$ and matrices in the dyadic height range, including the identity. At any conjugate $`z`$ of $`\alpha`$ an endpoint has modulus at most $`n\max(1,|z|)^{n-1}`$. Hence the log of a nonzero absolute determinant norm is at most $`d\ln(4R n^2)+2(n-1)H=O_a(n^2)`$, with the same polynomial cost for single endpoints. The discarded count on the dyad is at most $`X_0^{2a+\epsilon/3+o(1)}`$. Dyadic summation gives the stated exceptional set.

At a retained mark, reduction bijects the native and modular projective directions and lifts all the specified edges. The identity-matrix tests settle equality of directions, and the single-endpoint tests ensure a nonzero homogeneous pair stays defined. In particular every modular component comes from a subset of **one** native $`\mathrm{PSL}_2(\mathbb Z)`$ orbit, independently of path lengths.

## Bounding every orbit that meets the native directions

Write $`h`$ for absolute logarithmic projective height. Every native direction satisfies

~~~math
                h([u:v])\le L=\ln n+(n-1)H/d .                           \tag{2}
~~~

Indeed homogeneous coordinates are algebraic integers, so finite places give nonpositive contributions and the archimedean terms have the endpoint bound above.

Suppose two directions $`z,w`$ of degree at least three are in the same native orbit. The unique rational projectivity $`M`$ with $`Mz=w`$ has

~~~math
                        \ln R(M)\le 3h(z)+3h(w)+\ln 6 .                  \tag{3}
~~~

Here take the primitive integral matrix representative when speaking of a rational projectivity. To prove (3), take three embeddings giving distinct conjugates $`z_j`$ of $`z`$. Their corresponding images $`w_j`$ are distinct as well. Each pair gives a row of the linear system for the four matrix entries. The row for finite affine values is $`(z_j,1,-w_j z_j,-w_j)`$, of projective height $`h(z)+h(w)`$. Finiteness follows from the degree condition. The system has rank three because the two triples determine a unique projectivity, as is also seen by sending each triple to infinity, zero and one. The signed maximal minors therefore give its homogeneous coordinates. At each place every minor is bounded by the product of the three row sup norms, with an extra factor six at archimedean places. Summing over places gives (3), since the height of a primitive rational integer vector is the logarithm of its largest absolute entry.

Fix one vertex of degree at least three. All others in its component have the same degree, since a rational projectivity has a rational inverse. Equations (2) and (3) bound all the connecting matrices by $`6e^{6L}`$, and unimodular matrix counting bounds their total number by $`O(e^{12L})`$. This counts even products of arbitrarily many allowed edge matrices. Starting at $`x`$ gives the sharper bound $`R(M)\le6n^3\exp(3nH/d)`$ for a single matrix taking it to a direction, since $`h(\alpha)=H/d`$. In this statement $`d\ge3`$ once $`g_0`$ is sufficiently small, by bounded-degree finiteness for nontorsion units.

The remaining components contain only directions of degree at most two. There are $`O(e^{6L})`$ such algebraic numbers of height at most $`L`$, including infinity by convention. A primitive minimal polynomial of degree at most two has Mahler measure at most $`e^{2L}`$ and each of its three or fewer coefficients has absolute value at most $`4e^{2L}`$. Counting coefficient triples and roots proves the bound. In all cases,

~~~math
                  \ln(2+|C|)\le12\ln n+12(n-1)H/d+O(1).                 \tag{4}
~~~

Finally Voutier's degree-height estimate gives $`H\gg(\ln\ln d/\ln d)^3`$ for large $`d`$. Since $`H\ll g`$ and bounded degrees are excluded as $`g\downarrow0`$, first one obtains $`\ln d\gg g^{-1/3}`$, then $`\ln d\gg g^{-1/3}\ln(1/g)`$ by substitution. Now $`n\gg d`$, so both $`d^{-1}`$ and $`(\ln n)/(ng)`$ are bounded by the right side of (1) after reducing its absolute constant. Divide (4) by $`\ln Y=ng`$ to finish. The same estimate for $`\ln R(M)/\ln Y`$ proves the one-edge version. A uniform lower bound on the size of a qualifying component or the existence of a qualifying edge at every candidate remains open. [Voutier, An effective lower bound for the height of algebraic numbers](https://arxiv.org/abs/1211.3110)
