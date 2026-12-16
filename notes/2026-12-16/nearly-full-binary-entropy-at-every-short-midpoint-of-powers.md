# Nearly full binary entropy at every short midpoint of powers

Suppose $p$ is an odd prime and $x\in\mathbb F_p^\times$ satisfies
~~~math
             2=\epsilon_a x^a+\epsilon_b x^b,\qquad
             0<a<b,\qquad \epsilon_a,\epsilon_b\in\{-1,1\}.
~~~
Assume the two terms on the right are not both $1$ in $\mathbb F_p$. Put $n=\lceil\log_2p\rceil$. For every $1\le t\le n$ and every $z\in\mathbb F_p$, the number of binary words of length $t$ ending at $z$ satisfies
~~~math
 \#\left\{\eta\in\{0,1\}^t:\ \sum_{i=0}^{t-1}\eta_i x^i=z\right\}
                      \le \exp\!\big(O(b\ln(2+t/b))\big).              \tag{1}
~~~
The constant is absolute. In particular, if $b=o(n)$ then every endpoint of the length-$n$ fair word has probability at most $p^{-1+o(1)}$, and there are $p^{1-o(1)}$ distinct subset sums. There is no order hypothesis, no exceptional set of primes and no required spacing between $a$ and $b$. The same holds if both displacements are negative by reversal. The elementary resultant estimate previously gave this support conclusion for $b=o(n/\ln n)$. [One-sided resultant and growth bounds](binary-growth-from-a-one-sided-average-of-powers.md)

More generally, fix any prime integer $B$. Replace the midpoint equation by
~~~math
       B=\sum_{i=1}^b c_i x^i,\qquad c_i\in\mathbb Z,\quad |c_b|=1,
                            \quad \sum_i|c_i|\le B .                    \tag{2}
~~~
Require that either $\sum_i|c_i|<B$ or at least one occupied site satisfies $x^i\ne\mathrm{sgn}(c_i)$. Then (1) holds, with a constant depending only on $B$, for $1\le t\le\lceil\log_B p\rceil$. If $b=o(n)$ this gives at least $p^{\ln2/\ln B-o(1)}$ ordinary length-$n$ endpoints and maximum endpoint probability at most $p^{-\ln2/\ln B+o(1)}$. Adding independent bits cannot increase the largest endpoint probability.

## The coefficient quotient

Let $R(T)=B-\sum_i c_iT^i$, considered up to sign so its leading coefficient is one. All roots have modulus at least one, by strict triangle inequality in the open disk. On the unit circle a root requires equality of the coefficient sum bound and $T^i=\mathrm{sgn}(c_i)$ at all occupied sites. Write $c$ for their gcd. If the signs are compatible, these roots are exactly those of $T^c-\epsilon$ for some $\epsilon=\pm1$. Indeed Bézout determines the common value of $T^c$ from the signs, and all solutions of that one equation give the same powers at occupied sites. They are simple because the logarithmic derivative sum $\sum i c_i T^i$ there is $\sum i|c_i|>0$. When the coefficient sum is smaller or the signs are incompatible there are no such roots.

Remove that monic factor if present to obtain the monic polynomial $P$ of degree $d$. Its reduction still vanishes at $x$ by nondegeneracy; if the factor was present then $x^c=\epsilon$ would enforce all excluded sign equalities even in characteristic $p$. Every root of $P$ has modulus strictly greater than one. Each nonconstant monic integer factor has constant coefficient of absolute value at least two, and $|P(0)|=B$ is prime. Thus $P$ is irreducible. No nonzero trimmed difference of binary words can vanish at its root $\alpha$, since that difference has leading and constant coefficients of magnitude one and every root is an algebraic unit.

Use the coefficient basis $1,T,\ldots,T^{b-1}$ on $\mathbb R[T]/(R)$ with its usual Euclidean norm. Project to $E=\mathbb R[T]/(P)$ with the quotient Euclidean metric, and write $\pi$ for this map. The lattice $\mathcal O=\pi\mathbb Z^b=\mathbb Z[\alpha]$ has
~~~math
                         (\det\mathcal O)^{1/d}\gg_B1,\qquad d\ge b/2 .
                                                                         \tag{3}
~~~
If no factor was removed then $d=b$ and $\det\mathcal O=1$. Otherwise there are at least two occupied sites, since $|c_b|=1<B$ and the coefficient sum is $B$. Hence $c\le b/2$. The kernel lattice has the integral basis $P,TP,\ldots,T^{c-1}P$ by monic division. These vectors have disjoint supports modulo $c$. Dividing $R$ by $T^c-\epsilon$ shows that each coefficient of $P$ is a signed partial sum of coefficients of $R$ and has magnitude at most $2B$. Thus each basis vector has length at most $2B\sqrt{1+b/c}$. The product of the kernel covolume and the orthogonal projection lattice covolume is one, by extending a basis of the primitive kernel to a basis of $\mathbb Z^b$. Since $c\ln(1+b/c)=O(b)$ and $b\le2d$, this proves (3).

## Bounded integral multipliers on the quotient

Denote multiplication by $T$ on the coefficient space by $A$, and its induced map on $E$ by the same symbol. It is invertible over $\mathbb R$. Before projection, $A^{-1}$ sends basis site $j>0$ to $j-1$ and site zero to the signed vector with entries $c_i/B$ at $i-1$. Its entrywise absolute value $M$ has column sums at most one. In addition the vector $w_j=\sum_{i>j}|c_i|$, $0\le j<b$, satisfies $1\le w_j\le B$ and $Mw\le w$. Indeed $(Mw)_j=w_{j+1}+|c_{j+1}|w_0/B$ with $w_b=0$. Thus every $M^h$ has maximum row sum at most $B$ and maximum column sum at most one. Since $|A^{-h}|\le M^h$ entrywise,
~~~math
                      \|A^{-h}\|_{2\to2}\le\sqrt B\qquad(h\ge0).
~~~
The bound passes to the quotient by its induced norm.

For $1\le j\le b$, the integer polynomial $K_j(T)=\sum_{i\ge j}c_i T^{i-j}$ satisfies
~~~math
                     K_j(A)=B A^{-j}-\sum_{i<j}c_i A^{i-j}.
~~~
Consequently its operator norm is at most $2B^{3/2}$ even though its integral coefficients may be spread over many sites. These polynomials have consecutive degrees $b-1,\ldots,0$ with leading coefficient $c_b=\pm1$, so they span the entire rational coefficient space. On the field $\mathbb Q(\alpha)$, for every nonzero $\beta$ their products $K_j(\alpha)\beta$ span the field over $\mathbb Q$, by surjectivity onto it and invertibility of $\beta$.

## The lattice in a single endpoint fiber

Let $L$ be the kernel of evaluation $\mathcal O\to\mathbb F_p$ at $x$. It has index $p$, since integer constants already surject. For a word multiply its native endpoint by $\alpha^{-t}$. Two normalized endpoints in the same modular fiber differ by a vector in the lattice $\Lambda=A^{-t}L$. Its covolume satisfies
~~~math
                \det\Lambda=B^{-t}p\det\mathcal O .
~~~
This uses $|\det(A|_E)|=|P(0)|=B$. In the stated width range, $p B^{-t}\ge1/B$. Every integral multiplier $K_j(A)$ preserves $\Lambda$ by inclusion: it preserves the evaluation kernel and commutes with $A^{-t}$. We claim there is a constant $C_B$ such that every positive-rank sublattice of $C_B\Lambda$ has determinant at least one.

Here are the volume details. Let $\lambda$ be the minimum over nonzero sublattices of $\Lambda$ of their covolume raised to the reciprocal rank, attained by discreteness of the exterior power lattices. Choose a minimizing sublattice $\Gamma$ of rank $k$. Append the images $K_j(A)\Gamma$ one by one to the span obtained so far. The spans eventually fill $E$ by the field assertion above, since the points of $\Lambda$ belong to $\mathbb Q(\alpha)$. If a step adds $l$ dimensions, its kernel on $\Gamma$ after projecting away the previous span is primitive and has rank $k-l$. This follows from rationality of the previous span relative to the lattice. Its covolume is at least $\lambda^{k-l}$, with the zero-rank convention one. Therefore the projection of $\Gamma$ orthogonal to this kernel within its own span has covolume at most $\lambda^l$. The projected operator has norm at most $2B^{3/2}$ and kills the kernel. Choosing basis extensions and taking their images gives $l$ new lattice vectors with projected volume at most $(2B^{3/2}\lambda)^l$. Multiplying these successive volumes bounds the determinant of a full rank sublattice and yields $\det\Lambda\le(2B^{3/2}\lambda)^d$. In view of (3) this gives the claim. [Flag argument for integral multipliers](../2026-12-09/covering-the-prime-cycle-from-a-short-rational-quotient-of-power-sums.md#the-leading-time-at-an-irreducible-rational-radical)

## A common ball containing every normalized word

All normalized endpoints are projections of sums of vectors $A^{-h}e_0$ for $1\le h\le t$, with each vector taken zero or one time. Their individual coordinate magnitudes before projection are bounded by the corresponding coordinates of $\sum_{h=1}^t M^h e_0$. Dominate $M$ entrywise by a stochastic transition matrix by adding its missing probability, if any, to the transition from zero to $b-1$. Starting at zero, the walk descends one site deterministically at each step and jumps from zero to $i-1$ with the adjusted probability. Its successive return times to zero have independent increments $J\in[1,b]$ with $\mathbb EJ\ge b/B$, because the jump of length $b$ has probability at least $1/B$. Every excursion visits any one site at most once when counting its final zero and omitting its initial zero.

Stop at the first excursion whose cumulative duration is strictly greater than $t$, and let $H$ be the number of excursions used. Then $H\le t+1$. The total duration is at most $t+b$ and has expectation $\mathbb EJ\,\mathbb EH$. This identity follows by summing the independent products of the next duration and the indicator that the next excursion was started. Hence $\mathbb EH\le B(1+t/b)$. The visits to any individual site by times $1,\ldots,t$ are bounded by $H$ pathwise. Every normalized word thus lies in the same Euclidean ball about zero in $E$ of radius
~~~math
                            B\sqrt b\,(1+t/b).                          \tag{4}
~~~
Projection can only decrease this radius.

Finally a weakly stable lattice $\Gamma$ of rank $d$ satisfies
~~~math
 \rho_s(\Gamma)=\sum_{v\in\Gamma}e^{-\pi\|v\|^2/s^2}
                   \le(1-e^{-1/(2es^2)})^{-d}\qquad(s>0).
~~~
This is Corollary 4.4 of Letwin, Reis and Rothvoss. The Gaussian mass of any translate is at most the centered mass, by Poisson summation and the triangle inequality on the dual series. Apply this to $\Gamma=C_B\Lambda$. A translate has at most $\exp(\pi(C_B R_0)^2/s^2)\rho_s(\Gamma)$ points at distance at most $C_B R_0$ from zero, where $R_0$ is the radius in (4). Take $s=\max(1,C_B R_0/\sqrt d)$. The logarithm of the bound is $O_B(d\ln(2+t/b))$ since $d\ge b/2$. Each fiber consists of distinct native endpoints in one translate, proving (1). Division by $2^t$ gives the asserted pointwise probability bounds. [Letwin, Reis and Rothvoss, Corollary 4.4 and (4.6)](https://arxiv.org/pdf/2610.29238#page=19)
