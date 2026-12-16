# Ordinary subset sums on rational graphs and plane curves at a fixed unit

Fix a nontorsion algebraic unit $\alpha$, write $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, and put $H=\log M(\alpha)>0$. At a prime $p$ let $x\in\mathbb F_p$ be any root of its minimal polynomial. Put $n=\lceil\log_2p\rceil$ and let $S_x$ be the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Write $Y=|S_x|$. The following estimates hold simultaneously at **every sufficiently large prime** with such a root, with no restrictions on the coefficients of the curves in the residue field.

* If $4H<\log2$, every non-affine projectivity $T$ satisfies

  ~~~math
              |S_x\cap T(S_x)|\le \exp\big(O_\alpha(n/\log n)\big).   \tag{1}
  ~~~

* More generally, let $R=A/B$ be a reduced rational function over $\mathbb F_p$ with numerator degree $a\ge0$ and denominator degree $b\ge1$. Set $W_{a,b}=a(a+1)/2+(b+1)(b+2)/2$. If $W_{a,b}H<\log2$, at most $\exp(O_{\alpha,a,b}(n/\log n))$ inputs in $S_x$ have their finite image in $S_x$. The same bound holds for all nonpolynomial rational functions of degrees at most $r$ when $(r+1)^2H<\log2$.
* Let $e\ge2$ and $W_e=e(e+1)(e+2)/3$. If $W_eH<\log2$, every absolutely irreducible affine plane curve $C$ of degree $e$ over $\mathbb F_p$ satisfies

  ~~~math
           |C\cap(S_x\times S_x)|\ll_{\alpha,e}
               n^{1+d/e}\exp\big((n-1)H/e\big).                       \tag{2}
  ~~~

The constants and the starting prime may depend on the fixed source and degrees. The rational maps, curves and scalar reduction may vary with the prime. In particular (1) gives $Y^{o(1)}$ intersections at each such source. The identity map has $Y$ matches, so the finite-pole hypothesis distinguishes a necessary exception.

## Lifting interpolation at the original prime

Write $S_n$ for the ordinary endpoints evaluated at $\alpha$. Choose a prime of $K$ above $p$ realizing $\alpha\mapsto x$, extending the evaluation homomorphism of the monogenic order. At each embedding $\sigma$ write $R_\sigma=\max(1,|\sigma\alpha|)$. Every $u\in S_n$ has $|\sigma u|\le nR_\sigma^{n-1}$. Distinct endpoints have a nonzero integral difference with absolute norm at most $n^d\exp((n-1)H)$, by the same bound for signed words. If $H<\log2$, this is less than $p$ eventually, so the full endpoint sets correspond bijectively.

Take $N$ monomials in two coordinates with sum of their total degrees $W$. At any $N$ pairs of lifted endpoints the determinant of the monomial evaluation matrix is an algebraic integer. If it is nonzero, then

~~~math
              \log|N_{K/\mathbb Q}(\det)|
                \le d\log(N!)+dW\log n+(n-1)WH .                     \tag{3}
~~~

This follows by bounding the entries separately in each column before expanding. If $WH<\log2$, every such determinant vanishing on reduction vanishes in $K$ at all sufficiently large $p$. The bound is simultaneous in the point choices. Whenever the modular kernel on a set of rows is one-dimensional, choose $N-1$ independent reduced rows. The native signed maximal minors of those rows give a kernel vector integral over $\mathbb Z$ with some entry nonzero on reduction. Equation (3) makes it annihilate all the other rows. Each conjugate of every entry is at most $\exp(O_{\alpha,N,W}(n))$ by the same determinant bound.

## Divisors of a single resultant

For a reduced rational graph use the monomials $1,U,\ldots,U^a$ and $V,UV,\ldots,U^bV$. Their total degree sum is $W_{a,b}$. With more than $a+b$ distinct finite matched inputs, the modular kernel has dimension one. Indeed any other pair $A',B'$ of these degree bounds fitting the points satisfies $A'B-AB'=0$ at all matched inputs. Its degree is at most $a+b$, so it vanishes identically. Coprimality and the exact degrees force $(A',B')$ to be a scalar multiple of $(A,B)$, also allowing the zero pair.

Interpolation now gives $F,G\in\mathcal O_K[U]$ of degrees $a,b$, with reductions proportional to $A,B$ by a common nonzero scalar, and $F(u)=vG(u)$ at every matched native pair. The resultant $J=\operatorname{Res}(F,G)$ is a nonzero algebraic integer since its reduction is nonzero. It is a bounded-size polynomial in the minors, so $\log|N_{K/\mathbb Q}(J)|\ll_{\alpha,a,b}n$. The resultant Bézout identity over $\mathcal O_K[U]$ shows $G(u)\mid J$ in $\mathcal O_K$. No matched input is a pole. Also each conjugate of $G(u)$ is bounded by $\exp(O_{\alpha,a,b}(n))$.

If $N_0=|N_{K/\mathbb Q}(J)|$, there are at most $\tau(N_0)^d$ integral ideal divisors of $(J)$. Indeed there are at most $d$ prime ideals above each rational prime, each with exponent at most that prime's exponent in $N_0$. For $\log N_0=O(n)$ the divisor bound gives $\tau(N_0)\le\exp(O(n/\log n))$. To see it directly, primes at most $\sqrt n$ contribute at most $O(\sqrt n\log n)$ to the log divisor count. The larger primes have total exponent $O(n/\log n)$, and $k+1\le2^k$ bounds their contribution.

For a fixed ideal, any two occurring generators $G(u)$ differ by a unit. All their archimedean logarithms are $O_{\alpha,a,b}(n)$ in absolute value, since each generator is integral and its absolute norm is at least one. The logarithmic unit lattice of the fixed number field therefore allows only $O_{\alpha,a,b}((1+n)^{r_1+r_2-1})$ ratios, with the finite roots of unity absorbed in the constant. Each generator comes from at most $b$ inputs because $G$ is nonconstant, proving the rational graph estimate. A finite-pole projectivity uses $a\le1,b=1$ and $W_{1,1}=4$, which gives (1).

## Counting integral points on the lifted plane curve

Use every monomial $U^iV^j$ of total degree at most $e$. There are $N=(e+1)(e+2)/2$, and their degree sum is $\sum_{k\le e}k(k+1)=W_e$. If there are at most $e^2$ points the stated estimate already holds. Otherwise Bézout's theorem shows that every polynomial of degree at most $e$ passing through the reduced points is proportional to the defining polynomial of $C$. Indeed another curve without this irreducible component would meet $C$ in at most $e^2$ points over the algebraic closure.

The lifted kernel vector gives a degree-$e$ polynomial over $\mathcal O_K$ passing through all the lifted points and specializing to the given equation up to a nonzero scalar. Its homogenization is absolutely irreducible. A factorization over an extension field could be taken over a finite extension of $K$. At a valuation above the chosen prime, scale both homogeneous factors to have integral coefficients and a unit coefficient each. Their product is still primitive locally, so agrees with the homogenized equation up to a local unit after scaling. Their reductions would give two nonzero homogeneous factors of positive degrees of the absolutely irreducible special fiber.

To use the archimedean box in the affine point count, write $L_\sigma=\log n+(n-1)\log R_\sigma$ and let $\bar L=d^{-1}\sum_\sigma L_\sigma$. The vector with coordinates $\bar L-L_\sigma$ has weighted sum zero over the archimedean places, using weight two for complex places. Dirichlet's unit theorem gives a unit $\varepsilon_n\in\mathcal O_K^\times$ whose logarithmic absolute values approximate this vector within $O_K(1)$ at all places, since the logarithms form a full lattice in that hyperplane. Thus **one unit for the whole set** moves both coordinates of every matched pair to a box with all conjugate magnitudes at most $B^{1/d}$, where

~~~math
                        \log B=d\log n+(n-1)H+O_K(1).
~~~

Scaling both coordinates sends the lifted curve to another integral affine plane curve of the same degree. Paredes and Sasyk's affine uniform bound over a number field gives $O_K(e^3 B^{1/e}(\log B+e))$ integral points in this box. Its constant is independent of the coefficients of the scaled curve. Substitution proves (2). [Paredes and Sasyk, Theorem 1.9](https://arxiv.org/pdf/2101.12174#page=3) · [Normalization of the box in §5.2](https://arxiv.org/pdf/2101.12174#page=29)

## A simultaneous restriction on possible small-growth examples

Let $s=s(\alpha)=\lim_{m\to\infty}m^{-1}\log |S_m|$. Submultiplicativity gives the limit. The native largest-fiber estimate and the embedding upper bound give

~~~math
                       (1-e^{-2H})/2\le s\le H .
~~~

Hence $\log Y=ns+o_\alpha(n)$ at these scalar reductions. Uniformly over all degree-$e$ curves in (2), the limsup of the log of the maximum incidence count divided by $\log Y$ is at most

~~~math
                      \frac{H}{es}\le\frac{2H}{e(1-e^{-2H})}
                          =\frac{1+O(H)}e\qquad(H\to0).
~~~

At the same marks the maximum count for the finite-pole rational maps has log ratio tending to zero. The order of $x$ is at least $n$ at every sufficiently large scalar reduction here: each $\alpha^j-1$ for $1\le j<n$ has nonzero absolute norm at most $2^d e^{(n-1)H}<p$. [Native all-width support bound](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale)

For a Salem source $\alpha$ with real expanding conjugate $1<\beta<2$, one has $s=H=\log\beta$. Indeed the real endpoint set covers the interval between its extreme values with gaps at most one. This follows by induction on adjoining the translate by $\beta^j$, because $\beta^j\le1+\sum_{i<j}\beta^i$ when $\beta\le2$. Its largest element is at least $\beta^{n-1}$, giving the matching lower rate. In this case the exponent in (2) relative to $Y$ is at most $1/e+o_\alpha(1)$ at each fixed eligible degree.

If the positive-gap conjecture fails, take fixed units with $H\downarrow0$ successively. For each such source the primes splitting its normal closure have positive relative density. They therefore meet every prescribed density-one set in arbitrarily large primes. For example one may require (1), its rational-map extension up to $r=\lfloor(\log2/(2H))^{1/2}\rfloor-1$, and (2) for **all** $2\le e\le\lfloor(\log2/(2H))^{1/3}\rfloor$ simultaneously for small $H$. For each fixed source these are finite lists of degrees, so the starting prime may be chosen to make all rate errors as small as desired before decreasing $H$. The resulting binary rates tend to zero, with subpower rational-graph intersections and at most $Y^{(1+o(1))/e}$ points on each tested degree-$e$ curve. Proving a positive rate on this restricted family would give the uniform positive gap. The bounds above do not supply that rate.

## Larger degrees on a density-one set for each source

Still assume $H<\log2$. For any fixed monomial list as above, the condition $WH<\log2$ ensuring determinant transfer at every large prime may be replaced by $2Ns<\log2$ on a density-one set of primes depending on the source and the list. On a dyadic interval $2^{n-1}<p<2^n$ there are at most $|S_n|^{2N}$ ordered native determinants to inspect. Each nonzero determinant has log absolute norm $O_{\alpha,N,W}(n)$ by (3), so only $O_{\alpha,N,W}(1)$ prime divisors in this interval. Since $|S_n|=\exp((s+o(1))n)$, the deleted primes are exponentially fewer than the primes in the interval whenever $2Ns<\log2$. Summing the dyads proves the density statement. The remaining arguments use exactly the same native point bounds.

In particular the split-prime counterexample selection can impose the rational-graph estimate for every $r\le\lfloor(\log2)/(8H)\rfloor-1$ and the plane-curve estimate for every $2\le e\le\lfloor\sqrt{(\log2)/(2H)}\rfloor-2$, all at the same marks. Here $N\le2r+2$ for the maps and $2N=(e+1)(e+2)$ for the curves. Intersecting finitely many density-one sets for each fixed source leaves the same positive split density. Thus the number of tested degrees may grow linearly in $1/H$ for rational maps and proportionally to $1/\sqrt H$ for general plane curves.
