# The progression size of a dense mask of Salem powers

Fix $0<\eta<1$ and a positive integer $r$. There are power-stable Salem units of arbitrarily large degree $d$, with a positive density $\eta+o(1)$ of sites among $a$ consecutive powers, for which the selected powers have affine dimension $u=(\eta+o(1))d$ over the rationals, even though $d=o(a)$. For their reductions, write $V_r(p,x)$ for the **least actual cardinality** of a translated generalized arithmetic progression of rank at most $r$ containing the selected powers in $\mathbb F_p$.

Take $b\to\infty$ through multiples of 30, $L=\lfloor\sqrt b\rfloor$, $a=bL$, $q=\lceil\eta b\rceil$, $u=q+3(L-1)-1$ and $X=2^{2^a}$. Throughout $X<p\le2X$, the natural width $\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ is exactly $a$. For **every** scalar reduction $x$ of the specified Salem polynomial in this dyad,

```math
                     V_r(p,x)\le p^{1-r/u}(\ln p)^{o(1)}.                 \tag{1}
```

Outside $O_{r,\eta}(X/(\ln X)^3)$ rational primes, **every** such reduction also satisfies

```math
                     V_r(p,x)\ge p^{1-r/u}(\ln p)^{-5}.                  \tag{2}
```

At least $\gg X/(d\ln X)$ primes in the dyad have such a root of order greater than $\lceil\log_2 p\rceil$ satisfying both bounds. Thus the exponent is strictly smaller than $1-r/d$, with leading deficit $r(1/\eta-1)/d$. The measure tends to the plastic number. This family has exponential ordinary binary growth.

## The exact affine dimension

Take $A=T^3-T-1$ and $`A^*=1-T^2-T^3`$. The degree-$`d`$ polynomial $`P_b=(T^bA-A^*)/(T-1)`$ is irreducible for $b\equiv0\pmod{30}$, with $d=b+2$ and a unique exterior root $\alpha>1$. It is Salem and $\alpha$ tends from below to the real root $\rho$ of $T^3-T-1$. No distinct conjugates of $\alpha$ have torsion quotient: send the first root to the unique exterior one, and the second would also have its modulus. Moreover $`\mathop{\mathrm{Res}}(A,A^*)=-1`$, so the denominator $A(x)$ is nonzero at every scalar reduction. [Gross, Hironaka and McMullen, Theorem 1.1 and Corollaries 1.2–1.4](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf#page=2) · [Plastic-seed limit and indexing](the-degree-cutoff-for-growth-polynomials-of-coxeter-polygons.md#which-polygons-can-contribute)

Select exactly $j=bh+i$ with $0\le h<L$ and $0\le i<q$. After multiplication by $A(\alpha)^{L-1}$, these powers have polynomial representatives

```math
           F_{h,i}(T)=T^i A(T)^{L-1-h} A^*(T)^h,\qquad \deg F_{h,i}\le u.
```

Let $U_m$ be the rational polynomials of degree less than $m$. For $m\ge3$ one has $`AU_m+A^*U_m=U_{m+3}`$. Coprimality makes the intersection $`AA^*U_{m-3}`$, so the dimensions agree. Starting at $U_q$ and iterating proves the representatives span $U_{u+1}$. For large $b$, $u+1\le d$ and evaluation at $\alpha$ is injective. Every representative takes the same nonzero value $(-1)^{L-1}$ at one, so their affine dimension is exactly $u$. The argument also works whenever $q\ge3$ and $u+1\le d$. In particular taking $L=\lfloor\kappa b\rfloor$ for $0<3\kappa<1-\eta$ leaves a positive fraction of the degree missing even at a width proportional to $d^2$.

Fix the anchor $F_{0,0}$. Each polynomial $(F_{h,i}-F_{0,0})/(T-1)$ is integral, of degree less than $u$, and has coefficient sum in absolute value, and hence Euclidean norm, at most $K=2(u+1)3^{L-1}$. Indeed before division the coefficient sum in absolute value is at most $2\cdot3^{L-1}$, and polynomial division takes partial sums. At prime reductions with $x\ne1$, the selected values are a common translate and a common nonzero multiple of the readings of these vectors by $(1,x,\ldots,x^{u-1})$. A reduction $x=1$ has a singleton image and satisfies (1) directly.

## Compressing an integer ball into a progression

Let a nonzero linear form modulo $p$ read vectors in $\mathbb Z^u$ of Euclidean norm at most $K\ge1$. For $1\le r<u$ and $p$ sufficiently large in terms of $r$, assume $u^{(u-r)/2}<p^{r/u}$. Then the image is contained in a rank-$`r`$ progression of presentation volume at most

```math
                 (3K)^r c_r u^{(u-r)/2}p^{1-r/u}.                        \tag{3}
```

The integer kernel has determinant $p$. Minkowski's second theorem for the unit cube gives $u$ successive sup-norm minima of product at most $p$. The smallest $u-r$ have product at most $p^{1-r/u}$. Take independent kernel vectors realizing these minima and let $S$ be the intersection of their real span with $\mathbb Z^u$. Their Euclidean volume is at most $u^{(u-r)/2}p^{1-r/u}<p$. Their index in $S$ is at most this volume since $S$ has covolume at least one. Hence $S$ is still in the kernel, by invertibility of that index modulo $p$.

The integral orthogonal complement of $S$ has rank $r$ and the same covolume. This follows by applying the Hodge star to the exterior product of a primitive lattice basis: its complementary minors are again relatively prime and give the primitive exterior product of the orthogonal lattice. The Euclidean second theorem there gives independent vectors $y_1,\ldots,y_r$ with product of lengths at most $c_r\det S$, where $`c_r=2^r/\mathop{\mathrm{vol}}(\mathbb B^r)`$. Their index in the orthogonal lattice is at most $c_r$. Thus for $p>c_r$ their rows span its reduction, which is the full mod-$`p`$ annihilator of $S$ by primitivity. The reading is a linear combination of these rows. Each integer coordinate $y_i\cdot v$ lies in an interval containing at most $`3K\|y_i\|`$ integers. Multiplying these bounds proves (3). Here $\ln K=O(L+\ln d)$ and $d\ln d=o(a)$, so its extra factor has logarithm $o(\ln\ln p)$, proving (1).

## A lower bound for almost every prime

Choose $u$ natively independent differences from the anchor among the selected powers. They have the form $\alpha^{j_i}-1$ with $1\le j_i<a$. Suppose a progression of rank $r$ and actual size $V$ contains the original powers after reduction. Choose coordinate representatives for their differences within the centered difference box. The sums of up to $h$ copies of each of the $u$ differences lie in at most $(2uh+1)^r$ translates of the progression, by covering each integer coordinate interval. For $h=\lceil[2(3u)^rV]^{1/(u-r)}\rceil$, the $(h+1)^u$ tuples outnumber their possible residues. Thus $x$ is a root of a polynomial

```math
               W(T)=\sum_{i=1}^u c_i(T^{j_i}-1),\qquad
                      |c_i|\le h,\qquad W(\alpha)\ne0 .
```

The last assertion uses the native independence. If (2) fails, all these choices over the dyad number at most $X/(\ln X)^4$ for sufficiently large $b$. Indeed $(2h+1)^u\le 5^u[2(3u)^rV]^{u/(u-r)}$. Substituting $V<(2X)^{1-r/u}(\ln X)^{-5}$ gives a factor $2X$, a saving of at least $(\ln X)^5$, and remaining factors $\exp(O_r(u+\ln u))=(\ln X)^{o(1)}$. Each nonzero integer norm has

```math
            \ln|N(W(\alpha))|\le d\ln(2uh)+a\ln\rho\ll_{r,\eta}\ln X .
```

Only $O_{r,\eta}(1)$ dyadic primes can divide it. This bound suffices for the exceptional set in (2), and applies to all roots at each remaining prime.

The field $\mathbb Q(\alpha)$ has $\ln(3|\Delta|)+d\ln(2d)=O(d\ln(2d))=o(\ln\ln X)$ by the Vandermonde discriminant bound and $M(P_b)<\rho$. The degree-one prime estimate supplies $\gg X/(d\ln X)$ rational primes with a scalar reduction. Primes having a root of order at most $\lceil\log_2(2X)\rceil$ divide the product of the nonzero norms $N(\alpha^j-1)$ up to that exponent. Its logarithm is $O(d\ln X+(\ln X)^2)$, so at most $O(d+\ln X)$ dyadic primes are lost. This proves simultaneous attainment at eligible primes. [Uniform degree-one prime estimate](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions)

## What the integral norm gives at every quotient

For fixed $b$ and an integer $k$ tending to infinity, let $Q=|P_b(k)|$. Evaluation at $k$ gives a cyclic quotient of the power order of index $Q$. In this quotient the least actual cardinality of a translated rank-$`r`$ progression containing the selected values is of order

```math
                              Q^{(u-r)/d}.                                 \tag{4}
```

For the lower bound, in any scalar quotient of index $Q$ use the same $u$ independent differences. Choose $h=\lfloor Q^{1/d}\rho^{-a/d}/(4u)\rfloor$. Distinct digit sums on these differences with digits from zero through $h$ differ by a nonzero algebraic integer of absolute norm at most $(2uh)^d\rho^a<Q$. An element of the kernel has norm divisible by $Q$, since its principal ideal lies in the kernel. The coordinate-box covering therefore gives $(h+1)^u\le(2uh+1)^rV$, which implies the stated lower bound with a constant depending on $b,r$.

For the upper bound at $k$, $A(k)$ is invertible modulo $Q$ by the resultant, and $Q^{1/d}\sim k$. Split the $u$ coefficients of each anchor-subtracted and divided representative into $r$ nonempty consecutive blocks. A block of $m$ coefficients, after shifting its first exponent to zero, takes an integer value of magnitude at most $K k^{m-1}$ by the coefficient sum bound. Using the starting powers of $k$ as the directions gives presentation volume at most $(3K)^r k^{u-r}$. Translating and scaling recovers the original visits. This proves (4). Thus the integral norm lower bound can be attained in cyclic quotients. Attainment of this smaller exponent at exceptional primes in the prescribed dyads is open here.

For all large $b$, $\alpha>13/10$ and $\alpha^3>2$. Every third site has distinct binary sums by the largest differing power. Every signed word of width $a$ with nonzero native value has norm of absolute value at most $a^d\rho^a<p$, so the same holds at every scalar reduction in these dyads. For any fixed measure ceiling strictly below $\rho$, only finitely many members of this family remain. In particular the low-rank examples of unbounded degree do not have measure below $6/5$. [Quantitative convergence to the plastic number](the-critical-determinant-degree-cutoff-for-pisot-shifts.md#the-plastic-seed-at-the-endpoint)

```gp
A=x^3-x-1; B=1-x^2-x^3; b=30; L=3; q=9;
P=(x^b*A-B)/(x-1); assert_true(t)=if(!t,error("check"));
assert_true(polresultant(A,B)==-1 && polisirreducible(P) && poldegree(P)==32);
F=vector(q*L,k,x^((k-1)%q)*A^(L-1-(k-1)\q)*B^((k-1)\q));
u=q+3*(L-1)-1; M=matrix(u+1,#F,i,j,polcoef(F[j],i-1));
N=matrix(u+1,#F-1,i,j,M[i,j+1]-M[i,1]);
assert_true(matrank(M)==15 && matrank(N)==14);
```
