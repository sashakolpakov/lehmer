# The product moments of the small projection slopes

Use the [finite projection experiment](the-height-and-distribution-of-all-projection-slopes.md#recovering-all-widths-from-a-single-width), with the same hypotheses. At $M=\lfloor\ln(p)/s\rfloor$ write $`Z_c`$ for the set of all nonzero slopes $z$ for which

~~~math
      \left|\left\{\sum_{i\lt M} b_i(x^i+z x^{M-1-i}):
                                 b_i\in\{0,1\}\right\}\right|
                           \le p^{(1+c)/2}.
~~~

In particular $`|Z_c|=p^{c+o(1)}`$ for each fixed $`0<c<1`$. Write $`Z_c^{(k)}`$ for the set of products of $k$ elements of $`Z_c`$, with repetitions allowed.

## The counts

For every fixed positive integer $k$, uniformly in the specified prime and multiplier,

~~~math
 \boxed{\begin{aligned}
 \#\{(z_1,\ldots,z_{2k})\in Z_c^{2k}:
        z_1\cdots z_k=z_{k+1}\cdots z_{2k}\}
      &=p^{\max(kc,\,2kc-1)+o(1)},
                  \\ |Z_c^{(k)}|&=p^{\min(kc,\,1)+o(1)} .
 \end{aligned}}                                                       \tag{1}
~~~

The first exponent is the smallest compatible with the cardinality of the set and the group. More generally, for fixed $l$ and fixed $`0<c_i<1`$, with $`S=\sum_{i=1}^l c_i`$, any prescribed signs and any $`z\in\mathbb F_p^\times`$ satisfy

~~~math
       \#\left\{(z_i)\in\prod_i Z_{c_i}:
                         \prod_i z_i^{\pm1}=z\right\}
                   \le p^{\max((S-h_p(z))/2,\,S-1)+o(1)}.                      \tag{2}
~~~

Here $`h_p(z)`$ is twice the log projection size divided by $\ln p$, less one, as in the finite experiment. If $`h_p(z)>S+\eta`$ for a fixed $\eta>0$, no such product occurs eventually, by the height formula and the product inequality. In particular these estimates apply at **every** minimizing pair on a density-one set of dyadic indices under failure of uniform growth.

## The two costs in an exact product

Use the field $K=\mathbb Q(\beta)$ of the [height formula](the-height-and-distribution-of-all-projection-slopes.md#the-intrinsic-quantity), degree $d$ with $d\ln n=o(n)$, involution $\iota(\beta)=\beta^{-1}$, and degree-one prime $\mathfrak p$ at $x$. Put $\lambda=\ln p$, $F=K^\iota$. Thus $[K:F]=2$. The field discriminant of $K$ has logarithm $o(\lambda)$ by the same Vandermonde bound. Use the height $`\mathcal H_K`$ of that formula, and $`\mathcal H_F`$ with the same convention over $F$.

For each allowed $`z_i`$ fix a lift of $`z_i^{\pm1}`$ at $\mathfrak p$ to $`u_i`$ with

~~~math
          u_i\iota(u_i)=1,\qquad
          \ln\mathcal H_K(u_i)\le(c_i+o(1))\lambda .
~~~

Inversion preserves height. The lifts exist by $`c_i<1`$ and the uniform height formula. A tuple counted in (2) has exact product $`u=\prod_i u_i`$ reducing to $z$. Put $`h=\ln\mathcal H_K(u)/\lambda\le S+o(1)`$.

For each possible **exact** $u$, we claim that at most

~~~math
                               p^{(S-h)/2+o(1)}                       \tag{3}
~~~

tuples give that product. Write $`\mathfrak b_i,\mathfrak b`$ for the denominator ideals of $`u_i,u`$ in the full ring of integers. The respective numerators are $`\iota\mathfrak b_i,\iota\mathfrak b`$. With $`\mathfrak B=\prod_i\mathfrak b_i`$ we have

~~~math
        \mathfrak B=\mathfrak b\,\mathfrak J,\qquad
                  \iota\mathfrak J=\mathfrak J
~~~

for an integral ideal $\mathfrak J$, by canceling the common part of $\mathfrak B$ and $\iota\mathfrak B$. Moreover

~~~math
     N\mathfrak J\le
          \frac{\prod_i\mathcal H_K(u_i)}{\mathcal H_K(u)}
                    \le p^{S-h+o(1)}
~~~

because the archimedean part of the height is submultiplicative.

An invariant ideal in a quadratic extension is an extended ideal times a squarefree product of ramified prime ideals. This follows from the exponents over split, inert and ramified primes separately. There are $\exp(o(\lambda))$ possibilities for the ramified part by the relative discriminant and the tower discriminant formula. The extended part has norm the square of the base norm. The Euler product bound from [the slope count](the-height-and-distribution-of-all-projection-slopes.md#counting-the-slopes) works over $F$ as well, so there are at most $p^{(S-h)/2+o(1)}$ choices for $\mathfrak J$.

Each $\mathfrak B$ so obtained has $p^{o(1)}$ ordered factorizations into $l$ ideals. Indeed $N\mathfrak B\le p^{S+o(1)}$. For fixed $R>2$ there are at most $dR$ prime ideals of norm at most $R$, each with $O(n)$ possible exponents, giving log count $`O_{R,l}(d\ln n)=o(n)`$. The other prime ideals occur with total multiplicity $`O_l(n/\ln R)`$ and each occurrence can be allocated in $l$ ways. Send $R\to\infty$. Finally each $`\mathfrak b_i`$ gives only $p^{o(1)}$ possibilities for $`u_i`$ by the unit packing bound in the slope count, since its numerator is fixed. This proves (3).

## Counting products at one prescribed residue

For fixed $A>0$ and $0\le v\le A$, uniformly,

~~~math
 \boxed{\displaystyle
    \#\{u:u\iota(u)=1,\ u\bmod\mathfrak p=z,
                          \ \mathcal H_K(u)\le p^v\}
                          \le p^{(v-1)_++o(1)}.}                          \tag{4}
~~~

Replace $u$ and $z$ by their negatives if $z=-1$. Thus $u\ne-1$. Set

~~~math
        y=\frac{u-1}{(u+1)(\beta-\beta^{-1})}\in F .
~~~

This expression is fixed by $\iota$, determines $u$, and has a single prescribed residue at $`\mathfrak q=\mathfrak p\cap\mathcal O_F`$ since $x^2\ne1$. We have $N\mathfrak q=p$. Also

~~~math
    \mathcal H_F(y)^2=\mathcal H_K(y)
       \le 2^{2d}\mathcal H_K(\beta)^2\mathcal H_K(u)
       \le p^{v+o(1)}.
~~~

For the fractional linear map $u\mapsto (u-1)/(u+1)$ use the maximum of the two homogeneous coordinates at each place. The finite maxima cannot grow and each archimedean maximum grows by a factor at most two. For the remaining factor use inversion and $`\mathcal H_K(\beta-\beta^{-1})\le 2^d\mathcal H_K(\beta)^2`$. Here $`\ln\mathcal H_K(\beta)=H=o(1)`$.

Write $Y=p^{v/2+o(1)}$ for this upper bound on $`\mathcal H_F(y)`$. Its denominator $\mathfrak c$ has norm at most $Y$ and is prime to $\mathfrak q$. Fix $\mathfrak c$, and round each $`\ln^+|\sigma y|`$ up to an integer, giving radii $`D_\sigma`$ by exponentiation. The number of choices is $`\exp(O_A(d\ln n))=p^{o(1)}`$, and

~~~math
                      \prod_\sigma D_\sigma
                             \le e^d Y/N\mathfrak c .
~~~

We can pack all the points in the same box **across different denominators**. Put $`D=\prod_\sigma D_\sigma\ge1`$. For two distinct such points $y,y'$ with denominators $\mathfrak c,\mathfrak c'$ we have

~~~math
     y-y'\in\mathfrak q(\mathfrak c\mathfrak c')^{-1},\qquad
     |N_{F/\mathbb Q}(y-y')|
        \ge \frac p{N\mathfrak c\,N\mathfrak c'}
        \ge \frac{p D^2}{e^{2d}Y^2}.
~~~

Scale the radii to one. The product of the moduli of each scaled difference is at least $pD/(e^{2d}Y^2)$, so the [same separation and packing argument](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) gives at most $e^{O(d)}\max(1,Y^2/(pD))$ points in the box. This proves (4) by summing over the radii alone.

Group $h$ into intervals of length $1/n$ up to $S+o(1)$. Combining (3) and (4) at the two ends of a bin with lower endpoint $v$ gives at most

~~~math
                   p^{(S-v)/2+(v-1)_++o(1)}
~~~

tuples there. A nonempty bin has $`v\ge h_p(z)-o(1)`$ by the height formula. For $v\le1$ the exponent is therefore at most $`(S-h_p(z))/2+o(1)`$, and above one it is at most $S-1+o(1)$. This proves (2). For (1) take $l=2k$ with $k$ signs of each kind and $z=1$, for which $`h_p(1)=o(1)`$. Equal tuples give the lower bound $p^{kc+o(1)}$ and Cauchy–Schwarz with at most $p-1$ products gives $p^{2kc-1+o(1)}$. Applying Cauchy–Schwarz again with the actual number of products gives the second formula.

These counts allow the projection restrictions to be tested using only addition and multiplication in the prime field. A fixed exponent violation of (1) at minimizing pairs on a positive upper density of dyadic scales would give uniform exponential growth. No such violation has been proved.

## Additive energy at the same primes

Under failure of uniform growth take the [minimizing units and primes of the random subset transition](the-full-random-subset-transition-around-the-prime-orbit.md#selecting-primes-for-wrapped-intervals). For each such unit one may retain $2^{n-o(n)}$ primes so that **for every fixed** $`0<c<1`$ the same $`Z_c`$ also has

~~~math
   \boxed{\begin{aligned}
      \#\{(z_i)\in Z_c^4:z_1+z_2=z_3+z_4\}
                      &=p^{\max(2c,4c-1)+o(1)},
                \\ |Z_c+Z_c|&=p^{\min(2c,1)+o(1)} .
   \end{aligned}}                                                       \tag{5}
~~~

No averaging over the multiplier is needed at the retained primes. The reductions at every root of the chosen unit there satisfy the same bounds.

Indeed fix a rational $c'$ with $`c<c'<1`$ and write $Q=2^n$. Use the full list of norm-one elements of $K$ of height at most $Q^{c'}$, of size $Q^{c'+o(1)}$ at most by [the denominator count](the-height-and-distribution-of-all-projection-slopes.md#counting-the-slopes). This list contains a lift of every member of $`Z_c`$ for all sufficiently large inputs, uniformly over the primes in question.

An equality $`u_1+u_2=u_3+u_4`$ on this list also holds for the inverses by applying $\iota$. At nonzero common sum this fixes the product, hence the unordered pair, while the zero sums give at most the square of the list size in quadruples. So there are at most $Q^{2c'+o(1)}$ exact equalities.

For every other quadruple $`y=u_1+u_2-u_3-u_4`$ has $`\mathcal H_K(y)\le 4^d Q^{4c'}`$. This follows by bounding $`\max(1,|y|)`$ place by place. Its numerator ideal has norm at most this height by the product formula, so only $O(1)$ different $n$-bit primes can give an extra equality for this quadruple, even allowing every possible reduction where the four entries are defined. Summing shows that for any fixed $\eta>0$, at most $Q^{1-\eta+o(1)}$ primes give more than $Q^{4c'-1+\eta}$ extra equalities.

Discard these exceptional sets for finitely many rational $c',\eta$ at a time and let the lists increase sufficiently slowly. This preserves $Q^{1-o(1)}$ primes and works for each fixed rational pair eventually. Now let $c'\downarrow c$ and $\eta\downarrow0$. This proves the upper bound on energy. The matching lower bound and the assertion about the sumset follow by Cauchy–Schwarz and the size of $`Z_c`$.

In particular when $`0<c<1/2`$ the numbers of nonzero sums with two different unordered representations are negligible relative to $`|Z_c|^2`$ at these primes. When $`1/2<c<1`$, sums and products both attain exponent one. These are simultaneous requirements under failure. Their incompatibility with the consecutive powers of a minimizing multiplier has not been established.
