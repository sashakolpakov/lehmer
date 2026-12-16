# Unipotent projective orbits in ordinary cyclic subset sums

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and let $`S`$ be the distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, where $`x`$ has order at least $`n`$. Put $`Y=|S|`$ and $`g=(\log Y)/n`$. Consider a fractional linear map $`T\in\operatorname{PGL}_2(\mathbb F_p)`$ with exactly one fixed point over the algebraic closure, and suppose this fixed point is finite. Such a map is non-affine and unipotent in the projective group. Suppose $`e_0,\ldots,e_{m-1}\in S`$ are distinct and $`T(e_j)=e_{j+1}`$ for $`0\le j<m-1`$. Let $`k`$ bound the number of sites in a chosen binary representation for each of these endpoints. One can always take $`k=n`$.

**Theorem.** There are absolute $`g_0,c,C>0`$ and a set of primes of relative density one such that the following holds at every sufficiently large prime of the set, simultaneously for all eligible $`x`$ and all such orbits. If $`g\le g_0`$ and $`m\ge C\log(2k)`$, then

~~~math
        g\ge c\left(\frac{\log\log(4+n/m)}{\log(4+n/m)}\right)^3.       \tag{1}
~~~

The same assertion holds **at every sufficiently large prime** under the additional hypothesis

~~~math
                       \log(2k)\le c\,\frac{\log(1/g)}{g}.               \tag{2}
~~~

In particular, for every fixed $`A>0`$, an orbit of at least $`ng^A`$ terms forces $`Y>\exp(c_A n)`$ on a density-one set of primes. At every sufficiently large prime, the same positive conclusion holds for endpoints with bounded site counts, with a constant allowed to depend on the bound. For $`A=1`$ the orbit test needs only $`\lceil\log Y\rceil`$ terms. These are arithmetic progressions in a fractional linear coordinate with a finite pole.

## A finite-difference bound for integral values

Let $`K`$ be a number field of degree $`d`$. Suppose the $`m`$ values

~~~math
                    U_j=a+\frac{q}{b+j},\qquad 0\le j<m,               \tag{3}
~~~

are algebraic integers in $`K`$, with $`a,b,q\in K`$, $`q\ne0`$ and all denominators nonzero. For every complex embedding $`\sigma`$ take $`M_\sigma\ge\max(1,\max_j|\sigma U_j|)`$. Then

~~~math
               m\ll 1+\frac1d\sum_\sigma\log M_\sigma                  \tag{4}
~~~

with an absolute constant. The bound is independent of the height of the pole and of the degree of the field.

For $`m\ge60`$ put $`h=\lfloor m/20\rfloor`$ and take the two blocks of $`h+1`$ consecutive indices starting at $`s=0`$ and $`s=m-1-h`$. In either block the order-$`h`$ forward difference $`D_s=\Delta^h U_s`$ is a nonzero algebraic integer. The identity for the finite difference of a reciprocal gives

~~~math
             D_s=(-1)^{h-1}h!\,
                    \frac{U_{s+1}-U_s}{\prod_{i=2}^h(b+s+i)}.          \tag{5}
~~~

This follows by induction from $`\Delta^h(1/z)=(-1)^h h!/[z(z+1)\cdots(z+h)]`$ with the unit forward shift. At any embedding, at most one of the two blocks can have an index $`s+i`$ within distance $`4h`$ of $`-\sigma b`$ because the blocks are separated by more than $`8h`$. For the other block (5) gives $`|\sigma D_s|\le 2M_\sigma h!/(4h)^{h-1}`$. For the first use the binomial expansion of the difference to obtain $`|\sigma D_s|\le2^hM_\sigma`$. Consequently

~~~math
       |\sigma(D_0 D_{m-1-h})|\le 8h\,2^{-h} M_\sigma^2 .
~~~

The choice of the farther block may change with the embedding. The product involves both blocks at every embedding, and its absolute field norm is a positive integer. Taking logarithms gives $`h\log2\le\log(8h)+(2/d)\sum_\sigma\log M_\sigma`$, proving (4). Bounded $`m`$ is absorbed by the absolute constant.

## Lifting the orbit and its finite fixed point

When $`g`$ is sufficiently small the all-prime full-width inverse gives a nontorsion unit $`\alpha`$ whose monic minimal polynomial vanishes at $`x`$, with degree $`d`$ and $`H=\log M(\alpha)`$ satisfying

~~~math
                   H\ll g,\qquad d\ll ng/\log(1/g).                    \tag{6}
~~~

Work in $`K=\mathbb Q(\alpha)`$, reducing $`\mathbb Z[\alpha]`$ by $`\alpha\mapsto x`$. Write $`U_j=W_j(\alpha)`$ for lifts of the endpoints by word polynomials on at most $`k`$ sites. The lifts are distinct because their reductions are distinct. For $`m\ge4`$, three successive pairs determine the map $`T`$. For a pair $`u,w`$ form the row $`R(u,w)=(u,1,-uw,-w)`$. A matrix with entries $`A,B,C_1,D`$, read by rows, maps $`u`$ to $`w`$ when its entries annihilate $`R(u,w)`$ and its determinant is nonzero. The three rows of the seed pairs have rank three modulo $`p`$. The source and target triples each have distinct points, so there is a unique invertible projective map between them. A singular nonzero matrix cannot satisfy all three conditions, since two of the three source points outside its kernel would have the same image. [Inverse theorem at the full width, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Projective reconstruction from three transitions](the-ratios-of-long-geometric-progressions-among-ordinary-cyclic-subset-sums.md#recovering-the-projective-transformation-of-the-endpoints)

Take the four signed cofactors of the first three native rows, giving a matrix $`M=\left(\begin{smallmatrix}A&B\\ C_1&D\end{smallmatrix}\right)`$ in $`\mathbb Z[\alpha]`$. It reduces to a representative of $`T`$. In particular $`\det M`$ and $`C_1`$ have nonzero reductions because $`T`$ is invertible and does not fix infinity. For $`j\ge3`$ the equation imposing the next transition is the vanishing of the four-by-four determinant with the fourth row $`R(U_j,U_{j+1})`$. It involves at most six endpoints and has total degree four as a polynomial in them. One more polynomial, evaluated at the four seed endpoints, is

~~~math
               \mathcal D=(A+D)^2-4(AD-BC_1)
                         =(A-D)^2+4BC_1 .                               \tag{7}
~~~

It has degree at most six since the four cofactors have degrees $`3,4,2,3`$. Both (7) and every transition determinant vanish on reduction. All have bounded integer coefficient one-norm as polynomials in the endpoints.

At any embedding $`|\sigma U_j|\le k\max(1,|\sigma\alpha|)^{n-1}`$. Hence any nonzero value among these polynomials has absolute norm with logarithm at most $`C_2(d\log(2k)+nH)`$ for an absolute $`C_2`$. Under (2) and (6) this is less than $`\log p`$ on taking $`c,g_0`$ sufficiently small. Divisibility by $`p`$ proves that all these values are zero in $`K`$, simultaneously at the given prime.

For unrestricted site counts work on $`X=2^{n-1}<p<2X`$ and take $`B_0=X^{1/8}`$. List the monic irreducible nontorsion unit polynomials of degree below $`n`$ and measure at most $`2^{1/32}`$, which includes (6) for small enough $`g_0`$. The Dubickas–Konyagin count gives at most $`X^{1/16}`$ such labels at large widths. At each root stop at the first width through $`n`$ with native support larger than $`B_0`$, or at $`n`$ if there is no crossing. There are at most $`2B_0`$ stopped values. Delete prime divisors of the nonzero native differences between them, of every nonzero discriminant (7), and of every nonzero transition determinant on the stopped set. The total number of deletions is at most $`X^{1/16}(2B_0)^6 n^{O(1)}=o(X/\log X)`$ by the norm bound with $`k=n`$. At a surviving prime, for $`g\le g_0`$ we have $`Y\le B_0`$, so injectivity at the stopped width rules out a crossing. Thus the complete endpoint set lifts bijectively and every required determinant vanishes in $`K`$. Summing over dyads proves relative density one. [Dubickas–Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) · [Endpoint stopping argument](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

## Applying the bound to binary words

Now $`\lambda=(A+D)/2`$ satisfies $`\lambda^2=\det M\ne0`$ and $`C_1\ne0`$. The fixed point $`a=(A-D)/(2C_1)`$ belongs to $`K`$. For the native map $`T_0`$ represented by $`M`$, direct calculation gives

~~~math
   \frac1{T_0(z)-a}=\frac1{z-a}+\frac{C_1}{\lambda}.
~~~

Each native pair is carried to the next by $`T_0`$ because the matrix is invertible and the imposed equations hold. No term equals $`a`$, since all terms are distinct and $`a`$ is fixed. Iterating with $`q=\lambda/C_1`$ gives (3) with $`b=q/(U_0-a)`$. In (4) take $`M_\sigma=k\max(1,|\sigma\alpha|)^{n-1}`$. We obtain the more precise bound

~~~math
                    m\ll 1+\log k+(n-1)H/d .                           \tag{8}
~~~

Thus $`m\ge C\log(2k)`$ with a sufficiently large $`C`$ gives $`d\ll nH/m\ll n/m`$. Voutier's degree bound, with bounded-degree finiteness at the small degrees, gives $`H\gg(\log\log(4+d)/\log(4+d))^3`$. Substitution in (6), using eventual monotonicity of this last function, gives (1). [Voutier, height lower bound](https://arxiv.org/pdf/1211.3110#page=2)

For the claimed positive rate, $`g^{-1}\ll\log^3(2d)`$ and $`d<n`$ imply $`ng^A\gg_A n/\log^{3A}(2n)`$. This exceeds $`C\log(2n)`$ eventually. If $`m\ge ng^A`$ then (8) and (6) give $`d\ll g^{1-A}`$. As $`g\to0`$, the bound $`g^{-1}\ll\log^3(2d)`$ requires $`d`$ to tend to infinity faster than any fixed power of $`1/g`$. The two bounds contradict each other. For fixed $`k`$ condition (2) holds throughout a sufficiently small fixed range of $`g`$, proving the all-prime specialization.

The finite fixed point matters. At a fixed Salem number $`1<\beta<\sqrt2`$ of degree $`d`$, ordinary binary endpoints contain affine arithmetic progressions of length comparable to $`(\beta^n n^{d-2})^{1/d}`$, including at all sufficiently large scalar reductions at their original width. Their lengths can therefore exceed the right side of (8) exponentially. For these affine progressions the second difference already vanishes, so the nonzero norm in (4) is unavailable. The unrestricted growth question remains open for endpoint sets where every long unipotent orbit has its fixed point at infinity. [Affine progressions for a fixed Salem source](../2026-12-11/the-longest-arithmetic-progression-in-the-binary-sums-at-a-fixed-small-salem-number.md)
