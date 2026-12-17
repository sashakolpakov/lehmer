# Which pairs of positions can change in many first-collision masks

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$.
Write $`Y_j(x)`$ for the number of subset sums of $`1,x,\ldots,x^{j-1}`$ in $`\mathbb F_p`$, and put $`g=\ln Y_n(x)/n`$.
Let $`b\ge(\ell+1)^{10}`$ be prime with $`b\ell\le\log_2 n`$.
Assume $`Y_\ell(x^b)=2^\ell`$ and the next site gives a collision, with normalized overlap
$`\rho=(2^{\ell+1}-Y_{\ell+1}(x^b))/2^\ell\ge\delta>0`$.
A first mask is the support of a monic signed relation of degree $`\ell`$ at $`x^b`$ with coefficients in $`\{-1,0,1\}`$.

Fix any set $`E\subseteq\{0,\ldots,\ell\}`$ and any collection of pairs $`i<j`$ for which $`E\mathbin\triangle\{i,j\}`$ is a first mask. Call $`i,j`$ its endpoints and $`j-i`$ its gap. Let $`q`$ be the gcd of all the gaps. Fix $`A>0`$ and set $`W=A\ell/\ln(8\ell)`$.
Either of the following tests gives $`g\ge c(A,\delta)>0`$ at every sufficiently large prime.

* Three distinct **signed gap lengths**, taken from all the numbers $`\pm(j-i)`$, lie in an interval of span at most $`W`$.
* Three distinct **endpoints**, taken from any of the pairs, lie in such an interval, and $`q\le W`$.

In particular, along any sequence with $`g\to0`$, $`\rho\ge\delta`$ and $`\ell\to\infty`$, the number of distinct positive gaps is $`o(\ln\ell)`$, uniformly over the choice of $`E`$. If the family occupies at least $`\epsilon\ln\ell`$ endpoints, all its gaps must be multiples of a single integer $`q`$ with $`q\ln\ell/\ell\to\infty`$. Indeed, among $`m\ge3`$ points in $`[0,\ell]`$ some consecutive triple has span at most $`2\ell/(m-2)`$, by summing the spans of all consecutive triples. The statements allow the endpoints to change in both coordinates and impose no condition on the signs of the observed returns.

## Two effects of reciprocity on pair sums

For a sufficiently large prime, the first-collision lifting argument gives a common monic irreducible nontorsion unit factor $`P`$ for all observed first relations. Write $`d=\deg P`$ and $`H=\ln M(P)`$. The overlap gives $`H\le B_\delta`$ for a finite constant depending only on $`0<\delta<1`$. Either $`H>(\ln2)/2`$ or $`d\ge\ell\ln2/(2\ln(8\ell))`$. If $`P`$ is nonreciprocal, Smyth already gives $`H\ge\ln\theta`$, where $`\theta>1`$ solves $`\theta^3=\theta+1`$. [Lifting, overlap and ordinary growth](positive-ordinary-growth-from-two-first-collision-relations.md) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

Take $`P`$ reciprocal and work in $`R=\mathbb F_2[T]/(\bar P)`$, writing $`z=T\bmod\bar P`$.
Put $`e(T)=\sum_{i\in E}T^i`$, $`U=e(z)`$ and $`V=e(z^{-1})`$. Inversion preserves the relations since $`\bar P`$ is reciprocal and $`z`$ is a unit. For every observed pair,

~~~math
                  U=z^i+z^j,\qquad V=z^{-i}+z^{-j}.
~~~

For its gap $`a=j-i`$, multiplication gives $`UV=z^a+z^{-a}`$ in characteristic two. All $`z^{\pm a}`$ therefore solve the same monic quadratic $`Y^2-UVY+1=0`$ in $`R`$. Three roots of a monic quadratic over any commutative ring have vanishing Vandermonde determinant, since its column of squares is a linear combination of its first two columns. Thus three distinct signed gaps $`r<s<t`$ give

~~~math
            \bar P\mid (T^{s-r}-1)(T^{t-r}-1)(T^{t-s}-1).             \tag{1}
~~~

The argument counts repeated factors of $`\bar P`$ in full. A related use of the Vandermonde determinant compares different word widths at one mask autocorrelation. [Three widths with the same autocorrelation](../2026-12-15/what-the-missing-positions-in-three-binary-collisions-determine.md#three-widths-and-the-exact-eliminant)

For the endpoints themselves let $`C=\gcd(\bar P,e)`$ and $`D=\bar P/C`$, taking monic gcds. The identity $`U=z^i(1+z^{j-i})`$ gives $`C\mid T^q-1`$ by the polynomial gcd identity for periods. Also $`V=z^{-i-j}U`$ gives $`\gcd(\bar P,e(T^{-1}))=C`$ up to Laurent units. Hence $`V(z^{i+j}-z^{i_0+j_0})=0`$ for any two pairs implies

~~~math
                  T^{i+j}\equiv T^{i_0+j_0}\pmod D.
~~~

Fix one pair $`i_0<j_0`$. Modulo $`D`$ every endpoint power solves $`Y^2-e(T)Y+T^{i_0+j_0}=0`$, because the sum and product of each pair of powers are fixed there. Applying the same Vandermonde identity to three distinct endpoints $`r<s<t`$ and multiplying by the period for $`C`$ yields

~~~math
       \bar P\mid (T^q-1)(T^{s-r}-1)(T^{t-r}-1)(T^{t-s}-1).           \tag{2}
~~~

This cancellation uses the polynomial quotient $`D=\bar P/C`$ and works even when $`C`$ and $`D`$ share factors or $`U`$ is zero.

## A uniform growth margin

In either test $`\bar P`$ divides a product of at most four period binomials with positive exponents at most $`W`$. Hence some $`u\le W`$ has $`k=\deg\gcd(\bar P,T^u-1)\ge d/4`$, by summing multiplicities factor by factor. The dyadic period estimate gives

~~~math
                    H\ge\frac{(5k-d)\ln2}{16u}
                       \ge\frac{d\ln2}{64W}.
~~~

Indeed the five integer factors of $`T^{16u}-1`$ given by $`T^u-1`$ and $`T^{2^ju}+1`$ for $`0\le j\le3`$ each have resultant with $`P`$ divisible by $`2^k`$, by their multiplication-matrix nullities modulo two. The absolute resultant of their product lies between one and $`2^d\exp(16uH)`$ since the marked unit is nontorsion. [Fixed-prime period estimate](../2026-12-15/a-fixed-prime-period-test-and-its-simultaneous-escape.md)

Combining the alternatives gives $`H\ge h_A=\min(\ln\theta,(\ln2)/2,(\ln2)^2/(128A))>0`$. The ordinary transfer estimate at the original multiplier now yields

~~~math
 g\ge I(h_A)\min(1,\ln2/B_\delta)-o_\delta(1),\qquad
 I(h)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],\quad
 v=\sqrt{1-e^{-2h}} .
~~~

The right-hand side has a positive limit inferior. The argument leaves open families whose few gap lengths all share a large divisor, as well as first collisions with vanishing normalized overlap. [Ordinary transfer estimate (1)](positive-ordinary-growth-from-two-first-collision-relations.md#lifting-the-complete-compressed-partition)
