# The factorial lower bound for joint theta values at power strides

Take a prime $`p`$, a nonzero residue $`x`$, and put

~~~math
 n=\lceil\log_2p\rceil,\qquad m=\lfloor\sqrt n\rfloor,\qquad
 K=\lfloor n^{1/4}\rfloor,\qquad s=\exp(\sqrt n).
~~~

For $`z\in\mathbb F_p`$ with any integer representative $`z_0`$, define the periodized Gaussian

~~~math
 G_s(z)=\sum_{j\in\mathbb Z}\exp[-\pi s^2(j+z_0/p)^2]
       =s^{-1}\sum_{v\in\mathbb Z}\exp(-\pi v^2/s^2)e^{2\pi i v z_0/p}.
~~~

For a nonempty set $`I\subseteq[1,K]\cap\mathbb Z`$ use the sum over all $`p^{|I|}`$ frequency tuples, including zero,

~~~math
 C_I=\sum_{t\in\mathbb F_p^I}\ \prod_{j=0}^{m-1}
                G_s\!\left(\sum_{a\in I}t_ax^{aj}\right),\qquad
 \mathcal R_I=\frac{C_I}{\prod_{a\in I}C_{\{a\}}}.
~~~

Suppose a nontorsion algebraic unit $`\alpha`$ reduces to $`x`$, write $`d=[\mathbb Q(\alpha):\mathbb Q]`$, and let $`H=\ln M(\alpha)`$. Fix $`C>0`$ and $`0<\delta<2`$, and assume $`d\le C\ln\ln n`$ and $`H\le2-\delta`$. These conditions include the source recovered from an enlarged proper progression for slow ordinary subset sums. [Recovery of the algebraic unit](the-integer-recurrence-for-the-labeled-powers-of-a-proper-progression.md#the-slowly-growing-ranks-at-logarithmic-width)

**Theorem.** Put $`d_b=[\mathbb Q(\alpha^b):\mathbb Q]`$. For every sufficiently large $`p`$ in this range,

~~~math
 \mathcal R_{[1,K]}\ \ge\ (1-O(e^{-n^2}))\prod_{b=1}^K b^{d_b}
      \ \ge\ (1-O(e^{-n^2}))(K!)^2,\qquad
 \ln\mathcal R_{[1,K]}\ \gg\ \frac{dK\ln K}{\ln\ln(3d)}.               \tag{1}
~~~

If all the powers generate $`\mathbb Q(\alpha)`$, the first product is $`(K!)^d`$. The proof identifies the full leading factor, including the contribution of the angles between the evaluation spaces. The threshold on $`p`$ may depend on $`C,\delta`$.

## Lifting and evaluating the joint Gaussian

For $`v\in\mathbb Z^m`$ put $`A_v(T)=\sum_{j<m}v_jT^j`$. Fourier expansion and character orthogonality give the exact normalization

~~~math
 C_I=p^{|I|}s^{-m}\sum_{\substack{v\in\mathbb Z^m
                  \\ A_v(x^a)=0\pmod p\ (a\in I)}}e^{-\pi\|v\|_2^2/s^2}.   \tag{2}
~~~

Write $`F_a`$ for the monic minimal polynomial of $`\alpha^a`$. The polynomials are pairwise distinct since their roots have absolute logarithmic height $`aH/d`$, which varies with $`a`$. Set $`F_I=\prod_{a\in I}F_a`$ and $`D_I=\sum_{a\in I}d_a\le Kd<m`$. On the ball $`\|v\|_2\le n^2s`$, the congruences in (2) are equivalent to $`F_I\mid A_v`$ in $`\mathbb Z[T]`$. Indeed if $`A_v(\alpha^a)`$ is nonzero, the logarithm of its absolute integral norm in $`\mathbb Q(\alpha)`$ is at most

~~~math
              d\ln(\sqrt m\,n^2s)+a(m-1)H=o(n)<\ln p .
~~~

An algebraic integer here reducing to zero has norm divisible by $`p`$. Conversely divisibility implies the congruences at any such reduction. The Gaussian tail outside the ball, even on the whole of $`\mathbb Z^m`$, is at most $`\exp(-\pi n^4/2)(1+\sqrt2s)^m`$ by extracting half its exponent and bounding each one-dimensional sum by one plus the integral. The congruences and the native divisibility condition therefore give theta sums differing by $`O(e^{-3n^2})`$ before multiplication by $`p^{|I|}s^{-m}`$. Both sums contain the zero vector.

Let $`\Lambda_I`$ be the lattice of coefficient vectors with $`F_I\mid A_v`$, of rank $`m-D_I`$ and intrinsic covolume $`\Delta_I`$. The shifts $`T^jF_I`$ for $`0\le j<m-D_I`$ form an integral basis because $`F_I`$ is monic. Its coefficient norm obeys

~~~math
 \|F_I\|_2\le\|F_I\|_1\le
 2^{Kd}\exp\!\left(\tfrac12 HK(K+1)\right).
~~~

Indeed $`\|F_a\|_1\le2^{d_a}M(F_a)`$ and $`\ln M(F_a)=(d_a/d)aH\le aH`$. Every nonzero vector of the intrinsic dual lattice pairs to a nonzero integer with some basis vector, so its length is at least $`1/\|F_I\|_2`$. In particular $`s/\|F_I\|_2\ge\exp(\delta\sqrt n/4)`$ eventually. For a lattice of rank at most $`m`$ with shortest length $`u`$, the number of points inside radius $`(j+1)u`$ is at most $`(2j+3)^m`$ by disjoint-ball packing. Summing over shells shows that all nonzero dual terms in Poisson summation together contribute $`O(e^{-3n^2})`$. Thus (2) gives simultaneously for all $`I`$

~~~math
 C_I=(1+O(e^{-3n^2}))\,p^{|I|}s^{-D_I}/\Delta_I,\qquad
 \mathcal R_I=(1+O(e^{-n^2}))\frac{\prod_{a\in I}\Delta_{\{a\}}}{\Delta_I}. \tag{3}
~~~

Here both the powers of $`p`$ and the powers of $`s`$ cancel, since the distinct irreducible polynomials give additive degrees.

## Resultants and the angles between evaluations

For a monic squarefree polynomial $`F`$ of degree $`D<m`$, form the complex matrix $`E_F`$ with rows $`(1,\gamma,\ldots,\gamma^{m-1})`$ at its roots $`\gamma`$. Its first $`D`$ columns form a square Vandermonde matrix $`U_F`$. Remainder upon division by $`F`$ is an integral $`D\times m`$ coefficient matrix $`A=[I_D\ B]`$, and $`E_F=U_FA`$. The formal-multiple lattice has basis given by the columns of $`[-B^{\mathsf T}\ I_{m-D}]^{\mathsf T}`$. Its squared covolume is

~~~math
 \Delta(F)^2=\det(I+B^{\mathsf T}B)=\det(I+BB^{\mathsf T})
             =\frac{\det(E_FE_F^*)}{|\det U_F|^2}.
~~~

The Vandermonde determinant for the full set of roots splits into within-polynomial factors and the cross differences that form the pair resultants. Hence, writing $`E_a=E_{F_a}`$ and $`E_I=E_{F_I}`$,

~~~math
 \frac{\prod_{a\in I}\Delta_{\{a\}}}{\Delta_I}
  =\prod_{\substack{a,b\in I\\a\lt b}}|\mathop{\mathrm{Res}}(F_a,F_b)|
    \left(\frac{\prod_{a\in I}\det(E_aE_a^*)}{\det(E_IE_I^*)}\right)^{1/2}.
                                                                            \tag{4}
~~~

The square root is at least one. In the Gram volume for the stacked rows, each new block of rows can only lose volume upon projection perpendicular to the preceding blocks. All the resultants in (4) are nonzero integers. The arithmetic divisibility already implies (1), with the last factor of (4) retained if a sharper estimate of the angles is available.

## Prime powers and the factorial

Whenever $`a,b\in I`$ and $`b/a=\ell^j`$ is a positive power of a prime, we have

~~~math
                         \ell^{d_b}\mid\mathop{\mathrm{Res}}(F_a,F_b).       \tag{5}
~~~

Indeed put $`\gamma=\alpha^a`$. Frobenius in the ring of integers modulo $`\ell`$ gives $`F_a(\gamma^{\ell^j})\equiv F_a(\gamma)^{\ell^j}=0`$. Thus $`F_a(\alpha^b)/\ell`$ is an algebraic integer belonging to $`\mathbb Q(\alpha^b)`$. Taking its norm there proves (5), including at ramified primes. For each $`b\le K`$ and each prime $`\ell\mid b`$, the indices $`a=b/\ell^j`$ for $`1\le j\le v_\ell(b)`$ all occur in $`[1,K]`$. The pairs are distinct. Their product contributes $`\ell^{v_\ell(b)d_b}`$, giving $`\prod_{b\le K} b^{d_b}`$ in (1). A nonzero power of a nontorsion unit cannot be a rational unit, so $`d_b\ge2`$. This gives the unconditional factor $`(K!)^2`$ within this family.

## Full-degree powers outside the divisors of one small integer

Let $`E=\mathbb Q(\alpha)`$ and let $`J`$ be the product of all odd primes $`\ell`$ for which a primitive $`\ell`$th root of unity belongs to $`E`$. The field contains their cyclotomic compositum of degree $`\prod_{\ell\mid J}(\ell-1)\le d`$. This bounds the number of such primes and gives $`J\le d^2`$, since $`\ell\le(\ell-1)^2`$ at odd primes. Put $`N=2\mathop{\mathrm{rad}}(d)J\le2d^3`$.

We claim $`d_b=d`$ whenever $`(b,N)=1`$. Factor $`b`$ into primes and form the power successively. At the first degree loss let $`\beta`$ be the current power generating $`E`$, and put $`E_0=\mathbb Q(\beta^\ell)`$. The relative degree $`e=[E:E_0]`$ is between two and $`\ell`$. If $`e=\ell`$ then $`\ell\mid d`$. Otherwise $`(e,\ell)=1`$. With $`u=N_{E/E_0}(\beta)`$ we have $`u^\ell=(\beta^\ell)^e`$. Choose integers $`A,B`$ with $`Ae+B\ell=1`$. Then $`u^A(\beta^\ell)^B\in E_0`$ is an $`\ell`$th root of $`\beta^\ell`$. Its ratio with $`\beta`$ is a nontrivial $`\ell`$th root of unity in $`E`$ since $`\beta\notin E_0`$. In either case $`\ell\mid N`$, a contradiction.

By Mertens' product theorem, $`\phi(N)/N\gg1/\ln\ln(3N)`$. For instance take $`z=\max(3,\ln N)`$. The factors from primes up to $`z`$ have product $`\gg1/\ln z`$. The primes dividing $`N`$ above $`z`$ have reciprocal sum at most $`(\ln N)/(z\ln z)`$, so their product is bounded below by an absolute positive constant. Counting complete periods of length $`N`$ in $`(K/2,K]`$ gives $`\gg K/\ln\ln(3d)`$ integers coprime to $`N`$, since $`N\le2d^3=o(K)`$. Each contributes at least $`d\ln(K/2)`$ to $`\sum_b d_b\ln b`$. This proves the logarithmic bound in (1). [Mertens' product theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)

## The degree-ten benchmark

For a Salem number $`\alpha`$, every positive power generates $`\mathbb Q(\alpha)`$. Each embedding fixing $`\alpha^b`$ must send $`\alpha`$ to a conjugate of the same modulus $`\alpha>1`$, and the expanding conjugate is unique. Hence the relative degree is one. In particular the degree-ten benchmark already gives $`\mathcal R_{[1,K]}\ge(1-O(e^{-n^2}))(K!)^{10}`$ at all its sufficiently late degree-one reductions.

In fact every fixed Salem source in the theorem satisfies $`\ln\mathcal R_{[1,K]}\gg_\alpha K^3`$. Choose $`a,b`$ independently and uniformly from the integers in $`[K/4,K/2]`$ and $`[3K/4,K]`$ respectively. For each pair of unit-circle conjugates $`z_i,z_j`$, the points $`z_i^a,z_j^b`$ converge in distribution to two independent uniform circle points. Each conjugate has infinite order, so every nonconstant Fourier coefficient of either marginal tends to zero by the geometric-series formula. Independence holds because $`a,b`$ are chosen independently. The probability that the distance of a given pair is below $`\epsilon`$ is therefore $`O(\epsilon)+o(1)`$. Choose $`\epsilon>0`$ sufficiently small in terms of $`d`$ and take a union bound. A positive proportion of the $`(a,b)`$ satisfy $`|z_i^a-z_j^b|\ge\epsilon`$ for every such pair.

For these $`(a,b)`$, every other cross difference between a root of $`F_a`$ and a root of $`F_b`$ has magnitude at least a fixed positive multiple of the larger root modulus. Indeed the two powers of the expanding real root have exponent gap at least $`K/4`$, as do the two powers of the contracting real root. Each off-circle power is separated in modulus from every unit-circle root. In the product of the larger moduli, the expanding $`b`$-root contributes $`\alpha^{db}`$, the expanding $`a`$-root contributes $`\alpha^{(d-1)a}`$ for the remaining columns, and the contracting pair contributes $`\alpha^{-a}`$. All remaining factors have larger modulus one. Thus $`|\mathop{\mathrm{Res}}(F_a,F_b)|\gg_\alpha\alpha^{db+(d-2)a}`$ for $`\gg_\alpha K^2`$ pairs. Every omitted resultant has absolute value at least one. Equations (3) and (4) prove the cubic lower bound.

Consequently even exceeding $`(K!)^A`$ for every fixed $`A`$ occurs at the benchmark. The companion estimate compares joint theta values to recover the logarithmic Mahler measure with a quantitative error. [Uniform height estimate from joint theta values](a-uniform-error-for-the-mahler-measure-from-joint-theta-values.md) · [Benchmark and first-drop equivalence](../2026-12-17/the-first-positive-fourier-coefficient-of-the-prime-theta-difference.md)
