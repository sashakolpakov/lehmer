# The positive partition series modulo five and the monodromy of a first drop

Fix a real threshold $0<s\le\ln2$. For each positive odd $m$ retain $m$ in $S$ when the minimum of $2^{\deg P}\lVert P^{[m]}\rVert_1$ over minimal polynomials of nontorsion algebraic units is at least $e^{sm}$. The roots of $P^{[m]}$ are the $`m`$th powers of those of $P$, with multiplicity. Write $h=\inf_P\ln M(P)$. If $h\ge s$, all positive odd sizes survive. If $h<s$, a single polynomial of log measure below $s$ excludes every sufficiently large odd size. In both cases $1\in S$. [Score inequalities and the selector alternative](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#the-square-root-for-the-full-odd-product)

Define the ordinary integer counts
~~~math
 P_S(x)=\prod_{m\in S}(1+x^m)^{24},\qquad
 Z_k=[x^k]P_S(x)^k,\qquad F_S(z)=\sum_{k\ge0}Z_kz^k .
~~~
Thus $Z_k$ counts selections of total size $k$ from $24k$ distinguishable copies of every retained size. Write $f$ for the reduction of $F_S$ modulo five and $K=\overline{\mathbb F}_5(z)$.

**Theorem.** If $h\ge s$, then $f^2=(1-z)/(1+z)$ and $[K(f):K]=2$. If $h<s$, then
~~~math
 [K(f):K]=24\sum_{m\in S}m ,
~~~
and the Galois group of the normal closure is nonsolvable. In particular, at a single fixed positive threshold, proving that $f$ lies in a solvable Galois extension of $K$ would give $h\ge s$. The arithmetic input needed to establish solvability remains open.

## The quadratic series at the full selector

Write $S_0$ for all positive odd sizes. The full level-two period gives
~~~math
 F_{S_0}(z)=\frac{(1-64z)^{-1/2}}{H(z)^2},\qquad
 H(z)=\sum_{k\ge0} b_k^2z^k,\qquad
 \sum_{k\ge0} b_kz^k=(1-8z)^{-1/4}.
~~~
Here the fractional powers have constant term one and $b_k$ are integers. The identity comes from the quadratic transformation of the elliptic period. [Derivation and integrality](the-first-nonsquare-coefficient-of-the-positive-partition-period.md#a-hypergeometric-function-for-the-full-set)

Let $g=\sum b_kz^k$ modulo five. Its fourth power is $(1-8z)^{-1}$, so $g(z)=(1-8z)g(z^5)$. Consequently the only possible nonzero digits in the last base-five position of the index are zero and one, with respective multipliers $1$ and $-8$ on the previous coefficient. Squaring coefficients gives $H(z)=(1+64z)H(z^5)=(1-z)H(z)^5$ in characteristic five. Thus $H^{-4}=1-z$, and the period formula proves $f^2=(1-z)/(1+z)$. Its right side has a simple zero at one and hence is nonsquare in $K$.

The constant term fixes the root as $f=(1-z)(1-z^2)^{-1/2}$. For all $j\ge0$ this gives
~~~math
 Z_{2j}\equiv 4^{-j}\binom{2j}{j},\qquad
 Z_{2j+1}\equiv-4^{-j}\binom{2j}{j}\pmod5 .
~~~
For a proper selector these congruences locate the first omitted odd width $M$. The first failure occurs at $M$ if $5\nmid M$ and at $M+1$ otherwise. All earlier counts through $M-1$ agree. Exactly $24M$ single-part selections disappear at $M$. If $5\mid M$, then at $M+1$ the lost selections each use one size-$`M`$ part and one size-one part, in $[24(M+1)]^2\equiv1\pmod5$ ways. No additional odd size between $M$ and $M+1$ can be omitted.

## The two points over zero

For finite $S$ set $B(x)=\prod_{m\in S}(1+x^m)$, $d=\sum_{m\in S}m$ and $D=24d$. The map $z=x/B(x)^{24}$ has degree $D$ over $k=\overline{\mathbb F}_5$, since $B(0)=1$. Its derivative at zero is one, so it is separable. Lagrange inversion gives the following rational function after substitution in the integral series and reduction modulo five:
~~~math
 f(z(x))=\left(1-24\sum_{m\in S}\frac{m x^m}{1+x^m}\right)^{-1}.
~~~
Indeed the inverse branch $x(z)$ satisfies $F_S(z)=zx'(z)/x(z)$. The rational function on the right has degree at most $d$, as multiplying the numerator and denominator by $B$ shows. It is nonconstant because the coefficient of $z$ in $f$ is $24$. Thus $f$ lies in $k(x)$ and lies outside $k(z)$, since a nonconstant rational function of $z(x)$ has degree at least $D$. [Formal inversion for the partition series](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md#inverting-the-series-and-identifying-the-modular-form)

There are no intermediate fields strictly between $k(z)$ and $k(x)$. Indeed, take the smooth projective curve of any intermediate field. Its fiber above zero has at most two points, since the fiber on the $x$-line is $x=0,\infty$ with multiplicities $1,D-1$. If the intermediate fiber has one point, its ramification index equals the degree down to the $z$-line. This divides the local degree one at $x=0$. If the intermediate fiber has two points, $x=0$ is the sole point above its image on that curve. Its ramification index for the upper map equals the degree of the upper map, and again divides one. Both arguments use that the constant field is algebraically closed. In particular $K(f)=k(x)$.

The normal closure acts primitively on its $D$ embeddings, since an intermediate field would correspond to a subgroup strictly between a point stabilizer and the whole group. A faithful primitive solvable permutation group has prime-power degree. Indeed, a minimal nontrivial normal subgroup of a finite solvable group is elementary abelian. Its orbits are blocks, so it is transitive. In an abelian transitive subgroup an element fixing one point fixes them all, so the subgroup is regular and the degree is its order. Here $D$ is divisible by both two and three. This proves nonsolvability. [Primitive solvable groups, Jones, Theorem 4.6](https://www.savbb.sk/conf/sschool/material/PermGpsNotes.pdf#page=18)

This also rules out $f^a\in K$ for every integer $a>0$ on the finite branch. The extension $K(f)/K$ is separable. The prime-to-five part of such a power equation defines a cyclic extension over $K$, which contains all its roots of unity, and its remaining fifth-power part is purely inseparable. A separable subextension would have solvable normal closure.
