# The winning-degree partition product from a scalar binary return moment

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ raise its roots to their $`m`$th powers with multiplicities. Let $G_m$ minimize $`2^{\deg P}\|P^{[m]}\|_1`$, where the norm sums absolute coefficients. Write $d_m$ for the least degree of a minimizer. A single scalar return probability recovers $d_m$ exactly. A shorter test for the positive-gap degree bound averages over all candidate marks and uses only $m^4$ independent fair binary words per return side.

## The prime and the scalar moment

At each integer $m\ge100000$ use the existing catalogue prime. Explicitly put $w=8m\lceil\log_2(4m)\rceil$, $l=\lceil\log_2(4w)\rceil$, $k=1024wl^4$, and take the first prime $p>\max(2^k,(4w)^{4w^2})$ splitting all monic polynomials of degree below $w$ with coefficients in $`\{-1,0,1\}`$ and constant term $\pm1$. Retain the marks of order $>2w^2$ with a binary collision at width $w$ and at most $2^{s/4}$ distinct binary outputs at $s=\lfloor k/(4l)\rfloor$. Group marks with identical width-$`k`$ binary partitions, and keep the classes of size at most $m$.

The catalogue theorem identifies each class $E$ with the full set of distinct reductions of the conjugates of one unit of degree $d=|E|$ and log measure $H<1/5$. Its integer score $S_m(E)$ is obtained by forming $\prod_{x\in E}(Z-x^m)$ modulo $p$, taking centered representatives of the coefficients, summing their absolute values, and multiplying by $2^d$. Every least-degree winner is represented. There are at most $N\le w3^w$ retained marks by counting signed word differences and their roots. [Finite cyclic catalogue and score theorem](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#a-finite-cyclic-calculation-of-the-dyadic-coefficient)

For $x\in E$ let $J_{R,u}(x)$ be the probability that the sum of $R$ independent fair width-$`u`$ binary words evaluated at $x$ equals the sum of another $R$ independent copies. A width-$`u`$ word uses the positions $1,x,\ldots,x^{u-1}$. This rational probability has the scalar Fourier formula
~~~math
 J_{R,u}(x)=\frac1p\sum_{a\bmod p}
                    \prod_{j=0}^{u-1}\cos^{2R}(\pi a x^j/p).             \tag{1}
~~~
For $u\le m$ and $1\le R\le m^{16m}$ all these probabilities equal their native values at a complex root of $P$. A difference polynomial with coefficients bounded by $R$ which fails to vanish natively has nonzero integral norm of magnitude at most $(Ru)^d e^{(u-1)H}<p$. The last strict bound follows already from $d\le m$, $H<1/5$ and $p>(4w)^{4w^2}$. A modular zero would make this norm divisible by $p$. Thus any one mark in the class suffices throughout.

## Recovering an exponent of the partition product

Take $R=m^{16m}$ and $u=m$. For every catalogue class,
~~~math
     d\le -\frac{2\ln J_{R,m}(x)}{\ln R}< d+\frac12 .                  \tag{2}
~~~
The first $d$ powers are independent over the rationals. Conditional on the later differences, the first $d$ coefficient differences must each take one prescribed value if the endpoints agree. Their maximal atom is $b_R=4^{-R}\binom{2R}{R}\le(R+1)^{-1/2}$ by induction on $R$. This gives $J_{R,m}\le b_R^d$.

For the reverse estimate, let $B$ be the integer matrix of the first $m$ powers in the integral power basis of $\mathbb Z[\alpha]$. Its first $d$ columns form the identity. The random endpoint $X$ of the $R$ words has covariance $RBB^{\mathsf T}/4$. Add independent uniform noise on the half-open unit cube to $X$. Its differential entropy is exactly the discrete Shannon entropy of $X$, which dominates $-\ln J_{R,m}$ by concavity of the logarithm. Comparing this differential entropy with that of a Gaussian of the same covariance gives
~~~math
 -2\ln J_{R,m}\le d\ln(2\pi e(R/4+1/12))+\ln\det(BB^{\mathsf T}).
~~~
Here $BB^{\mathsf T}\succeq I$. To bound the determinant apply Hadamard to the complex evaluations at the $d$ conjugates. The squared norm of evaluation row $i$ is at most $m\max(1,|\alpha_i|)^{2(m-1)}$. The squared absolute determinant of the change-of-basis Vandermonde is the absolute discriminant, a positive integer. Hence $\det(BB^{\mathsf T})\le m^d e^{2(m-1)H}$. Inserting $R=m^{16m}$, $d\le m$ and $H<1/5$ proves (2).

Consequently the integer part in (2) at a least-degree winning mark is the exponent of $1/(1-q^m)$ in the winning-degree product. This determines every factor at $m\ge100000$ from one scalar moment; the preceding finite factors retain their defining exponents. The much smaller repetition count in the next test suffices when only the degree bound is needed. [Definition and cusp limits of the partition product](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md)

## Averaging over all marks at polynomial repetition count

Use dyadic $m$ and $h=\log_2m$. Fix a positive integer $A$, set $u=\lceil A m/h^4\rceil$ and $r=m^4$, and consider sufficiently large $m$ so that $u\le m$. For each retained mark write $S_x=S_m(E_x)$. Define the rational number
~~~math
 Z_{m,A}=
 \frac{\sum_x S_x^{-mh} J_{r,u}(x)^m}{\sum_x S_x^{-mh}} .              \tag{3}
~~~
The catalogue, prime and sum in (3) require no choice of winner. The following two tail conditions are equivalent.

1. $d_m=O(m/h^4)$ at the dyadic widths.
2. For some positive integer $A$, at all sufficiently large dyadic widths,
   $Z_{m,A}^5\ge r^{-2mu}$.

To prove this, put $g=\ln G_m$ and $`F=\min_x\{h(\ln S_x-g)-\ln J_{r,u}(x)\}`$. Factoring out $G_m^{-mh}$ and comparing sums with their largest terms gives
~~~math
        \left|-m^{-1}\ln Z_{m,A}-F\right|\le\frac{\ln N}{m}=O(\ln m).
~~~
If condition 1 holds, take $A$ large enough that a least winner has $d\le u/10$. Its $r$-word endpoints have digits between zero and $r$. The native support has size at most $(1+2ru)^d e^{uH}$ by norm separation. At each archimedean embedding the endpoints have magnitude at most $ru\max(1,|\alpha_i|)^{u-1}$. Boxes enlarged by unit real intervals or modulus-one disks around distinct points have disjoint interiors if those neighborhoods have respective radius $1/2$, since a nonzero integral difference has some conjugate of modulus at least one. Comparing volumes gives the bound, also at complex places counted twice. Thus $-\ln J_{r,u}\le d\ln(1+2ru)+uH$ by Cauchy–Schwarz. As $r=m^4$ and $u\le m$, this is at most $(1/8+o(1))u\ln r$. The $O(\ln m)$ error is $o(u\ln r)$, proving condition 2.

Conversely, under condition 2 some class satisfies
~~~math
    h(\ln S_x-g)-\ln J_{r,u}(x)\le(2/5+o(1))u\ln r .
~~~
If its degree were at least $u$, independence of the first $u$ powers would give $J_{r,u}=b_r^u\le r^{-u/2}$. Thus $d<u$, and its log score exceeds $g$ by at most $O(u\ln r/h)=O(u)$. For any candidate of degree $d$ and log measure $H$ its log score at width $v$ lies between $vH+d\ln2$ and $vH+2d\ln2$. Testing this candidate at $m/2$ gives $2\ln G_{m/2}-\ln G_m\le3d\ln2+O(u)$. Root squaring a winner at $m/2$ gives the opposite bound $2\ln G_{m/2}-\ln G_m\ge d_{m/2}\ln2$. This proves condition 1 after shifting the dyadic index.

The established degree criterion makes condition 2 sufficient for a positive uniform gap. What remains is to bound the average (3) from below at every sufficiently large dyadic width with one fixed $A$. The covariance inequality and the estimate on the number of candidate marks yield the equivalence without giving that lower bound. [Root-squaring degree criterion](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)
