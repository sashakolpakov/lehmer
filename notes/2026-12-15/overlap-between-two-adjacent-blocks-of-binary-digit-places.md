# The overlap between two adjacent blocks of binary digit places

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $A$ be the sums of subsets of $1,x,\ldots,x^{n-1}$. Take the prescribed integer $J=2^{\lceil\log_2n\rceil^2}$ and set $S=(J-1)A$. Thus $S$ uses the lowest block of binary places in each digit and $JS$ uses the adjacent block. Write $D=S-S$. With $`H_*`$ the infimum of the log Mahler measures of nontorsion algebraic units, one has

~~~math
 \liminf_{p\to\infty}\min_{\mathrm{ord}_p(x)\ge n}
             \frac1n\log |D\cap J D|
 =
 \liminf_{p\to\infty}\min_{\mathrm{ord}_p(x)\ge n}
             \frac1n\log\frac{|S|^2}{|S+JS|}
 = H_* .                                                               \tag{1}
~~~

There is no selection on the size, doubling or covering cap of $A$. In particular one open inequality purely in the cyclic group is the existence of $c>0$ and $p_0$ such that $|D\cap JD|\ge e^{cn}$ for all eligible $x$ at every prime $p\ge p_0$. The same equivalence holds after restricting to any density-one set of primes.

Two other choices in the same limit give $`H_*`$ as well. They are the largest number of representations $z=u+Jv$ with $(u,v)\in S^2$, and the additive energy $\sum_z r(z)^2$ divided by $|S|^2$, where $r(z)$ counts those representations. Each quantity is between $|S|^2/|S+JS|$ and $|S|$, by averaging, Cauchy–Schwarz and $r(z)\le |S|$. For the centered intersection take a largest fiber and fix one pair $(u_0,v_0)$ in it. Its distinct values $u-u_0=J(v_0-v)$ all lie in $D\cap JD$. This gives the same lower bound, with upper bound $|D|$.

## Lower bound uniform over the multipliers

In fact the proof allows any integer $J$ with $\log n=o(\log J)$ and $\log J=o(n)$. The first condition suffices for the lower bound if $J<p$. If $S$ is the whole group, the cardinality ratio in (1) is $p$. Otherwise choose the parameter $w=\log J-\frac12\log\log(2n)-C$ with a sufficiently large absolute $C$. The cap $\lceil4e^w\sqrt{(e/\pi)\log(2n)}\rceil$ misses a residue because it is at most $J-1$. The single-width inverse supplies a marked monic irreducible unit polynomial $P$ of degree $d\le (\log p)/w$, with $H=\log M(P)<(\log p)/n<\log2$. Its marked factor is nontorsion for large $n$ since $d=o(n/\log n)$ whereas a cyclotomic factor at this order has degree at least $n/(1+\log_2 n)$. For every integer relation of width $n$ and coefficient Euclidean norm at most $B=e^{w-2(\log p)/n}$, vanishing at $x$ is equivalent to divisibility by $P$. Consequently the complete partition of digit words through cap $m=\lfloor B/\sqrt n\rfloor$ agrees with that at a complex root $\alpha$ of $P$. [Covering inverse and protected coefficient norm](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md#a-common-divisor-of-every-short-relation)

For a native cap $u$ write $Y_u=|uA_n(\alpha)|$. At $n\ge d$ and $u+1\ge v+1\ge2$ one has

~~~math
           Y_u\ge \left\lfloor\frac{u+1}{v+1}\right\rfloor^d Y_v .      \tag{2}
~~~

Set $r=\lfloor(u+1)/(v+1)\rfloor$. For each native cap-$`v`$ sum $y$, take $ry+\sum_{i<d}a_i\alpha^i$ with $0\le a_i<r$. Its digits are bounded by $r(v+1)-1\le u$. Modulo $r\mathbb Z[\alpha]$ the initial power basis determines all $a_i$. Equality then determines $y$ in the torsion-free order.

Put $v=2\lceil2\log(2n)\rceil$. A finite-alphabet estimate gives $\log Y_v\ge nH-1$ uniformly here for large $n$. Indeed for $v=2K$, $e^{-H}K\ge1$, the log count at any width is at least $n(H-3\exp(-\pi e^{-H} K))$. At this choice $e^{-H}>1/2$ makes the total error less than one. Thus (2) at $u=m$, and the protected cap, give

~~~math
 \log|S|\ge nH+d\big(\log J-\tfrac12\log n
                              -\tfrac32\log\log(2n)-O(1)\big)-1 .
~~~

This lower bound uses the radix in the first $d$ positions at the same time as the smaller alphabet in all $n$ positions. It avoids any dependence on the coefficient sum of $P$. [Gaussian alphabet bound and truncation error](../2026-12-12/the-critical-rate-for-two-dilates-and-a-fixed-digit-alphabet.md#explicit-truncation-and-mesh-errors)

Reading the two digit blocks gives the exact identity $S+JS=(J^2-1)A$. Every modular sum is a reduction of a native sum. The embedding-box estimate at the larger cap gives

~~~math
 \log |S+JS|\le (n-1)H +d\log(1+2nJ^2)
                  \le nH+d(2\log J+\log(3n)).
~~~

Twice the preceding lower bound minus this upper bound cancels the two terms $d\log J$. One gets

~~~math
  \log\frac{|S|^2}{|S+JS|}
    \ge nH-d\big(2\log n+3\log\log(2n)+O(1)\big)-2 .                  \tag{3}
~~~

Since $d\le(\log p)/w=o(n/\log n)$, the error divided by $n$ tends to zero uniformly. In the full-field case $`\log p/n\to\log2>H_*`$ by the golden example. This proves all the lower bounds. [Native embedding-box count](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

## Attainment and uniformity in the choice of radix

Fix any nontorsion unit of log measure $H<\log2$. Its polynomial has a scalar root at a positive density of primes by complete splitting. At all sufficiently large such primes each root has order at least $n$. Otherwise the norm of $\alpha^j-1$ for some $1\le j<n$ would be divisible by $p$ while its log absolute value is at most $d\log2+jH<\log p$. Apply the native upper bound also to $D$, a translate of $2(J-1)A$. At fixed $d$ this gives $\log|D|\le nH+O_d(\log n+\log J)=nH+o(n)$. This bounds all four quantities above, including the centered intersection and the normalized additive energy. Taking the infimum over fixed units proves (1), also in any density-one prime set. The estimates are uniform if one can choose the radix afresh for each prime and multiplier in a prescribed range $J_-\le J\le J_+$ with $\log n=o(\log J_-)$ and $\log J_+=o(n)$.

## A positive exponent when the order has totient at most a fixed multiple of the width

Use the admissible dyadic radix $`J=2^{\lceil\sqrt n\rceil}`$. For any fixed $`K_0\ge1`$ the four quantities of (1) have normalized logarithm at least

~~~math
 \max\left(\frac{\log2}{K_0},
        \min\left(\log\rho,\frac{2\log2}{K_0}\right)\right)-o(1)
 \qquad\text{when }\varphi(\mathrm{ord}_p(x))\le K_0 n ,
~~~

where $`\rho>1`$ is the real root of $`X^3-X-1`$. The error is uniform at these marks and $`\rho<2`$. Thus a sequence with vanishing overlap exponent must satisfy $`\varphi(\mathrm{ord}_p(x))/n\to\infty`$.

Write $`r=\mathrm{ord}_p(x)`$. Then $`r\le2\varphi(r)^2=O_{K_0}(n^2)`$. The coefficient length of $`\Phi_r`$ has logarithm at most $`2^{\omega(r)}\log(2r+2)`$, where $`\omega`$ counts distinct prime factors. Indeed use the Möbius product for $`\Phi_r`$ in power series through degree $`r`$. Each of its at most $`2^{\omega(r)}`$ nontrivial factors is a binomial or the truncation of its reciprocal and has coefficient length at most $`2r+2`$. Also $`2^{\omega(r)}=r^{o(1)}`$ since $`r\ge\omega(r)!`$. At a missing $`S`$ the recovered $`P`$ has $`d=O(\sqrt n)`$, so $`d\log\|\Phi_r\|_1=o(n)`$. Its nonzero resultant with $`\Phi_r`$ is divisible by $`p`$, and its log absolute value is at most $`\varphi(r)H+d\log\|\Phi_r\|_1`$. This proves $`H\ge(\log2)/K_0-o(1)`$. If $`H<\log\rho`$, Smyth's bound forces reciprocity. The two distinct roots $`x,x^{-1}`$ of both reductions then give nullity at least two in multiplication by $`\Phi_r`$ on $`\mathbb Z[T]/P`$ modulo $`p`$. Thus $`p^2`$ divides the resultant, giving $`H\ge(2\log2)/K_0-o(1)`$ in that case. Apply (3), whose error is $`o(n)`$ here. A full $`S`$ gives all four quantities equal to $`p`$. [Order and reciprocal resultant inequalities](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md)

At the boundary $`m=\varphi(r)\le n`$, one can prove **exactly $`S=\mathbb F_p`$** at every sufficiently large eligible prime, even using any radix of size at least $`\exp(n^\epsilon)`$ for fixed $`\epsilon>0`$. To see this take a complex primitive $`r`$th root $`\zeta`$ and reduce its order $`\mathbb Z[\zeta]`$ by $`\zeta\mapsto x`$. In its integral power basis of length $`m`$, every power of $`\zeta`$ has each coefficient bounded by $`B_r=\|\Phi_r\|_1\|Q_r\|_1`$, where $`Q_r=(X^r-1)/\Phi_r`$. Indeed use interpolation at the primitive roots $`z`$ to reduce $`X^j`$ modulo $`\Phi_r`$. Its summand is $`z^j\Phi_r(X)/((X-z)\Phi'_r(z))`$. Each coefficient of the quotient by $`X-z`$ has modulus at most $`\|\Phi_r\|_1`$ by synthetic division, and $`1/|\Phi'_r(z)|=|Q_r(z)|/r`$. The same truncated Möbius product applied to $`Q_r`$ gives $`\log B_r=O(2^{\omega(r)}\log(2r))`$.

Put $`R=\lfloor p^{1/m}\rfloor`$. By counting $`(R+1)^m>p`$ choices of the first $`m`$ digits there is a nonzero kernel element $`y`$ of coefficient height at most $`R`$. Its first $`m`$ multiples $`\zeta^i y`$ form a real basis of kernel vectors of coefficient height at most $`m R B_r`$ in the power basis. Starting with any integral representative of a residue, subtract nearest integer multiples in this basis. The integral remainder has coefficient height at most $`m^2 R B_r/2`$. Translating this common box gives a nonnegative covering cap at most $`\lceil m^2 R B_r\rceil`$ at width $`m\le n`$. Since $`r\ge n`$ and $`r/m\le1+\log_2r`$ by sorting the primes dividing $`r`$, we have $`\log R=O(\log n)`$ throughout this range. Hence the logarithm of the covering cap is $`n^{o(1)}`$. This proves exact full coverage. The argument uses only cyclotomic linear algebra and applies at the order boundary itself.

## How fast the occupied fraction falls at smaller digit caps

There is a more precise simultaneous upper estimate at individual primes. Write $b$ for the least cap filling the field. For $b$ sufficiently large compared with $\sqrt{\log(2n)}$, take $w=\log b-\frac12\log\log(2n)-C$ as above with $w>2(\log p)/n$. The inverse proof furnishes one integer $1\le k\le(\log p)/w$ such that at every integer $1\le t<b$, writing $q=b/t$,

~~~math
       \frac{|tA|}{p}\le
         \left(\frac{C_1\sqrt{(n/k)\log(2n)}}q\right)^k .             \tag{4}
~~~

Here $C_1$ is absolute. At the last two consecutive widths with equal codimension the inverse constructs a primitive marked polynomial $F$ of degree $1\le f\le k$. If $D_s(F)$ is the Euclidean parallelotope volume of its first $s$ coefficient shifts, it proves $D_n(F)<p B^{-k}$ for $B=e^{w-2(\log p)/n}$. Every successive volume ratio is at least $M(F)\ge1$ by the monic multiplier minimum and Jensen. [Determinant at the last equal pair and its extension, equations (3)–(4)](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md#a-common-divisor-of-every-short-relation)

Project orthogonally along the $n-f$ shifts of $F$ in width $n$, with projection $\pi$ and image lattice $\Gamma=\pi(\mathbb Z^n)$. Those shifts are a basis of the integer lattice in their span by primitivity and Gauss's lemma, so $\det\Gamma=1/D_{n-f}(F)$. Indeed a basis of the saturated kernel extends to an integral unimodular basis, whose volume factors under orthogonal projection. The projection of the unit cube centered at zero is an $f$-dimensional zonotope of volume at most $\sqrt{\binom nf}$ by its maximal-minor volume formula and Cauchy–Binet on an orthonormal row matrix. The zonotope contains a measurable fundamental region for $\Gamma$ since orthogonal projection of the centered unit cubes about $\mathbb Z^n$ covers the image. Translating this region about the projected digit points bounds their total count by $(t+1)^f\sqrt{\binom nf}D_{n-f}(F)$. Each projected point determines a unique residue since $F(x)=0$. Now $f\le k<n/2$, $D_{n-f}(F)\le D_n(F)$, and $\binom nf\le(en/k)^k$. These estimates prove (4).

For example suppose $g=\log|A|/n\to0$, and $q\ge n^{1/2+\eta}$ for fixed $\eta>0$. Put $E=\log(p/|tA|)/\log q$. Formula (4) gives $E\ge(2\eta/(1+2\eta)-o(1))k$. The marked factor supplied by the common-divisor proof has degree $d\le k$. Since $B>\sqrt n$, all ordinary binary equalities lift at the original width. The cyclotomic exclusion at this covering cap follows from $d=O(n/\log n)$ and the stronger elementary estimate $r/\varphi(r)=O(\sqrt{\log(2r)})$ cited below. The native bound gives $g\ge(1-e^{-2H})/2$, hence $H\le(1+o(1))g$. As $g\to0$, the degrees tend to infinity by the finite coefficient boxes. Louboutin's lower bound $H\ge(9/4-o(1))(\log\log d/\log d)^3$ therefore implies

~~~math
             \liminf\frac{g^{1/3}\log E}{\log(1/g)}\ge12^{-1/3}.
~~~

Indeed $\log d\ge((9/4)^{1/3}-o(1))g^{-1/3}\log\log d$, and this first gives $\log\log d\ge(1/3-o(1))\log(1/g)$. This quantifies the earlier divergence of $E$ when the relative cap grows past the square-root scale in the word width. The uniform positive lower bound in (1) for the remaining multipliers is open. [Fixed-exponent result](the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md) · [Order exclusion](recovering-a-growing-degree-from-a-single-missing-residue.md#a-smaller-cap-for-recovery-by-factoring-one-collision) · [Height lower bound, page 2](https://arxiv.org/pdf/1211.3110#page=2)
