# Counting curve norms in an affine block fiber

Let $n=\lceil\log_2p\rceil$, $b=\lceil n^A\rceil$ with fixed $A>0$, and $m\sim\ln p/\ln(b+1)$. Suppose digits $0,\ldots,b$ on the first $m$ powers of $x$ are proper modulo $p$. Assume that $R(T,Z)$ is a primitive integral polynomial irreducible over $\mathbb Q$, of fixed positive vertical degree $s$, horizontal degree at most $h\le C m^2/n$, coefficient one-norm at most $K$, and $R(x,x^m)=0$. If
```math
             \mathop{\mathrm{ord}}_p x>2(sm+h)^2,\qquad A>(s-1)/2,               \tag{1}
```
then $|S_n(x)|\ge p^\delta$ for all sufficiently large primes, with $\delta>0$ depending only on $A,s,K,C$. In particular quadratic block relations work at every fixed polynomial-cap exponent greater than $1/2$. The estimate counts the possible nonzero resultants in a modular fiber and the input residues over each resultant. [Algebraic block relations and the individual resultant bound](binary-growth-from-an-algebraic-relation-for-a-block-shift.md)

## Binary words with controlled row polynomials

Write $L_0$ for $R(T,T^m)$ with initial powers of $T$ removed. As in the linked proof, a fair binary word of width $N$ has native residues modulo $L_0$ of probability at most $e^{-g_K N}$, where $g_K>0$ is uniform. Choose $w=\lfloor m/(3s)\rfloor$, $k=\lfloor\eta n/m\rfloor$ for small fixed $\eta>0$, and divide the first $km$ sites into $k$ rows of width $m$. Cut the columns into $d=\lceil m/w\rceil$ disjoint consecutive strips. Denote a strip width by $u\le w$. A good word has every centered row polynomial of every strip of supremum norm at most $B=C_0\sqrt{w\ln n}$ on the unit circle, with absolute $C_0$. Here each of its $u$ binary coefficients is centered by subtracting $1/2$, and columns are indexed relative to their strip start.

A uniform full word is good with probability at least one half for large $n$. At each point of an evenly spaced mesh with $O(n^3)$ points, the real and imaginary parts of each row satisfy Hoeffding's bound. The derivative in the angle is at most $w^2$, so the mesh controls the full circle. A union bound over the mesh and at most $n$ row pieces proves the assertion for sufficiently large $C_0$.

The good full words have at least $e^{g_K km}/2$ native residues. Their count is at most the product of the good strip support sizes since horizontally shifting and adding the strip polynomials recovers the full residue. Thus one strip of width $u\le w$ has at least $(e^{g_K km}/2)^{1/d}$ native residues. Keep one good strip representative from each such residue. Horizontal translation by a power of $T$ is invertible modulo $L_0$ and scales the actual field endpoints by a nonzero scalar.

## How many elimination polynomials can occur at one modular endpoint?

Fix one field endpoint of the retained representatives and choose one word $W_0$ over it. Write $D(T,Z)$ for the difference between any representative over that same endpoint and $W_0$, with $\deg_T D<u$ and $j=\deg_Z D<k$ when $D\ne0$. All its row polynomials have supremum at most $2B$ on the circle. Set $`H_D=\mathop{\mathrm{Res}}_Z(R,D)`$. We have $H_D(x)=0$, and
```math
 \deg H_D\le s(w-1)+(k-1)h\lt m,\qquad
 \|H_D\|_2\le Q:=K^{k}(2kB)^s.                                              \tag{2}
```
Choose $\eta$ with $\eta C<1/3$ for the degree bound. For the second bound expand the Sylvester determinant at each point of the circle. Each of its $j$ shifted $R$ rows has sum of entry moduli at most $K$, and each of its $s$ shifted $D$ rows has sum at most $2kB$. This bounds the supremum of $H_D$ and hence its coefficient Euclidean norm by Parseval.

Distinct resultant vectors in this fiber have a difference evaluating to zero modulo $p$. Properness prevents two such vectors from belonging to one grid cell of $b+1$ consecutive integers per coordinate. Round each coefficient divided by $b+1$ to its nearest integer with ties toward positive infinity. The rounded vector has norm at most $2Q/(b+1)$, since a nonzero rounded entry has magnitude at most twice the original magnitude after scaling. If $Q\le b\sqrt m$ the count is at most $e^{O(m)}$. For example, the number of integer vectors of squared norm at most $4m$ is bounded by $e^{4m}(\sum_{z\in\mathbb Z} e^{-z^2})^m$. With $m\asymp n/\ln n$, (2) gives
```math
 \ln\frac{Q}{b\sqrt m}
 \le \left(\frac{s-1}{2}-A\right)\ln n+k\ln K+O_{s,A}(\ln\ln n).
```
Since $k\sim\eta A\ln n/\ln2$, a small enough positive $\eta$ ensures $Q\le b\sqrt m$. The zero resultant contributes only $W_0$: a nonzero difference with zero resultant is divisible by $R$ over $\mathbb Q[T,Z]$, so its specialization vanishes modulo $L_0$.

## Counting inputs with a prescribed nonzero norm

Fix a nonzero value $H$ of $H_D$ and the integer $j$. Let $X$ be the disjoint union of the smooth projective normalizations of the complex irreducible components of $R=0$. The curve is reduced in characteristic zero. Each component maps nonconstantly and finitely to the projective $T$-line, and the total degree of this map $\pi$ is $s$. Indeed $R$ is primitive as a polynomial in $Z$ over $\mathbb Q[T]$, so it has no vertical component even over $\mathbb C$ by a Bézout identity for its coefficients. Its factors over $\mathbb C$ are distinct by separability in $Z$. The sum of the pole degrees of the coordinate function $Z$ is at most $h$: on components where it is nonconstant, count the generic fiber over a constant $Z$ using the degree in $T$; on constant components it has no poles. The pole divisor of $T$ has degree $s$. [Smooth projective curves and their function fields](https://stacks.math.columbia.edu/tag/0BXX)

Write $a(T)$ for the leading $Z$-coefficient of $R$. On $X$ the product of the component field norms of $D$ is the rational function $H/a^j$, by the product formula for the resultant. Thus $D$ is nonzero on every component. Let $E=(u-1)(T)_\infty+j(Z)_\infty$. Each $D$ yields the effective divisor $`V_D=\mathop{\mathrm{div}}(D)+E`$ of total degree at most $s(u-1)+jh<m$. Its pushforward is $`\mathop{\mathrm{div}}(H/a^j)+\pi_* E`$, the same for all these differences. Every point downstairs has at most $s$ preimages. For a given effective divisor downstairs of degree less than $m$, assigning each unit of its multiplicity to one of those preimages gives at most $s^m$ effective lifts. Consequently there are at most $s^m$ possibilities for $V_D$. [Pushforward of a principal divisor under a generically finite map](https://stacks.math.columbia.edu/tag/02RS)

For a fixed lift, the ratio of two such functions $D$ is a nonzero constant on each component. Choose a root of unity $\zeta$ of order $q=O(\sqrt m)$ at which $aH$ does not vanish. This choice depends only on $a,H$. The distinct roots of unity of orders up to $U$ number $\sum_{q\le U}\varphi(q)\gg U^2$, and $\deg(aH)<2m$. For example the quadratic lower bound follows by counting coprime pairs in the $U$ by $U$ square, discarding at most $U^2\sum_{j\ge2}j^{-2}<U^2$ pairs, and restricting by symmetry to ordered pairs with first entry at most the second. All points above $T=\zeta$ have finite $Z$ since $a(\zeta)\ne0$, and their $D$ values are finite and nonzero by $H(\zeta)\ne0$. The entire polynomial $D(\zeta,Z)$ therefore fixes all the componentwise constants relative to any reference function with that divisor.

In each of its at most $k$ rows, $D(\zeta,Z)$ is specified by the integer coefficient sums in the $q$ residue classes of the horizontal exponents. Each sum has magnitude at most $w$. This gives at most $(2w+1)^{kq}$ different specializations. When two $D$ define the same functions on all components of $R$, their difference is divisible by $R$ over $\mathbb C[T,Z]$ and hence over $\mathbb Q[T,Z]$. Evaluating at $Z=T^m$ then identifies the full native residues. The number of retained representatives with a fixed endpoint is consequently at most
```math
     1+ k\exp(O(m))\,s^m(2w+1)^{O(k\sqrt m)}=\exp(o(km)).                 \tag{3}
```
Here $m,k\to\infty$, the constants are uniform in $R$, and $\ln m=o(\sqrt m)$. Dividing the good strip support by (3) gives $\ln|S_n(x)|\ge g_K km/d-o(n)$. Since $d=O_s(1)$ and $km\sim\eta n$, this proves the positive exponent in (1).
