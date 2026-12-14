# Which multiblock relations keep an exterior root away from the unit circle?

Let $A(T,Y)=\sum_{j=0}^b A_j(T)Y^j$ have integer polynomial coefficients and $b\ge1$. Suppose $A_b$ has no zeros on $1\le |T|\le R$ for some $R>1$. Assume every root of $A(t,Y)$ lies in the closed unit disk whenever $|t|=1$. On $|t|=R$ let $B\ge1$ bound the moduli of all its roots, and put $L=\ln B/\ln R$. Then

```math
 A(t,y)=0,\qquad 1\le |t|\le R
       \quad\Longrightarrow\quad |y|\le |t|^L.                 \tag{1}
```

Consequently, if the positive integer $m>L$, every nontorsion algebraic unit satisfying $A(\alpha,\alpha^m)=0$ has a conjugate of modulus greater than $R$. For any $h$ with $R^h\ge2$, the original positions $0,h,2h,\ldots$ have distinct binary subset sums at that unit. The assertion holds for each individual factor and allows repeated roots in the fibers on the unit circle.

Indeed the power sums $s_k(t)=\sum_{i=1}^b y_i(t)^k$ are holomorphic functions of $t$ on the annulus, by Newton's identities for $A/A_b$. They have absolute value at most $b$ on the inner circle and $bB^k$ on the outer one. The three-circles theorem gives $|s_k(t)|\le b|t|^{kL}$. For fixed $t$, the power series $\sum_{k\ge1}s_k(t)z^{k-1}$ equals $\sum_i y_i(t)/(1-y_i(t)z)$. Every distinct nonzero root contributes a pole, with residue equal to the negative of its multiplicity. Thus $\limsup_k |s_k(t)|^{1/k}=\max_i |y_i(t)|$, including the case where every root is zero. This proves (1). [Hadamard's three-circles theorem](https://haroldpboas.gitlab.io/courses/618-2004a/apr23.pdf)

A nontorsion algebraic unit has an exterior conjugate $z$ by Kronecker's theorem. Equation (1) excludes $1<|z|\le R$ at $y=z^m$. On a signed difference supported at multiples of $h$, its largest occupied term at $z$ dominates the sum of the absolute values of all earlier terms by the geometric series bound. This proves the selection. For the finitely many positive $m\le L$, each nonzero $A(T,T^m)$ has finitely many nontorsion unit factors. Thus a fixed $A$ gives a uniform positive fraction at every stride for which its specialization is nonzero. For any finite collection of such $A$, take the smallest of their positive fractions. This extends the radial bound for rational functions and unitary matrix realizations directly to one-sided bounds on polynomial fibers. [Rational functions and unitary matrices](../2026-12-13/what-a-proper-wider-prefix-forces-on-a-return-between-two-short-words.md#a-fixed-unitary-matrix-in-place-of-a-rational-function)

There is also a separate finite test for a polynomial $A$ and its reversal $`A^*(T,Y)=T^uY^b A(T^{-1},Y^{-1})`$, where $u=\deg_T A$. If $`S(T)=\mathop{\mathrm{Res}}_Y(A,A^*)`$ is nonzero, every *reciprocal* irreducible unit factor of a nonzero $A(T,T^m)$ divides $S(T)$. In fact inversion carries any root $\alpha$ of that factor to another root, so $A(\alpha,Y)$ and $`A^*(\alpha,Y)`$ share $Y=\alpha^m$. Nonreciprocal irreducible units already satisfy Smyth's absolute gap. This criterion uses a fixed one-variable resultant for all $m$. [Reversal and the resultant](../2026-12-13/what-a-proper-wider-prefix-forces-on-a-return-between-two-short-words.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

## A positive fraction from the two end coefficients alone

Suppose $A_0$ and $A_b$ have **no common zero on the unit circle**. Then every nontorsion unit factor of every nonzero $A(T,T^m)$, $m\ge1$, has Mahler measure bounded away from one in terms of $A$ alone. The other coefficients may give roots of any modulus on the circle. In particular a finite collection of fixed coefficient arrays satisfying this end condition yields a uniform positive fraction of the original positions for every marked factor of every array.

It suffices by Smyth's theorem to consider a reciprocal irreducible factor $P$ of degree $d$. Let $z$ be a conjugate of largest modulus, put $r=|z|>1$ and $t=z/r$. Its inverse conjugate $w=1/\overline z$ is also a root of $P$. By compactness there are $\eta>0$ and $R>1$, depending only on $A$, such that whenever $1\le r\le R$, at least one of $|A_b(rt)|$ and $|A_0(t/r)|$ exceeds $\eta$. All coefficients have absolute value at most some $K$ on $1/R\le|t|\le R$. The first alternative bounds the $Y$-roots at $z$ by $B=1+K/\eta$. The second bounds the inverse $Y$-roots at $w$ by the same number. Since $|w|=1/r$, both give $r^m\le B$. If $r>R$ the measure already exceeds $R$.

Dimitrov's house bound gives $d\ln r\ge(\ln2)/4$. Hence $r\le R$ forces $d\ge m\ln2/(4\ln B)$. The specialization has at most $`k=|\mathop{\mathrm{supp}}A|`$ terms and degree at most $u+bm\le(u+b)m$. Dobrowolski's sparse-factor estimate gives the explicit alternative

```math
    M(P)>R\qquad\text{or}\qquad
    M(P)\ge 1+\frac{0.31\ln2}{4k!(u+b)\ln B}.
```

Thus factors of small degree relative to the stride already have an exterior conjugate beyond $R$, and the sparse-factor estimate handles the other degrees. A positive measure gap supplies a constant fraction of dissociated positions at every width. It transfers to the original prime list whenever the marked factor gives its signed equalities. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [All-width selection and prime transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## Three signed blocks with crossing roots

Put $U(T)=1+T-T^2$, $V(T)=T^2+T-1$, and take

```math
 A(T,Y)=T U(T)Y^2+(1+T^4)Y+T V(T).
```

Here $A$ is irreducible over $\mathbb C(T)$ as a polynomial in $Y$. Its discriminant $(T^2-1)^2(T^4+6T^2+1)$ has four simple zeros from the last factor. At $t=e^{i\theta}$ the equation after division by $t^2$ has coefficients $c,2\cos(2\theta),\overline c$, with $c=1-2i\sin\theta$. Substitution of $Y=(\overline c/|c|)w$ and multiplication by $c/|c|$ gives

```math
     |c|(w^2+1)+2\cos(2\theta)w=0 .
```

Since $|c|\ge1$, both roots have modulus one. They coincide at $t=1$ and $t=-1$.

Take $R=3/2$. The roots of $U$ are $\varphi=(1+\sqrt5)/2$ and $-1/\varphi$. Thus $TU$ is nonzero throughout the closed annulus. At radius $R$ its modulus is at least $R(\varphi-R)(R-1/\varphi)>1/8$, using $\varphi-3/2>1/9$ and $3/2-1/\varphi>3/4$. The other two coefficients have magnitude below $8$, so Cauchy's root bound permits $B=65$. Since $(3/2)^{11}>65$, (1) applies for every $m\ge11$.

The signed three-block polynomial

```math
 F_m(T)=A(T,T^m)/T
       = U(T)T^{2m}+T^{m-1}+T^{m+3}+V(T)
```

has exactly one root outside the closed unit disk, counted with multiplicity. To count roots outside radius $R$, deform $A(T,T^m)$ to $T U(T)T^{2m}$ by multiplying its coefficient of $Y^j$ by $s^{2-j}$ for $0\le s\le1$ before substitution. On $|T|=R$ this replaces each $Y$-root by $s$ times itself. All have modulus less than $R^m$ throughout the deformation. The argument principle preserves the number of interior zeros, and the degree stays $2m+3$. Exactly one zero of $T U(T)T^{2m}$ lies outside $R$. Equation (1) excludes every zero in $1<|T|\le R$, and division by $T$ removes only a zero at zero. Finally $F_m(\varphi)>0$ and $F_m(2)=-2^{2m}+17\cdot2^{m-1}+5<0$ for $m\ge11$. The exterior zero therefore belongs to $(\varphi,2)$. The polynomial is reciprocal, has unit leading and constant coefficients, and has exactly one nontorsion irreducible factor. Every other factor is cyclotomic. This proves directly that the even positions at every width have distinct binary sums at any root of the nontorsion factor.

## Original positions in a prime cycle

Let $p$ be prime, $N=\lceil\log_2p\rceil$, $a=\lfloor\log_2N\rfloor$ and let $x$ have order at least $N$ modulo $p$. Suppose a signed relation on the first $a$ positions is $F_m(x)=0$, with $m\ge11$ and $2m+2<a$. Then the $\lceil a/2\rceil$ positions $0,2,4,\ldots<a$ have distinct binary subset sums modulo $p$.

To check the transfer, a cyclotomic factor $\Phi_j$ of $F_m$ has $\varphi(j)<a$ and $j\le2\varphi(j)^2<2a^2$. The elementary totient inequality follows by multiplying the contributions $r^{e-2}(r-1)^2$ to $\varphi(j)^2/j$ from $r^e\Vert j$; only the prime two can contribute less than one, and its contribution is at least $1/2$. Since $a\ge25$ and $N\ge2^a>2a^2$, no such factor vanishes at $x$. Hence $x$ annihilates the unique monic nontorsion factor $G$ modulo $p$.

If a nonzero signed difference $W$ on even positions vanished at $x$, then $p$ would divide $`\mathop{\mathrm{Res}}(G,W)`$. Its evaluation at the exterior conjugate proves this resultant is nonzero. On the other hand $\deg G<a$, $\deg W<a$ and $M(G)<2$, so its absolute value is at most $a^{\deg G}M(G)^{\deg W}<(2a)^a<p$. The last inequality follows from $p>2^{2^a-1}$ and $a\log_2(2a)<2^a-1$ for $a\ge25$. This contradiction proves the claim directly on the given prime cycle.

## A signed polynomial whose three blocks coincide only modulo three

Set

```math
 C=T^{12}-2T^{10}-T^9+2T^6-T^3-2T^2+1,\qquad
 A_0=C+3T^9,\quad A_1=C,\quad A_2=C+3T^3.
```

For every even $m>12$ define

```math
 G_m(T)=\frac{A_0(T)+A_1(T)T^m+A_2(T)T^{2m}}{1-T^2}.
```

This is a signed polynomial of degree $D=2m+10$. To divide by $1-T^2$, take cumulative sums separately on even and odd sites. At even sites the coefficients of the quotient in each block begin $1,-1,-1,1,1,-1,0$ and then stay at zero. At odd sites their initial lists in the successive blocks are $(0,-1,-1,-1,1,1)$, $(1,0,0,0,-1,-1)$, and $(-1,1,1,1,0,0)$. After each list the coefficients keep its last value until the next block. The last block ends at zero in both parities.

For $3\nmid m$ take $v$ of order $m$ in $\overline{\mathbb F}_3$. The three coefficient polynomials have the same reduction, giving

```math
 \frac{\overline G_m(vT)}{\overline G_m(T)}
     =\frac{\overline C(vT)(1-T^2)}{\overline C(T)(1-v^2T^2)} .
```

Thus $D-\deg\gcd(\overline G_m(T),\overline G_m(vT))\le14$. The rotation order grows proportionally to $D$. Over the integers the three rows are pairwise nonproportional. The following argument gives a positive fraction on original positions for **every** nontorsion factor, including factors of small degree relative to $D$. [Rotating the residue roots of a signed polynomial](when-rotating-the-residue-roots-recovers-an-exact-factor-of-the-power-word.md)

Take $A(T,Y)=A_0+A_1Y+A_2Y^2$. On $t=e^{i\theta}$ its normalized end coefficients $A_0(t)/t^6$ and $A_2(t)/t^6$ are conjugates and its normalized middle coefficient is real. The normalized discriminant is

```math
 \frac{C(t)^2-4A_0(t)A_2(t)}{t^{12}}
      =12\sin^2\theta\;D_0(2\cos\theta),
```

where

```math
 D_0(x)=x^{10}-12x^8+2x^7+50x^6-14x^5-83x^4
                         +26x^3+39x^2-6x-7 .
```

Here $D_0<0$ on $[-2,2]$. For an exact check, the signs in the ordinary Sturm chain starting with $D_0,D'_0$ at $-2$ are $-,+,+,-,+,-,-,+,+,+,+$. At $2$ they are $-,+,+,+,+,+,-,-,+,-,+$. Each gives five variations, and $D_0(0)=-7$. The chain ends in a nonzero constant, and neither endpoint is a root. Hence the discriminant is also nonsquare over $\mathbb C(T)$: the zeros over the ten simple roots of $D_0(T+T^{-1})$ are simple, since $T+T^{-1}$ branches only at the values $\pm2$. In particular the quadratic is irreducible over $\mathbb C(T)$.

Away from $t=\pm1$ the negative normalized discriminant forces the end coefficients to be nonzero and both roots to be unimodular, by the same quadratic calculation as above. At $t=\pm1$ the end coefficients have modulus one, and the two roots coincide on the unit circle. Thus $A_2$ is nonzero on some closed annulus $1\le |t|\le R$, $R>1$. Equation (1) gives a fixed $h$ such that every nontorsion factor of $G_m$ has dissociated sites $0,h,2h,\ldots$ for all sufficiently large even $m$. The finitely many smaller $m>12$ admit the same conclusion by increasing $h$, since each nontorsion factor has an exterior conjugate. These cases occur for arbitrarily large $m$: the monic unit polynomial $A_2$ has an exterior root because it is nonreciprocal, whereas a product of cyclotomics with nonzero value at one is reciprocal. Choose $R$ below the smallest modulus of an exterior root of $A_2$. The deformation used for $F_m$ then preserves the positive number of roots outside $R$ for all sufficiently large $m$.

If $G_m(x)=0$ at a prime input as above and $D<a$, the same sites are dissociated modulo $p$. The order excludes every cyclotomic factor, so some monic nontorsion factor $P$ vanishes at $x$. Here $M(P)\le M(G_m)\le\sqrt{D+1}\le\sqrt a$ by the coefficient norm. A nonzero signed difference on the selected sites evaluates nontrivially at its exterior conjugate, and its resultant with $P$ has absolute value at most $a^{3a/2}<p$. This proves the transfer without a lower bound on $\deg P/D$. Establishing the circle-fiber bound or another uniform estimate for all possible rows remains open.

### Explicit retained positions for this family

One may take $R=21/20$ and $B=6$. Since $R^{37}>6$ and $R^{15}>2$, for even $m\ge38$ keep $0,15,30,\ldots<a$. For $14\le m\le36$ the marked factor has degree at most 82. Dimitrov's bound applied to the reciprocal of its minimal polynomial supplies a conjugate of modulus at least $2^{1/328}$, so every 328th position suffices throughout those widths. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975)

Here are rational checks of the two radii and the coefficient bounds. For $f(T)=A_2(rT)$ with real coefficients $c_0,\ldots,c_n$, record the sign of $|c_n|-|c_0|$. For a positive sign replace $f$ by $`(c_n f-c_0 f^*)/T`$, and for a negative sign replace it by $`c_0 f-c_n f^*`$, with $`f^*(T)=T^nf(1/T)`$. Repeat to degree zero. The signs for $r=99/100$ are `---+++-+-+--`, and for $r=21/20$ they are `+++---++----`. Both chains reach a nonzero constant and have five positive signs. A root on the circle would persist to that constant. Rouché's theorem therefore counts one interior root removed at each positive sign and zero at each negative sign, proving that $A_2$ has no zero between these radii.

At $r=21/20$ form the two polynomials in $x=2\cos\theta$ given by $25|A_2(re^{i\theta})|^2-|A_j(re^{i\theta})|^2$, $j=0,1$. They can be computed using $u_0=2$, $u_1=x$, $u_{k+1}=xu_k-u_{k-1}$ to express each pair of conjugate terms at difference $k$. For both polynomials the ordinary Sturm signs at $-2$ are `++-++-+----++`, and those at $2$ are `+------+-+--+`. Each polynomial is positive at zero. The equal variation counts give $|A_j/A_2|<5$ throughout this outer circle for both $j$, which proves the claimed Cauchy bound $B=6$.
