# Individual irreducible factors of signed Boyd sections

Put $B(X,Y)=X(X+1)Y^2+(X^2+X+1)Y+(X+1)$ and $H(x)=\log M(x)$ for an algebraic integer $x$. Let $a,b$ be positive integers, $`s,t\in\{-1,1\}`$, and let $x$ be any nontorsion root of $B(sT^a,tT^b)$. Then

~~~math
 [\mathbb Q(x):\mathbb Q]\ge\frac{\max(a,b)}{35},
 \qquad H(x)\ge\delta:=\frac{\log(19/7)}{2660}.
~~~

The common divisor of the exponents and the number of other noncyclotomic factors are unrestricted. In particular the degree generating function counting individual noncyclotomic factors whose Gram ratio at degree squared is less than $e^{2\delta}$ is identically zero. This uses the all-index inequality $\Delta_j/\Delta_{j-1}\ge M(x)^2$. The larger thresholds $6/5$ and $49/40$ for the **whole polynomial** transfer to an individual factor when its cofactor is cyclotomic. [Whole-polynomial cutoffs](a-uniform-degree-cutoff-for-the-generalized-boyd-family.md) · [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Signs and arbitrary exponents

By symmetry of $B(X,Y)/(XY)$, write the section as $G(T^g)$ up to a monomial of modulus one on the circle, with $G(T)=B(sT^u,tT^v)$, $g=\gcd(a,b)$, $1\le u\le v$, and $\gcd(u,v)=1$. Here $G$ is monic, has constant term one, degree $L=2(u+v)$ and coefficient one-norm at most seven.

The primitive section $G$ cannot have both $y$ and $-y$ as roots for nontorsion $y$. Set $X=sy^u,Y=ty^v$. When $u$ is even, subtract $B(X,-Y)$ from $B(X,Y)$ to find $X^2+X+1=0$. When $v$ is even, interchange $X,Y$. When both are odd, subtract the two centered equations at $(X,Y)$ and $(-X,-Y)$ to obtain $(X+Y)(1+1/(XY))=0$. Both alternatives force torsion if $u<v$. When $u=v=1$ and $s=t$, $X+Y$ is nonzero. When $u=v=1$ and $s=-t$, the centered equation becomes $1-y^2-y^{-2}=0$ and every root is torsion.

First suppose $x$ and $-x$ are not conjugate, and put $U=gu$, $V=gv$, $D=[\mathbb Q(x):\mathbb Q]$. The radial slit estimate uses the signed section as follows. At an exterior conjugate $y$ put $R=|y|$, $z=sy^U$ and $w=ty^V\sqrt z$. The triangle inequality on the seven terms gives $R^V(1-R^{-U})\le5$, independently of the signs. For $V\le40U$ this yields $V\log R\le\log400$ and Dimitrov's house bound gives $D\ge V/35$. For $V\ge40U$ one gets $|z|\le5/4$, and the same quadratic on the curve gives

~~~math
 w+w^{-1}=-\frac{1+z+z^2}{\sqrt z(1+z)},\qquad
 R^V|1-z^j|<32\quad(j=2,4).
~~~

In fact $R^V|1+z|\le 11/2$. Multiplying by $(1+|z|)(1+|z|^2)$ suffices. Since $j$ is even, $z^j=y^{Uj}$ for either sign. The two even powers of every conjugate therefore satisfy precisely the endpoint estimates in the radial slit proof with $U$ spokes before deformation. That proof uses the distinct conjugate squares to obtain a nonrational integral square-root series and gives $D\ge(V-16U)/20\ge3V/100$. If $x$ and $-x$ are conjugate, then $g$ is even by the primitive opposite-root exclusion. Replacing $(x,g)$ with $(x^2,g/2)$ halves both $D$ and $V$. Iterating gives $D\ge gv/35$ in all cases. [Radial slit proof and capacity inequality](../../research/lehmer-mahler-measure/a-uniform-mahler-gap-for-boyds-primitive-specializations.md) · [Power substitutions in the unsigned family](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md#arbitrary-power-substitutions) · [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

Write $\beta=x^g$, $d=[\mathbb Q(\beta):\mathbb Q]$. If $d>304$, then $G(\beta^{19})\ne0$. Indeed the curves $B(X,Y)=0$ and $B(X^{19},Y^{19})=0$ have at most $4\cdot76=304$ common points by Bézout. The first curve is absolutely irreducible as established in the linked curve calculation. At $X=1$ its two roots in $Y$ solve $2Y^2+3Y+2=0$. They are reciprocal and nontorsion, so taking nineteenth powers sends neither to a root of the same quadratic. This excludes a common component. The signed torus point $(s\beta^u,t\beta^v)$ has $d$ conjugates because $u,v$ are coprime, and taking nineteenth powers preserves both signs. Frobenius gives $G(\beta^{19})\in19\mathcal O_{\mathbb Q(x)}$. Bounding its norm at every embedding gives $19^D\le7^D M(x)^{19gL}$. Now $gL\le4gv\le140D$, proving $H(x)\ge\delta$. For $d\le304$ let $e=D/d$ and $b_0=N_{\mathbb Q(x)/\mathbb Q(\beta)}(x)$. Then $b_0^g=\beta^e$. The absolute logarithmic height identity gives $`d\,h(b_0)=H(x)`$. The nontorsion unit $b_0$ has degree at most $304$, so $H(x)\ge H(b_0)\ge(\log2)/1216>\delta$. [Curve intersection and norm argument](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md)

If distinct conjugates of $x$ have no root-of-unity quotient, their $`g`$th powers are distinct. Thus $\mathbb Q(x)=\mathbb Q(\beta)$, and $gv/35\le D=d\le L\le4v$ gives the additional bound $g\le140$.

## A finite bound on exponents in the same field for other polynomials

Let a nonzero $G\in\mathbb Z[T]$ have degree $N$, coefficient one-norm at most an integer $S\ge2$, and a nonzero nontorsion algebraic integer root $\beta=x^g$ with $g\ge1$. Suppose $\mathbb Q(x)=\mathbb Q(\beta)$ has degree $d$ and $N\le Cd$. Set

~~~math
 \delta_0=\log\!\left(1+\frac{0.31}{C\,S!}\right),\quad
 B_0=\frac{\log S}{\delta_0}S^{1+C/2},\quad
 J=\mathop{\mathrm{lcm}}(1,\ldots,\lfloor B_0\rfloor).
~~~

Then $g\mid J$ and $H(x)\ge\delta_0/J$. Every intermediate power $x^k$ with $k\mid g$ generates the same field and is integral. Whenever it is a root of $G$, its monic minimal polynomial divides $G$ and Dobrowolski's sparse factor bound gives $H(x^k)\ge\delta_0$, since $G$ has at most $S$ nonzero terms. Also $H(\beta)\le\log S$. This is the bounded-coefficient, same-field case of the more general division-line result. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Sparse division-line bound](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md)

Fix $p^a\Vert g$ and let $\gamma_i=x^{g/p^i}$ for $0\le i\le a$. Write $P_i$ for its monic minimal polynomial. If every $\gamma_i$ is a root of $G$, then $p^a\le H(\beta)/\delta_0$. Otherwise let $i$ be the first index with $G(\gamma_i)\ne0$. Since $G(\gamma_{i-1})=0$, we have $p^{i-1}\le H(\beta)/\delta_0$. Apply the integral trace congruence $`\mathop{\mathrm{tr}}(T^{p^b})\equiv\mathop{\mathrm{tr}}(T^{p^{b-1}})\pmod{p^b}`$ to every exterior power of multiplication by $x^{g/p^a}$ on the ring of integers, with $b=a-i+1$. These traces give all characteristic coefficients, and each characteristic polynomial in this comparison equals the minimal polynomial because the elements generate the field. Thus $P_{i-1}\equiv P_i\pmod{p^{a-i+1}}$. Monic division by $P_{i-1}$ shows $G(\gamma_i)\in p^{a-i+1}\mathcal O_{\mathbb Q(x)}$. Its nonzero norm yields

~~~math
 p^{a-i+1}\le S\exp\!\left(\frac{N H(\beta)}{d p^i}\right)
               \le S^{1+C/2}.
~~~

Multiplying the bounds gives $p^a\le B_0$ in both cases. Taking the least common multiple over the possible prime powers gives $g\mid J$. Finally $gH(x)=H(\beta)\ge\delta_0$. [Proof of the integral trace congruence and characteristic-polynomial comparison](../../research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md#a-bound-on-each-prime-power-in-the-index)
