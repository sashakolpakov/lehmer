# Isolating the common factor of three-block sections at a polynomial spacing

Let $P(X)=X^dQ(X+X^{-1})$ be monic, irreducible, reciprocal and noncyclotomic of degree $2d\ge4$, with $1<M(P)\le2$. Put $H=\log M(P)$ and $h=\log\max_{P(z)=0}|z|$. For $0\le a<h$, let $s$ be the number of roots of $P$ of modulus greater than $e^a$, counting conjugate nonreal roots separately. Write $D_j(z+z^{-1})=z^j+z^{-j}$, take $C_j$ to be the remainder of $D_j$ modulo $Q$, and set
~~~math
 S_j(X)=X^{2j}-X^j C_j(X+X^{-1})+1.
~~~
These are the canonical monic reciprocal three-block sections for $j\ge d$. Their common factor at a prescribed spacing satisfies
~~~math
 N(h-a)\ge100d\log(2d)
 \quad\Longrightarrow\quad \gcd_{\mathbb Q[X]}(S_N,S_{N+1},\ldots,S_{N+s})=P.   \tag{1}
~~~
The gcd is monic. In particular two consecutive sections suffice at this spacing if just one root has modulus greater than $e^a$. The bound also allows several roots tied at the largest modulus, without any restriction on ratios of conjugates. It controls common factors of every degree and measure. An earlier two-section estimate with one separated outermost root required $N(h-a)\gg d^2$. [Canonical sections](../../research/lehmer-mahler-measure/every-reciprocal-unit-as-a-factor-of-a-separated-quadratic-section.md) · [Earlier consecutive-section bounds](../../research/lehmer-mahler-measure/isolating-a-reciprocal-polynomial-by-consecutive-trace-sections.md#two-consecutive-sections)

For $H\le1/12$, choose $a=h/2$. The house–measure inequality $(6+20dh)H\ge1$ gives $h\ge1/(40dH)$. Each of the $s$ roots contributes more than $h/2$ to $H$, so
~~~math
 s\le 80dH^2,\qquad N=\lceil8000d^2H\log(2d)\rceil\text{ suffices in (1).}   \tag{2}
~~~
Thus any sequence with $H\to0$ is represented using $o(d)$ consecutive sections at a polynomially bounded spacing. At the end we compress them to two monic reciprocal three-block polynomials with explicit coefficient weights. [House–measure inequality, applied in degree $2d$](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

A single section gives a factorwise gap. If $H\le1/32$ and $Nh\ge2000d\log(2d)$, **every noncyclotomic factor of $S_N/P$ has logarithmic measure greater than $1/24$**. Thus $P$ is simple and is the unique noncyclotomic irreducible factor of $S_N$ of logarithmic measure at most $1/24$. The statement holds at every $N\ge\lceil2500d^2\log(2d)\rceil$. The proof counts roots in an annulus at finite $N$, with multiplicity. [Single-section proof](#a-uniform-gap-for-every-noncyclotomic-complementary-factor)

## A common root with a lower bound on its evaluation

Choose one $z_i$ of modulus at least one from each reciprocal pair, and put $t_i=z_i+z_i^{-1}$. The $t_i$ are the distinct roots of the monic integer polynomial $Q$. We have $|z_i|\le2$, $|t_i|\le5/2$ and $\sum_i\log |z_i|=H$. Put $D=d\log(2d)$. A determinant estimate at the trace nodes gives
~~~math
 |Q'(t_i)|^{-1}\le(2\sqrt d)^{d-1}e^{(d-2)H}\le e^{2D}.                     \tag{3}
~~~
Indeed the full Vandermonde determinant in the monic basis $1,D_1,\ldots,D_{d-1}$ has modulus at least one by the integral nonzero discriminant. Upon removing node $i$ and the last column, the ratio of the minor to the full determinant has modulus $1/|Q'(t_i)|$. Each remaining row has Euclidean norm at most $`2\sqrt d\,|z_j|^{d-2}`$. The same proof in the ordinary monomial basis at the $2d$ roots of $P$ gives
~~~math
 |P'(z_i)|^{-1}\le (\sqrt{2d})^{2d-1}e^{(2d-2)H}\le e^{2D}.                 \tag{4}
~~~

Write $L_i(t)=\prod_{k\ne i}(t-t_k)/Q'(t_i)$ for the Lagrange basis. Hence $C_N(t)=\sum_iL_i(t)(z_i^N+z_i^{-N})$. On $[-2,2]$ each $|t-t_i|\le9/2$, so $|C_N(t)|\le 2d(9/2)^{d-1}e^{Nh+2D}\le e^{Nh+5D}$. The Laurent polynomial $C_N(X+X^{-1})$ has at most $2d-1$ coefficient sites and its coefficient sum in absolute value is at most $e^{Nh+6D}$ by Fourier integration.

Suppose an irreducible monic $V\ne P$ divides all the sections in (1). It has integer coefficients since the sections are monic. The integer $\mathop{\rm Res}(V,P)$ is nonzero, so some root $\gamma$ of $V$ satisfies $|P(\gamma)|\ge1$. All the sections are reciprocal units. If $|\gamma|<1$, use $1/\gamma$ instead. It is a common root and $|P(1/\gamma)|=|\gamma|^{-2d}|P(\gamma)|\ge1$. In particular this choice works when $V$ is nonreciprocal.

We have $1\le|\gamma|\le3$. Indeed
~~~math
 (N-d+1)\log|\gamma|\le Nh+7D
~~~
by the section equation $\gamma^N+\gamma^{-N}=C_N(\gamma+\gamma^{-1})$ and the Laurent coefficient bound. Under (1), $Nh\ge100D$, $N\ge100d$ and $h\le\log2$, so the result follows. Set $\beta=\gamma+\gamma^{-1}$. Since $|\beta|\le4$, every $|\beta-t_i|\le7$. Also $|Q(\beta)|=|\gamma|^{-d}|P(\gamma)|\ge3^{-d}$, and $|Q'(t_i)|\le5^{d-1}$ by the other trace nodes. Thus
~~~math
 e^{-3D}\le |L_i(\beta)|=\left|\frac{Q(\beta)}{(\beta-t_i)Q'(t_i)}\right|
            \le e^{4D}.                                                       \tag{5}
~~~
For the upper bound use the product definition of $L_i$ and (3). None of these estimates uses the degree or height of $V$.

## Eliminating the largest bases

Put $`J=\{i:|z_i|>e^a\}`$ and choose $`i_*`$ attaining $`|z_{i_*}|=e^h`$. Write $`z_*=z_{i_*}`$. Define two monic polynomials
~~~math
 B_0(Z)=\prod_{i\in J,\ i\ne i_*}(Z-z_i),\qquad B_1(Z)=\prod_{i\in J}(Z-z_i).
~~~
Their moduli are at most $4^d\le e^D$ on $|Z|\le2$ and at most $5^d\le e^{2D}$ on $|Z|\le3$. Two lower bounds follow from integral evaluations,
~~~math
 |B_0(z_*)|\ge e^{-4D},\qquad |B_1(\gamma)|\ge e^{-3D}.                       \tag{6}
~~~
For the first, divide $`|P'(z_*)|`$ by the omitted root distances, all at most four, and use (4). For the second, divide $|P(\gamma)|\ge1$ by the omitted distances, all at most five.

For $j=N,\ldots,N+s$, the common-root equations read
~~~math
 \gamma^j+\gamma^{-j}=\sum_i L_i(\beta)(z_i^j+z_i^{-j}).
~~~
Multiplying these equations by the coefficients of a polynomial $B$ of degree at most $s$ and adding replaces each term $u^N$ by $u^N B(u)$. With either $B=B_0$ or $B_1$, the sum of terms from all inverse bases and from positive bases outside $J$ has modulus at most $e^{Na+6D}$ on the right, by (5). With $B_0$ the remaining term has modulus at least $e^{Nh-7D}$ by (5) and (6). The left has modulus at most $2e^{2D}|\gamma|^N$. Since $N(h-a)\ge100D$, this forces $|\gamma|^N\ge e^{Nh-11D}$.

Now use $B_1$. No large positive base remains on the right. Its estimate and the bound for $|\gamma^{-N}B_1(\gamma^{-1})|$ give $|\gamma^N B_1(\gamma)|\le e^{Na+7D}$. But (6) gives $|\gamma^N B_1(\gamma)|\ge e^{Nh-14D}$, a contradiction. This excludes every $V\ne P$. Finally, the excess $\gcd(S_N,S_{N+1})/P$ has degree at most $2d-2$ by the consecutive trace identity. In particular $P$ cannot occur twice in the gcd, completing (1). [Multiplicity and degree of the excess](../../research/lehmer-mahler-measure/isolating-a-reciprocal-polynomial-by-consecutive-trace-sections.md#two-consecutive-sections)

## Two three-block polynomials suffice

Using only the sections in (1), form the monic reciprocal polynomial
~~~math
 T_k(X)=\sum_{j=1}^{s} k^{s-j}X^{s-j}S_{N+j}(X).
~~~
There is a positive integer $k\le1+(s-1)(2N-2d)$ such that $\gcd(S_N,T_k)=P$. For any root $u$ of $S_N/P$, at least one $S_{N+j}/P$ does not vanish there, including when $u$ is a root of $P$. Since $u\ne0$, the quotient evaluated as $(T_k/P)(u)$ is a nonzero polynomial in $k$ of degree at most $s-1$. The $2N-2d$ roots counted with multiplicity forbid at most $(s-1)(2N-2d)$ values. A sequence of rational polynomial gcd calculations can choose $k$ without evaluating the complex roots.

The end blocks of $T_k$ occupy $[0,s-1]$ and its reflection across $N+s$. The coefficient of $X^u$ in the low block is $k^u$. Its middle coefficients occupy $N+s+[-d+1,d-1]$. Thus all middle blocks line up, the new end blocks have only $s$ terms, and the largest combination weight is $k^{s-1}$. Under (2) the extra end width is $o(d)$ along any sequence of measures tending to one. The gcd identifies the prescribed factor at these spacings. A uniform positive lower bound for the measure of that common factor remains open.

## Counting all complementary roots in an annulus

Keep $0\le a<h$. Put $\delta=h-a$, let $s$ be as in (1), and write $H_N=S_N/P$. If
~~~math
 N\delta\ge20d\log(1000d/\delta),
~~~
then, counting roots with multiplicity,
~~~math
 \#\{\gamma:H_N(\gamma)=0,\ |\log|\gamma||\le a\}\le 2(s-1).               \tag{7}
~~~
This is uniform over all $P$ with $M(P)\le2$, including varying degrees and tied largest moduli. A previous result counted up to $2(s-1)$ interior roots as $N$ tends to infinity with the source fixed and $s$ the number of outermost reciprocal pairs. Its Salem estimate gave a uniform onset for a single expanding pair. [Earlier complementary-root estimates](../../research/lehmer-mahler-measure/a-factorwise-gap-for-the-complement-of-a-canonical-salem-section.md)

Use the positive large bases to form
~~~math
 A(y)=\sum_{i\in J}z_i^N L_i(y)
     =W(y)\prod_{i\notin J}(y-t_i),\qquad \deg W\le s-1.
~~~
The factorization follows from the Lagrange products, and $`A(t_*)=z_*^N`$ at $`t_*=t_{i_*}`$. The polynomial $B(X)=X^{d-1}A(X+X^{-1})$ has degree at most $2d-2$. Take $r\in[a+\delta/4,a+\delta/2]$ at distance at least $\lambda=\delta/(32d)$ from all numbers $|\log|u||$ for nonzero roots $u$ of $B$. The deleted intervals have total length at most $2(2d-2)\lambda<\delta/4$.

On either circle $|x|=e^{\pm r}$, and for every root $u$ of $B$, we have
~~~math
                    \frac{|x-u|}{|z_*-u|}\ge\frac{\lambda}{24}.
~~~
The denominator is nonzero by $`A(t_*)=z_*^N`$. For $0<|u|\le4$, the two log radii differ by at least $\lambda$. Thus $|x-u|\ge|x|(1-e^{-\lambda})\ge\lambda/4$, and $`|z_*-u|\le6`$. A zero root satisfies the claimed inequality directly. For $|u|>4$ the ratio is at least $(|u|-2)/(|u|+2)>1/3$. Multiplying the ratios and using $`|x|\le|z_*|`$ gives on both circles
~~~math
 \log|A(x+x^{-1})|\ge Nh-2d\log(768d/\delta).                              \tag{8}
~~~
Meanwhile $|x+x^{-1}|\le4$. By the upper estimate for the $L_i$ in (5), the omitted terms, consisting of all inverse bases and the positive bases outside $J$, give $`|C_N-A|\le 2d\,e^{Na+4D}\le e^{Na+5D}`$. Also $|x^N+x^{-N}|\le2e^{Nh-N\delta/2}$. The sum of these two upper bounds is strictly less than the lower bound (8). Indeed $U=d\log(1000d/\delta)\ge D$, $N\delta\ge20U$, and $e^{-15U}+2e^{-10U}<e^{-2U}$.

On both boundary circles $x^N+x^{-N}-C_N(x+x^{-1})$ is therefore closer to $-A(x+x^{-1})$ than the modulus of the latter. By the argument principle on the annulus between these circles, these Laurent polynomials have the same number of zeros there. Indeed the straight homotopy has no boundary zeros, and none of the Laurent polynomials has a pole inside the annulus. Multiplication by $x^N$ leaves that zero count unchanged. Each of the $d-s$ trace factors $y-t_i$ in $A$ has both of its lifts among the roots of $P$ in the annulus because $\log|z_i|\le a<r$. The remaining $W$ has at most $2(s-1)$ lifts of zeros, including multiplicities. Subtracting the zeros of $P$ gives (7) even on the smaller closed annulus with radii $e^{\pm a}$.

## A uniform gap for every noncyclotomic complementary factor

For any monic irreducible $V\mid H_N$ put $f=\deg V$. The sum of the absolute radial logarithms of its roots is $2m(V)$ since $V$ is an integral unit. By (7) at most $2(s-1)$ of them have absolute radial logarithm at most $a$. Also $H\ge h+(s-1)a$. Thus
~~~math
             2m(V)\ge fa-2(s-1)a\ge f(h-\delta)-2(H-h).                   \tag{9}
~~~
For example, if $Nh\ge100D$ one obtains
~~~math
 h-\frac{20d\log(1000N)}{N}-\frac{2(H-h)}{f}
 \ \le\ \frac{2m(V)}{f}\ \le\ h+\frac{9D}{N}.                                \tag{10}
~~~
For the lower bound take $\delta=20d\log(1000N)/N$ when it is smaller than $h$, so $\log(1000d/\delta)\le\log(1000N)$. Otherwise the lower bound is immediate. The upper bound follows for every section root from $(N-d+1)|\log|\gamma||\le Nh+7D$, proved above for exterior roots directly from the section equation and extended to interior roots by reciprocity. In fact $N\ge100d$ and $(d-1)h\le D$.

Now take $H\le1/32$ and $Nh\ge2000D$. The house–measure inequality gives $h\ge1/(40dH)\ge 4/(5d)$. Set $\delta=h/10$. Then
~~~math
 \log(1000d/\delta)\le\log(12500d^2)\le 8\log(2d),
~~~
because $(2d)^8\ge12500d^2$ for $d\ge2$. The hypothesis of (7) is satisfied. Write $h_S=\log\max_{S_N(z)=0}|z|$. The preceding pointwise root bound gives $h\le h_S\le h+9D/N\le1.01h$. If $V$ is noncyclotomic, Dimitrov's disk theorem applied to its reversal, whose constant coefficient is one, gives $fh_S\ge f\log\max_{V(z)=0}|z|\ge(\log2)/4$. By (9),
~~~math
 m(V)\ge\frac{\log2}{8}\,\frac{0.9}{1.01}-H>\frac1{24}.                      \tag{11}
~~~
For the strict numerical bound use $\log2>0.69$ and $H\le1/32$. In particular $H_N$ cannot contain a second copy of $P$. The same hypotheses follow from $N\ge\lceil80000d^2 H\log(2d)\rceil$, so $N\ge\lceil2500d^2\log(2d)\rceil$ works for every such $H$. [Dimitrov's Schinzel–Zassenhaus theorem](https://annals.math.princeton.edu/articles/22975)

There is also a limiting version. If $H\to0$ and $Nh/(d\log(1000N))\to\infty$, (10) and the same house theorem give $\liminf m(V)\ge(\log2)/8$, uniformly over all noncyclotomic irreducible complementary factors. Indeed the radial error in (10) is $o(h)$ and the house of every such factor is at most $e^{h+o(h)}$. The earlier bound $(\log2)/4$ for Salem complements uses the stronger house theorem for reciprocal factors without unit-circle zeros.

## Counting the marked degree using the section alone

Under the hypotheses of (11), set $R_S=e^{h_S}$. The number $K$ of all section roots in $R_S^{-1/3}\le|z|\le R_S^{1/3}$, counted with multiplicity, satisfies
~~~math
                  2d-240dH^2\le K\le2d+90dH^2.                             \tag{12}
~~~
Indeed at most $6H/h_S\le240dH^2$ marked roots can lie outside this annulus since their absolute radial logarithms sum to $2H$. The annulus is contained in the one in (7) at $a=0.9h$. At that $a$, $2(s-1)\le2(H-h)/(0.9h)\le90dH^2$.

The count also identifies the marked irreducible factor. Keep every distinct irreducible factor of $S_N$ having at least half its roots in this same annulus. The marked $P$ passes since $240H^2<1$. All other passing factors have combined degree at most $180dH^2<2d$, since they contribute at most $90dH^2$ roots there in total. Thus $P$ is the unique kept factor of largest degree. The comparison can use algebraic numbers throughout by cubing absolute moduli. This identifies the marked factor and estimates its degree. Bounding its own logarithmic measure away from zero remains the unrestricted step.
