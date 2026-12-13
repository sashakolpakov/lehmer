# A uniform Mahler gap for polynomials monic in a variable of bounded degree

Let $A(X)$ be any Laurent polynomial with integer coefficients. For every $x$ on the unit circle put $\rho(A(x))=\max(|y|,|y|^{-1})$, where $y+y^{-1}=A(x)$. This expression is independent of which root is chosen and continuous in $x$. Then
```math
      \frac1{2\pi}\int_0^{2\pi}\log\rho(A(e^{it}))\,dt
                      =0\qquad\text{or}\qquad
      \frac1{2\pi}\int_0^{2\pi}\log\rho(A(e^{it}))\,dt
                      \ge\frac1{12}\log(11/4)>0.084.                      \tag{1}
```
There is no restriction on the degree, number of terms or coefficient sizes of $A$. By Jensen's formula the integral is $m(Y+Y^{-1}-A(X))$, the logarithmic Mahler measure. When $A(e^{it})$ is real, its integrand is $`\mathop{\mathrm{arcosh}}(\max(1,|A(e^{it})|/2))`$. Thus (1) gives a uniform gap for the annular integrals of all these reciprocal trace curves. The root-count example $A(X)=1+X+X^{-1}$ is one instance.

## A congruence on each finite cycle

Fix a prime $q>4$. At a different prime $p$ put $K=\mathbb Q(\zeta_p)$, where $\zeta_p$ is primitive, and $t=A(\zeta_p)$. Let $\sigma$ send $\zeta_p$ to $\zeta_p^q$. The trace polynomial $C_q$ is defined by $C_q(y+y^{-1})=y^q+y^{-q}$. The identity modulo $q$ is $C_q(T)\equiv T^q$, and for any $a\in\mathbb Z[\zeta_p]$ one has $a^q\equiv\sigma a\pmod{q}$. Therefore $D=C_q(t)-\sigma t$ belongs to $q\mathbb Z[\zeta_p]$.

If $D=0$, iterating around the order $b$ of $\sigma$ gives $C_{q^b}(t)=t$. It follows that $y^{q^b}=y$ or $y^{q^b}=y^{-1}$ for either root at this trace; all its conjugates are roots of unity. Otherwise the integer $|N(D)|$ is at least $q^{p-1}$. At each embedding $\tau$ one has
```math
            |\tau D|\le 4\rho(\tau t)^q\rho(\tau\sigma t).
```
Summing logarithms over the embeddings and permuting them by $\sigma$ gives the finite-cycle alternative
```math
         L_p=\frac1{p-1}\sum_{a=1}^{p-1}\log\rho(A(\zeta_p^a))
                   =0\qquad\text{or}\qquad L_p\ge\frac{\log(q/4)}{q+1}.
```
As $p\to\infty$ these means converge to the integral by continuity and ordinary Riemann summation. Taking $q=11$ proves (1).

## Fixed degree in the second variable

More generally let $F(X,Y)\in\mathbb Z[X^{\pm1},Y]$ be monic in $Y$ of degree $r\ge1$. For each prime $q>2^r$ one has
```math
               m(F)=0\qquad\text{or}\qquad
               m(F)\ge (\log q-r\log 2)/(q+1).                           \tag{2}
```
At $p\ne q$, factor the monic polynomial $F(\zeta_p,Y)$ into monic irreducibles over $K$. All their coefficients lie in its integer ring $\mathbb Z[\zeta_p]$. If their total Mahler measure averaged over the embeddings of $K$ is positive, some factor $B$ has positive average. Write $b=\deg B\le r$. Its roots are nonzero and nontorsion since an irreducible factor at zero or a root of unity would have zero average.

Form the monic integral polynomial $B^{[q]}$ whose roots are the $`q`$th powers of the roots of $B$, counted with multiplicity. Its coefficients reduce modulo $q$ to those of $\sigma B$ by the elementary symmetric functions and Frobenius. If the resultant of these two polynomials vanished, irreducibility and equal degree would give $B^{[q]}=\sigma B$. Iterating would permute the roots of $B$ by the positive power $`q^{\mathop{\mathrm{ord}}(\sigma)}`$, making them roots of unity. Thus $`R=\mathop{\mathrm{Res}}(B^{[q]},\sigma B)`$ is a nonzero element of $q^b\mathbb Z[\zeta_p]$: evaluate $\sigma B-B^{[q]}$ at the $b$ roots of the monic first polynomial, or subtract the corresponding Sylvester rows. At each embedding the product of the $b^2$ root differences gives
```math
        |\tau R|\le 2^{b^2}M(\tau B)^{qb}M(\tau\sigma B)^b.
```
Taking norms and dividing by $b(p-1)$ bounds the mean of $\log M(\tau B)$ below by $(\log q-b\log2)/(q+1)$. It is at most the mean for the original polynomial, since each other monic factor has nonnegative logarithmic Mahler measure at every embedding. The coefficients of $F(e^{it},Y)$ vary continuously, as does its one-variable Mahler measure by continuity of the unordered roots. Riemann sums and Jensen's formula now give (2). In relative-height terminology the qualitative gap for bounded degree over an abelian field also follows from the theorem of Amoroso and Zannier. The congruence here gives a direct constant on these finite cycles. [Relative Dobrowolski theorem](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

This method concerns bounded degree in a monic direction and does not supply an absolute constant when that degree tends to infinity.

## Counting the radial roots of univariate reciprocal specializations

Let $A(X)=A(X^{-1})$ have real integer coefficients, Laurent degree $h\ge1$, and set $L=\sum |a_i|$. Let $N>h$. The monic degree-$`2N`$ polynomial $P_N(X)=X^{2N}-X^NA(X)+1$ satisfies the two-sided estimate
```math
 \big|m(P_N)-m(Y+Y^{-1}-A(X))\big|
               \le \frac{15h\log(1+L)}{N-h}.                              \tag{3}
```
The comparison is uniform in the degree and size of the middle coefficient list. We derive it by counting the roots outside each annulus.

For $a>0$ put $r=e^{a/N}$, $R=e^a$, and $z=r e^{it}$, $y=z^N$. Write $u_1,u_2$ for the unordered solutions of $u+u^{-1}=A(z)$ and put $\rho(A(z))=\max(|u_1|,|u_2|)$. If $\rho<R$, both solutions have modulus less than $R$; if $\rho>R$, the larger one is uniquely defined, continuous, of modulus greater than $R$, and the smaller has modulus less than one. For almost every $a$,
```math
  \left|\#\{z_0:P_N(z_0)=0,\ N\log|z_0|>a\}
    -N\int_0^{2\pi}\mathbf1_{\{\log\rho(A(re^{it}))>a\}}\frac{dt}{2\pi}
                 \right|\le14h.                                          \tag{4}
```
Multiplicities count. To verify the uniform winding error, discard the finitely many radii containing roots of $P_N$. The equality $\rho=R$ means that $A(z)$ lies on the ellipse with semiaxes $R+R^{-1}$ and $R-R^{-1}$. The boundary equation is
```math
          \frac{(\Re A(re^{it}))^2}{(R+R^{-1})^2}
            +\frac{(\Im A(re^{it}))^2}{(R-R^{-1})^2}=1 .
```
This is a trigonometric polynomial equation of degree at most $2h$, hence it has at most $4h$ solutions unless identically true. The latter case can occur for only finitely many radii: at $t=0$ its difference from one is a rational function of $r$ tending to $-1$ as $r\to\infty$, since $N>h$. Also cut at every zero of $\Im A(re^{it})$. There are at most $2h$ of these since $A$ is real reciprocal and $r>1$; its coefficient at $\sin(ht)$ is $a_h(r^h-r^{-h})\ne0$. With the origin of the angle interval included there are at most $6h+1$ open intervals.

On an interval with $\rho<R$ one has
```math
           P_N(z)=y^2\prod_{j=1}^2(1-u_j/y).
```
Each parenthesis is in the open right half-plane, so the sum of its two principal arguments is continuous and confined to $(-\pi,\pi)$ even if the unordered roots exchange. The argument increment of $P_N$ is $2N$ times the interval length up to an error of at most $2\pi$. On an interval with $\rho>R$ let $u$ be the outside solution. Then
```math
           P_N(z)=-uy(1-y/u)(1-1/(uy)).
```
The two parentheses again lie in the right half-plane. The outside $u$ avoids the positive real axis on this interval, since a positive real $u$ would make $A(z)$ real. A continuous determination of $\arg u$ therefore ranges over an interval of length $2\pi$. The argument increment of $P_N$ is $N$ times the interval length up to $4\pi$. Endpoint increments follow by continuity of the nonvanishing product (individual boundary arguments have finite one-sided limits, or one may first trim each of this finite list of intervals). The argument principle counts the roots inside $r$ by adding these increments and dividing by $2\pi$. Subtracting from $2N$ gives (4), since $2(6h+1)\le14h$.

To integrate the moving level sets define, for $s\in\mathbb R$ and $a\ge0$,
```math
       B(s,a)=\int_0^{2\pi}(\log\rho(A(e^{s+it}))-a)_+\,\frac{dt}{2\pi}.
```
For each fixed $a$ this is an even convex function of $s$. Indeed $\log\rho(v)$ is a continuous subharmonic function of $v$, as follows from the circle potential $`\int\log|v-2\cos t|\,dt/(2\pi)`$ by Jensen's formula. Holomorphic composition and taking the maximum with a constant preserve subharmonicity, whose circular means are convex in the logarithm of the radius. Reciprocity of $A$ gives evenness after reversing the angle. We have $B(s,a)\le h|s|+\log(1+L)$ from $\rho(v)\le1+|v|$. Thus its slopes in $s\ge0$ lie between zero and $h$, and it is globally one-Lipschitz in $a$. Consequently $f(a)=B(a/N,a)$ is Lipschitz. For each $a$ its forward increments at fixed radius have derivative equal to minus the fraction of angles where $\log\rho(A(e^{a/N+it}))>a$, by dominated convergence with the right derivative of the positive part. Changing the radius as well adds between zero and $h/N$ to the difference quotient. At almost every $a$ the ordinary derivative $f'(a)$ therefore lies between this negative angle fraction and the same fraction plus $h/N$.

Take $`a_*=N\log(1+L)/(N-h)`$. At $`s=a_*/N`$ one has $`\log\rho(A(e^{s+it}))\le hs+\log(1+L)\le a_*`$, hence $`f(a_*)=0`$. Every exterior root also has $`N\log|z_0|\le a_*`$ by $|z_0|^N\le L|z_0|^h+1$. The integral of the angle fraction over $`[0,a_*]`$ consequently lies between $f(0)=m(Y+Y^{-1}-A(X))$ and $`f(0)+h a_*/N`$. The integral of the exact root count divided by $N$ equals $m(P_N)$, by the layer-cake identity for the positive logarithms of all root moduli. Equation (4) gives (3); its one-sided lower error can be taken as $14h\log(1+L)/(N-h)$. General effective results for monomial specialization allow polynomials in several variables and give bounds depending on the number of coefficients. [Brunault, Guilloux, Mehrabdollahei and Pengo, Theorem 4.1](https://www.numdam.org/articles/10.5802/aif.3611/)

## Consequences for a moving univariate input

For any sequence of noncyclotomic $P_N$ with $h\log(1+L)=o(N)$ one has $\liminf m(P_N)\ge \log(11/4)/12$, by (1) and (3) once the zero-integral case is ruled out. In particular if the coefficients of $A$ are $0,\pm1$, every hypothetical sequence of positive measures $m(P_N)\to0$ has
```math
                    h\ge(c+o(1))N/\log(2N+2),
           \qquad c=\log(11/4)/168 .
```
Indeed the one-sided error gives $(m(Y+Y^{-1}-A)-m(P_N))(N-h)\le14h\log(1+L)$ and $L\le2N+1$. Thus an interior coefficient must lie at least this distance away from the center in addition to the monic end coefficients. For a reducible polynomial the bound concerns the sum of the measures of its factors.

If the integral vanishes then $|A(e^{it})|\le2$ everywhere. Write $A(X)=B(X+X^{-1})$ with $B$ integral of degree $h$ and leading coefficient $a_h\ne0$. The monic trace polynomial $C_h$ has supremum two on $[-2,2]$, alternating between its extrema at $2\cos(k\pi/h)$, $0\le k\le h$. By the Chebyshev minimax theorem it is the unique monic minimizer. Hence $a_h=\pm1$ and $A(X)=\pm(X^h+X^{-h})$. Each specialization factors into binomials whose roots are roots of unity. For a constant $A$ the zero-integral alternatives are just the integers of absolute value at most two, with the same conclusion. All other instances of (3) have their bivariate integral bounded below by (1).

## Any fixed number of blocks along an arithmetic progression

Let $F(X,Y)=Y^b+\sum_{j=0}^{b-1}A_j(X)Y^j$ with integral Laurent coefficients of horizontal degrees at most $h\ge1$ in absolute value. Write $L$ for the sum of the absolute values of all coefficients, including the leading one. For each integer $N>h$,
```math
        |m(F(X,X^N))-m(F)|
                \le\frac{15b^2h\log(1+L)}{N-h}.                           \tag{5}
```
Thus if $b$ is bounded and $h\log(1+L)=o(N)$, any sequence of noncyclotomic specializations has a fixed positive lower bound from (2). The blocks $A_j$ need not be reciprocal. A monomial factor is ignored in saying that a Laurent polynomial is cyclotomic.

We give the winding details since the vertical roots need not be paired. Remove any common factor $Y^e$; it has zero measure before and after specialization. This only decreases $b$, and a constant remaining polynomial gives a trivial case. Abbreviate $z=re^{it}$, $r=e^{a/N}$, $R=e^a$, $y=z^N$, $a>0$. Let $u_1(t),\ldots,u_b(t)$ denote the unordered roots of $F(z,Y)$. For almost every $a$, the number of zeros of $F(X,X^N)$ with modulus above $r$, counted with multiplicity, differs by at most $14b^2h$ from
```math
          N\int_0^{2\pi}\#\{i:|u_i(t)|>R\}\,\frac{dt}{2\pi}.            \tag{6}
```
Exclude the finitely many radii at which the univariate specialization has a zero on the contour, or any vertical root vanishes anywhere there (the latter uses the nonzero Laurent coefficient $A_0$).

First detect all modulus crossings. At a fixed radius consider the resultant in $Y$ of $F(z,Y)$ and $Y^b\overline{F(z,R^2/\overline Y)}$. The bar conjugates the original value with $z$ held fixed, so its coefficients in the resultant are trigonometric polynomials in $t$. A crossing forces the resultant to vanish. It has trigonometric degree at most $2bh$ by the Sylvester determinant. Its value at $t=0$ is a Laurent polynomial in $r$ because $N$ is an integer. It is nonzero for large $r$: every vertical root there has modulus at most $1+Lr^h<R$, so no pair can be related by the radius reflection. Thus the resultant is not identically zero in $t$ except at finitely many radii and produces at most $4bh$ cuts.

Next choose a ray of argument $\phi$ so that at $t=0$ no two nonzero vertical roots are carried to one another by $u\mapsto e^{2i\phi}\bar u$, allowing the same root twice. Only finitely many directions are forbidden. A root on this ray forces a common root of $F(z,Y)$ and $\overline{F(z,e^{2i\phi}\overline Y)}$. This second resultant is nonzero at $t=0$ by construction, and its trigonometric degree is again at most $2bh$. Cut at its at most $4bh$ zeros. There are altogether at most $8bh+1$ intervals.

If there are $k$ outside roots on an interval, write the product of the $b$ factors $y-u_i$ as $y^{b-k}$ times the product of the $k$ exterior factors $-u_i$ times the residual factors $1-y/u_i$ outside and $1-u_i/y$ inside. Every residual factor has positive real part. Thus the sum of its principal arguments, over all residuals, is continuous on the interval and has range of length at most $b\pi$. For the exterior product a branch of argument cut along the selected ray has range of length $2\pi$ per root. The sums of these branches are continuous for the unordered exterior multiset as well. The winding increment is $(b-k)N$ times the interval length with error at most $3b\pi$. At infinity $F(X,X^N)$ has leading term $X^{bN}$, so its exterior root count equals $bN$ minus its winding around the origin on $|X|=r$, including any pole at zero in the latter winding. Adding the interval bounds proves (6), since $3b(8bh+1)/2\le14b^2h$.

For integration replace the earlier positive part by the sum $\sum_i(\log|u_i|-a)_+$. Its circle mean in $t$ is convex in $\log r$: Jensen in $Y$ writes the sum as the unit-circle mean of $\log|F(z,e^a e^{iv})|$ minus $ba$, which is subharmonic in $z$. It is nonnegative and at most $h|\log r|+\log(1+L)$ by the monic coefficient bound at $a=0$. Its radial slopes thus lie in $[-h,h]$, including for nonsymmetric coefficients. Its right derivative in $a$ at fixed radius is minus the mean count of vertical roots above $e^a$; it is $b$-Lipschitz in $a$. Integrating (6) along the same diagonal up to $`a_*=N\log(1+L)/(N-h)`$ proves (5). Both level-set tails vanish above this bound, using the monic coefficient root bound at radius $r$.

Finally, if $m(F)=0$, then $v(z)=\log M(F(z,Y))$ is continuous, nonnegative and subharmonic, with $v=0$ everywhere on the unit circle. For $|z|\ge1$ its upper bound is $h\log|z|+\log(1+L)$. The maximum principle on annuli with radii $1,R'$ gives $v(z)\le (h+\log(1+L)/\log R')\log|z|$ for $1\le |z|\le R'$. Letting $R'\to\infty$, every vertical root there has modulus at most $|z|^h$. Thus $F(z,z^N)$ has no zeros at $|z|>1$. Clearing the Laurent monomial gives a monic integer polynomial with all roots of modulus at most one, so its nonzero roots are roots of unity by Kronecker's theorem.
