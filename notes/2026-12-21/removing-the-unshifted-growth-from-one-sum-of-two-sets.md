# Removing the unshifted growth from one sum of two sets

## Two estimates in the same prime cycle

Use the [set with compatible representatives](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) at any sufficiently large width $n$ and any tie choice. Keep its notation

~~~math
 \begin{aligned}
    A&\subseteq\mathbb F_p,\qquad S=\ln|A|,\qquad v=\ln|T_n|/n,\qquad
                  L=\ln(1/v),
    \\ h&=\ln M(G),\qquad D=\deg G,\qquad
           t=t_n,\qquad Y=n(t-h),\qquad \Lambda=\ln(n/D).
 \end{aligned}
~~~

All estimates below hold whenever $v$ is sufficiently small. Put

~~~math
     r=\lceil\log_2|A|\rceil,\qquad b=\lceil\log_2|T_n|\rceil/n,
        \qquad k=\lceil b^{-5/6}\rceil,\qquad \ell=kr .
~~~

Thus $b\asymp v$. Let $P$ be an irreducible factor of $G$ vanishing at the selected $x$ modulo $p$. Write $d=\deg P$, $H=\ln M(P)$.

**Ordinary sums.** Subtract the log size of the unshifted sumset and use a multiple of the [shift determined by the size](one-shift-determined-by-the-size-of-the-set.md#a-single-sum-of-two-sets). At every such input,

~~~math
 \boxed{\displaystyle
   \frac1\ell \ln\frac{|A+x^\ell A|}{|A+A|}
         = h+O(v/L)
         = v-\frac Sn+O(v/L).}                                      \tag{1}
~~~

In particular the upper bound per step is $v+O(v/L)$. At just $r$ steps the additive $O(D)$ errors in ordinary log counts need not be negligible compared with $rv$.

**A weighted sum at the original shift.** There is one finite even nonnegative function $F$ on the same prime cycle, constructed below with rational squared values, satisfying

~~~math
    A\subseteq\mathop{\mathrm{supp}}F,\qquad
    \ln|\mathop{\mathrm{supp}}F|=S+O(S/L),\qquad
    F(a)\ge\exp(-O(Dv^8))\quad(a\in A),\qquad
    \ln\sum_y F(y)^2=S+O(S/L).                                      \tag{2}
~~~

For $F_j(y)=F(x^{-j}y)$ and ordinary unnormalized convolution define

~~~math
    E(j)=\ln\frac{\max_y (F*F)(y)}{\max_y(F*F_j)(y)} .
~~~

This is the gain in the negative log of the largest atom of the sum of two independent samples with weights $F$, upon shifting one sample. Normalizing the weights cancels from the ratio. For **all** $1\le j\le\ell$,

~~~math
 \boxed{\displaystyle
 \frac d2\ln\cosh\left(\frac{2jH}{d}\right)-O(Dv^8)
      \ \le\ E(j)\ \le\ j\big(h+O(v/L)\big)+O(Dv^8).}               \tag{3}
~~~

There is no cost of order $D$ for taking one sum in (3). For example when $H\gg v$ the estimate at the original $r$ gives

~~~math
                v^{5/3}L\ll E(r)/r\le v+O(v/L).
~~~

Indeed $\ln\cosh u\gg\min(u^2,u)$ for $u\ge0$ and $d/r\ll v^{1/3}/L$ as recalled below. At $\ell$ the lower bound per step is at least $H-O(v^{7/6}/L)$, by $\ln\cosh u\ge u-\ln 2$. Thus when $G/P$ has only cyclotomic factors the weighted estimate at $\ell$ has the main term in (1) as well. We allow $G/P=1$.

Neither (1) nor (3) provides the missing uniform positive exponent for the original ordinary sumset at $r$. In particular the function in (2) is supported on an enlargement of $A$, and a bound on the largest atom alone does not compare two support sizes.

## The ordinary comparison

By the [size estimate and degree saving](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) and the [projected ball bounds](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates),

~~~math
 \begin{aligned}
   S&=Y+O(D+Y/\Lambda),\qquad v=t+O(D/n),
   \\ S&\asymp Y,\quad t\asymp v,\qquad DL\ll v^{1/3} S,\qquad
             \Lambda\gg L,\qquad S\le nv .
 \end{aligned} \tag{4}
~~~

Here small $v$ implies small $t$ by $\ln|T_n|\ge nt-\ln2$ from the list at width $n$. Then $D\ln(1/t)\ll t^{1/3}Y$ and $Y\le nt$ give the other comparisons. In particular $S\to\infty$ as $v\to0$ and

~~~math
    r\asymp S,\qquad \ell/n\ll v^{1/6},\qquad
     \ell h\ll v^{1/6} S,\qquad D/\ell\ll v^{7/6}/L.
~~~

Apply the [two prescribed shifts estimate (15)](a-lower-bound-for-sums-of-shifted-full-orbits.md#two-prescribed-shifts-of-the-convex-body-subset-at-every-width) at $\ell$ and at zero. This gives

~~~math
     \ln\frac{|A+x^\ell A|}{|A+A|}
          =\ell h+O\big(D+\ell(h+S/n)/\Lambda\big).
~~~

Divide by $\ell$ and use (4) to prove (1).

## A quadratic form using two intervals of times

Use the lattice $\mathcal O=\mathbb Z[X]/(G)$ in $V=\mathbb R[X]/(G)$, multiplication by $X$ denoted by $J$, and the real quotient norm $`\|\cdot\|_n`$ of a width-$`n`$ coefficient vector modulo the fitting multiples of $G$. Use the monomial basis through degree $D-1$ and give $\mathcal O$ covolume one. For a positive definite quadratic form $U$ put $\lambda(U)=\tfrac12\ln\det U$. We identify forms and matrices and use $U[z]$ for evaluation. Set

~~~math
 Q_i[z]=\|J^i z\|_n^2,\qquad
 m=\lfloor r/(4b)\rfloor,\qquad N=n-\ell,\qquad
 R_i=Q_i+Q_{N-m+i},\qquad
 M=\frac1{m+1}\sum_{i=0}^{m}R_i .
~~~

Here $r\le m$, $m\asymp S/v$ and $2m<N$ for small $v$, since $r\le nb$ and $\ell=o(n)$. Write $M_j[z]=M[J^jz]$. The two estimates we need are

~~~math
 \begin{aligned}
    -\lambda(M)&= S+O(S/L),
    \\ \lambda((M+M_j)/2)-\lambda(M)&\le j\big(h+O(v/L)\big)
                                             \qquad(j\ge1).
 \end{aligned} \tag{5}
~~~

First, $\lambda(Q_i)=-(n-D)t$ by [the quotient determinant (3)](a-lower-bound-for-sums-of-shifted-full-orbits.md#the-lattice-of-pairs-at-two-times) and $\det J=\pm1$. For every $u\ge0$,

~~~math
           \lambda(Q_i+Q_{i+u})\ge -(n-D)t+u h .                     \tag{6}
~~~

Indeed the gain is the sum of $\tfrac12\ln(1+s_a^2)$ over the singular values of $J^u$ in the metric $Q_0$. The product of the largest $q$ singular values dominates the product of the largest $q$ eigenvalue moduli by the exterior power bound. Take $q$ equal to the number of expanding eigenvalues with multiplicities.

Every point of the [orbit body](covering-the-orbit-body-by-rounding-one-relation.md#one-lattice-cell-for-all-times) $K$ has $Q_i[z]\le20000^2D$ for $0\le i\le n$. The body contains a lattice cell and has volume at least $\exp(S-O(D))$ by (1) there. Comparing with the ellipsoid $M[z]\le 2\cdot20000^2D$ gives $\lambda(M)\le -S+O(D)$. In the other direction retain only the first $r$ terms of the first interval and the last $r$ terms of the second. Monotonicity and concavity of log determinant and (6) give

~~~math
   \lambda(M)\ge -(n-D)t+(N-r+1)h+\frac D2\ln\frac{r}{m+1}.
~~~

This proves the first estimate of (5) by (4), since $(\ell+r)h\ll v^{1/6} S$ and $DL\ll v^{1/3}S$.

For the second estimate set $U_a=\sum_{i=0}^{a-1}R_i$ for all $a\ge1$. Then $\lambda(U_a)$ is concave in the integer index $a$. Indeed the gain in adding a fixed positive form $B$ to a form $C$ is decreasing in $C$ in the positive semidefinite order. This follows by writing the gain as $\tfrac12\ln\det(I+B^{1/2} C^{-1} B^{1/2})$. When charging the last term of $U_{a+2}$, drop the first term of the preceding sum. This can only increase the gain, and shifting all remaining indices down by one preserves determinants. Also $(m+1)(M+M_j)/2\preceq U_{m+1+j}$. Consequently

~~~math
 \begin{aligned}
   \lambda((M+M_j)/2)-\lambda(M)
      &\le\frac{j}{m+1-r}
                \big(\lambda(U_{m+1})-\lambda(U_r)\big)
      \\ &\le\frac{j}{m+1-r}
          \left((m+\ell)h+Y-S+O(D)+\frac D2\ln\frac{m+1}{r}\right).
 \end{aligned}
~~~

For the second inequality use $\lambda(M)\le-S+O(D)$ and average (6) on the $r$ terms $R_i$ with $u=N-m$. Since $\ell/m\ll v^{1/6}$ and $|Y-S|\ll S/L$, this proves (5).

## Finite weights in the prime cycle

Let $\rho$ be evaluation at $x$ from $\mathcal O$ to $\mathbb F_p$. Put $\sigma=b^{-4}$ and $u(z)=M[z]/\sigma^2$. For $z\in\mathcal O$ define

~~~math
 w(z)=
 \begin{cases}
     (1-u(z)/n^{10})^{n^{10}}, & u(z)\le 100 r,
     \\ 0,& u(z)>100 r ,
 \end{cases}
 \qquad F(y)=\left(\sum_{\rho(z)=y}w(z)\right)^{1/2}.                 \tag{7}
~~~

All squared weights in the group are rational since the coefficient projection defining $Q_0$ is rational. Only finitely many lattice points meet the cutoff. On this ellipsoid,

~~~math
            e^{-u(z)-O(n^{-8})}\le w(z)\le e^{-u(z)}
~~~

by $r\le n$. Each element of $A$ has a lift in $K$, so $F(a)\ge\exp(-O(Dv^8))$ there. Here and below $n^{-8}\ll Dv^8$ since $nv\ge S\ge 1$ eventually.

The cell inside $K$ bounds the number of lattice points in the ellipsoid by

~~~math
        \exp\left(-\lambda(M)+
                   O\big(D(1+\ln\sigma+\ln(r/D))\big)\right).
~~~

Indeed add the cell at each point. All translates fit in the ellipsoid of radius $10\sigma\sqrt r+O(\sqrt D)$ in the $M$ metric, and the unit ball in dimension $D$ has volume at most $(C/\sqrt D)^D$ with $C$ absolute. Since $D/S\ll v^{1/3}/L$ and $u\ln(1/u)$ increases near zero, $D\ln(r/D)\ll v^{1/3} S$. This proves the two upper estimates in (2), since each $w(z)\le 1$. The lower estimates follow from the weights on $A$.

We record a uniform Gaussian comparison. If $U$ is a positive definite form bounded above by $M+M_j$ for $0\le j\le\ell$, let

~~~math
      Z(U)=\sum_{z\in\mathcal O}e^{-U[z]/\sigma^2},\qquad
      I(U)=(\sqrt\pi\,\sigma)^D e^{-\lambda(U)}.
~~~

Then

~~~math
       I(U)\le Z(U)\le I(U)\exp(O(D/\sigma^2)).                       \tag{8}
~~~

The lower bound follows because a translated sum is maximal at zero and its average is the integral $I(U)$. For the maximum assertion, the Fourier series of the periodized Gaussian has nonnegative coefficients by the Gaussian Fourier transform. For the upper bound, take a centered Voronoi cell of $\mathcal O$ for the $U$ metric. It has squared radius $O(D)$ since there is a fundamental domain inside $K$ and both $M,M_j$ are $O(D)$ on $K$ by $N+j\le n$. The cell is symmetric up to its boundary. Integrate $e^{-U[z+u]/\sigma^2}$ over this cell in $u$. Jensen's inequality gives at least $e^{-U[z]/\sigma^2-O(D/\sigma^2)}$ since the cross term has mean zero. Summation gives (8).

If the sum defining $Z(U)$ is restricted to $U[z]\le50r\sigma^2$, the lost mass is at most $e^{-25r} Z(U/2)\le e^{-20r}I(U)$ eventually, by (8) and $D=o(r)$. This is negligible on the log scale $Dv^8$, since $r\gg L v^{-1/3}$. In particular

~~~math
             \ln\sum_y F(y)^2=\ln I(M)+O(Dv^8).                      \tag{9}
~~~

## Comparing the largest atoms

Write $R=M_j$ for $1\le j\le\ell$. We can use $F_{-j}$ instead of $F_j$ in the denominator of $E(j)$, since multiplying the sum by $x^{-j}$ and exchanging the entries preserves the maximum. The numerator equals $\sum_y F(y)^2$ by evenness and Cauchy–Schwarz.

At output zero, Cauchy–Schwarz inside each fiber gives

~~~math
 \begin{aligned}
       \max_y(F*F_{-j})(y)
          &\ge\sum_z \sqrt{w(z)w(J^jz)}
          \\ &\ge I((M+R)/2)\exp(-O(Dv^8)).
 \end{aligned}
~~~

Indeed $(M+R)[z]/2\le50r\sigma^2$ ensures both cutoffs in (7), so the last line follows from (8) and the tail estimate. This proves the upper bound of (3) by (5) and (9).

For the other direction we must allow all outputs and possible collisions on reduction. Let $\theta$ be a root of $P$ and let $B:V\to V_P=\mathbb R[X]/(P)$ be the quotient map. Its lattice image is $\mathbb Z[\theta]$. On the support in (7) all equalities between sums with the two shifts $0,j$ lift exactly to this image. Here are the details. We have

~~~math
        \|z\|_n^2=Q_0[z]\le 100(m+1) r\sigma^2=n^{O(1)}
~~~

on the support, using $v^{-1}\le n$. Hence a real word of width $n$ and polynomially bounded coefficient one-norm represents $z$. For each conjugate $\theta_i$, evaluation of this word gives the corresponding embedding of the algebraic integer $Bz$. For any difference $\delta$ of two sums $Bz_1+\theta^j Bz_2$ from this support, its algebraic norm thus has absolute value at most

~~~math
            \exp\big(O(d\ln n)+(n+j)H\big)\lt p
~~~

for large $n$, since $d\le n$, $H\le t$, $j\le n$ and $p$ has bit length $n^2$. If $\delta$ reduces to zero at $x$ this norm is divisible by $p$, by the quotient homomorphism to $\mathbb F_p$. Thus $\delta=0$. This also handles single entries by taking the other entry zero. Multiplying by the unit $\theta^j$ handles sums with shifts $0,-j$.

Define on $\mathbb Z[\theta]$

~~~math
      p_0(y)=\sum_{Bz=y} w(z),\qquad
      p_1(y)=\sum_{Bz=y} w(J^j z).
~~~

By the exact lifting, at any output with positive mass the convolution in question equals

~~~math
                   \sum_y\sqrt{p_0(y)p_1(y-\delta)}                   \tag{10}
~~~

for some single lifted output $\delta\in\mathbb Z[\theta]$. We used evenness. The projection to $P$ can still have many points in one fiber.

For a positive definite form $U$ on $V$ denote the real quotient form by $\overline U[y]=\min_{Bz=y} U[z]$. Set $C=\overline M$, $C'=\overline R$ and

~~~math
                     s(y)=\frac{C[y]-C'[y-\delta]}{2\sigma^2}.
~~~

Apply Cauchy–Schwarz in (10) with factors $e^{s(y)/2}$ and $e^{-s(y)/2}$. After bounding weights by the full Gaussians, the two sums whose geometric mean bounds (10) have exponents given by the negatives of

~~~math
 \begin{aligned}
    &\big(M[z]-C[Bz]+\tfrac12(C[Bz]+C'[Bz-\delta])\big)/\sigma^2,
    \\ &\big(R[z]-C'[Bz]+\tfrac12(C[Bz+\delta]+C'[Bz])\big)/\sigma^2 .
 \end{aligned}
~~~

In the second sum we have used $Bz=y-\delta$. Each affine quadratic is nonnegative and has positive definite quadratic part. Write $U_0,U_1$ for these parts before division by $\sigma^2$. Both are at most $M+R$. Completion of squares and the translated maximum assertion of (8) show that the respective sums are at most $I(U_i)\exp(O(Dv^8))$.

By splitting off $\ker B$ orthogonally in the $M$ metric, $U_0$ preserves the kernel metric and replaces the quotient form $C$ by $(C+C')/2$. Hence

~~~math
  \frac{I(U_0)}{I(M)}
      =\left(\frac{\det C}{\det((C+C')/2)}\right)^{1/2}.
~~~

Likewise the ratio for $U_1,R$ has $C'$ in the numerator. Since $J$ is unimodular both upstairs and on $V_P$, $\det R=\det M$ and $\det C'=\det C$. Taking the geometric mean and using (9) gives

~~~math
      E(j)\ge\frac12\ln\frac{\det((C+C')/2)}{\det C}-O(Dv^8).         \tag{11}
~~~

Let $e^{a_i}$ be the singular values of multiplication by $\theta^j$ in the metric $C$. Their product is one. The main term on the right of (11) equals

~~~math
      \frac12\sum_{i=1}^d\ln\frac{1+e^{2a_i}}{2}
         =\frac12\sum_{i=1}^d\ln\cosh(a_i).
~~~

As in (6), $\sum_i(a_i)_+\ge jH$. Hence $\sum_i |a_i|\ge 2jH$. Apply Jensen to the convex function $\ln\cosh$ on the absolute values to prove (3).

The positive upper scale for the normalized gain is now linear in $v$, even at the original shift for the weighted comparison. The lower bound at that shift depends on how the expansion is distributed over the $d$ embeddings. It can be much smaller than $v$ under the estimates available here.
