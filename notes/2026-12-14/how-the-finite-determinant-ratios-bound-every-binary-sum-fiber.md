# How the finite determinant ratios bound every binary sum fiber

Let $P$ be a monic integer polynomial of degree $d\ge1$ with constant term $\pm1$. In $\mathbb Z[T]/(P)$ form a random sum of $1,T,\dots,T^{n-1}$ by including each term independently with probability $1/2$. Write $p_n$ for its largest atom and $Y_n$ for the number of distinct sums. Let $\Delta_j$ be the Gram determinant of the coefficient vectors of $P,TP,\dots,T^{j-1}P$, with $\Delta_0=1$. Put

```math
 \rho_j=\frac{\Delta_j}{\Delta_{j-1}},\qquad s_j=\tfrac12\ln\rho_j,
 \qquad \psi(b)=\tfrac12[(1+b)\ln(1+b)+(1-b)\ln(1-b)]
```

for $-1\le b\le1$, with $0\ln0=0$. At **every finite index $K$**, its single integer determinant ratio bounds every shorter binary word:

```math
        Y_n\ge p_n^{-1}\ge
        \exp\!\left[n\,\psi\!\left(\sqrt{1-1/\rho_K}\right)\right],
                  \qquad 1\le n\le K.                                  \tag{1}
```

In particular (1) applies at $K=D^2$ in the determinant reduction. A finite ratio $\rho_K\ge1+\epsilon$ yields the explicit positive exponent $\psi(\sqrt{\epsilon/(1+\epsilon)})$ on the whole range. The existence of an absolute $\epsilon$ for every polynomial on the cutoff list remains open. The earlier stationary Gaussian comparison gives the same function at $\ln M(P)$. Here the finite $s_K$ can be larger, and the complete sequence $\rho_1,\ldots,\rho_n$ gives a stronger bound below. [Integer determinant reduction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Stationary maximum-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## All the determinant increments in one estimate

Write $v_j$ for the column of coefficients of $T^{d+j-1}\bmod P$ in the first power basis, for $j\ge1$. Set $G_0=I_d$ and $G_j=G_{j-1}+v_jv_j^{\mathsf T}$. The Gram matrix of the first $d+j$ power columns has determinant $\Delta_j$. Indeed the matrix of their transposed coefficient rows is orthogonal to the shift columns defining $\Delta_j$, since every shift is zero modulo $P$. Their complementary maximal minors agree up to sign: the two exterior products are scalar multiples under the Hodge star, and the initial power basis and the complementary monic triangular minor fix the scalar's magnitude at one. Cauchy–Binet gives the equality. The determinant lemma now gives

```math
     \ell_j=v_j^{\mathsf T}G_{j-1}^{-1}v_j=\rho_j-1>0 .
```

The positive square roots of the $\rho_j$ are nonincreasing. Each is the least coefficient norm of $PQ$ for a monic real $Q$ of degree $j-1$, by orthogonal projection of the last shift off the preceding ones. Multiplying a minimizer by $T$ supplies a competitor of the next degree with the same norm.

For $t>0$, $\ell\ge0$ define

```math
 \Gamma_t(\ell)=\min_{-1\le b\le1}
       \left[\psi(b)+\frac{\ell-(1+\ell)b^2}{2t}\right].
```

Then

```math
                  -\ln p_n\ge\sup_{t>0}\sum_{j=1}^n\Gamma_t(\ell_j).
                                                                        \tag{2}
```

The proof works with any ordered real vector columns and a positive definite $G_0$ for their signed sum. The initial power basis specifies $G_0$ for (1).

## An unconditional bound at widths proportional to the degree

For all $k\ge1$ the determinant ratio satisfies

```math
             \rho_k\ge 1+\frac{d}{d+2k-1}.
```

Put $W=d+k$. At width $W$, the orthogonal projection onto the column space of the matrix of power-basis remainder rows has the same diagonal entry $1-1/\rho_k$ at each endpoint. Indeed its orthogonal complement is spanned by the coefficient shifts. Their first and last rows each have a single coefficient of modulus one. The corresponding two diagonal entries of the inverse shift Gram matrix both equal $\Delta_{k-1}/\Delta_k$ by the cofactor formula.

Now take $2W-1$ consecutive rows. Every site is an endpoint of some consecutive subwindow of width $W$. Passing to that subwindow can only increase the diagonal projection entry at the site: it is the supremum, over nonzero coefficient vectors, of the squared evaluation at the site divided by the sum of squared evaluations over the window. All the subwindows have the same projection matrix up to reindexing, since a common power shift acts invertibly on the power basis. The projection on all $2W-1$ rows has trace $d$. Thus $d\le(2W-1)(1-1/\rho_k)$, as required. This proves a uniform ratio gap on $k\le Cd$ for every fixed $C$. At $k=d^2$ the surplus supplied by this bound is of order $1/d$.

## Comparing the Gaussian densities

Write $\phi_C$ for the centered Gaussian density with covariance $C$. Start with $\phi_{tG_0}$ and convolve successively with a fair choice of $\pm v_j$. At a single step put $G=G_{j-1}$, $v=v_j$, $\ell=v^{\mathsf T}G^{-1}v$, and $z=v^{\mathsf T}G^{-1}y/t$. Completing the squares in the two shifted Gaussian densities and using the rank-one inverse formula gives

```math
 \frac{\phi_{tG}(y-v)+\phi_{tG}(y+v)}
      {2\phi_{t(G+vv^{\mathsf T})}(y)}
     =\sqrt{1+\ell}\,
         \exp\!\left(-\frac{\ell}{2t}
                     -\frac{tz^2}{2(1+\ell)}\right)\cosh z .
```

The identity $\ln\cosh z=\max_{-1\le b\le1}(bz-\psi(b))$ follows by differentiation. Maximizing the right side in $z$ therefore bounds the displayed ratio by $\sqrt{1+\ell}\exp[-\Gamma_t(\ell)]$. Iteration bounds the final density pointwise by $\sqrt{\det G_n/\det G_0}\exp[-\sum_j\Gamma_t(\ell_j)]\phi_{tG_n}$. At the center of any signed-sum atom of mass $w$, its own Gaussian translate contributes $w\phi_{tG_0}(0)$. Since the final Gaussian is largest at zero, the two determinant factors cancel and give (2). Signed and binary sums have identical atom weights by an affine change of coordinates. The appended $n$ columns read $T^d$ times the original word, and $T$ is invertible in the quotient.

For every $b$ the expression minimized in $\Gamma_t(\ell)$ is nondecreasing in $\ell$. Fix $K$ and put $\ell=\ell_K$, $\delta=\sqrt{\ell/(1+\ell)}$, $t=(1+\ell)\delta/\mathop{\mathrm{arctanh}}\delta$. On $0<b<1$ the derivative of the minimized expression in $b$ is $\mathop{\mathrm{arctanh}}b-(1+\ell)b/t$. Since $\mathop{\mathrm{arctanh}}b/b$ is strictly increasing, the minima are at $\pm\delta$. The nonentropy term there vanishes. Hence $\Gamma_t(\ell_j)\ge\psi(\delta)$ for $j\le K$, proving (1).

At an input prime admitting a root $x$ of an irreducible $P$, reduction preserves the binary partition at width $n$ whenever $p>n^d M(P)^{n-1}$. A nonzero difference modulo $P$ would otherwise have a nonzero integer resultant with $P$ divisible by $p$ and of magnitude at most the stated bound. Thus both estimates apply to the ordinary sums at that $x$ under this finite test.

## One hundred bits at a degree-ten polynomial

Take $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ and $K=n=100$. The two last determinants are

```math
   \Delta_{99}=322378872037307712005632,\qquad
   \Delta_{100}=479500728983331391161840 .
```

The single-ratio test gives $p_{100}<2^{-25}$. Using all one hundred ratios in (2) improves this to **$`p_{100}<2^{-29}`$, so more than $2^{29}$ ordinary sums occur**. Both inequalities have rational certificates. Put $u=b^2$ and use $\psi(b)=\sum_{j\ge1}u^j/[2j(2j-1)]$. For (1) its first three terms exceed $347/2000$ at $u=1-\Delta_{99}/\Delta_{100}$. For (2) the first three terms also give $\psi(b)\ge7u/15+3u^2/20$, since $u^3\ge2u^2-u$. The code minimizes this quadratic in $u\in[0,1]$ at $t=3/2$. The comparison uses $\ln2<347/500$, obtained from the series $2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$ by bounding the tail after the first two terms geometrically.

```gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
powerRows(k)=matrix(k+10,10,i,j,polcoef(lift(Mod(x,P)^(i-1)),j-1));
ds=vector(101,i,my(B=powerRows(i-1));matdet(B~*B));
if(ds[100]!=322378872037307712005632 || ds[101]!=479500728983331391161840,error("determinants"));
u=1-ds[100]/ds[101];
if(u/2+u^2/12+u^3/30<=347/2000,error("last ratio"));
lower(t,l)={my(c=(1+l)/(2*t)-7/15,w=max(0,min(1,10*c/3)));l/(2*t)-c*w+3*w^2/20};
total=sum(i=1,100,lower(3/2,ds[i+1]/ds[i]-1));
if(total<=29*347/500,error("all ratios"));
```
