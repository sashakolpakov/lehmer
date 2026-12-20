# A thin-shell estimate for the volume gained by one power

## A bound at every width

Let $A$ be a real $d$ by $d$ matrix with $|\det A|=1$, and let $a$ be a cyclic vector. Use the centered zonotope and volume

~~~math
        K_N=\sum_{j=0}^{N-1}[-A^ja/2,A^ja/2],\qquad
                        Z_N=\mathop{\mathrm{vol}}_d K_N .
~~~

Take any nonzero real invariant quotient on which the induced map $C$ has all eigenvalues strictly inside the unit circle. Write $s$ for its dimension and $h=-\ln|\det C|$. One may also take such a quotient for $A^{-1}$. For every $N\ge d$,

~~~math
 \boxed{\displaystyle
    \ln\frac{Z_{N+1}}{Z_N}\gg\frac{d^{3/4}}N,\qquad
    \ln\frac{Z_{N+1}}{Z_N}\gg\frac{1-e^{-2h}}{s^{1/4}}.}              \tag{1}
~~~

The first bound needs no strictly contracting quotient. All constants are absolute. The proof works with arbitrary Jordan blocks.

For a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$, use multiplication in its power basis and $a=1$. Put $r$ equal to the smaller of the numbers of expanding and contracting conjugates. Thus for $H\le1$ the second estimate gives $H/r^{1/4}$ up to a constant. For $F(T)=d^{-1}\ln Z_{Td}$ this gives, on summing over one block,

~~~math
                F(T+1)-F(T)\gg
                       \max\{1/(Td^{1/4}), H/r^{1/4}\}.
~~~

These are individual estimates before the [infimum over units](the-volume-gained-by-appending-a-short-block-of-powers.md#a-bound-for-every-block). They do not supply an absolute positive lower bound for its increments.

## A quadratic estimate for adding a segment

We use [Klartag and Lehec, Thin-shell bounds via parallel coupling, Theorem 1.1](https://arxiv.org/pdf/2507.15495#page=2). For a centered log-concave vector $Y$ with covariance $M$ and a positive definite matrix $B$ put $q(y)=y^{\mathsf T}By$ and $G=B^{1/2}MB^{1/2}$. Then

~~~math
              \mathop{\mathrm{Var}} q(Y)\ll \|G\|\mathop{\mathrm{tr}}G .      \tag{2}
~~~

Indeed diagonalize $G$ and whiten $B^{1/2}Y$ on its support. Write the quadratic as the integral over $`0<t<\|G\|`$ of the squared length of the whitened vector in the coordinates whose eigenvalues exceed $t$. For $k(t)$ such coordinates the cited theorem gives variance at most $Ck(t)$ by log-concavity of linear images. Cauchy–Schwarz for the integral of the centered variables proves (2), since $`\int k(t)\,dt=\mathop{\mathrm{tr}}G`$.

Let $K$ be any full-dimensional centrally symmetric convex body centered at zero, $v\ne0$, and set

~~~math
       K_b=K+[-bv/2,bv/2],\qquad |K_b|=(1+b\delta)|K|,\qquad b\ge0 .
~~~

The volume identity follows by extending each chord parallel to $v$. Write $Y_b$ for the image of a uniform point of $K_b$ by a fixed surjective linear map, $M_b$ for its covariance and $G_b=B^{1/2}M_bB^{1/2}$. If $0<\delta\le1$, then

~~~math
 \boxed{\displaystyle
   |\mathbb E q(Y_1)-\mathbb E q(Y_0)|
                 \ll \delta\sqrt{\|G_0\|\mathop{\mathrm{tr}} G_0}.}       \tag{3}
~~~

To see this, the mean $m(b)$ of the same quadratic on the projected points from the layer $K_b\setminus K$ is a polynomial of degree at most two for $b>0$. Choose a transverse coordinate uniformly in the perpendicular projection of $K$, choose either endpoint of its chord with equal probability and extend outward by $bU v/2$ with the corresponding sign, for $U$ uniform on $[0,1]$. This samples uniform volume on the layer by Fubini.

At $b=i/\delta$, $i=1,2,3$, the uniform law on $K_b$ is a mixture of the old body and the layer with both weights at least $1/4$. In particular $M_b\preceq C M_0$ for an absolute constant. Here is a proof of the comparison. In each direction an interval $[-2\sigma,2\sigma]$ with $\sigma$ the old standard deviation still contains at least $3/16$ of the mass. For any even log-concave density $f$ this implies $f(0)\gg 1/\sigma$ and hence standard deviation $O(\sigma)$. Indeed at $x=2/f(0)$ the density is at most $f(0)/4$ by integration and monotonicity. Beyond that point log-concavity gives an exponential tail on scale $1/f(0)$.

The between-component variance and (2) now give

~~~math
           |m(i/\delta)-\mathbb E q(Y_0)|
                \ll\sqrt{\mathop{\mathrm{Var}} q(Y_{i/\delta})}
                \ll\sqrt{\|G_0\|\mathop{\mathrm{tr}}G_0}.
~~~

Interpolate the quadratic in $\delta b$ at $1,2,3$ and evaluate at $\delta\in[0,1]$. The interpolation coefficients are bounded absolutely. This bounds $|m(1)-\mathbb E q(Y_0)|$ by the same expression. The layer at $b=1$ has probability $\delta/(1+\delta)$, proving (3).

## Two windows and a regularized determinant

Write $K=K_N$, $K_+=K_{N+1}$, $\delta=Z_{N+1}/Z_N-1$. We can assume $\delta\le1/8$, since both right sides of (1) are bounded. The first and last windows give

~~~math
      K_+=K+[-A^Na/2,A^Na/2]=AK+[-a/2,a/2].
~~~

Reversal preserves $Z_N$ at all widths since $|\det A|=1$. For the second estimate of (1) take the indicated quotient after reversal if needed, and put $\tau=0$. For the first, take the quotient retaining all eigenvalues in the closed disk with multiplicities, after reversal if needed so $s\ge d/2$, and put $\tau=1/N$.

Use the [contracting coordinates (3)–(6)](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#a-metric-for-the-infinite-contracting-orbit) on the quotient for $D=e^{-\tau}C$, with initial vector the image of $a$, denoted by $\omega u$ with $`\|u\|=1`$. The quotient is cyclic and the damped orbit is summable. The two properties we need are

~~~math
     D^{\mathsf T}(I+\omega uu^{\mathsf T})D\preceq I,\qquad
     1\ge\omega\ge (1-|\det D|^2)/2 .                                \tag{4}
~~~

In particular $s\tau\ll\omega$ in both cases. All projected points of $K_+$ have norm at most $e\sqrt s/2$ by the bound on sums in those coordinates since $e^{j\tau}\le e$ for $0\le j\le N$.

Let $X$ be the projection of a uniform point of $K$, and put

~~~math
          \Sigma=\mathop{\mathrm{Cov}} X,\qquad S=C\Sigma C^{\mathsf T},
                    \qquad \lambda=(\omega/\delta)^2 .
~~~

Each covariance has trace $O(s)$. Since $K,AK$ have equal volume in $K_+$, the total variation distance between $X$ and $CX$ is at most $\delta$. By the one-dimensional interval argument in the proof of (3), $\Sigma\preceq c_2 S$ for an absolute $c_2$. Also $CX\pm\omega u/2$ have distance at most $\delta$ from each other by the same volume comparison on the translated bodies. Consequently

~~~math
                       S\succeq c_3\lambda uu^{\mathsf T}.             \tag{5}
~~~

Indeed in each direction $z$ a real variable $\langle z,CX\rangle$ has distance at most $\delta$ from its translate by $\omega\langle z,u\rangle$. For a nonzero shift each half-open interval of that length has mass at most $\delta$ by testing on half-lines. At most $1/(4\delta)+2$ intervals cover the centered interval of radius $\omega|\langle z,u\rangle|/(8\delta)$, so at least half the mass is outside. This proves (5).

For $L(M)=\ln\det(I+M/\lambda)$, put $S_D=D\Sigma D^{\mathsf T}=e^{-2\tau}S$. By (4), determinant monotonicity, the identity $\det(I+UV)=\det(I+VU)$ and the rank-one determinant formula,

~~~math
 \begin{aligned}
   L(\Sigma)
     &\ge \ln\det\left(I+
        \Sigma^{1/2}D^{\mathsf T}(I+\omega uu^{\mathsf T})D\Sigma^{1/2}/\lambda
                                                        \right)
     \\ &=L(S_D)+\ln\left(1+\omega u^{\mathsf T}
                                S_D(\lambda I+S_D)^{-1}u\right)
       \ge L(S_D)+c_4\omega .
 \end{aligned}                                                       \tag{6}
~~~

For the last inequality use (5), $e^{-2\tau}\ge e^{-2}$ and the monotonicity of $M(\lambda I+M)^{-1}=I-\lambda(\lambda I+M)^{-1}$ in the positive semidefinite order.

Conversely put $B=(\lambda I+S)^{-1}$. The tangent bound for the concave log determinant gives

~~~math
      L(\Sigma)-L(S)\le\mathop{\mathrm{tr}}(B(\Sigma-S)).
~~~

This trace is the difference of the means of $q$ on the projections of $K$ and $AK$. Compare each to the mean from $K_+$ by (3). For either starting covariance $M=\Sigma,S$ we have $B^{1/2}MB^{1/2}\preceq c_5 I$ and its trace is at most $O(s/\lambda)$. Thus

~~~math
         L(\Sigma)-L(S)\ll\delta\sqrt{s/\lambda},\qquad
        L(S)-L(S_D)\le 2\tau\mathop{\mathrm{tr}}(S)/\lambda .
~~~

Combining with (6) yields

~~~math
     \omega\ll\delta\sqrt{s/\lambda}+\tau s/\lambda
                 \ll \delta^2\sqrt s/\omega .
~~~

Hence $\delta\gg\omega/s^{1/4}$. For $\tau=1/N$ use $\omega\gg s/N$ and for $\tau=0$ use $\omega\gg1-e^{-2h}$. This proves (1).

## From volume to finite digit counts

For a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$ of degree $d$, put $`B_0=\|P\|_1`$. Use its power basis. For an integer $Q>B_0+1$, write $Y_Q(N)$ for the number of distinct readings at $\alpha$ of length $N$ with digits in $`\{0,\ldots,Q\}`$. Uniformly in $N\ge d$,

~~~math
              (Q-B_0-1)^d Z_N\le Y_Q(N)\le (Q+1)^d Z_N.             \tag{7}
~~~

For the upper bound attach disjoint half-open unit cubes centered at the readings. The columns begin with the standard basis, so their union lies in a translate of $(Q+1)K_N$. For the lower bound take real readings with all digits in $[(B_0+1)/2,Q-(B_0+1)/2]$ and round their $d$ coordinates to the nearest integers. This uses at most $1/2$ of slack in each of the first $d$ digits. The rounded reading admits an integral representation using the first $d$ digits without size restrictions. The difference of this representation from the adjusted real one lies in the real kernel, spanned by the coefficient vectors of $X^iP$ for $0\le i<N-d$. Round its coefficients in this basis to integers and subtract the resulting kernel vector from the integral representation. The error relative to the adjusted real digits is at most $B_0/2$ at every site. This produces an allowed integral representation. The unit cubes therefore cover the indicated smaller zonotope up to boundaries.

Take an $n$-bit prime and a multiplier $x$ of order at least $n$. Use $m=\lfloor n/2\rfloor$, $k=\lfloor\sqrt m\rfloor$, $j=m4^k$. Suppose the [two-list return probability](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime) satisfies $M_j\ge 2^{-m/2}$. Then for all sufficiently large $n$, with $Q=2^k$, the prime-cycle counts with these digits satisfy

~~~math
       \boxed{\displaystyle
          \ln\frac{Y_Q(N+1;x)}{Y_Q(N;x)}
                \gg\max\{d^{3/4}/N,H/r^{1/4}\}
                       \qquad (d\le N\lt n).}                          \tag{8}
~~~

In fact the unit supplied by the return test has $d\le3k/4$ and $H\le(\ln 2)/2+O(\ln n/n)$. Every digit difference polynomial through width $n$ that vanishes at $x$ vanishes at the unit. Otherwise its nonzero integral norm is divisible by $p$ and has log bounded above by

~~~math
              d\ln(nQ)+(n-1)H
                    \le(3/8+1/2+o(1))n\ln 2<\ln p.
~~~

Reduction proves the converse. Also $B_0\le 2^d e^H$ by expanding the polynomial, so (7) gives

~~~math
             \ln Y_Q(N;x)=d\ln Q+\ln Z_N+O(d\,2^{-k/4}).
~~~

The error is $o(1/n)$ and (1) proves (8). At smaller widths $N<d$ the exact ratio is $Q+1$ by independence. The [binary bound](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#growth-at-every-width) applies to the same input with a cube root in place of the fourth root. The volume argument alone does not transfer (8) to binary digits.
