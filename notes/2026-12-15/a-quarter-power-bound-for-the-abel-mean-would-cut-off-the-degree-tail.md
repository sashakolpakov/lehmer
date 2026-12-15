# A quarter-power Abel bound would cut off the degree tail

Write $A_\lambda(X)=(1-e^{-1/X})F_\lambda(e^{-1/X})$ for the normalized Abel mean of the degree series at rational $1<\lambda<2$. The trivial upper bound is $O(\sqrt X)$. The weaker requirement

~~~math
                    A_\lambda(X)=O(X^{1/4})                         \tag{1}
~~~

already gives a positive measure gap. The constant in (1) may be arbitrarily large. This holds separately for the Gram-determinant series and the series computed from ordinary binary subset counts. If nontorsion units have measures tending to one, **each** of these two means satisfies $\limsup_{X\to\infty} A_\lambda(X)/X^{1/4}=+\infty$ at every threshold $\lambda$ in this interval. The upper bound (1) itself remains open.

The coefficients are those of the [degree Abel mean](an-abel-mean-that-bounds-the-last-degree-to-check.md). At degree $N$, a monic irreducible nontorsion unit polynomial $P$ gets weight $d(P)^2$, where $d(P)$ is its degree divided by the gcd of the positive exponents of its nonzero coefficients. Retain the polynomial if its Gram ratio $R_{N^2}(P)<\lambda^2$, or use the separate binary criterion $K_{N^2}(P)<\lambda^{N^2}$, where $K_m$ counts distinct sums of subsets of the first $m$ powers of a root. In each version truncate the total weight to $b(N)=\min(N,\lfloor\sqrt{200N}\rfloor)$ to obtain $a_N$, and put $F_\lambda(z)=\sum_{N\ge1}a_N z^N$. The trivial upper estimate follows by Jensen's inequality for the square root under the geometric probability weights $(1-e^{-1/X})e^{-N/X}$ on $N\ge0$, setting $a_0=0$. The mean of $N$ under those weights is $1/(e^{1/X}-1)\le X$.

## One low-measure unit forces a large mean at a specified radius

Write $s=\log\lambda$ and $s_0=(\lambda-1)/\lambda<s$. Given a nontorsion unit of log measure $H$, take, among all nontorsion units of log measure at most $H$, one of least degree $d$, and then of least log measure $h$ at that degree. In particular $d\ge2$ and $0<h\le H$. Take any integer $L\ge1$ satisfying $Lh\le s/2$. Put

~~~math
              X=d^4L^2,\qquad K=X/d=d^3L^2 .
~~~

If either $d\ge64/s_0^2$ or $L\ge8/s_0$, then, for each of the two series,

~~~math
                  \frac{A_\lambda(X)}{X^{1/4}}
                        \ge\frac{\sqrt L}{3e^2}.                  \tag{2}
~~~

To see this, let $\alpha$ be the chosen unit. Its distinct conjugates have nontorsion quotients and neither sign of $\alpha$ is a prime power in $\mathbb Q(\alpha)$, by the least-degree and least-measure choices. Consequently for every $1\le j\le L$, the minimal polynomials $B_j^\pm$ of $\pm\alpha^j$ have degree $d$, exponent gcd one and measure $e^{jh}$. For $(k,j)=1$ the two substitutions $B_j^\pm(T^k)$ are irreducible, of degree $N=dk$, each of weight $d^2$. The two signs are distinct, and the measures distinguish different $j$. These facts include the quartic exception in the binomial irreducibility theorem. [Irreducibility and the minimal representative](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

For $K\le k<2K$ put $m=d^2k$. The Gram test on a substitution is the test $R_m(B_j^\pm)<\lambda^2$. Similarly the binary test is $K_m(B_j^\pm)<\lambda^m$ by independence of the $k$ exponent classes. The two finite estimates are

~~~math
 \frac12\log R_m(B_j^\pm)
       \le jh+\frac{(d-1)jh+(d/2)\log(m+d)}m,
 \qquad
 \frac1m\log K_m(B_j^\pm)\le jh+\frac{d\log(6m)}m .
~~~

The Gram error follows by bounding the Gram determinant by its evaluation matrix and using monotonicity of successive ratios. The binary error is the embedding-box count. Since $jh\le s/2<1/2$ and $m\ge d$, the displayed binary error dominates the Gram error. For $m\ge d^2$ it is at most $\log(6d^2)/d\le3/\sqrt d$. Also $m\ge d^5L^2$ gives $d\log(6m)/m\le3d/\sqrt m\le3/L$. Here $\log(6v)/v$ decreases for $v\ge1$, and the elementary inequalities $\log(6v)\le3\sqrt v$ and $\log(6d^2)\le3\sqrt d$ hold for $v\ge1$, $d\ge2$ by differentiation. Either hypothesis of (2) thus places both errors below $s/2$. All the indicated polynomials pass at every selected coprime pair. [Finite Gram errors](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Binary embedding-box count and the substitution identity](an-abel-mean-that-bounds-the-last-degree-to-check.md#a-version-computed-using-only-ordinary-binary-subset-counts)

The cap leaves room for all $2Ld^2$ possible contributions at every $N=dk$ in the interval because $N\ge d^4L^2$. There are at least $KL/3$ pairs $(k,j)$ with $K\le k<2K$, $1\le j\le L$ and $(k,j)=1$. Indeed a prime $q\le L$ divides both entries of at most $(L/q)(K/q+1)$ pairs. We have $\sum_{q\ {\rm prime}}q^{-2}\le1/2$ by separating the prime two and bounding $(2i+1)^{-2}<1/[4i(i+1)]$ for $i\ge1$. Also $\sum_{q\le L}q^{-1}\le1+\log L$ and $K\ge8L^2$. The number of bad pairs is at most $KL/2+L(1+\log L)\le5KL/8$. In particular the stated weaker lower bound holds.

For $X\le dk<2X$ the Abel weight is at least $e^{-2}/(2X)$, since $1-e^{-1/X}\ge1/(2X)$. Summing $2d^2$ over the coprime pairs proves $A_\lambda(X)\ge dL/(3e^2)$. Division by $X^{1/4}=d\sqrt L$ gives (2). If a sequence of input measures tends to one, its representatives have $h\to0$. Choosing $L=\lfloor s/(2h)\rfloor$ makes $L$ and $X$ tend to infinity and proves the unbounded normalized limsup.

## Effective cutoff from an upper estimate

Suppose $A_\lambda(X)\le C X^{1/4}$ for $X\ge X_0\ge1$, with specified $C\ge0$ and $X_0$. Define the integers

~~~math
 D=\max\left(2,\left\lceil64/s_0^2\right\rceil,
                       \left\lceil X_0^{1/4}\right\rceil\right),
 \qquad q=2(1+729\lceil C\rceil^2).
~~~

Every input with $H< s/q$ has a representative of degree strictly below $D$ and log measure at most $H$. Otherwise its representative would have $d\ge D$, and the integer $L=\lfloor s/(2h)\rfloor$ would satisfy $L\ge1$ and $X\ge X_0$. Inequality (2) gives $L\le9e^4 C^2\le729\lceil C\rceil^2$, whereas $h\le H<s/q$ gives $L\ge1+729\lceil C\rceil^2$. Enumerate the nontorsion unit polynomials in degrees $i<D$ with coefficient magnitudes bounded in position $j$ by $\lambda\binom ij$. The smaller of $\lambda^{1/q}$ and the measures on this finite list is a positive distance above one and is a lower bound in every degree.

An explicit gap requiring no polynomial enumeration is also available. Take any integer

~~~math
 L_*\ge\max\left(\lceil8/s_0\rceil,\lceil\sqrt{X_0}\rceil,
                                  1+729\lceil C\rceil^2\right).
~~~

An input with $`H\le s/(2L_*)`$ gives (2) at $`L=L_*`$, in any degree, with $X\ge X_0$. The upper estimate would imply $`L_*\le9 e^4 C^2`$, a contradiction. Therefore $`M>\lambda^{1/(2L_*)}`$ for every nontorsion unit, conditional on the stated upper estimate.

## An equivalent inequality on integer coefficient sums

Let $S(Y)=\sum_{1\le N\le Y}a_N$ for real $Y\ge1$. For either choice of coefficients, (1) holds if and only if there exist integers $B\ge1$ and $j_0\ge0$ such that

~~~math
                  S(2^j)^4\le B\,2^{5j}\qquad(j\ge j_0).
~~~

Indeed, at $X=Y\ge1$, every degree $N\le Y$ has Abel weight at least $1/(2eY)$. Thus $S(Y)\le2eY A_\lambda(Y)$, proving one direction.

Conversely, enlarge $B$ to cover the finitely many indices $0\le j<j_0$. Monotonicity and rounding $Y$ up to the next power of two give $S(Y)\le B^{1/4}(2Y)^{5/4}$. Split the Abel sum into blocks $mX<N\le(m+1)X$ for integers $m\ge0$. Since $1-e^{-1/X}\le1/X$, for $X\ge1$ this gives

~~~math
 A_\lambda(X)\le X^{-1}\sum_{m\ge0} e^{-m}S((m+1)X)
      \le 29 B^{1/4}X^{1/4}.
~~~

Here $\sum_{m\ge0}e^{-m}(m+1)^{5/4}\le\sum_{m\ge0}2^{-m}(m+1)^2=12$ and $12\cdot2^{5/4}<29$. Thus a proof of the dyadic inequality with specified $B,j_0$ supplies explicit inputs for the cutoff above. Checking finitely many dyadic sums alone leaves the assertion for larger $j$ open.

## A sparse test for the sharp threshold at 59/50

Let $\lambda=59/50$ and let $\tau$ be Lehmer's degree-ten Salem number. For either original series, the following upper estimate by itself would imply that every nontorsion unit has measure at least $\tau$:

~~~math
 X_d=2d^4/25,\qquad
        A_{59/50}(X_d)\le(29/10)X_d^{1/4}
             \qquad\text{for every integer }d\ge56 .               \tag{3}
~~~

This test only uses the displayed radii. The last upper estimate is unproved.

Indeed an input of smaller measure would give a least-degree representative as above of degree $d\ge56$. Its stable degree equals $d$ since every power still has distinct conjugates. The known census excludes any such representative through stable degree 55. Write $h=\log M(\alpha)$ and take $j=1$. The rational bound $\tau<117629/100000$ gives

~~~math
             \log\lambda-h>\log(118000/117629)\ge371/118000.
~~~

Both signs pass at **every** $k\ge K_0=\lceil d^3/50\rceil$. Indeed $m=d^2k\ge d^5/50$ there. Both finite errors in the preceding proof are bounded by $d\log(6m)/m$ since $h<\log(59/50)<1/2$. By monotonicity this is at most $250\log d/d^4\le250/d^3<371/118000$ for $d\ge56$. The cap at $N=dk\ge d^4/50$ is at least $2d^2$ because $d^2\ge100$ and $\sqrt{200N}\ge2d^2$. Thus $a_{dk}\ge2d^2$ for all these $k$. [Stable-degree census and exact calibration](an-abel-mean-that-bounds-the-last-degree-to-check.md#an-exact-calibration-at-5950) · [Rational bracket for the degree-ten root](an-abel-degree-cutoff-from-the-first-small-binary-subset-count.md#a-computed-boundary-value-and-the-unrestricted-alternatives)

Sum that entire geometric tail. With $X=X_d$ one has

~~~math
 A_{59/50}(X)\ge2d^2\frac{1-e^{-1/X}}{1-e^{-d/X}}e^{-dK_0/X}
       \ge 2d\exp\left(-\frac14-\frac{25}{2d^3}\right).
~~~

The second inequality uses $\sum_{j=0}^{d-1}e^{-j/X}\le d$ and $K_0\le d^3/50+1$. Upon division by $X^{1/4}$ the right side is at least $2(25/2)^{1/4}\exp(-1/4-25/(2d^3))>29/10$. To verify the strict rational margin, $(25/2)^{1/4}>15/8$ and $1/4+25/(2d^3)<51/200$ already at $d=56$. At $t=51/200$, $(15/4)(1-t+t^2/2-t^3/6)>29/10$, and the cubic is a lower bound for $e^{-t}$. This contradicts (3). If (3) holds only from a specified integer $D>56$, just the finite degrees $56\le d<D$ need the additional search.
