# A quasimodular limit for the actual dyadic scores

There is a generating function whose coefficient at each power of two is the logarithm of the corresponding minimum, with no thresholding and no choice of a winning polynomial. Selecting its even coefficients repeatedly gives a single explicit quasimodular limit. After subtracting the known benchmark growth, the best approximation error by classical weight-two forms at dyadic level $N$ is $O(N^{-2})$ if the benchmark is optimal. A first drop changes the error to order $N^{-1}$. At each level the explicit truncation attains the best error among all holomorphic weight-two forms on that group.

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units, with $P^{[m]}$ obtained by raising the roots to their $m$th powers with multiplicity. Put $g_j=\ln G_{64\cdot2^j}$ and $h=\inf_P\ln M(P)$. If $d$ is the degree of a winner at $m$, multiplying $P^{[m]}(T)$ by $P^{[m]}(-T)$ gives $G_{2m}\le 2^{-d}G_m^2$. The elementary bounds $2^{\deg P}M(P)^m\le 2^{\deg P}\|P^{[m]}\|_1\le 4^{\deg P}M(P)^m$ then give $g_j/(64\cdot2^j)\downarrow h$. [Score bounds and the first-drop theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Write $q=e^{2\pi iz}$ and $\sigma_1(n)=\sum_{d\mid n}d$. Use the holomorphic functions

~~~math
 E(z)=\sum_{u\ {\rm odd},\ u\ge1}\sigma_1(u)q^u,\qquad
 F(z)=\sum_{j\ge0}g_j E(2^jz),\qquad
 L(z)=\frac{E_2(2z)-E_2(z)}{24},
~~~

where $E_2(z)=1-24\sum_{n\ge1}\sigma_1(n)q^n$. Explicitly, the coefficient of $F$ at $2^j u$ for odd $u$ is $g_j\sigma_1(u)$. The definition extends the dyadic coefficients to other indices by an odd-divisor sum. The original series with coefficient $G_m$ at every index has its own obstruction to meromorphic modularity. [The ordinary integer series](why-the-integer-score-series-has-no-meromorphic-modular-model.md)

## A limit on the whole upper half-plane

Let $U_2(\sum a_nq^n)=\sum a_{2n}q^n$ and $\|f\|_*=\sup_{x\in\mathbb R,\,y>0}y^2|f(x+iy)|$. For every $J\ge0$ one has

~~~math
 \left\|\frac{U_2^J F}{64\cdot2^J}-hL\right\|_*
 \le \frac1{32}\left(\frac{g_J}{64\cdot2^J}-h\right).
 \tag{1}
~~~

In particular the limit is nonzero exactly when there is a positive uniform gap. Every odd-prime weight-two Hecke coefficient identity holds for $F$ in either case. Each truncation through $j=J$ is a holomorphic modular form of weight two on $\Gamma_0(2^{J+2})$, and the truncation error in $\|\cdot\|_*$ is at most $g_0\,2^{-J}/64$.

Indeed $E=(-E_2(z)+3E_2(2z)-2E_2(4z))/24$. It is modular on $\Gamma_0(4)$ since the transformation anomalies cancel. Equivalently it is a linear combination of $E_2(z)-2E_2(2z)$ and its dilation by two, both holomorphic at the cusps. For an odd prime $\ell$ and Fourier coefficients $a_n$ of $F$, the identity $a_{\ell n}+\ell a_{n/\ell}=(1+\ell)a_n$ follows from the divisor sum on the odd part, taking the second term to be zero when $\ell\nmid n$. [Eisenstein series and the transformation of $E_2$, Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

One has $\|E\|_*=1/64$. Jacobi's identity gives $16E(z)=\vartheta_2(0\mid 2z)^4$. At each height the positive coefficients maximize the modulus on the imaginary axis. Theta inversion gives

~~~math
 y^2 E(iy)=\frac1{64}\vartheta_4(0\mid i/(2y))^4 .
~~~

The product for $\vartheta_4$ puts the right side below $1/64$ and shows convergence to $1/64$ as $y\downarrow0$. [Jacobi's odd-divisor identity](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6583-11511_2006_Article_BF02392948.pdf#page=28) · [Theta inversion](https://dlmf.nist.gov/20.7) · [Theta products](https://dlmf.nist.gov/20.5)

The norm of a dilation by $2^j$ is $4^{-j}$ times the original norm. This gives the truncation estimate since $g_j\le2^j g_0$. It also justifies termwise cusp limits and convergence on compact sets. Now $U_2^J F=\sum_{k\ge0}g_{J+k}E(2^kz)$ by the disjoint Fourier supports. On writing $n=2^k u$ with $u$ odd, the coefficient of $\sum_{k\ge0}2^kE(2^kz)$ is $2^k\sigma_1(u)=\sigma_1(n)-\mathbf1_{2\mid n}\sigma_1(n/2)$. Thus this last series is $L$. The coefficient of $E(2^kz)$ in the difference in (1) lies between zero and $2^k(g_J/(64\cdot2^J)-h)$. Summing its norm proves (1).

## A cusp bound that would exclude the first drop

Let $T_m$ be the score of the degree-ten benchmark $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. For every $r\ge1$ the following real limit exists:

~~~math
 D_r=-24\cdot 4^r\lim_{y\downarrow0}y^2F(2^{-r}+iy)
     =\frac34\sum_{k\ge0}4^{-k}
        \big(2g_{r-1+k}-g_{r+k}\big).
 \tag{2}
~~~

The weights on the right sum to one. If the benchmark wins at every dyadic width starting at $64$, then $D_r\le30\ln2$ for every $r$. If it ever loses on this grid, then $D_r\ge56\ln2$ for every $r$ with $64\cdot2^{r-1}$ at or beyond the first drop. An independent estimate $\liminf_{r\to\infty}D_r<56\ln2$ would therefore exclude a drop, even if that estimate exceeds the benchmark upper bound. Boundedness of the same lower limit would already prove attainment of the infimum and a positive gap.

To compute (2), for coprime integers $b,c$ with $c>0$ the coefficient of $y^{-2}$ in $E_2(d(b/c+iy))$ is $-\gcd(c,d)^2/(c^2 d^2)$. This follows by transforming the reduced rational cusp to infinity. The quasimodular correction is $O(1/y)$. Applying this to the three terms of $E$ gives

~~~math
 64\lim_{y\downarrow0}y^2 E(2^j(2^{-r}+iy))
 =4^{-j}\big(\mathbf1_{j\ge r}-\mathbf1_{j=r-1}\big).
~~~

Multiplying by $g_j$ and summing proves the first expression in (2) equals $\tfrac38(4g_{r-1}-\sum_{k\ge0}4^{-k}g_{r+k})$. Writing that difference as a sum of successive defects gives (2). If the benchmark of measure $\tau$ always wins, the bounds $2^{10}\tau^m\le T_m\le2^{20}\tau^m$ give $2g_j-g_{j+1}\le30\ln2$. After a first loss all subsequent winning degrees are at least $56$ by persistence and the degree census, so doubling gives $2g_j-g_{j+1}\ge56\ln2$ throughout that tail. [Persistence and the degree cutoff](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Finally $D_r$ bounds the degree of every winner at width $64\cdot2^{r-1}$ from above after multiplication by $4/(3\ln2)$. Bounded $D_r$ on a subsequence leaves only finitely many possible winning polynomials there, by the uniform measure bound and the coefficient bounds at fixed degree. A recurring winner attains $h$, which is positive by Kronecker's theorem. Conversely an attaining polynomial of degree $d$ gives $g_j\le64\cdot2^j h+2d\ln2$ at every width and bounds every $D_r$ by $4d\ln2$.

## How close to a modular form would settle the first drop

One can give a numerical tolerance for the **best** approximation by the whole space of classical weight-two forms. Subtract the known linear growth of the benchmark and the midpoint of its allowed logarithmic coefficient cost. This gives the explicit series

~~~math
 R(z)=\sum_{j\ge0}
       \big(g_j-64\cdot2^j\ln\tau-15\ln2\big)E(2^jz).
~~~

For $N=2^{J+2}$ with $J\ge0$, put

~~~math
 d_N=\inf_{f\in M_2(\Gamma_0(N))}\|R-f\|_*.
~~~

The approximation space uses holomorphic forms with trivial character. The two outcomes give disjoint bounds:

| Outcome for the unrestricted scores | Best approximation error |
| --- | --- |
| The benchmark always wins on the grid | $N^2 d_N\le(5/12)\ln2$ at every level in the sequence |
| A first drop occurs | $N^2 d_N\ge(41/24)\ln2$ at every sufficiently large level in the sequence |

For the first bound, if the benchmark always wins, every weight multiplying $E(2^jz)$ in $R$ has absolute value at most $5\ln2$. Truncating through $J$ gives an admissible modular form. Its error is at most $(5\ln2/64)\sum_{j>J}4^{-j}$. Multiplication by $N^2=16\cdot4^J$ gives $(5/12)\ln2$.

For the second bound, the cusp calculation (2) applies to any weights growing at most as $O(2^j)$. A linear term in $2^j$ makes zero contribution to the successive defects, and subtracting the constant $15\ln2$ subtracts precisely $15\ln2$ from their weighted mean. Hence

~~~math
 -24N^2\lim_{y\downarrow0} y^2 R(1/N+iy)=D_{J+2}-15\ln2 .
~~~

Any approximant with finite error has zero constant term at infinity, since $R(iy)$ decays exponentially as $y\to\infty$. The matrix with bottom row $(N,1)$ and top row $(1,0)$ identifies infinity with $1/N$ on $\Gamma_0(N)$. Therefore $y^2 f(1/N+iy)\to0$, independently of every other coefficient of $f$. The norm of the error is at least the absolute radial limit at this cusp. Equation (2) now gives the second bound.

## The exact best approximant and the change of exponent

For any weights $a_j$ with $\sum_j4^{-j}|a_j|<\infty$, set $A(z)=\sum_j a_jE(2^jz)$. Write $d_N(A)$ for its distance from $M_2(\Gamma_0(N))$ in the same norm. At each $N=2^{J+2}$ one has the exact identity

~~~math
 d_N(A)=\left\|\sum_{j>J}a_jE(2^jz)\right\|_* .                       \tag{3}
~~~

To prove it, put $s=2^{J+1}$ and average over the $s$ translates $z+t/s$ for $0\le t<s$. This linear operator contracts the norm, retains exactly the Fourier modes divisible by $s$, and sends $A$ to the tail in (3). We show it sends every eligible modular approximant of finite error to zero.

On Fourier series the average of a form $f$ is $(U_2^{J+1}f)(sz)$. For even $M$, the operator $U_2$ sends $M_2(\Gamma_0(2M))$ into $M_2(\Gamma_0(M))$ and preserves the constant at infinity. To see the level change, write $U_2 f=(f(z/2)+f((z+1)/2))/2$. For $\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\Gamma_0(M)$ and $t=0,1$, choose $t'\in\{0,1\}$ congruent to $b+td$ modulo two. Then

~~~math
 \begin{pmatrix}1&t\\0&2\end{pmatrix}\gamma
 =
 \begin{pmatrix}
 a+tc & (b+td-(a+tc)t')/2\\
 2c & d-ct'
 \end{pmatrix}
 \begin{pmatrix}1&t'\\0&2\end{pmatrix}.
~~~

The middle matrix belongs to $\Gamma_0(2M)$, and $t'$ permutes the two terms. This proves the transformation law. Each term is holomorphic at the cusps because rational dilations and translates send rational cusps to rational cusps and give nonnegative exponents in a local Fourier parameter. Iteration gives $U_2^{J+1}f\in M_2(\Gamma_0(2))$. Its constant at infinity is zero since a finite-error approximant to $A$ must decay there. The only such form at level two is zero. Indeed multiplying its weight-two translates over the three cosets of $\Gamma_0(2)$ gives a level-one form of weight six vanishing at infinity, which the valence formula excludes for a nonzero form. [Level-one valence formula, Zagier, Proposition 2](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=9)

The translate average applied to $A-f$ now bounds the error from below by the norm of the tail. Truncation achieves equality, proving (3) even for mixed signs. When the tail weights all have the same sign, its norm is $\tfrac1{64}\sum_{j>J}4^{-j}|a_j|$ because all its dilates attain their limiting norms at the same cusp $z=iy$, $y\downarrow0$.

It follows that if $2^{-j}a_j\to b$, then $N d_N(A)\to |b|/16$. For $b\ne0$ and real weights, all sufficiently late weights have its sign, and one can apply (3) and dominated convergence. More generally the weights $a_j-b2^j=o(2^j)$ have truncation error $o(1/N)$, while the weights $2^j$ defining $L$ have best error exactly $1/(16N)$ by (3). Applying this result to the raw and centered series gives

~~~math
 \lim_{N\to\infty}N d_N(F)=4h,\qquad
 \lim_{N\to\infty}N d_N(R)=4(\ln\tau-h).
 \tag{4}
~~~

For $F$ the scaled best error actually decreases to the limit, since $Nd_N(F)=4\sum_{k\ge1}2^{-k}g_{J+k}/(64\cdot2^{J+k})$. A first drop forces $h<\ln\tau$ by the first-drop theorem. Thus (4) gives an error asymptotic to $4(\ln\tau-h)/N$ in that case. At the benchmark the preceding section gives the stronger $O(N^{-2})$ error.

In particular an independent estimate $d_N(R)=o(1/N)$ along any unbounded dyadic subsequence would prove benchmark optimality. A positive lower bound on $Nd_N(F)$ at unbounded levels would prove a positive gap. The exact projection shows where either proof must use the arithmetic of the scores. At every finite level the optimal error comes entirely from the coefficients beyond the truncation. A bound resolving either alternative remains open.

## The boundary of the Dirichlet series at a nonreal point

Let $a_j=g_j/(64\cdot2^j)$ and let $w_j=a_{j-1}-a_j>0$ for $j\ge1$. Form the ordinary Dirichlet series of the Fourier coefficients of the completion $F$ defined above. Its values on a single vertical line detect both a positive gap and a first drop. Write
~~~math
 \mathcal L(s)=\sum_{n\ge1}\frac{[q^n]F}{n^s},\qquad
 K(s)=\zeta(s)\zeta(s-1)(1-2^{-s}),\qquad
 s_k=1+\frac{2\pi i k}{\ln2}\quad(k\in\mathbb Z\setminus\{0\}).
~~~
Then the limit from the right at each such point is
~~~math
 \lim_{\delta\downarrow0}\mathcal L(s_k+\delta)
        =32\,h\,\zeta(s_k)\zeta(s_k-1).
~~~
Both zeta factors are nonzero. In particular the value measures the actual infimum $h$. It is zero exactly in the gapless case, and equals the same expression with $h=\ln M(P_0)$ exactly when the degree-ten benchmark persists. [Zeta zeros on the boundary lines](https://dlmf.nist.gov/25.10#i) · [First-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

In fact for $\Re s>2$ absolute convergence and the divisor sum on odd Fourier indices give
~~~math
       \mathcal L(s)=64K(s)A(2^{1-s}),\qquad
       A(z)=(1-z)\sum_{j\ge0}a_jz^j
           =a_0-\sum_{j\ge1}w_jz^j .
~~~
The two Euler factors removed from $\zeta(s)\zeta(s-1)$ to sum over odd indices are $1-2^{-s}$ and $1-2^{1-s}$. This identity continues the Dirichlet series meromorphically to $\Re s>1$. Since $\sum_{j\ge1}w_j=a_0-h$, the last series for $A$ converges absolutely and uniformly on the closed unit disk. In particular $A(1)=h$. At $s_k$ the factor $1-2^{-s_k}$ equals $1/2$, which proves the limit. The normalized boundary value satisfies
~~~math
 \Re A(e^{i\theta})
    =h+\sum_{j\ge1}w_j(1-\cos j\theta)
    \ge h+w_1(1-\cos\theta).
~~~
Thus the minimum is strict away from $\theta=0$ modulo $2\pi$. The normalized trace is continuous even where $K$ is singular. The formula at each nonreal $s_k$ also holds under unrestricted approach from the open half-plane. [Dirichlet series and Euler products](https://dlmf.nist.gov/27.4)

There is a test that only measures regularity of the boundary trace. Fix any $k\ne0$ and read
~~~math
 B(\theta)=\Re A(e^{i\theta})
   =\Re\frac{\mathcal L(s_k-i\theta/\ln2)}
                    {64K(s_k-i\theta/\ln2)}
~~~
near zero using the continuous boundary values above. For $0<\epsilon<1$, put
~~~math
 J(\epsilon)=\frac1\epsilon\int_0^\epsilon
        \big(4B(\theta)-B(2\theta)-3B(0)\big)\,d\theta .
~~~
A bounded value of $J(\epsilon)/\epsilon^3$ along any sequence $\epsilon\downarrow0$ proves a positive gap. In particular a $C^{2,1}$ trace near one $s_k$ suffices, meaning that its second derivative is Lipschitz there. If the infimum is attained, $J(\epsilon)=O(\epsilon^4)$.

To verify the test, use $4(1-\cos t)-(1-\cos 2t)=2(1-\cos t)^2$. After integration the weight of $w_j$ in $J(\epsilon)$ is nonnegative and equals $3-4\operatorname{sinc}(j\epsilon)+\operatorname{sinc}(2j\epsilon)$, with $\operatorname{sinc}(t)=\sin(t)/t$. This weight is at least $15/8$ for $j\epsilon\ge4$. Telescoping gives
~~~math
 J(\epsilon)\ge\frac{15}{8}
       \big(a_{\lceil4/\epsilon\rceil-1}-h\big).
~~~
For the scores at $64\cdot2^j$, the degree-height estimate gives $a_j\ge(9/(4(\ln2)^3)-o(1))(\ln j/j)^3$. Consequently if $h=0$, then
~~~math
 \liminf_{\epsilon\downarrow0}
 \frac{J(\epsilon)}{\epsilon^3(\ln(1/\epsilon))^3}
    \ge \frac{135}{2048(\ln2)^3}.
~~~
For a $C^{2,1}$ trace, evenness of $B$ removes the linear term and the displayed difference cancels the quadratic term, leaving $J(\epsilon)=O(\epsilon^3)$. For an attaining polynomial the score bounds give $a_j-h=O(2^{-j})$, hence $\sum_j j^4w_j<\infty$ and the square-cosine kernel gives the asserted fourth-power bound. Continuity alone follows for every sequence of these minima. An independent upper estimate for this boundary difference at the stated scale is open. [Degree-height estimate for dyadic scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity) · [Voutier on Dobrowolski and Louboutin](https://arxiv.org/pdf/1211.3110#page=2)

More generally, for each $0<\beta<4$ the estimate $J(\epsilon)=O(\epsilon^\beta)$ for all small $\epsilon$ is equivalent to $a_N-h=O(N^{-\beta})$. One direction follows from the lower bound with $\epsilon=4/(N+1)$. For the converse the integrated kernel is at most $\min(8,(j\epsilon)^4/10)$ by $2(1-\cos t)^2\le t^4/2$. At $N=\lfloor1/\epsilon\rfloor$, summation by parts and the assumed tail estimate give $\sum_{j\le N}j^4w_j=O(N^{4-\beta})$. The remaining weights sum to $a_N-h$. Together these are the claimed upper bound.
