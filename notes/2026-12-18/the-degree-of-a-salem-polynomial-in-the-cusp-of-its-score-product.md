# The degree of a Salem polynomial in the cusp of its score product

Let $P$ be the minimal polynomial of a fixed Salem number $\lambda$ of degree $2r+2$, $r\ge1$. Write $P^{[m]}$ for the polynomial with the $`m`$th powers of the roots, retaining multiplicities, and use the sum of absolute coefficients for $\lVert\cdot\rVert_1$. At $X>0$ keep the odd indices
~~~math
 S_X(P)=\{m\ge1:m\text{ odd},\quad
 2^{2r+2}\lVert P^{[m]}\rVert_1\ge \exp(m(\ln\lambda+1/X))\}.
~~~
For a set $S$ of positive odd integers define
~~~math
 U_S(q)=q^{-1}\prod_{m\in S}(1-q^m)^{24},\qquad
 R_S(q)=\frac{(U_S(q)+16)^3U_S(q^2)^2}{U_S(q)(U_S(q^2)+256)^3}.
~~~
For the full odd set, $U_S=\Delta(z)/\Delta(2z)$ with $q=e^{2\pi iz}$ and the level-two modular equation gives $R_S=1$. [Level-two parametrization](https://arxiv.org/abs/math/0611041) · [Normalization and duplication identity](the-error-in-modular-duplication-at-two-fixed-nomes.md)

**Theorem.** Put
~~~math
 a=(2r+3)\ln2,\qquad c_r=\frac{2^{(r+1)/2}}{\pi^r r^{r/2}},\qquad
 K_r=12\,r!\,c_r\,a^{r+1}.
~~~
For fixed real $y$, take
~~~math
 W=\frac{aX}{\ln X-(r+1)\ln\ln X+y},\qquad q=e^{-1/W}.
~~~
Then as $X\to\infty$,
~~~math
                   R_{S_X(P)}(q)\longrightarrow\exp(-K_r e^{-y}).
                   \tag{1}
~~~
The convergence is locally uniform in $y$ for fixed $P$. The coefficient of $\ln\ln X$ in the location of the transition is half the degree of $P$. The constants in the equidistribution error may depend on $P$.

For the ordinary minimum $G_m=\min_Q 2^{\deg Q}\lVert Q^{[m]}\rVert_1$ over minimal polynomials of nontorsion algebraic units, use the degree-ten Lehmer number $\lambda_0$. Replace the score of $P$ in the definition of $S_X(P)$ by $G_m$ and call the result $S_X$. With $r=4$, $a=11\ln2$ and $`K_4=72\sqrt{2}\,a^5/\pi^4`$, the **unrestricted limit** is
~~~math
 \lim_{X\to\infty}R_{S_X}(e^{-1/W})=
 \begin{cases}
    \exp(-K_4e^{-y}),&\inf_Q\ln M(Q)=\ln\lambda_0,
    \\ 0,&\inf_Q\ln M(Q)<\ln\lambda_0 .
 \end{cases}                                                        \tag{2}
~~~
At $y=\ln K_4$ the two values are $1/e$ and zero. A positive limsup at this prescribed scale would prove sharp optimality. At any fixed positive threshold a positive limsup of its duplication ratio would already give a positive gap. The arithmetic lower bounds for the unrestricted scores remain open.

## The proportion of angles near the lowest score

Write the neutral pairs as $e^{\pm2\pi i\beta_j}$. For independent uniform angles $\theta_j$ modulo $2\pi$ put
~~~math
 Q_\theta(Z)=\prod_{j=1}^r(Z^2-2\cos\theta_j\,Z+1),\qquad
 B(\theta)=(2r+2)\ln2+\ln\lVert Q_\theta\rVert_1 .
~~~
The real-pair factor divided by $\lambda^m$ equals $-Z+O_P(\lambda^{-m})$ in coefficient norm. Thus the log score minus $m\ln\lambda$ equals $B(2\pi m\beta)+O_P(\lambda^{-m})$. The minimum of $B$ is $a$, attained precisely when $Q_\theta=Z^{2r}+1$. The two endpoint coefficients already contribute two, and the roots of $Z^{2r}+1$ give $r$ feasible pairs. We claim
~~~math
                \Pr(B\le a+t)=c_r t^r(1+O_r(t))\qquad(t\downarrow0).
                \tag{3}
~~~
Set $u_j=2\cos\theta_j$. At the minimum their unordered values are the distinct roots of $D(Y)=2T_r(Y/2)$, where $T_r(\cos w)=\cos(rw)$. From the coefficients of $\prod(Y-u_j)$ after the leading term to the first $r$ coefficients $b_1,\ldots,b_r$ after the leading term of $Q_\theta$, the transformation is triangular with diagonal one. Indeed substitute $Y=Z+Z^{-1}$ and multiply by $Z^r$. The absolute Jacobian from ordered roots to coefficients is the Vandermonde product.

At the roots $v_j=2\cos w_j$, $w_j=(2j-1)\pi/(2r)$, we have $\prod(4-v_j^2)=4$ by evaluating $D$ at $2$ and $-2$. Also $|D'(v_j)|=r/\sin w_j$ and $\prod_j\sin w_j=2^{1-r}$ by evaluating $Z^r+1$ at one using its roots $e^{2iw_j}$. Thus the squared Vandermonde is $2^{r-1}r^r$. Each $u_j$ has density $1/(\pi\sqrt{4-u^2})$. Including the $r!$ permutations gives coefficient density $r!/(2\pi^r\sqrt{2^{r-1}r^r})$ at zero. It is smooth nearby since the roots are simple and interior. The event in (3) is $2\sum_{j<r}|b_j|+|b_r|\le2(e^t-1)$. Its volume is $2^{r+1}(e^t-1)^r/r!$. Multiplying proves (3). [Degree-ten endpoint calculation](the-two-edges-of-the-benchmark-transition-in-prime-eisenstein-coefficients.md#computing-the-endpoint-volumes)

## Averaging the omitted Euler factors on the odd progression

Write $v=X/W$ and let $I_X$ sum $e^{-m/W}$ over omitted odd indices. At the scale of (1),
~~~math
        I_X\sim \frac W2\int e^{-vB(\theta)}\,d\mu(\theta)
              \sim\frac{W e^{-av}}{2v^r}\,r! c_r ,
              \tag{4}
~~~
where $\mu$ is Haar probability on the angle torus. The first equivalence requires accuracy for sets shrinking with $X$.

No nonzero integer combination of the $\beta_j$ is rational. Indeed, if a product of the chosen neutral roots is torsion, send any one chosen root to $\lambda$ by a field automorphism of the splitting field. Its inverse goes to $\lambda^{-1}$ and all other chosen roots retain modulus one. Taking absolute values makes the chosen exponent zero. Linear forms in logarithms for these fixed algebraic roots and $-1$ give $\lVert2k\cdot\beta\rVert_{\mathbb R/\mathbb Z}\gg_P(1+|k|_\infty)^{-C_P}$ for all nonzero $k\in\mathbb Z^r$. Summing the geometric progressions in the Erdős–Turán–Koksma inequality, with a sufficiently small power of the interval length as frequency cutoff, gives box count error $O_P(L^{1-\sigma})$ for some $0<\sigma<1$ on every block of $L$ consecutive odd indices, uniformly in its starting point and the box. [Linear forms in logarithms, Theorem 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)

For a box $C$ and real $b$ in a fixed neighborhood of the range of $B$, partial summation from $bX$ gives
~~~math
 \sum_{m\ {\rm odd},\,m\ge bX} e^{-m/W}\mathbf1_C(2\pi m\beta)
       = e^{-bv}\left(\tfrac W2\mu(C)+O_P(W^{1-\sigma})\right).
~~~
Rounding to the first odd site costs $O(e^{-bv})$. Partition the torus into boxes of side comparable to $(\ln X)^{-2}$. On each, the Lipschitz function $B$ varies by $O_P((\ln X)^{-2})$. Every omitted site satisfies $m>(2r+2)X\ln2$, by the lower score bound $2^{2r+2}\lambda^m$. Thus in bracketing each box's cutoff by the minimum and maximum of $B$ on it we can allow an exponentially small tolerance for the real-pair error. On this mesh the two weights $e^{-bv}$ differ by a factor $1+o(1)$ since $v=O(\ln X)$. The total counting error is $O_P((\ln X)^{2r} e^{-av}W^{1-\sigma})$, which is $o(We^{-av}v^{-r})$. Integrating (3) against $`v e^{-vt}\,dt`$ gives $\int e^{-v(B-a)}d\mu\sim c_r r!v^{-r}$. These estimates prove both equivalences in (4).

At the stated $W$, equation (4) gives $I_X\to c_r r!a^{r+1}e^{-y}/2$. All omitted weights tend uniformly to zero. Against the full odd product $U_0$ we therefore have $\delta(q)=\ln(U_{S_X(P)}(q)/U_0(q))=24 I_X+o(1)$ and $\delta(q^2)=o(1)$. Both products at $q$ tend to zero since the first index survives. For $g(u)=(u+16)^3/u$, the derivative of $\ln g$ with respect to $\ln u$ tends to $-1$ as $u\downarrow0$. The corresponding derivative for $(u+256)^3/u^2$ is bounded. Subtracting the full duplication identity thus gives $\ln R_{S_X(P)}=-24 I_X+o(1)$ and proves (1).

For (2), if the benchmark attains the infimum then its score equals the unrestricted score at all sufficiently large widths by the low-degree comparison. Each of the remaining finitely many widths survives for large $X$ by $G_m\ge2\lambda_0^m$. Its selector consequently agrees with the benchmark's. If a unit of smaller measure exists, its upper score bound $4^{\deg Q}M(Q)^m$ omits every sufficiently large $m$ uniformly in $X$. The bounded set of possible retained indices stabilizes by monotonicity in $X$. It contains one for large $X$. For a fixed finite selector of size $k\ge1$, factorization gives $R_S(q)\asymp_S(1-q)^{24k}$ as $q\uparrow1$. [Unrestricted benchmark comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Finite-selector cusp order](the-error-in-modular-duplication-at-two-fixed-nomes.md#a-uniform-tolerance-near-the-other-cusp)

## A single coefficient of the partition generating function

Let $p_S(N)=[q^N]\prod_{m\in S}(1-q^m)^{-1}$, and let $p_{\rm odd}(N)$ use every odd part. At $N$ equal to the nearest integer to $\pi^2W^2/12$,
~~~math
             \frac{p_{S_X(P)}(N)}{p_{\rm odd}(N)}
                     \longrightarrow \exp(-K_r e^{-y}/24).
~~~
Indeed the uniform odd-part coefficient theorem approximates this probability, with absolute error $o(1)$, by the product of $1-\exp(-\pi m/\sqrt{12N})$ over omitted odd $m$. Rounding $N$ changes the corresponding $W$ by $O(1/W)$ and the parameter $y$ by $o(1)$. The log product tends to $-\lim I_X$ by (4). For the unrestricted degree-ten comparison the coefficient ratio has this same limit under optimality and tends to zero on the smaller-measure branch, by stabilization and the same coefficient theorem. Taking $y=\ln(K_4/24)$ makes these two coefficient limits $1/e$ and zero. [Uniform estimate for the probability that a partition uses only selected parts](../2026-12-16/partition-coefficients-at-the-first-drop-of-the-score.md#a-coefficient-and-a-real-evaluation)

Let $N_{1/2}(X)$ be the **first partition size** for which at most half the odd partitions use only the parts in $S_X(P)$. Then
~~~math
 \frac{a\pi X}{\sqrt{12N_{1/2}(X)}}
    =\ln X-(r+1)\ln\ln X+\ln\!\left(\frac{K_r}{24\ln2}\right)+o(1).
    \tag{5}
~~~
Indeed all odd parts through $(2r+2)X\ln2$ survive, so the first such partition size tends to infinity. At fixed $X$ the product approximating the coefficient ratio decreases as $N$ increases. For any fixed $\epsilon>0$, evaluate it at the two prescribed values $y=\ln(K_r/(24\ln2))\pm\epsilon$. The larger $y$ gives a limiting probability strictly above one half and bounds the product below for all smaller partition sizes. The other gives a limiting probability strictly below one half. The uniform absolute coefficient error tends to zero over all $N$ at or beyond the guaranteed prefix. Hence the two values bracket the first crossing, even if adjacent coefficient ratios are unordered. Let $\epsilon$ decrease to zero to obtain (5). Existence for each sufficiently large fixed $X$ also follows since the allowed set is finite while the number of odd partitions grows exponentially in $\sqrt N$.

For the unrestricted minimum at the degree-ten threshold, (5) holds under benchmark optimality. If a smaller unit exists then $N_{1/2}(X)$ is eventually a fixed integer because the entire selector stabilizes. This partition crossing and the first width where a polynomial beats the benchmark are different observables.
