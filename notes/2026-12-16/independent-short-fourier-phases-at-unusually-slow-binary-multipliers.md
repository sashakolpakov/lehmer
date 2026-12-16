# Independent short Fourier phases at unusually slow binary multipliers

Let $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$ have order at least $n$, and $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Write $g=(\ln Y_n(x))/n$. For a positive integer stride $s$ and $b\ge2$ put

~~~math
 A_{p,x}(b,s)=\frac1p\#\left\{\xi\in\mathbb F_p:
 \left|\sum_{j=0}^{b-1}\exp(2\pi i\xi x^{sj}/p)\right|\ge b-1\right\}.
~~~

Let $J_b$ be the probability of the same event for $b$ independent uniform phases. Put $F(t)=(\ln t/\ln\ln t)^3$ for large $t$, and let $\mathcal D=\liminf_{\deg\beta\to\infty}F(\deg\beta)\ln M(\beta)$ over nontorsion algebraic units. One has $\mathcal D\ge9/4$, with infinity allowed. [Louboutin's bound in Voutier's account](https://arxiv.org/pdf/1211.3110#page=2)

**At every prime, unusually slow growth of the full subset sums forces the independent near-maximum frequency law on short progressions.** Fix $0<D<\mathcal D$ and $0<\eta<1$. As $b\to\infty$, uniformly whenever $g F(b)\le D$ and $(b-1)s\le(1-\eta)\ln(p)/g$, one has

~~~math
 A_{p,x}(b,s)=J_b\big(1+O(1/b)\big),\qquad
 J_b\sim e^{1/4}\sqrt b\left(\frac{e}{\pi b}\right)^{b/2}.             \tag{1}
~~~

The comparison with $J_b$ holds even after multiplying the $b$ summands by arbitrary specified unit complex numbers, chosen separately for each input. An arbitrary starting exponent is also allowed by rescaling $\xi$. The relative error in comparison with $J_b$ has an absolute constant once the asymptotic hypotheses have taken effect. Along these inputs even polynomially large digit alphabets on the $b$ sites have no collisions. The independent-phase asymptotic is for the complex modulus with a free common direction. [Independent comparison and radial density](../2026-12-15/the-two-sided-near-maximal-frequency-count-at-every-prime.md#localizing-the-independent-distribution)

At the prescribed width $a=\lfloor\log_2 n\rfloor$ and stride one this gives a direct dichotomy. On every sequence with $p\to\infty$ on which $A_{p,x}(a,1)/J_a$ stays a fixed positive distance from one,

~~~math
                  \liminf F(a)\frac{\ln Y_n(x)}n\ \ge\ \mathcal D.       \tag{2}
~~~

In particular a joint obstruction to the two exponential bounds, with $g\to0$ and $-\ln A_{p,x}(a,1)=o(a)$, must satisfy (2). The logarithms in $F$ are evaluated at $a$, which is of order $\ln\ln p$, rather than the full width $n$. The coefficient in (2) is sharp if $\mathcal D$ is finite. The proof below realizes it with the ordinary stride and the prescribed $a$, including the subexponential near-maximum condition.

## Exact agreement of low Fourier modes

The all-prime inverse for ordinary binary support gives a monic irreducible unit polynomial marking $x$. A nontorsion complex root $\alpha$ has log measure $H\le(1+o(1))g$ and degree $d\ll ng/\ln(1/g)$ as $g\to0$. The hypothesis $gF(b)\le D$ implies $g\to0$ and $g\ln b=o(1)$. [All-prime inverse and simultaneous degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Take a nonzero $W\in\mathbb Z[T]$ of degree below $b$ with coefficients of magnitude at most $b^6$. If $W(x^s)=0$ and $W(\alpha^s)\ne0$, then $p$ divides the nonzero norm of $W(\alpha^s)$. Its log absolute value is at most

~~~math
       d\ln(b^7)+(b-1)sH\le o(\ln p)+(1-\eta)(1+o(1))\ln p<\ln p.
~~~

This is impossible. If $W(\alpha^s)=0$, the field $K=\mathbb Q(\alpha^s)$ has degree below $b$. The relative norm $\beta=N_{\mathbb Q(\alpha)/K}(\alpha)$ is a nontorsion algebraic unit, since $\beta^s=(\alpha^s)^{[\mathbb Q(\alpha):K]}$. Also $\ln M(\beta)\le H$ by bounding the product at each infinite place of $K$ by the product of the maxima at its extensions. Counting all embeddings of $K$ can only increase the log measure obtained using the distinct embeddings of $\mathbb Q(\beta)$. Since $H\to0$, the degree of $\beta$ would tend to infinity by bounded-degree finiteness. Eventual monotonicity of $F$ would give

~~~math
 \mathcal D\le\liminf F(\deg\beta)\ln M(\beta)
            \le\limsup F(b)(1+o(1))g\le D .
~~~

Thus there is no such nonzero $W$ at $x^s$. Equivalently, the uniform measure of the points $\xi(1,x^s,\ldots,x^{(b-1)s})/p$ on the $b$-torus has the same Fourier coefficients as Haar measure on the whole frequency box $[-b^6,b^6]^b$. In particular all subset sums on the progression stay distinct with digits $0,\ldots,\lfloor b^6\rfloor$.

## Keeping the relative error at a rare boundary event

Set $L=b^5$ and perturb each coordinate independently by circular noise with probability density proportional to $|\sum_{j=0}^{L-1}e^{2\pi ijt}|^{2b}$. Its Fourier bandwidth is $b(L-1)<b^6$. Hence the perturbed vector has exactly product Haar law, including after any fixed translation in the torus corresponding to the specified phases. The probability that any coordinate changes by more than $b^{-3}$ turns is at most $\exp(-4b\ln b+O(b))$. Indeed on $|t|\le1/(4L)$ the unpowered modulus is at least $2L/\pi$ by the sine formula, while outside $\|t\|<b^{-3}$ it is at most $b^3/2$. Integrating, dividing by the lower bound for the normalization, and taking the union over the coordinates gives the estimate. This error is $o(J_b/b)$.

On the complementary event the modulus of the sum changes by at most $2\pi/b^2$. The independent radial distribution at deficits $1\pm2\pi/b^2$ differs from its value $J_b$ by $O(J_b/b)$. In fact its density at a deficit $v$ in $[1/2,3/2]$ is at most $CbJ_b v^{(b-3)/2}$, which is $O(bJ_b)$ on this short interval. Sandwiching the original event between the two perturbed events proves (1). In (2) any subsequence with $F(a)g\le D<\mathcal D$ satisfies the span condition for all sufficiently large primes, which gives the asserted contradiction. [Radial density estimate](../2026-12-15/the-two-sided-near-maximal-frequency-count-at-every-prime.md#localizing-the-independent-distribution)

## Realizing the constant at the prescribed Fourier width

Suppose $\mathcal D$ is finite and choose units $\alpha$ with $d=\deg\alpha\to\infty$, $H=\ln M(\alpha)$ and $F(d)H\to\mathcal D$. Put $b=\lceil d(\ln d)^5\rceil$, $n=2^b$. There is a prime $2^{n-1}<p<2^n$ with a reduction root $x$ of order at least $n$. To apply the effective degree-one prime estimate, take an auxiliary prime in $[(7/8)2^n,2^n]$ and use its interval with relative parameter $1/8$ and totient cutoff twice its logarithm. The field parameter $O(1+d\ln(2d)+dH)$ is $o(n)$. The chosen interval stays inside the required dyad, and the totient cutoff implies the order condition. Thus the actual Fourier width $a$ is exactly $b$. Counting native binary endpoints in conjugate boxes bounds $\ln Y_n(x)\le nH+d\ln(6n)$. In particular $\limsup F(b)g\le\mathcal D$. [Degree-one primes in an interval](../../research/lehmer-mahler-measure/a-nearby-smaller-eligible-prime-field-for-a-marked-unit.md#counting-degree-one-primes-in-the-interval) · [Embedding box bound](counting-slow-multipliers-without-sparse-returns-across-all-subfull-orders.md#a-signed-return-at-a-bounded-stable-degree)

To see that these marks genuinely depart from the independent law, write $v_j$ for the coefficient vector of $\alpha^j$ in its power basis and $V=(v_0,\ldots,v_{b-1})$. The ellipsoid $\|V^{\mathsf T}t\|_2\le1/(4\pi)$ embeds into the $d$-torus because the first $d$ columns are the identity. Averaging its translates, one contains at least $p$ times its volume in points $\xi(1,x,\ldots,x^{d-1})/p$. Subtract any one of these points from all of them. The resulting frequencies have phase vectors represented by $V^{\mathsf T}(t-t')$ of norm at most $1/(2\pi)$. The real-part deficit of their sum is at most $2\pi^2\|V^{\mathsf T}(t-t')\|_2^2\le1/2$. They all count in $A_{p,x}(b,1)$. Hadamard's inequality for the rows of the conjugate power matrix and $|\operatorname{disc}(\alpha)|\ge1$ give $\sqrt{\det VV^{\mathsf T}}\le b^{d/2}e^{(b-1)H}$. The $d$-dimensional unit ball contains the cube of side $2/\sqrt d$. The ellipsoid volume therefore gives

~~~math
       -\ln A_{p,x}(b,1)\le (b-1)H+(d/2)\ln(bd)+O(d)=o(b).
~~~

Compared with $-\ln J_b\sim(b/2)\ln b$, this forces $A_{p,x}(b,1)/J_b\to\infty$. Applying (2) proves $F(a)g\to\mathcal D$ on the constructed sequence. The lower bound in (2) still decays after dividing by $F(a)$. A fixed positive lower bound for $g$ or a uniform exponential upper bound on the exceptional frequencies across all eligible multipliers remains open. [Gram determinant estimate](../2026-12-15/the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#real-phases-and-the-volume-of-an-ellipsoid)

## A sharper bound when the observed Fourier count is subexponential in loss

For the ordinary untwisted stride-one count write $E=-\ln A_{p,x}(a,1)$ and suppose $E=o(a)$ along a sequence of eligible primes tending to infinity. Let $h_t$ be the Shannon entropy in nats of the sum of the first $t$ powers with independent fair binary digits. Then

~~~math
 T=\frac{2E}{\ln a}\longrightarrow\infty,\qquad
 \liminf F(T)\min\left\{h_{n+1}-h_n,\frac Ea\right\}
        \ge\mathcal D.                                                  \tag{3}
~~~

The one-bit increment is at most $h_n/n\le(\ln Y_n)/n$, since the increments decrease by data processing. In particular $E=O(\ln a)$ is impossible on such a sequence. The examples constructed above attain the constant in (3) on both entries separately when $\mathcal D<\infty$.

Put $m=a-1$. At a counted frequency let $z_j=e^{2\pi i\xi x^j/p}$ and take the unit vector $w$ in the direction of their sum. Then $\sum_j|z_j-w|^2\le2$. Each adjacent pair has $|z_j+z_{j+1}|\ge1$, since the other $a-2$ terms have total modulus at most $a-2$. For $q_j=|z_j+z_{j+1}|^2/4\ge1/4$ we have $\sum_j(1-q_j)=\sum_j|z_j-z_{j+1}|^2/4\le2$ by the squared triangle inequality about $w$. Since $-\ln q\le2(1-q)$ on $[1/4,1]$, $\prod_j q_j\ge e^{-4}$. The substitution $\xi\mapsto(x-1)\xi$ and character orthogonality identify the mean of this product over all frequencies with the collision probability of the fair $m$-bit word. That probability is therefore at least $e^{-E-4}$.

This exceeds $2^{-m}$ eventually, so there is a nonzero signed return on these sites. After trimming it, choose a monic irreducible unit factor $P$ with root $x\bmod p$. Its degree $d<m$ and log measure $H\le\tfrac12\ln m$ follow from Parseval and Jensen. It is nontorsion: a marked cyclotomic factor has degree at least $\varphi(\operatorname{ord}_p x)\ge\sqrt{n/2}>m$. Let $\gamma$ be a complex root of $P$. Every signed return on the first $m$ sites lifts to $\gamma$, since otherwise $p$ divides a nonzero norm with log absolute value at most $d\ln m+(m-1)H=O(a\ln a)<\ln p$. Every native return reduces. Thus the native collision probability is the same. It is bounded above by the largest native atom, which is at most $e^{-m I(H)}$ for an increasing $I$ positive away from zero, with $I(H)/H\to1$ at zero. Hence $m I(H)\le E+4$, so $H\to0$ and $d\to\infty$ by bounded-degree finiteness. [Native peak-entropy bound at small measure](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

No nonzero integer polynomial of degree less than $d$ and coefficient magnitudes at most $a$ can vanish at $x$: it cannot vanish at $\gamma$, and its log norm is at most $d\ln(ad)+(d-1)H=O(a\ln a)<\ln p$. Thus the block projection estimate on the first $d$ powers applies and gives $e^{-E}\le(8/3)(8\pi e/m)^{d/2}$. It follows that $T\to\infty$, $d\le(1+o(1))T$, and $\liminf F(T)H\ge\mathcal D$. Also $E\to\infty$, so $m I(H)\le E+4$ gives $E/a\ge(1-o(1))H$. [Block projection under the short-relation hypothesis](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#reading-a-block-of-d-coordinates)

The exact transfer now reaches all the way through width $n+1$: a signed difference of degree at most $n$ nonzero at $\gamma$ has log absolute norm at most $d\ln(n+1)+nH=o(\ln p)$, since $d<a=O(\ln n)$ and $H\to0$. Therefore $h_{n+1}-h_n$ at $x$ equals that same increment at $\gamma$. At the native unit the increments decrease to the Shannon entropy rate, which is at least $I(H)$ by the peak bound at every width. This proves (3), including divergence when $\mathcal D=+\infty$. [Entropy increments and exact transfer](one-bit-growth-in-terms-of-the-measured-curvature-of-ordinary-subset-sums.md#a-finite-bound-at-an-earlier-width)

On the realizing sequence, the ellipsoid estimate gives $E/b\le H+O(d\ln b/b)$ using the original realizing unit. After multiplication by $F(b)$ this error tends to zero. The one-bit gain is at most $(\ln Y_n)/n$, already bounded above there. Since $T\le b$ eventually, these two upper bounds and (3) give convergence to $\mathcal D$ for each normalized entry separately.

The near-maximum inverse (B2) from the supplied 14 December manuscript gives another route to the marked factor: it applies at $a\ge512$, $\operatorname{ord}_p(x)\ge n$, $0<c\le\ln(6/5)$ and the strict inequality $A_{p,x}(a,1)>e^{-ca}$. The choice $c=(E+1)/a$ meets these hypotheses eventually. The argument above obtains the factor and the required asymptotic height estimate directly from an ordinary binary collision. [Statement of (B2)](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)
