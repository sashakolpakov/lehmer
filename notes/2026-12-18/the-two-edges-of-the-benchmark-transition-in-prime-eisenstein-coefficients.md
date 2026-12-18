# The two edges of the benchmark transition in prime Eisenstein coefficients

Let $P_0$ be the degree-ten Salem polynomial of measure $\tau=1.1762808\ldots$. For each monic minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ have the powered roots with multiplicity, and let $L$ sum absolute coefficients. Put $G_m=\min_P 2^{\deg P}L(P^{[m]})$ and $h=\inf_P\ln M(P)$. For a real scale $X$ keep the odd $m$ for which

~~~math
                 G_m\ge \exp(m(\ln\tau+1/X)).
~~~

At a retained odd prime $\ell$, the Lambert series $\sum_{m\ {\rm kept}}m q^m/(1-q^m)$ has the full level-two Eisenstein coefficient $1+\ell$. At an omitted odd prime its coefficient is one. These statements apply for sufficiently large $X$, since $m=1$ is retained. Write $P_X$ for the first omitted odd prime and $Q_X$ for the last retained odd prime. Both exist for large $X$ by testing $P_0$ at large widths and the low-width scores. The threshold approaches the benchmark from above, so omissions occur even when the benchmark is optimal. [Threshold and normalization](the-first-prime-hecke-coefficient-after-a-drop-in-the-ordinary-scores.md)

Put $a=11\ln2$ and $b=18\ln2$. For some fixed $\eta>0$, the unrestricted coefficients at every sufficiently large $X$ satisfy

~~~math
                    P_X\le aX+O(X^{1-\eta}),\qquad Q_X\le bX+o(1).
\tag{1}
~~~

If $h=\ln\tau$, both edges are attained to power-saving accuracy: $P_X\ge aX-o(1)$ and $Q_X\ge bX-O(X^{1-\eta})$. If $h<\ln\tau$, both indices stay bounded as $X\to\infty$. The exponent depends only on $P_0$.

## The whole transition and its endpoint exponents

For independent uniform angles $\theta_j$ modulo $2\pi$ put

~~~math
 B=10\ln2+\ln L\left(\prod_{j=1}^4(Z^2-2Z\cos\theta_j+1)\right).
~~~

Under benchmark optimality, in each fixed interval $[uX,vX]$ with $0<u<v$ the fraction of primes whose coefficient is $1+\ell$ converges to

~~~math
                    \frac1{v-u}\int_u^v \Pr(B\ge t)\,dt .
\tag{2}
~~~

When $h<\ln\tau$ this fraction is eventually zero. For the scores of $P_0$ itself, (2) always holds. Its endpoint probabilities as $t\downarrow0$ are

~~~math
    \Pr(B\le a+t)\sim\frac{t^4}{2\sqrt2\,\pi^4},
    \qquad \Pr(B\ge b-t)\sim\frac{t^2}{\pi^2}.
\tag{3}
~~~

Consequently, in the band from $aX$ to $(a+t)X$, the benchmark omission fraction, first taking $X\to\infty$ and then $t\downarrow0$, is asymptotic to $`t^4/(10\sqrt2\,\pi^4)`$. From $(b-t)X$ to $bX$ its surviving fraction is asymptotic to $t^2/(3\pi^2)$.

Let $z_j=e^{2\pi i\beta_j}$ be one neutral conjugate from each inverse pair of $P_0$. If a product of powers of the $z_j$ is torsion, send any chosen conjugate to $\tau$ by a Galois automorphism. Its inverse goes to $\tau^{-1}$ and the other chosen conjugates keep modulus one. Taking absolute values makes the chosen exponent zero. Thus $\ell\beta$ is equidistributed on the four-torus along primes by Vinogradov's theorem and Weyl's criterion. On $[uX,vX]$ the joint law of $(\ell/X,\ell\beta)$ tends to uniform product measure by applying equidistribution on each fixed proportional subinterval. [Prime equidistribution and the benchmark angles](../2026-12-17/the-exact-distance-of-a-hecke-translate-of-the-odd-score-series-from-level-four.md#the-two-outcomes-along-primes)

After division by $\tau^m$ the real-pair factor of $P_0^{[m]}$ equals $-Z+O(\tau^{-m})$ in coefficient norm. The remaining factor has length at most $2^8$. Multiplication by $Z$ preserves length. Thus the logarithm of the normalized benchmark score is $B(2\pi m\beta)+O(\tau^{-m})$. The boundary $t=B(\theta)$ has joint measure zero by integration in $t$. This proves (2) for $P_0$. Under benchmark optimality the low-degree comparison gives its score at every sufficiently large ordinary width. If $h<\ln\tau$, a single $P$ with measure below $\tau$ has score at most $4^{\deg P}M(P)^m<\tau^m$ from some width onward, independently of $X$. [Unrestricted comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## Computing the endpoint volumes

Write $y_j=2\cos\theta_j$ and label the first four coefficients after the leading term in the neutral reciprocal polynomial by $c_1,c_2,c_3,c_4$. Its length is $2+2|c_1|+2|c_2|+2|c_3|+|c_4|$. The minimum requires $Z^8+1$, so the four unordered traces are the distinct roots of $R(Y)=Y^4-4Y^2+2$. The map from the coefficients of $\prod_j(Y-y_j)$ to $c_1,\ldots,c_4$ is triangular with diagonal one by the substitution $Y=Z+Z^{-1}$ and multiplication by $Z^4$. The absolute root-to-coefficient Jacobian is $\prod_{i<j}|y_i-y_j|$.

Each trace has density $1/(\pi\sqrt{4-y^2})$. At the minimum $\prod_j(4-y_j^2)=R(2)R(-2)=4$. The squared Vandermonde is $`\mathop{\mathrm{disc}}R=2^{11}`$ by taking the product of $R'(y_j)=4y_j(y_j^2-2)$. Including the $4!$ permutations gives continuous density $`3/(8\sqrt2\,\pi^4)`$ at $c=0$. The polytope $2\sum_{j=1}^3|c_j|+|c_4|\le s$ has volume $s^4/12$. Take $s=2(e^t-1)$ for the lower endpoint of (3).

The length is at most $\prod_j(2+|y_j|)\le2^8$. Equality requires every $y_j=\pm2$ with the same sign since mixed signs cancel in the coefficient of $Z^7$. Near all-positive traces the length equals $\prod_j(2+y_j)$ by alternation of coefficients. Thus $`b-B=\sum_j\theta_j^2/4+O(\|\theta\|^4)`$ near the origin in radians. Around the all-negative point use coordinates centered at that point. The four-ball of radius $2\sqrt t$ has volume $8\pi^2 t^2$. The two neighborhoods with Haar normalization $(2\pi)^{-4}$ give the upper endpoint of (3).

## Reaching the two edges at prime indices

There is a constant $C\ge2$ such that $`\|k\cdot\beta\|_{\mathbb R/\mathbb Z}\gg(1+|k|_\infty)^{-C}`$ for every nonzero integer four-vector $k$. Apply the linear forms in logarithms theorem to the fixed $z_j$ and $-1$, choosing the nearest multiple of $2\pi i$ and using independence modulo torsion. [Baker–Wüstholz bound, Theorem 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)

For $0<|k|_\infty\le X^{1/(8C)}$, use Dirichlet approximation to $k\cdot\beta$ by a reduced $r/q$ with denominator cutoff $\lfloor\sqrt X\rfloor$. The lower bound at $qk$ gives $q\gg X^{1/(2C)}/|k|_\infty$, hence $X^{1/(4C)}\le q\le\sqrt X$ for large $X$. Vaughan's estimate gives $O(X^{1-\sigma})$ for the von Mangoldt sum at this frequency up to any endpoint comparable to $X$, with some fixed $\sigma>0$. Removing prime powers costs $O(\sqrt X\ln^2 X)$. [Vaughan's exponential sum estimate](https://encyclopediaofmath.org/wiki/Vaughan_identity)

Choose $\eta>0$ smaller than $1/4$, $1/(40C)$, and $\sigma/6$. On intervals of length $X^{1-\eta}$ starting at either edge plus $O(X^{1-\eta})$, the short interval prime number theorem gives total prime log weight asymptotic to the interval length. Apply the Erdős–Turán–Koksma inequality to the log-weighted probability on primes with cutoff $\lfloor X^{1/(8C)}\rfloor$. The box discrepancy is $O(X^{-1/(8C)}+X^{-\sigma+\eta}\ln^4 X)=o(X^{-4\eta})$ by subtracting the two prefix estimates. Every box of side a fixed positive multiple of $X^{-\eta}$ therefore contains a prime phase on each such interval for sufficiently large $X$. [Short interval prime number theorem](https://math.mit.edu/~drew/MITNT/KaisaMatomakiSlides.pdf#page=11)

The function $B$ is Lipschitz because the coefficient vector is smooth on the torus and its length is at least two. A box of side $cX^{-\eta}$ about a minimizer has $B<a+X^{-\eta}$ for sufficiently small fixed $c>0$. Use the interval from $(a+2X^{-\eta})X$ to $(a+3X^{-\eta})X$. A prime in the box is omitted by $P_0$ and hence by $G_m$. Likewise a box at a maximizer in the interval from $(b-3X^{-\eta})X$ to $(b-2X^{-\eta})X$ gives a retained benchmark prime. The normalized log score for $P_0$ is always between $a-O(\tau^{-m})$ and $b+O(\tau^{-m})$. This excludes any retained prime above $bX+o(1)$. Under benchmark optimality, split the lower-edge comparison at $aX/2$: at widths above this midpoint the resulting location error is $O(X\tau^{-aX/2})$, and all sufficiently large widths below it survive. Every fixed initial width survives for large $X$ in that case since $G_m\ge4\tau^m$. These facts prove (1) and both reverse bounds under benchmark optimality.
