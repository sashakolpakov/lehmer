# How the determinant degree series grows at one fixed weight

Fix $\epsilon>0$. In each degree $d$ use the finite admissible list of monic irreducible reciprocal integer polynomials of even degree $d\ge8$, coefficient magnitudes at most $2^{d+1}$, with no root-of-unity ratio between distinct roots. Exclude cyclotomic polynomials. Let $\Delta_k(P)$ be the coefficient-shift Gram determinant of $P,XP,\ldots,X^{k-1}P$. Keep the polynomials with $\Delta_{d^2}\le(1+\epsilon)\Delta_{d^2-1}$. Write $h_d$ for the least $\log M(P)$ on the retained list, or $+\infty$ on an empty list. Consider the entire function

~~~math
 E(r)=1+\sum_{d\ge8}r^d\sum_{P\ {\rm retained\ at}\ d}
                                 \exp(-\Delta_{d^2-1}(P)).
~~~

This evaluates the existing weight polynomial $F_d(w)$ at $w=e^{-1}$. Put $h=\liminf_{d\to\infty}h_d$. With the reciprocal-square-root conventions at zero and infinity,

~~~math
 \limsup_{r\to+\infty}\frac{\log E(r)}{\log r\sqrt{\log\log r}}
                       =\frac{1}{\sqrt{2h}}.                              \tag{1}
~~~

In particular, a finite upper bound for this limsup at **one fixed margin** proves the uniform measure gap. A bound strictly below $1/\sqrt{\log(1+\epsilon)}$ proves that only finitely many degrees are retained at that margin. [Weight polynomials and determinant estimates](a-degree-recurrence-test-weighted-by-the-actual-gram-determinant.md) · [Single-index reduction for the full gap](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Coefficient bounds and an explicit last degree

Write $a_d=[r^d]E(r)$, $k=d^2-1$ and $H=\log M(P)$. For every retained $P$, the Gram lower bound and the Vandermonde upper bound give

~~~math
   2kH\le\log\Delta_k\le 2(k+d-1)H+d\log(k+d),\qquad
   2H\le\log(1+\epsilon).
~~~

At a nonempty degree the smallest determinant $m_d$ satisfies $-\log a_d=m_d+O(d^2)$ by the coefficient-box bound on the number of inputs. The integral minor bound gives $m_d\ge d^d$. Thus $E$ is entire and $\log(-\log a_d)=2d^2 h_d+O_\epsilon(d\log d)$. [Vandermonde estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For $0<b<a<2h$, eventually $a_d\le\exp(-e^{ad^2})$. Set $x=\log r$ and $t=\log x$. In the tail $d\ge\sqrt{t/b}$ one has $dx\le de^{bd^2}\le e^{ad^2}/2$ at large $t$, so that tail stays bounded. The lower degrees contribute at most $\exp(x\sqrt{t/b}+O(\log(2+t)))$. Conversely, for $a>2h$ there are arbitrarily large degrees with $a_d\ge\exp(-e^{ad^2})$. At $x=e^{ad^2}$ each yields $\log E(r)\ge(d-1)x$. These inequalities give (1), including $h=0$. Finite support gives $h=+\infty$ and a polynomial; any infinite retained list has $h\le\tfrac12\log(1+\epsilon)$.

Suppose $\log E(r)\le c\log r\sqrt{\log\log r}$ for all $r\ge R>e$, where $0<c<1/\sqrt{\log(1+\epsilon)}$. Set $U_d=(d^2+d)^d(1+\epsilon)^{d^2+d}$. On a retained degree, $m_d\le U_d$ and $\log E(\exp U_d)\ge(d-1)U_d$. Choose an integer $D\ge8$ with $U_D\ge\log R$ and

~~~math
 (1-1/D)^2>
    c^2\left[(1+1/D)\log(1+\epsilon)+3\log(2D)/D\right].                \tag{2}
~~~

Such a $D$ exists. The left side increases and the right side decreases beyond $D$. Since the bracket bounds $\log(U_d)/d^2$ at $d=D$ and likewise at every subsequent $d$, the assumed envelope excludes **every** $d\ge D$. Only degrees below $D$ need enumeration.

Unconditionally, Dobrowolski's bound in the coefficient estimate yields
$`\log E(r)=O_\epsilon(x\sqrt{t}\,(\log t/\log\log t)^{3/2})`$ as $t\to\infty$. Indeed beyond a sufficiently large constant times $\sqrt t(\log t/\log\log t)^{3/2}$, the increasing lower bound for $\log(-\log a_d)$ is at least $2t$ and grows faster than $\log d$; splitting the tail as above then gives the estimate. Removing the extra logarithmic factor remains open. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## A two-term asymptotic on an infinite family

Restrict the list to distinct noncyclotomic irreducible factors of the two families $`X^n A\pm A^*`$, $A=X^3-X-1$, $`A^*=1-X^2-X^3`$, $n\ge3$. Let $\rho>1$ be the real root of $A$ and $h_0=\log\rho$. If $1+\epsilon\le\rho^2$, the restricted series is a polynomial by the critical-threshold calculation. If $1+\epsilon>\rho^2$, it satisfies the full asymptotic

~~~math
 \log E(r)=x\left(\sqrt{\frac{t}{2h_0}}-
                       \frac{\log t}{8h_0}+O(1)\right).                  \tag{3}
~~~

For large $n$ there is a single Salem factor $P$. Its exterior root $\lambda$ satisfies $\log\lambda=h_0+O(c^{-n})$ for some $c>1$, by the simple root of $A$ and the equation at $\lambda$. Thus these factors eventually pass the Gram test. [Plastic-seed factorization and critical threshold](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md)

To check the possible degree gaps, put $`f=A^*/A`$. At a torsion root $\zeta$ we have $f(\zeta)=\pm\zeta^n$. At odd order, the Galois squaring automorphism gives $f(\zeta^2)=\pm f(\zeta)^2$. At twice odd order the same argument applies to $f(-X)$ at $-\zeta$. At order divisible by four, the automorphism $\zeta\mapsto-\zeta$ gives $f(-\zeta)=\pm f(\zeta)$. These six rational equations have only finitely many roots: the squaring identities would force a pole of modulus $\rho$ to generate an unbounded sequence of poles, and the pole set of $f$ is not invariant under negation. On the unit circle the root angles solve $n\theta-\arg f(e^{i\theta})\equiv 0$ or $\pi$ modulo $2\pi$ for the chosen sign. The derivative of the second term is bounded. Thus the circle roots are simple and separated by $\gg1/n$, the cyclotomic factor $C$ belongs to a fixed finite list, and $d=\deg P=n+O(1)$.

Put $N=d^2+d-1$. The determinant $\Delta_{d^2-1}$ equals the Gram determinant of the columns $(z^j)_{0\le j<N}$ over the roots $z$ of $P$, divided by $`|\mathop{\mathrm{disc}}P|`$. The squared column norms are $N$ at the $d-2$ circle roots, $\asymp\lambda^{2N}$ at $\lambda$ and $\asymp1$ at $\lambda^{-1}$. After normalization the off-diagonal correlations in each circle row sum to $O(d\log d/N)$ within the circle block by the geometric sum and separation. Each of the two other columns has cross-correlations $O(N^{-1/2})$ with each circle column; their mutual correlation is $O(N\lambda^{-N})$. Hence the normalized Gram matrix differs from the identity by $o(1)$ in operator norm.

At the circle roots the derivative of $`X^nA\pm A^*`$ has magnitude $\asymp n$ because $A$ has no circle root. At the two real roots the derivative magnitudes are $\asymp\lambda^n$ and $\asymp1$, using the equation and reciprocity. Removing $C$ from the derivative product over the roots of $P$ costs $`\log|\mathop{\mathrm{Res}}(P,C)|=O(\log n)`$: at each root of $C$, $P$ is the derivative of the host divided by $C'$, and $C$ ranges over a finite list of squarefree polynomials. Consequently $`\log|\mathop{\mathrm{disc}}P|=(d-2)\log n+O(d)`$, giving

~~~math
                 \log\Delta_{d^2-1}(P)=2h_0d^2+d\log d+O(d).
~~~

There are $O(1)$ inputs per degree since $n=d+O(1)$, and every sufficiently long fixed-length interval of degrees contains a factor. The real solution of $2h_0v^2+v\log v=t$ is $\sqrt{t/(2h_0)}-(\log t)/(8h_0)+O(1)$. Above $v$ by a sufficiently large constant the coefficient decay bounds the entire tail as in (1); below $v$ by a sufficiently large constant, choose an occupied degree within bounded distance. There $\Delta_{d^2-1}\le x$, giving $\log E(r)\ge (d-1)x$. This proves (3) and exhibits the scale of (1) on actual noncyclotomic inputs.
