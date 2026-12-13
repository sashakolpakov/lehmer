# A lower bound for one binary support satisfying Boyd's seven-term relation

Assign arbitrary signs independently to the seven terms of $1+X+(1+X+X^2)Y+(X+X^2)Y^2$, and let $P$ be the resulting polynomial. For a prime $p$ take $n=\lfloor\log_2 p\rfloor$ and let $S_n(x)$ be the binary subset sums of the first $n$ powers of $x$. Fix $0<\kappa<1/3$. On a set of primes of relative density one, all sufficiently large $p$ satisfy the following implication for every $x\in\mathbb F_p^\times$ of order greater than $(\log p)^2$, every assignment of signs, and all integers $1\le a\le b\le p^\kappa$:
```math
 \begin{split}
    P(x^a,x^b)=0 &\ \Longrightarrow\ |S_n(x)|>p^{1/350},
    \\ P(x^a,x^b)=0,\quad b\le2a &\ \Longrightarrow\ |S_n(x)|>p^{1/34}.
 \end{split}
```
For consecutive exponents one may use any fixed $\kappa<1/2$. Common divisors of $a,b$ are unrestricted. The test concerns a single ordinary multiplier even when the exponents in its relation are much larger than the measured word. The unsigned balanced family produces arbitrarily many components sharing one labeled collision partition near $\delta_B=0.3281860323\ldots$. These lower bounds exclude the same family, with any signs, from producing arbitrarily slow binary growth. [Construction near Boyd's exponent](how-many-components-one-collision-pattern-forces-below-boyds-exponent.md)

## A uniform bound for every nontorsion factor

Let $\alpha$ be any nontorsion root of $f=P(T^a,T^b)$. The extreme coefficients have absolute value one, so $\alpha$ is an algebraic unit. Write $d$ for its degree, $H=\log M(\alpha)$ and $R$ for its house, the largest modulus of a conjugate. We will use the previously derived capacity bounds
```math
 (1-3H)_+^2\le10d\sum_{\sigma}(\log^+|\sigma\alpha|)^2,\qquad
                    (6+10d\log R)H\ge1.                             \tag{1}
```
The general gap theorem for tempered polygons already gives a positive constant depending on the polygon polynomial. Here a binomial end of the specific seven-term pattern gives explicit constants uniform in every sign and slope. [Proof of the capacity inequalities](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Tempered polygons and factor degrees](../../solved-conjectures/research/lehmer-mahler-measure/factor-degrees-on-tempered-curves-and-dehn-filling-trace-fields.md)

For an exterior conjugate $z$ put $r=|z|$, $v=b/a$, $U=z^a$ and $V=z^b$. Group the seven signed terms by degree in $V$. With $s=|U|>1$, the leading coefficient has modulus at least $s(s-1)$, the linear coefficient has modulus at most $1+s+s^2$, and the constant has modulus at most $1+s$. Dividing the quadratic by its leading coefficient and by $V$ gives
```math
                  |V|\le\frac{s^2+2s+2}{s(s-1)}
                        \le1+\frac5{s-1}.
```
For $t=b\log r$ we have $s-1\ge t/v$. Hence $e^t\le1+5v/t$ and $t\le\log(1+5v)$, considering $t\ge1$ and $t<1$ separately. For $v\le200$ the degree bound $d\le2(a+b)\le4b$ and (1) give $H\ge 1/(6+40\log1001)>1/500$.

For $v\le2$ there is a stronger house bound. Let $w=r^{a+b}$ and $\gamma=a/(a+b)\in[1/3,1/2]$. Dividing by the top monomial in the original signed relation gives
```math
          1\le w^{-2}+w^{-1}+(1+w^{-1})(w^{-\gamma}+w^{\gamma-1}).
```
Convexity and symmetry about $1/2$ maximize the right-hand side at $\gamma=1/3$ in this interval. At $w=8$ that value is $\sum_{j=1}^{6}2^{-j}=63/64$. Hence $R^{a+b}<8$ and (1) yields $H>1/(6+20\log8)$.

For $v\ge200$, normalize the host by its leading monomial on the circle of radius $e^t$, $t>0$. Its top row is $B=1\pm e^{-at-ia\theta}$, and the five remaining signed terms together have modulus at most $5e^{-bt}$. This decomposition stays valid regardless of overlaps between the two rows. The mean of $\log|B|$ is zero. For $s_0=9/10$ one has $\log(1+z)\le z^{s_0}$ for $z\ge0$. For $z\le1$ use $\log(1+z)\le z$ and for $z\ge1$ use $\log(1+z)\le\sqrt z$. Also, for every $0\le\rho<1$,
```math
 \int_{-\pi}^{\pi}|1-\rho e^{i\theta}|^{-s_0}\,\frac{d\theta}{2\pi}
 \le\int_{-\pi}^{\pi}|\sin\theta|^{-s_0}\,\frac{d\theta}{2\pi}
 \le\frac1{1-s_0}.
```
The last bound follows from $\sin\theta\ge2\theta/\pi$ on $[0,\pi/2]$ and symmetry. Integer frequency $a\ne0$ and the choice of sign preserve the integral. By Jensen the sum $J_f(t)=\sum_{f(z)=0}(\log|z|-t)_+$, with multiplicity, is the circle mean of the normalized log modulus. Thus
```math
      J_f(t)\le C e^{-s_0bt},\qquad C=5^{s_0}/(1-s_0)<43.
```
For the irreducible factor of $\alpha$ its own sum is at most $\min(H,43e^{-s_0bt})$. Integrating twice this upper bound with respect to $t$ bounds the sum of the squared positive logarithms of its roots. Equation (1) then gives, when $0<H\le1/500$,
```math
       \frac{b}{d}(1-3H)^2
                  \le \frac{20}{s_0} H(1+\log(43/H)).
```
Here $b/d\ge100/201$. The left side is greater than $0.491$ while the right side is less than $0.488$, by monotonicity in $H$ on this interval. This contradiction proves $H>1/500$ for all the remaining ratios. [Radial Jensen argument for a binomial end](../../solved-conjectures/research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md#exponential-decay-of-the-radial-integral)

## Transfer to the original prime-field word

Take the density-one primes for exact lifting of all original binary partitions with support at most $p^{1/4}$ and order above $(\log p)^2$. On a dyad $Y<p\le2Y$ all the possible lifts come from a common list of $Y^{o(1)}$ nontorsion units of degree $O(\log Y)$ and bounded logarithmic Mahler measure. At each candidate $\alpha$ and every tested pair $a,b\le(2Y)^\kappa$, take the absolute norm of $P(\alpha^a,\alpha^b)$ if nonzero. Its logarithm is at most $d\log7+2(a+b)H(\alpha)=Y^{\kappa+o(1)}$. Discard the dyadic primes dividing those norms. There are at most $Y^{3\kappa+o(1)}$ discarded primes, summing over the pairs, the candidates and every assignment of signs. For consecutive exponents only $O(Y^\kappa)$ pairs occur and the count is $Y^{2\kappa+o(1)}$. Both bounds give the stated density-one conclusions. When $a<b$ and $2(a+b)<n$, the seven exponents are distinct and the relation equates two ordinary binary words in the original window, so exact partition lifting alone suffices.

At every surviving prime a tested modular relation at a slow input therefore lifts to the same signed relation in characteristic zero. The binary atom bound gives $|S_n(x)|\ge e^{n I(H)}$, with $I$ increasing and $I(H)\ge (1-e^{-2H})/2$. At $H=1/500$ this last lower bound exceeds $(\log2)/350$. At $H=1/(6+20\log8)$ it exceeds $(\log2)/34$. The strict margins absorb the floor in $n=\lfloor\log_2p\rfloor$. Inputs above $p^{1/4}$ already meet both lower bounds. A uniform exponent for arbitrary high-order multipliers would require treating inputs with no such signed relation. [Simultaneous partition lifting](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#recovering-all-partitions-below-the-square-root-scale) · [Subexponential bounded-measure catalogue](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md) · [Native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
