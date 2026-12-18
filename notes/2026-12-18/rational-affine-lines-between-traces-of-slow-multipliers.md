# Rational affine lines between traces of slow multipliers

Put $n=\lceil\log_2p\rceil$ for a prime $p$. For $z\in\mathbb F_p^\times$ write $t_z=z+z^{-1}$ and let $Y(z)$ be the number of sums of subsets of the first $n$ powers $1,z,\ldots,z^{n-1}$. Call $z$ slow if its order is at least $n$ and $Y(z)\le\exp(n/55)$.

Fix a dyad $X<p\le 2X$ and $1\le D\le X$. Outside at most $D X^{o(1)}$ primes, the traces of two slow marks satisfy none of the primitive integer equations

```math
       A t_x+B t_y=C\pmod p,\qquad AB\ne0,\qquad
       |AB|\max(1,|C|)\le D,
       \tag{1}
```

apart from the two lines $t_y=t_x$ and $t_y=-t_x$. Here primitive means $\gcd(A,B,C)=1$, and the $o(1)$ is uniform in $D$. Thus one incidence on any other such line forces $\max(Y(x),Y(y))>\exp(n/55)$ if both orders are at least $n$. With $D=X^\delta$ for fixed $0\le\delta<1$, the exceptional count is $X^{\delta+o(1)}$. The equations may be selected after choosing the prime and the marks.

There is also an every-prime conclusion. Suppose each mark admits two different binary words of width $m_x,m_y\le n$, respectively, with equal value and at most 256 differing bits. If $m_xm_y\ln(7D)\le4\ln p$, the same growth conclusion for an incidence holds at every sufficiently large prime. Both estimates concern the original ordinary words.

## Integer points on an affine line in a trace field

Let $\alpha$ be a reciprocal nontorsion algebraic unit, $t=\alpha+\alpha^{-1}$, $K=\mathbb Q(t)$, $e=[K:\mathbb Q]$, and $H=\ln M(\alpha)$. Write $`g(z)=\ln\max\{|w|:w+w^{-1}=z\}`$. The conjugates of $\alpha$ above each conjugate $t_i$ of $t$ are an inverse pair, so $\deg\alpha=2e$ and $\sum_i g(t_i)=H$.

For a real interval $J=[a,b]$ of positive length, define $g_J(z)$ by

```math
              \cosh g_J(z)=\frac{|z-a|+|z-b|}{b-a},\qquad g_J(z)\ge0 .
```

Then $g=g_{[-2,2]}$. For any degree-$`k`$ polynomial $F$,

```math
        |F(z)|\le \max_{u\in J}|F(u)|\,e^{k g_J(z)}.                    \tag{2}
```

Indeed put $z=(a+b)/2+(b-a)(w+w^{-1})/4$ with $|w|\ge1$. The ellipse formula gives $\ln|w|=g_J(z)$. Apply the maximum modulus principle on the exterior disk, including infinity, to $w^{-k}F(z)$.

**If $M(\alpha)<4/3$, then**

```math
             \mathcal O_K\cap(\mathbb Q+\mathbb Q t)=\mathbb Z+\mathbb Zt.
             \tag{3}
```

A rational integral trace of a nontorsion unit has absolute value at least three, giving $M(\alpha)\ge(3+\sqrt5)/2$. Thus here $e\ge2$. If (3) fails, take an integer $v=(a+bt)/m$ of $K$ with $m>1$, $\gcd(a,b,m)=1$, and choose a prime $\ell\mid m$. If $\ell\mid b$ then $a\in\ell\mathcal O_K\cap\mathbb Z=\ell\mathbb Z$, contradicting primitivity. Therefore $b$ is invertible modulo $\ell$ and $t\equiv h\pmod{\ell\mathcal O_K}$ for some rational integer $h$ with $|h|\le\ell/2$. Set $u=(t-h)/\ell\in\mathcal O_K$ and $J=([-2,2]-h)/\ell$. At every embedding $g_J(u_i)=g(t_i)$.

For $\ell\ge3$ the interval $J$ lies in $[-1,1]$, including $\ell=3$ where $|h|\le1$. This also holds for $\ell=2,h=0$. The polynomial $U^3-U$ has absolute value at most $2/(3\sqrt3)$ there. Since its roots are rational and $u$ is irrational, (2) and its nonzero integer norm give $H\ge(e/3)\ln(3\sqrt3/2)$. For the remaining residue choose $\ell=2,h=1$. On $J=[-3/2,1/2]$ the absolute value of $U^2+U$ is at most $3/4$, so $H\ge(e/2)\ln(4/3)$. Both inequalities contradict $H<\ln(4/3)$, proving (3).

This condition can be read from the monic minimal polynomial $Q$ of the trace. A residue $t\equiv h\pmod{\ell\mathcal O_K}$ occurs exactly when $\ell^{-e}Q(h+\ell U)$ has integer coefficients, since it is the monic minimal polynomial of $(t-h)/\ell$. Such a prime satisfies $`\ell^{e(e-1)}\mid\mathop{\mathrm{disc}}(Q)`$ by scaling all root differences. Thus testing (3) for an irrational trace uses only the prime divisors of one nonzero integer.

## A quantitative obstruction to translating traces

Let $s$ be the trace of a second reciprocal nontorsion unit $\beta$. If $t+s=c$ for a nonzero integer $c$, the two traces generate the same field. With $e$ its degree we have

```math
             \ln M(\alpha)+\ln M(\beta)
                    \ge \frac{e\ln(64/45)}{4\sqrt3}.                    \tag{4}
```

Negating both units if necessary gives $c\ge1$. Take $I=[-1,2]$. Adding the two ellipse equations at $z$ and $c-z$, then using $|z+2|+|z-c-2|\ge c+4$ and $|z+1|\le |z-c+2|+c-1$, gives

```math
 |z+1|+|z-2|\le4(\cosh g(z)+\cosh g(c-z))-5.
```

For $a,b\ge0$ the power series for $\cosh$ gives $\cosh(2(a+b)/\sqrt3)-1\ge(4/3)(\cosh a+\cosh b-2)$. Consequently $g_I(z)\le(2/\sqrt3)(g(z)+g(c-z))$.

Put $V=Z^2-Z-1$ and $R(Z)=V(V^2-1)$. On $I$ the variable $V$ ranges over $[-5/4,1]$. Evaluating the endpoints and the two stationary values of $V^3-V$ gives $\max_I|R|=45/64$. Its roots are torsion traces. The roots from $V=\pm1$ belong to $`\{-1,0,1,2\}`$. Those from $V=0$ lift under $Z=w+w^{-1}$ to the roots of $w^4-w^3+w^2-w+1$. Thus $R(t)$ is a nonzero algebraic integer. Multiply (2) for $R$ over all embeddings and apply the estimate for $g_I$ to obtain

```math
         1\le |N_{K/\mathbb Q}R(t)|
             \le (45/64)^e\exp\big(4\sqrt3(\ln M(\alpha)+\ln M(\beta))\big).
```

This proves (4). In particular if $c-t$ is a conjugate of $t$ for a nonzero integer $c$, then $H\ge e\ln(64/45)/(8\sqrt3)$.

Now suppose $At+Bs=C$ over the rationals with both log measures below $3/160$. The common trace field has integral elements $s=(C-At)/B$ and $t=(C-Bs)/A$. By (3) and the irrationality of the traces, both $A/B$ and $B/A$ are integers, and $C/B$ is an integer. Thus $|A|=|B|$ divides $C$ and primitivity gives $|A|=|B|=1$. If $C\ne0$, (4) applied after the indicated sign choices contradicts $3/80<\ln(64/45)/(4\sqrt3)$. Only $s=\pm t$ remains.

## Reduction at the given prime

At every slow mark, the all-prime inverse theorem provides a monic irreducible nontorsion unit polynomial $P$ vanishing at that mark, of degree $d\le(\ln p)/12$ and log measure $H<3/160$. It is reciprocal by Smyth's bound. In each dyad all such polynomials come from a list of size $\exp(O(n/\ln(2n)))$. The associated monic trace polynomial $Q$ has degree $d/2$ and its roots have modulus at most $2e^H<3$. Because $P(T)=T^{d/2}Q(T+T^{-1})$, reduction of a marked root also marks its trace. [All-prime inverse and the constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For any two such trace polynomials $Q_1,Q_2$ of degrees $e_1,e_2$ and a line under test, use the integer

```math
       \mathop{\mathrm{Res}}_T\big(Q_1(T), B^{e_2}Q_2((C-AT)/B)\big)
                   =\prod_{i,j}(C-At_i-Bs_j).
```

The rational conclusion makes this integer nonzero. Its absolute value is at most $(7D)^{e_1e_2}$. Every prime with the marked incidence divides it, since $B$ is invertible there. For $D\le X$ and degrees $O(n)$ each integer therefore has only $n^{O(1)}$ prime divisors in the dyad. There are $O(D(1+\ln(2D))^2)$ possible triples, by summing over $|A|,|B|$ and then $C$. The two polynomial lists contribute $X^{o(1)}$, proving the exceptional count.

For the every-prime claim, choose the stated short signed word $F$ at each slow mark. If its marked $P$ does not divide $F$, the absolute resultant is a positive multiple of $p$ of logarithm at most $d\ln256+m_zH<\ln p$. The strict inequality follows from $d\le(\ln p)/12$, $m_z\le n$ and $H<3/160$. Hence $P$ divides $F$, so its trace degree is strictly less than $m_z/2$. The nonzero trace resultant above now has absolute value strictly below $p$ under the width condition, which rules out (1).

For a single multiplier one may take $y=x^k$ for a positive integer $k$ with $`\mathop{\mathrm{ord}}_p(x^k)\ge n`$. Group the first $kn$ positions into $k$ blocks of length $n$. This gives $Y(x^k)\le Y(x)^k$ and hence $Y(x)>\exp(n/(55k))$ upon observing a line covered by the theorem. Whether arbitrary eligible multipliers admit a uniform positive rate remains open.
