# What the missing positions in three binary collisions determine

A collision at width $m$ is a nonzero word $W_m=\sum_{i=0}^{m-1}w_i X^i$ with $`w_i\in\{-1,0,1\}`$ and $W_m(\alpha)=0$, where $\alpha$ is a nontorsion algebraic unit. The missing positions are those with $w_i=0$. In characteristic two let $V_m=\sum_{w_i=0}X^i$, and define its autocorrelation $c_m=V_m(X)V_m(X^{-1})$. This records the parity of the number of pairs of missing positions at each separation. Translating or reversing every missing position preserves $c_m$. The span of a nonempty mask is its largest position minus its smallest, with span zero for an empty mask.

Suppose the minimal polynomial $P$ of $\alpha$ is reciprocal, of degree $d=2b$. At **three widths $m,m+h,m+2h$ with the same mask autocorrelation**, put $g=\gcd(2m+h,2h)$. Then

~~~math
   \bar P\ \mid\ \frac{(X^h+1)(X^g+1)}{(X+1)^2}
        \quad\text{in }\mathbb F_2[X],\qquad
   d\le h+g-2\le 3h-2 .                                                   \tag{1}
~~~

In particular three consecutive widths never have the same autocorrelation at a reciprocal source. When $h$ is a power of two, $\bar P=(X+1)^d$ and $H=\log M(P)>(\log2)/4$. Odd prime-power spacings also give an absolute positive margin for each fixed prime, independently of the widths and degree.

## Two consecutive widths

Put $Y=X+X^{-1}$ and write $\bar P=X^b Q(Y)$ for the monic polynomial $Q$ of degree $b$ over $\mathbb F_2$. Every symmetric Laurent polynomial belongs to $\mathbb F_2[Y]$, since $X^j+X^{-j}$ is a polynomial in $Y$ by the second-order recurrence. In particular $c_m$ has degree at most the span of $V_m$. Put $S_m=1+\cdots+X^{m-1}$. Reduction of the return gives $V_m\equiv S_m\bmod\bar P$. Reciprocity allows inversion of $X$ in this congruence. Consequently $c_m$ reduces modulo $Q$ to $E_m=S_m(X)S_m(X^{-1})$, where

~~~math
 E_0=0,\quad E_1=1,\quad E_{j+2}=YE_{j+1}+E_j,\quad
 Y E_j=X^j+X^{-j}.
~~~

These identities follow by multiplying the geometric sums. Divisibility modulo $Q$ agrees with the Laurent-ring test because $\mathbb F_2[X,X^{-1}]$ is a free module over $\mathbb F_2[Y]$ with basis $1,X$, using $X^2=YX+1$.

Let $A=c_m$ and $B=c_{m+1}$. The identity $E_m+X E_{m+1}=X^{m+1}$ gives $A+XB\equiv X^{m+1}\bmod\bar P$. Multiplication by the inverted congruence yields

~~~math
                     Q\mid A^2+YAB+B^2+1 .                               \tag{2}
~~~

If the right side is nonzero and both spans are at most $L$, then $b\le 2L+1$ and $d\le4L+2$. If it is identically zero, $A+XB$ has Laurent norm one and is a unit, hence $A+XB=X^k$ for some $-L\le k\le L+1$. The period of $X$ modulo $\bar P$ then divides $|m+1-k|$ whenever this integer is positive. For $k=m+1$ the congruence is an identity. This equality is impossible when $m>L$.

If each adjacent collision has precisely one missing position, then $A=B=1$. Equation (2) yields $Q\mid Y+1$, hence $d\le2$. A nontorsion reciprocal quadratic unit has polynomial $X^2-tX+1$ with $|t|\ge3$ and a root of modulus greater than two. Every nonzero signed word has all roots strictly inside this circle by comparing its highest term to the sum of the others. Therefore the source must be nonreciprocal. Smyth's lower bound $M(P)\ge1.324717\ldots$ is sharp here. For the plastic polynomial $P=X^3-X-1$, both $P$ and $(X-1)P=X^4-X^3-X^2+1$ have exactly one missing position. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Three widths and the exact eliminant

If $c_u=c_v=c_w=C$ at three distinct widths $u<v<w$, their powers $X^u,X^v,X^w$ satisfy the same monic quadratic with linear coefficient $YC$ and constant term one modulo $\bar P$. Thus the Vandermonde determinant on these three elements vanishes even when $\bar P$ has multiple factors. Stripping its monomial factor gives

~~~math
       \bar P\mid(X^{v-u}+1)(X^{w-u}+1)(X^{w-v}+1).
~~~

For equal spacing a gcd removes redundant factors. Up to a Laurent monomial, $E_j+E_{j+h}$ equals

~~~math
              \frac{(X^h+1)(X^{2j+h}+1)}{(X+1)^2}.
~~~

This follows from $Y E_j=X^j+X^{-j}$. Both differences at $j=m$ and $j=m+h$ vanish modulo $\bar P$. Their monic polynomial gcd after stripping Laurent monomials is exactly the right side of (1), since $\gcd(2m+h,2m+3h)=g$ and $\gcd(X^a-1,X^b-1)=X^{\gcd(a,b)}-1$ in every characteristic. Clearing the common denominator before taking this gcd preserves multiplicities.

For dyadic $h$, the numerator in (1) has only the root one. The period $r$ of $X$ modulo $(X+1)^d$ is the least power of two at least $d$, hence $r<2d$. Since both $\alpha^r-1$ and $\alpha^r+1$ lie in $2\mathbb Z[\alpha]$, one has $4^d\le|N(\alpha^{2r}-1)|\le2^d e^{2rH}$. This gives the asserted lower bound on $H$. In fact the period of $X$ modulo $(X+1)^{d+1}$ is at most $2d$; lifting a quotient of the geometric sum at that period gives the stronger $H\ge0.427800/2$ by the modulus-two height theorem. [Period compression and the height theorem](one-third-of-the-total-in-an-even-subset-sum-set.md#recovering-the-period-from-the-ordinary-endpoints)

For $h=q^j$ with $q$ an odd prime, $g$ is odd and divides $h$. The polynomial in (1) has no root at one and all its multiplicities are at most two. All root orders of $\bar P$ are nontrivial powers of $q$. If the largest is $t$, then $\bar P$ divides $1+\cdots+X^{2t-1}$, and $d\ge\mathop{\rm ord}_t(2)$. Put $u=\mathop{\rm ord}_q(2)$ and $b_0=v_q(2^u-1)$. The prime-power order formula gives $d/t\ge u/q^{b_0}$. Lifting the quotient of the geometric sum by $\bar P$ gives a polynomial of degree $2t-1$ with all coefficients odd and with root $\alpha$. Hence $`H\ge0.427800\,u/(2q^{b_0})`$, in particular $H\ge0.1426$ at all ternary spacings. Any height lower bound $H\ge H_0>0$ here gives at every width $s$ at least $2\exp((s-1)(1-e^{-2H_0})/2)$ distinct binary endpoints. The argument requires the stated relation among the missing masks. A uniform bound for unrestricted collisions remains open. [Order formula](odd-subset-counts-at-prime-power-widths.md#which-widths-have-an-odd-count) · [Garza et al., Theorem 1](https://www.math.ksu.edu/~pinner/LittlewoodPolys.pdf#page=2) · [All-width growth estimate](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

At a sufficiently large prime of natural width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, these criteria also apply to signed collisions of any eligible multiplier $x$ at widths through $a$. A nonzero signed collision supplies a common marked integral factor, and the short-word resultant bound transfers every signed vanishing at $x$ through width $a$ to that one factor. The missing masks are read directly from the words, so the conditions persist exactly. The resulting binary growth inequalities apply to prefixes through width $a$. [Common-source lift at the natural width](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#transfer-and-optimality-in-the-prime-field)
