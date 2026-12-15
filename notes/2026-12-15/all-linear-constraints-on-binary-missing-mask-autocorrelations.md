# All linear constraints on binary missing-mask autocorrelations at low growth

Let $Y_n$ count binary subset sums of $1,\alpha,\ldots,\alpha^{n-1}$ at a fixed nonzero scalar. A signed return is a nonzero word $W$ with coefficients $0,\pm1$ vanishing at $\alpha$. Assume a return exists. Put $R=\mathbb F_2[X,X^{-1}]$, write $`f^*=f(X^{-1})`$, $Y=X+X^{-1}$ and $S=\mathbb F_2[Y]$. The symmetric Laurent polynomials form $S$. At width $m$, put $B_m=1+\cdots+X^{m-1}$ and let $w$ be the reduction of the return modulo two. Its missing mask is $B_m+w$. Define $V\subseteq S$ as the $\mathbb F_2$-linear span over **all** widths and returns of

~~~math
       (B_m+w)(B_m+w)^* - B_m B_m^* .
~~~

Let $g$ be the monic gcd of all $w$ after stripping initial zeros. It has constant term one. Write $`g^\vee=X^{\deg g}g^*`$, $\gamma=\gcd(g,g^\vee)$ and $k=\deg\mathop{\rm lcm}(g,g^\vee)$. For $a\in R$ write $`\mathop{\rm Tr}(a)=a+a^*`$. Define

~~~math
             U=\mathop{\rm Tr}(\gamma R)+\mathbb F_2\,\gamma\gamma^*.
~~~

Then $V\subseteq U$, and **if $V$ is a proper subspace of $U$, at every width $n\ge k$ one has $Y_n\ge 2^{(n-k)/2}$.** In particular one strict failure of this last bound forces $V=U$. So does any exponential growth rate below $\log(2)/2$. For a nontorsion algebraic unit this applies whenever $\log M(\alpha)<\log(2)/2$, by the embedding-box upper bound. If no signed return exists then $Y_n=2^n$. [Finite-width embedding bound](the-exponential-rate-of-a-large-gcd-of-random-digit-words.md#a-finite-width-estimate-with-a-uniform-error) · [The gcd of all signed returns](when-signed-returns-detect-the-minimal-polynomial-modulo-two.md)

The permitted space $U$ has a polynomial generator. If $\deg\gamma=2b$, write $\gamma=X^b Q(Y)$. Then $U=QS$ when $Q(0)=1$ and $U=YQS$ when $Q(0)=0$. If $\deg\gamma=2b+1$, write $\gamma=X^b(X+1)Q(Y)$; in this case $U=YQS$. Thus the result identifies every universal linear relation on the autocorrelation coefficients when growth is below the stated threshold.

## The algebraic containment

For a return $w=gu$, its contribution to $V$ is $`ww^*+\mathop{\rm Tr}(B_m w^*)`$. Since $`uu^*=u(1)+\mathop{\rm Tr}(v)`$ for some $v\in R$, this belongs to $`\mathop{\rm Tr}(gR)+\mathbb F_2 gg^*`$. The trace images of $gR$ and $`g^*R`$ coincide, hence both equal $\mathop{\rm Tr}(\gamma R)$ by Bézout. Writing $g=\gamma h$, the factor $h$ has $h(1)=1$, because $\gamma$ contains the full $(X+1)$-part of $g$. Thus $`gg^*`$ and $`\gamma\gamma^*`$ have the same class modulo $\mathop{\rm Tr}(\gamma R)$, proving $V\subseteq U$.

The free $S$-basis $1,X$ of $R$ gives $\mathop{\rm Tr}(R)=YS$ and $\mathop{\rm Tr}((X+1)R)=YS$. The latter image contains $Y=\mathop{\rm Tr}(X+1)$ and belongs to $YS$. These facts and $(X+1)(X^{-1}+1)=Y$ give all the displayed ideal formulas.

## The rank obstruction for an extra relation

Choose an $\mathbb F_2$-linear functional $L$ annihilating $V$. Put $\ell_j=L(X^j+X^{-j})$ for $j\ge1$, $\ell_{-j}=\ell_j$, and $\ell_0=0$. This assignment at zero concerns the trace of one, while $L(1)$ remains unrestricted. For a fixed normalized return $w$ of degree $b$, pad it with zeros through widths $n$ and $n+1$, where $n>b$. Subtract the two constraints. The difference is $`L(\mathop{\rm Tr}(X^n w^*))`$, so

~~~math
                   \sum_{i=0}^{b} w_i\ell_{n-i}=0\qquad(n>b).
~~~

Consequently $J(t)=\sum_{j\ge1}\ell_jt^j$ is rational. Its reduced denominator divides every normalized return, hence divides $g$. Its numerator degree is at most its denominator degree: $wJ$ has degree at most $\deg w$ for any normalized return. The same statement holds for $J=0$ with the zero numerator.

Let $G=\mathop{\rm lcm}(g,g^\vee)$, a reciprocal polynomial of degree $k$. Its convolution $b_j=\sum_{i=0}^kG_i\ell_{j-i}$ on the two-sided sequence vanishes for $j>k$ by rationality and for $j<0$ by reflection. Thus all possible defects are in the finite interval $0,\ldots,k$.

For each width $n$ the symmetric matrix $T_n=(\ell_{i-j})_{0\le i,j<n}$ is the polar form of the quadratic function of a binary support $w$ obtained by applying $L$ to the defining autocorrelation difference. Terms with two different positions give the entry $L(X^{i-j}+X^{j-i})$, and the diagonal is zero. Take the largest binary endpoint fiber and an anchor in it. For any two words of the fiber their bitwise difference modulo two is the support of a native return, or is zero. Each difference from the anchor, and the sum of every pair of such differences, therefore annihilate the quadratic function. The span of these differences is totally isotropic for $T_n$, and has dimension at least $n-\log_2Y_n$ by the size of the fiber. This gives

~~~math
                         \mathop{\rm rank} T_n\le 2\log_2Y_n .
~~~

If any $b_j$ is nonzero and $n\ge k$, multiply $T_n$ by the $n-k$ coefficient-shift columns of $G$. The resulting columns are precisely the successive shifts of the nonzero polynomial $\sum_{j=0}^k b_jX^j$, without truncation since its support is contained in $[0,k]$. They are linearly independent. Thus $\mathop{\rm rank}T_n\ge n-k$, giving the stated growth bound at every such width.

If all $b_j$ vanish, the two-sided sequence satisfies the recurrence $G$ everywhere. It is periodic since its length-$`k`$ state evolves by an invertible map of a finite set; when $k=0$ it is identically zero. The positive tail satisfies the recurrence $g$ as well, so periodicity extends that recurrence to every integer index. Equivalently $L$ annihilates $\mathop{\rm Tr}(gR)$. For each actual $w=gu$, the constraint then implies $`L(ww^*)=u(1)L(gg^*)=0`$. At least one such $u$ has $u(1)=1$ since the normalized quotients by $g$ have gcd one. Therefore $L$ annihilates $U$. If $V\subsetneq U$, linear separation supplies an $L$ not annihilating $U$, so its finite defect must be nonzero. This proves the dichotomy.

## Exact examples

For the plastic polynomial $P=X^3-X-1$, one has $g=\bar P$ since $P$ is itself signed, and $\gcd(g,g^\vee)=1$. Its positive root lies between one and $\sqrt2$ and the other roots have modulus below one. Thus $V=S$. One can see its constant polynomial one by width six. Encode a binary word by the integer having its bits in the corresponding positions. Sum the autocorrelation differences from the word pairs $(3,8),(6,16)$ at width five and $(3,8),(7,32)$ at width six. Each pair has the same endpoint by $\alpha^3=\alpha+1$. Direct pair counting gives the constant one.

For Lehmer's polynomial $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, again $g=\bar P$ and $M(P)<\sqrt2$. Here $\gamma=g$ and the exact span is

~~~math
               V=(Y^5+Y^4+Y^3+Y^2+1)\,\mathbb F_2[Y].
~~~

The additional factor $Y$ at $Q(0)=0$ occurs at the reciprocal polynomial

~~~math
       P=X^{10}-X^9+X^7+X^3-X+1,\qquad
       Q=Y^5+Y^4+Y^3+Y^2+Y .
~~~

Here $g=\bar P$, and $1.3043<M(P)<1.3044$. Thus $V=YQS$ is strictly smaller than $QS$. The following ball-arithmetic check encloses the measure, including any roots on the unit circle, and checks irreducibility exactly.

~~~python
from flint import arb, ctx, fmpz_poly

ctx.prec = 100
p = fmpz_poly([1,-1,0,1,0,0,0,1,0,-1,1])
assert p.factor()[1] == [(p,1)]
measure = arb(1)
for z, multiplicity in p.complex_roots():
    r = abs(z)
    measure *= ((1+r+abs(1-r))/2)**multiplicity
assert arb(13043)/10000 < measure < arb(13044)/10000
~~~

These are spans of actual autocorrelation differences. They describe exactly what can be forced by linear combinations; obtaining the same *individual* missing mask at several specified widths requires a separate argument. [Degree-ten measure and finite determinant computation](../2026-12-14/what-is-finite-in-the-determinant-gap.md#exact-check-at-the-degree-ten-example) · [Individual matches at several widths](what-the-missing-positions-in-three-binary-collisions-determine.md)
