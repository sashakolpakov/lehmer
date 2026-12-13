# How the common divisors of two matches bound all projective overlaps

Fix a nontorsion algebraic unit $\beta$ in $K=\mathbb Q(\beta)$ and write $H=\log M(\beta)$. At every sufficiently large degree-one reduction of $\beta$ to $x\in\mathbb F_p$ let $A$ be the ordinary subset sums of the first $n=\lfloor\log_2p\rfloor$ powers of $x$. For every nonaffine projectivity $g$ simultaneously,
```math
 \log\max(1,|A\cap gA|)
       \le (2\log2+o_\beta(1)) nH/\log n
                 \qquad (4H<\log2).
```
For the family of all nonaffine involutions the assertion holds throughout $3H<\log2$. At every fixed Salem number $1<\beta<2^{1/3}$ the involution bound is attained to leading order by some $g(u)=t/u$. This follows from the sharp ordinary product-fiber theorem, whose applicability only requires $2H<\log2$. For $1<\beta<2^{1/4}$ it follows also that the stated maximum over all nonaffine projectivities has this same leading coefficient. [Ordinary product multiplicities](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## Lifting matched pairs

The previous incidence argument for a general nonaffine $g$ lifts every matched pair to the same fractional linear map in $K$. Its coefficients, denoted by $a,b,c,d$, are algebraic integers, with $c\ne0$. The map can be read from three matched pairs by minors of their rows $(u,1,-uv,-v)$. The four-row determinant at any further pair has degree four in the endpoints. Its vanishing in the residue field implies vanishing in $K$ when $4H<\log2$, by the norm bound at the ordinary width. When there are fewer than three matches the incidence estimate is immediate. For an involution two distinct unordered matched pairs suffice, because all pairs satisfy a linear relation on $(1,u+v,uv)$. Its determinant has degree three. This gives the indicated transfer when $3H<\log2$. [General projective lifting](how-many-ordinary-endpoints-can-share-a-shifted-product.md) · [Involution lifting](split-and-nonsplit-projective-graphs-on-the-ordinary-subset-sums.md#a-sharper-arithmetic-upper-bound-for-all-nonaffine-involutions)

All lifted pairs satisfy
```math
                    (cu+d)(cv-a)=bc-ad\ne0 .
```
Let $L=(n-1)H+[K:\mathbb Q]\log(2n)$, so the absolute norm of any nonzero difference between two endpoint lifts is at most $e^L$. Write $J_1=\gcd((c),(d))$ and $J_2=\gcd((c),(a))$ as integral ideals of the maximal order and define
```math
   I_u=(cu+d)/J_1,\quad I'_v=(cv-a)/J_2,\quad
           T=(bc-ad)/(J_1J_2),\qquad W=\log NT .
```
These are integral ideals, and $I_u I'_v=T$. The determinant has degree at most six in the short lists of endpoints giving the coefficients above. For involutions the two-pair construction gives degree four. Thus $0\le W\le 6L+O_K(1)$ in the general case. All logs of conjugate moduli of the factors $cu+d,cv-a$ are $O_\beta(n)$ in absolute value, by their archimedean bounds and nonzero integral norms. For any specified ideal $I_u$ the number of compatible generators of $J_1I_u$ is polynomial in $n$, using the unit log lattice and finite torsion. Each compatible generator determines $u$. All these bounds are uniform in the choice of the projectivity at the prime.

## Distances between divisor allocations

For two distinct matches $(u,v),(u',v')$, both endpoint differences are nonzero. One has
```math
     \gcd(I_u,I_{u'})\mid(u-u'),\qquad
                \gcd(I'_v,I'_{v'})\mid(v-v') .
```
For the first assertion, subtract the two generating elements, giving $c(u-u')$. Every common divisor after division by $J_1$ therefore divides $((c)/J_1)(u-u')$. The ideal $I_u$ is coprime to $(c)/J_1$: at any prime with positive valuation on the latter, $v(c)>v(d)$, and therefore $v(cu+d)=v(d)$. This also works with $d=0$, when $(c)/J_1$ is the unit ideal. The second assertion uses $J_2$ in the same way. Hence the product of the two common-divisor norms is at most $e^{2L}$.

Write $T=\prod_\mathfrak p\mathfrak p^{e_\mathfrak p}$ and $i_\mathfrak p=v_\mathfrak p(I_u)$. The complementary exponent in $I'_v$ equals $e_\mathfrak p-i_\mathfrak p$. Taking logarithms of the two common divisors gives the following distance bound for the exponent vectors of distinct matches:
```math
       \sum_\mathfrak p |i_\mathfrak p-j_\mathfrak p|
                           \log N\mathfrak p\ \ge W-2L .
```
In particular these vectors are distinct if $W>2L$. The distance estimate only uses the norm bound on the ordinary *differences*.

Write $m$ for the number of matches. Their determinant-dependent bound is
```math
 \log\max(1,m)
     \le \frac{(\log2)\min\{W,(4L-W)_+\}+o_\beta(L)}{\log L},
             \qquad t_+=\max(t,0).
```
In particular the sharp coefficient in the first display can only be approached for $W=(2+o(1))L$. If $W\ge(4+\epsilon)L$ then $m\le2(W-2L)/(W-4L)$ for every fixed $\epsilon>0$.

First, for any ideal of log norm $U\le O(L)$ the number of its divisors is bounded in logarithm by $((\log2)U+o_K(L))/\log L$ uniformly in that range. To see this, remove primes of norm at most $L/(\log L)^3$. Their total log contribution is $O_K((L/(\log L)^3)\log L)=o(L/\log L)$. For the others, a prime exponent $e$ costs at most $e\log2$ in the log count and at least $e(\log L-3\log\log L)$ in log norm. Multiplying by the polynomial generator count above therefore proves the part with numerator $(\log2)W$.

For $W>2L$, choose a collection of whole prime-power coordinates on which to fix the exponents, of total weight $S=\sum e_\mathfrak p\log N\mathfrak p$. Inside a resulting class of size $m_0$, take two independent uniform members. Each coordinate satisfies
```math
  \mathbb E|i_\mathfrak p-j_\mathfrak p|
    =\sum_{h=1}^{e_\mathfrak p}
            2\Pr(i_\mathfrak p\ge h)(1-\Pr(i_\mathfrak p\ge h))
       \le e_\mathfrak p/2 .
```
Fixed coordinates have zero distance. With probability $1-1/m_0$ the two members differ. The distance bound implies $(1-1/m_0)(W-2L)\le (W-S)/2$. Hence
```math
             m_0\le\frac{2(W-2L)}{W+S-4L}
                      \qquad\text{if }W+S>4L.
```
This gives the assertion above $4L$ using $S=0$. For the uniform asymptotic estimate, put $\delta=(\log L)^{-1/3}$. For $W\le(2+\delta)L$ the unrestricted divisor bound already gives the claimed estimate with error $o_K(L)/\log L$. Otherwise select all prime-power coordinates of weight exceeding $\delta L$. They number $O(1/\delta)$ since $W=O(L)$. Their exponent choices have log count $O(\delta^{-1}\log L)=o(L/\log L)$. If necessary add further coordinates until $S\ge(4L-W)_++\delta L$. Enough weight is available since $W>(2+\delta)L$. When adding is necessary, the added coordinates have total weight at most $(4L-W)_++2\delta L$. Their number of exponent assignments is bounded by the fixed-field divisor estimate at that log norm. Each resulting class has $m_0=O(1/\delta)$ by the last display. This proves the profile uniformly, also in an $o(L)$ neighborhood of $4L$. Its uniform maximum is $(2\log2+o_\beta(1))L/\log L$, as claimed.

## A penalty for the heights of both poles

There is a further constraint on a projectivity that approaches the leading coefficient. For an ordinary word radius $R_v=n\max(1,|\beta_v|^{n-1})$ and an element $h\in K$ define
```math
 Q(h)=N\mathop{\mathrm{den}}(h)
       \prod_{v\mid\infty}\max(1,|h_v|/R_v)^{d_v},
      \qquad Z=\log Q(-d/c)+\log Q(a/c),
```
where $d_v$ is one or two. The poles of the map and its inverse appear here. The denominator is the integral denominator ideal in the reduced fractional ideal of a nonzero element, and is the unit ideal for zero. Then
```math
 \log\max(1,m)
   \le\frac{(\log2)\,[\min(W,4L-W,W-2Z)]_+ +o_\beta(L)}{\log L}
   \le\frac{(\log2)\,(2L-Z)_+ +o_\beta(L)}{\log L}.
```
In particular a map with log multiplicity $(2\log2-o(1))L/\log L$ must have $W=(2+o(1))L$ and $Z=o(L)$. Both denominators then have subexponential norm, and neither pole lies beyond the ordinary word bounds by an exponential factor at any place.

To prove it, partition all matches by the integer parts of the log moduli of both factors $F_u=cu+d$ and $F'_v=cv-a$ at every archimedean place. There are polynomially many cells in $n$. For two distinct matches in one cell and $h=-d/c$, the bounds at every place give
```math
 |F_u-F_{u'}|_v\le
    \min\big((1+e)|F_u|_v,\ 2|c|_v R_v\big).
```
Furthermore $\max(1,|h_v|/R_v)\le2\max(1,|u-h|_v/R_v)$, since $|u_v|\le R_v$. Combining the bounds and multiplying with weights $d_v$ gives
```math
 \frac{|N F_u|}{|N(F_u-F_{u'})|}\ge
       c_K\prod_{v\mid\infty}\max(1,|h_v|/R_v)^{d_v}
```
with a constant $c_K>0$. Put $`D_1=(c)/J_1=\mathop{\mathrm{den}}(h)`$ and $G_1=\gcd(I_u,I_{u'})$. As $G_1\mid(u-u')$, the ideal $D_1G_1$ divides $(F_u-F_{u'})/J_1$. Dividing norms and applying the last inequality shows $NI_u/NG_1\ge c_K Q(h)$. The complementary factors similarly give $NI'_v/N\gcd(I'_v,I'_{v'})\ge c_K Q(a/c)$. Adding logs shows that within every cell the weighted distance of two different matches is at least $Z-O_K(1)$, as well as at least $W-2L$.

Set $B=\max(0,W-2L,Z-O_K(1))$, taking the fixed constant in the distance estimate just proved. Here $B=O_\beta(L)$ by the archimedean coefficient bounds and the integral norms. Repeat the preceding shortening proof in each cell. If $B\le2\delta L$ or $W\le3\delta L$, the unrestricted divisor estimate already suffices with error $O(\delta L)/\log L+o(L)/\log L$. Otherwise fix whole prime-power coordinates of total weight at least $(W-2B)_++\delta L$. This is possible since $B>2\delta L$ and $W>3\delta L$. As before, all coordinates heavier than $\delta L$ together cost $o(L/\log L)$ in the log count, and the remaining fixed coordinates can be chosen to weigh at most $(W-2B)_++2\delta L$. In each resulting class, $(1-1/m_0)B\le(W-S)/2$ gives $m_0=O_\beta(1/\delta)$. Thus the numerator in the bound is $(\log2)(W-2B)_++o_\beta(L)$. Replacing $B$ by its definition gives the first inequality. Averaging $4L-W$ and $W-2Z$ gives the second. The polynomial number of archimedean cells costs $O_\beta(\log n)$ in the final logarithm.
