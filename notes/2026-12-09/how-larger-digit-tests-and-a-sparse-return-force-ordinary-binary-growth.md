# How larger digit tests and a sparse return force ordinary binary growth

Fix a sufficiently large prime $p$, put $n=\lfloor\log_2p\rfloor$, and let $y$ have multiplicative order greater than $p^{1/3}$. Give the first $n$ powers independent fair binary digits. Write $E=-\ln\Pr(S=S')$ for the collision entropy of two independent sums, and $v=E/n$.

Suppose that all $(B+1)^u$ words in digits $0,\ldots,B$ on the first $u$ powers have distinct finite-field values, where $B\ge1$ and $1\le u\le n$. Suppose also that a signed return, with coefficients in $\{-1,0,1\}$, has weight $s$ and span $m\le n$. Here the span is the difference of the largest and smallest occupied exponents. The digit test and the return may be chosen independently. Put
$$
 J=\frac{u\ln(B+1)}{\ln(8Bu)},\qquad R=\max\{1,m/J\}.
$$
Then, simultaneously for all such tests and returns, with an absolute constant,
$$
 \frac{E}{n}\gg
 \max\left\{\frac1{s!R},\
       \frac1{R\max\{s,R\ln^2(2R)\}}\right\}.                     \tag{1}
$$
The logarithm of the number of ordinary binary sums is at least $E$ by Cauchy–Schwarz. Every quantity on the right of (1) can be computed in the finite cyclic group. The input with more digits may use just a short prefix.

For example, fix $a,\theta>0$ and suppose a return of span $m$ occurs while words with digits through $\lceil m^\theta\rceil$ remain injective for at least $am$ positions. Then $R=O_{a,\theta}(1)$ and $E/n\gg_{a,\theta}1/s$. If the return has bounded weight, this gives a fixed positive exponent at the original width even as $m\to\infty$ and $m=o(n)$. More generally for fixed $s,\theta$, along a sequence with $v\to0$, the longest injective prefix with these digits has length
$$
 u\ll_{s,\theta} m v .                                             \tag{2}
$$
Indeed the first bound of (1) forces $J\ll s!m v$ for small $v$. For an injective prefix of length $\min(u,m)$ and $B=\lceil m^\theta\rceil$ one has $J\gg_\theta\min(u,m)$, so eventually $u<m$. This proves (2).

Let $g$ be the shortest width of any nonzero signed relation and suppose a return of weight $s$ has span $m\le A g$ for fixed $A$. Using $B=1$ and $u=g-1$ in (1) gives
$$
 v\gg_A
 \max\left\{\frac1{s!\ln(2g)},\
 \frac1{\ln(2g)\max\{s,\ln(2g)\ln^2(2\ln(2g))\}}\right\}.         \tag{3}
$$
In particular, at bounded $s$ the bound is $\gg_{A,s}1/\ln(2g)$. At $s=O(\ln g)$ it is $\gg_A 1/((\ln g)^2(\ln\ln g)^2)$, with the implied constant also depending on the weight bound. Either improves the earlier term $(\ln\ln(3g)/\ln(3g))^3$ in that regime. The remaining $g-1$ term and the earlier arithmetic lower bound still apply in every regime. [Original shortest-width bound](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

## From the two finite measurements to one algebraic degree

If $v$ exceeds a small absolute constant there is nothing to prove. Otherwise the observed-atom lift gives a nontorsion algebraic unit $\alpha$ admitting reduction to $y$, with
$$
 H=\ln M(\alpha)\ll v,\qquad
 d=[\mathbb Q(\alpha):\mathbb Q]\ll E/\ln(2+n/E).                  \tag{4}
$$
The input to the lift is the largest-atom exponent, which is at most $E$. The function $t/\ln(2+n/t)$ increases with $t$. A cyclotomic label would force the exponent to be $\gg\min(n,\mathrm{ord}_p y)$ and is excluded for small $v$. To use a formulation with $\lceil (\ln p)/\ln 2\rceil$, adjoin the single extra fair bit. This changes the largest-atom exponent by at most $\ln2$, which is at most $E$ by conditioning on any one binary digit. The same absolute bounds follow. [Observed-atom lift](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

The prefix test in the field implies the same injectivity at $\alpha$, since every equality at $\alpha$ survives reduction. At an embedding sending $\alpha$ to $z$, each digit value has absolute value at most $Bu\max(1,|z|^{u-1})$. Multiply that embedding coordinate by $e^{(u-1)H/d}/\max(1,|z|^{u-1})$, counting each complex embedding and its conjugate. The product of these scaling factors is one. A nonzero difference of two digit values is an algebraic integer of nonzero integral norm, so some scaled coordinate has modulus at least one. All coordinates of the digit values now have modulus at most $L=Bu e^{(u-1)H/d}$. Use one real coordinate at real embeddings and two at each complex pair. A half-open mesh of side $1/2$ contains at most one point per box, since a complex-coordinate difference within one box has modulus less than one. At most $(4L+2)^d$ boxes meet the allowed region. Hence
$$
 (B+1)^u\le(8Bu)^d e^{(u-1)H}.
$$
Taking $v$ small enough for $H<(\ln2)/2$ yields $d\ge J/2$. This degree lower bound holds for every digit test at the same $\alpha$.

Normalize the shortest and longest exponents of the given signed return $F$ to $0,m$ by a monomial shift. If $F(\alpha)\ne0$, its absolute norm is a positive integer divisible by $p$ and bounded by $s^d e^{mH}$. Thus $\ln p\le d\ln s+mH$ and (4) implies $v\gg1/\ln(2s)$. This is already at least both expressions in (1) up to absolute factors.

If $F(\alpha)=0$, then $R_0=m/d\ge1$ and $R_0\le2R$. Dobrowolski's sparse-factor lemma gives $M(\alpha)\ge1+0.31/(s!R_0)$. The signed minimum-weight estimate gives $R_0H\max\{s,R_0\ln^2(2R_0)\}\gg1$. Using $H\ll v$ proves (1). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Signed minimum-weight estimate and proof](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md)

## Integer coefficients and several tests

A nonzero return with $k$ nonzero integer coefficients and coefficient length $L_1=\sum_j|[T^j]F|\ge2$ satisfies the more general estimate
$$
 v\gg\min\left\{
  \frac{\ln(2+\ln L_1)}{\ln(2L_1)},\
  \max\left\{\frac1{k!R},\,
       \frac1{R\max\{L_1,R\ln^2(2R)\}}\right\}
            \right\}.                                              \tag{5}
$$
If the return lifts, the two native estimates use the number of terms and the coefficient length respectively. Otherwise $\ln p\le d\ln L_1+mH$ and the full degree estimate in (4) gives $v\ln(2L_1)\gg\ln(2+1/v)$ for small $v$. To invert it, either $v\ge1/\sqrt{\ln(2L_1)}$, which already suffices, or $\ln(2+1/v)\gg\ln(2+\ln L_1)$. This proves (5) and permits coefficient heights to grow.

The prefix test also admits an observed-count version. For any integer polynomial family of span $u-1$ on $[0,u)$ and coefficient length at most $A$, if its evaluations give $N$ distinct residues, the same boxes give
$$
 \ln N\le (u-1)H+d\ln(8A).
$$
Thus when the finite measurement gives $\ln N\ge \eta u$ for fixed $\eta>0$, reducing the small-$v$ threshold in terms of $\eta$ permits $J=\ln N/\ln(8A)$ in (1) and (5), with constants now depending on $\eta$. Any number of measurements can be used at once by taking their greatest dimension lower bound. The argument leaves open a fixed positive $v$ without constraints on the digit tests or the sparse returns.

## Comparing the span of one return with the gaps of another

Take two signed returns of spans at most $n$. Let $m$ and $s$ be the span and number of terms of the first. For the second, with $\ell\ge2$ terms, let $a$ be the smallest gap between successive occupied exponents and let $b$ be the larger of its two end gaps. Define
$$
 G=\max\{a,b/\ln(2\ell)\},\qquad K=\max(s,\ell).
$$
There are absolute positive constants. If $v$ is small and $v\ln(2K)\le c\ln(2+1/v)$ with a sufficiently small absolute $c$, then every such pair satisfies
$$
 \frac{G}{m}\ll\min\left\{s!v^2,\
          \max\{sv^2,\ v^{3/2}\ln(2/v)\}\right\}.                    \tag{6}
$$
There is no ratio condition on the spans of the two returns. In particular, bounded arities and $G\ge \eta m$ for a fixed $\eta>0$ give a fixed positive ordinary binary exponent at every eligible mark. If $s$ grows and $\ell\le (2s)^C$ for fixed $C$, the same spacing condition gives $v\gg_{\eta,C}1/\sqrt{s}$: failure of the norm budget already implies $v\gg_C1/\ln(2s)$, and the term $v^{3/2}\ln(2/v)$ tends to zero at a slow sequence. Thus a positive lower bound for $G/m$ in (6) requires $sv^2\gg_\eta1$ there. For bounded arity these conditions can hold when both relative end gaps of the first return are arbitrarily small and the second return is much longer than the first.

To prove (6), both relations hold at the one unit of (4) because $K^d e^{nH}<p$ in the stated range. For the first return put $R_0=m/d\ge1$. Its two native estimates give
$$
 d/m\ll\min\{s!v,\ \max(sv,\sqrt v\,\ln(2/v))\}.
$$
For the second bound, either $R_0Hs\gg1$ or $R_0^2H\ln^2(2R_0)\gg1$. In the latter case $R_0\ge v^{-1/2}$ already suffices, and otherwise $\ln(2R_0)\le\ln(2/v)$.

Let $\rho$ be the largest conjugate modulus, using $\alpha^{-1}$ and the reversed second word when the end gap $b$ is at the lower end. At an exterior conjugate, comparison with the leading monomial gives $\rho^b\le\ell-1$. Since the $j$-th term below the leading exponent is at distance at least $ja$, the same comparison gives $1\le\sum_{j=1}^{\ell-1}\rho^{-ja}<1/(\rho^a-1)$, and $\rho^a<2$. Thus $G\ln\rho\le1$. The one-sided radial capacity bound for the nontorsion unit in the selected orientation gives $1\le(6+10d\ln\rho)H$. For small $v$ it follows that $G\ll dH$. Multiplying the first return's degree bound by $H\ll v$ proves (6). The earlier one-word estimate uses the gaps and span of the same return. [Radial capacity inequality](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Earlier spacing bound for one return](how-far-apart-the-differing-bits-of-a-slow-prime-collision-can-be.md)

For a finite check, exact modular dynamic programming compared the right side of (1), before its absolute constant, with $E/n$ for 40,278 choices of mark, digit test and return span. The 5,363 marks used the eligible orders at primes through 251 having a signed return within the window, plus $p=10009$, $y=7076$. The digit tests used $B=1,2,4,8$. For each span the first and last coefficients were constrained to be nonzero, and the other positions were optimized to find the smallest possible weight. The smallest observed ratio of $E/n$ to the expression on the right was about 2.112. This finite comparison does not determine a universal constant.

## A stronger bound from the primes that preserve the degree

For a nonzero integer polynomial $F$ vanishing at $y$, trim its initial monomial and write $m$ for its resulting degree, $1\le m\le n$. Define its circle maximum $A=\max(2,\max_{|z|=1}|F(z)|)$. For the same finite digit test as in (1) set
$$
 T=R+\ln(2m),\qquad U=\max\{A,T\ln(2T)\}.
$$
There is a uniform bound
$$
                 v\gg \frac{\ln(2+U/A)}{R U}.                        \tag{7}
$$
This applies to any integral relation regardless of the signs and magnitudes of its coefficients. One can choose a different return for (7) than for (6).

In particular, suppose $m\le Cg$ with fixed $C$, put $L=\ln(2g)$ and $U_g=\max\{A,L\ln(2L)\}$. The first $g-1$ binary sites give $R,T\ll_C L$, and (7) gives
$$
                    v\gg_C \frac{\ln(2+U_g/A)}{L U_g}.               \tag{8}
$$
For $A\le C' L$, this gives $v\gg_{C,C'}\ln\ln L/(L^2\ln L)$ as $g\to\infty$. For $A\le L^{1-\delta}$ with any fixed $0<\delta<1$, it gives $v\gg_{C,\delta}1/L^2$. These improve the variable-arity term of (3). The independent factorial bound in (3) can be stronger at very small arity. For a signed return $W$ the choice $F=(1-T_0)W(T_0)$, where $T_0$ is the polynomial variable, bounds $A$ by the total variation of the coefficient sequence extended by zero at both ends, or by two if that is larger. Thus (8) applies also to dense returns with few constant-sign runs. These bounds still permit $v\to0$ for general intermediate $g$.

For the proof, maximum modulus on the disk and on the reversed polynomial gives $|F(z)|\le A\max(1,|z|)^m$ at every $z$. If $F$ fails to lift at the unit in (4), bounding its norm with this inequality gives $v\gg1/\ln(2A)$ as before. This suffices for (7) because $R\ge1$, $U\ge A$, and $\ln(2+x)/x$ decreases for $x\ge1$.

Otherwise $F(\alpha)=0$ and $d\le m$. Call a prime $q$ exceptional when $r_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]>1$. For any list of distinct primes one has $\prod_q r_q\le d$. Indeed the $r_q$ conjugates of $\alpha$ over $\mathbb Q(\alpha^q)$ differ by $q$-th roots of unity. Raising to a product $b$ of earlier primes preserves distinctness and makes all their $q$-th powers equal to $\alpha^{bq}$. Thus $[\mathbb Q(\alpha^b):\mathbb Q(\alpha^{bq})]\ge r_q$. Multiplying along the tower proves the claim, so at most $\log_2d$ primes are exceptional.

For every prime $q$, reduction in the algebraic integers gives $F(\alpha^q)\equiv F(\alpha)^q=0\bmod q$. If this algebraic integer is nonzero its absolute norm is at least $q^d$ and at most $A^d e^{qmH}$. Consequently every prime with
$$
                  q (m/d)H<\ln(q/A)
$$
forces $\alpha^q$ to be a root of $F$. At a nonexceptional prime the minimal polynomial of $\alpha^q$ has degree $d$. Different positive powers have different positive absolute logarithmic heights, so their minimal polynomials are different. At most $m/d$ nonexceptional primes can therefore be forced. Counting the exceptional ones as well, fewer than $C_0T$ primes can be forced, since $m/d\le2R$.

For a large absolute constant $K$, the interval $[KU,2KU]$ contains more than $C_0T$ primes. This follows from the dyadic prime number theorem and $U\ge T\ln(2T)$, increasing $K$ to cover bounded $T$. Some prime in this interval fails the forcing inequality. Since $q/A\ge K U/A$, this yields $H\gg\ln(2+U/A)/(R U)$ and (4) proves (7). [Earlier Frobenius method for a relation at a native unit](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md#counting-frobenius-powers-by-their-degrees)

The same argument allows a direct test at a specified power of the finite multiplier. For every prime $q>A$ such that $F(y^q)\ne0$ in $\mathbb F_p$, one has
$$
                 v\gg \frac{\ln(q/A)}{qR}.                           \tag{9}
$$
When $F$ lifts, $F(\alpha^q)$ is nonzero because its residue is nonzero, so the norm inequality immediately gives (9). Failure of the original lift gives $v\gg1/\ln(2A)$, again sufficient since $\sup_{q>A}\ln(q/A)/q=1/(eA)$. Thus one observed root and one failure of the same word at a specified powered multiplier can improve the prime-counting estimate. The prime $q$ in (7) only has to fail the stronger norm-forcing inequality.

More generally, take any finite family of returning polynomials with spans at most $m$ and circle maxima at most $A$, and let $b$ be the number of distinct monic irreducible nontorsion unit factors of their rational gcd. Put $T_b=\max(1,\min\{b,T\})$ and $U_b=\max\{A,T_b\ln(2T_b)\}$. In (7) one may replace $U$ with $U_b$. If some polynomial fails to lift, the same norm estimate suffices. Otherwise a forced prime gives a common root $\alpha^q$ for every member. Distinct forced primes yield different nontorsion factors of the gcd, so there are at most $b$ such primes. The previous degree argument still caps the number by $C_0T$ using any one family member. The same prime count proves the result. For just one common nontorsion factor and a common span at most a fixed multiple of $J$, the ordinary exponent is therefore $\gg 1/A$ even if $A$ is much smaller than $\ln m$.
