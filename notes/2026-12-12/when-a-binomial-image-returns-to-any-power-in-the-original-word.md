# When a binomial image returns to any power in the original word

At a prime $p$ let $n=\lfloor\log_2p\rfloor$, $b=e^{-\sqrt n}$, and let $x$ have multiplicative order greater than $p^{1/3}$. Put
```math
 Y(h)=\sum_{i\lt n}\sin^2(\pi h x^i/p),\quad A=\{h:b/2\lt Y(h)\le b\},\quad
 S_n(x)=\left\{\sum_{i\lt n}\xi_i x^i:\xi_i\in\{0,1\}\right\}.
```
Assume $|A|\ge p^{9/16}$. For either sign, positive integers $j,r$, and an integer $k$, count the individual characters for which a binomial multiplier returns to a rotated copy of the same annulus:
```math
 R_{k,r}(j)=\frac{|\{h\in A:(1\pm x^j)^r h\in x^k A\}|}{|A|}.
```
The sign in each comparison is kept fixed. The two counts at upper energy $b$ and $b/4$ give the marked degree $`d=\mathop{\mathrm{round}}(\log_2(|D(b)|/|D(b/4)|))`$, where $`D(s)=\{h:Y(h)\le s\}`$. For all large eligible primes this is the exact degree of the native unit. [Two-ball degree certificate](when-two-dilates-of-a-low-energy-annulus-add-to-every-residue.md#a-lag-from-two-ball-counts-throughout-the-varying-degree-range)

**Finite test for growth at the original multiplier.** Fix $K\ge1$ and $0<\epsilon<1$. There is $c_{K,\epsilon}>0$ such that $|S_n(x)|\ge\exp(c_{K,\epsilon}n)$ at every sufficiently large eligible prime whenever, for some sign and
```math
  1\le j\le Kd,\qquad |k|\le n,\qquad 1\le r\le\sqrt n/10,
  \qquad R_{0,1}(j)>0,\qquad R_{k,r}(j)\ge R_{0,1}(j)^{(1-\epsilon)r}.   \tag{1}
```
One may use all the positions of the original power window to choose $k$. The raw proportion $R_{0,1}(j)$ can be exponentially small in $d$. A family below exhibits this with an explicit independent subset of roughly one third of the original binary positions.

The obstruction behind (1) is the following bound. Suppose the marked unit $y$ is reciprocal, $d\to\infty$ and $jH=o(d)$, where $H=\ln M(y)$. Uniformly over $|k|\le n$ and all the indicated $r$,
```math
          \frac{1}{r d}\ln R_{k,r}(j)
                   \le -\ln(2/\sqrt3)+o(1).                              \tag{2}
```
A zero return is assigned log value $-\infty$. At $k=0,r=1$ the bound is an equality asymptotically. The earlier unrestricted-degree comparison for rotated returns required $|k|H=o(d)$, which can fail even inside the original window. [Unrotated asymptotic and the smaller-lag comparison](how-often-a-frequency-and-the-sum-of-two-of-its-rotates-share-an-annulus.md)

## When congruent short trace vectors are equal

The inverse at this cutoff gives $H\le(7/16)\ln2+o(1)$, $d\le0.62\sqrt n$, and exact native lifts of all the centered low-energy trajectories. Write $O=\mathbb Z[y]$, $I=\ker(O\to C_p)$, $\Lambda=I^\vee$ and $\Gamma=O^\vee$ for trace-dual lattices. Lifts of the same character differ by a period in $\Gamma$. For a trace vector $u$ use $V_n(u)=(\mathop{\rm Tr}(u y^i))_{i<n}$. Write $P$ for the monic minimal polynomial. Whenever $`\|V_n(u)\|_2\le c\sqrt b`$,
```math
 |P'(\sigma y)\sigma u|\le
   \frac{c d\|P\|_1\sqrt b}{\max(1,|\sigma y|^{n-d})}                  \tag{3}
```
for each embedding. Indeed take $P(T)/(T-\sigma y)=\sum_{l<d}q_l T^l$. Evaluating this polynomial at all conjugates gives
```math
  \sum_{l\lt d} q_l\mathop{\rm Tr}(u y^{s+l})
                      =P'(\sigma y)\sigma u\,(\sigma y)^s.
```
For $|\sigma y|\le1$ synthetic division from the leading coefficient gives $`|q_l|\le\|P\|_1`$; for $|\sigma y|>1$ start at the constant coefficient and divide by $\sigma y$ at each step. Choose $s=0$ or $n-d$ in the identity to prove (3). Also $P'(y)\gamma\in O$ for $\gamma\in\Gamma$, by the same formula at $s=0$ since the trace readings are then integers.

Set $a=y^{-k}(1\pm y^j)^r\in O$ and $J(a)=\prod_\sigma\max(1,|\sigma a|)$. For a counted pair of native lifts $u,w$ at $h,\bar a h$ both trace norms are $O(\sqrt b)$. If $\gamma=w-au$ were a nonzero period, its multiple $P'(y)\gamma$ would have absolute norm at least one. Multiplication of (3) over the embeddings would imply
```math
       \ln J(a)\ge(n-d)H+\tfrac12 d\sqrt n-O(d\ln(2d\|P\|_1)).
                                                                            \tag{4}
```
The reflected coefficient estimate gives $`\ln\|P\|_1\ll\sqrt d\ln(2d)`$ at bounded measure, so the error in (4) is $o(d\sqrt n)$ uniformly. On the other hand
```math
       \ln J(a)\le |k|H+r(d\ln2+jH)
                \le nH+(\ln2+o(1))d\sqrt n/10 .
```
Here $J(y^{-k})=e^{|k|H}$ since $y$ is a unit. The last two inequalities conflict, hence the two actual short lifts satisfy $w=au$ exactly. This argument uses the arithmetic of the period lattice and works when the operator norm alone permits wrapping. [Uniform coefficient estimate](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#when-the-gcd-equals-its-marked-factor)

## Simultaneous rounding of the input and image

Give the real embedding space the norm $`q(u)=\pi\|V_n(u)\|_2/\sqrt b`$. The unit ball in this norm has dimension $d$. The outer energy test at an exact low lift lies inside its $1+O(b)$ enlargement. In each embedding use the radius
```math
       s_\sigma=\frac{\sqrt b}{d\sqrt n\max(1,|\sigma y|)^n},
       \qquad V=\prod_\sigma s_\sigma.
```
The product box has $q$ norm at most $\pi$. With radii $s_\sigma/\max(1,|\sigma a|)$ both $q(u)$ and $q(au)$ have the same bound. Euclidean transference in the latter scaling gives the lattice $\Lambda$ covering radius $O(d(pV/J(a))^{-1/d})$ in the maximum of these two norms. Indeed its dual comes from $I$ with the inverse scaling and every nonzero ideal norm is divisible by $p$. In the notation above the cutoff inverse gives
```math
 \ln(pV)\ge (9/16)\ln p-O(d\ln n),\qquad
 \ln J(a)\le(7/16)\ln p+o(n)+(\ln2+o(1))d\sqrt n/10 .
```
Therefore $\ln(pV/J(a))\ge c n$ for an absolute $c>0$, since $d\le0.62\sqrt n$ and $0.62\ln2/10<(\ln2)/8$. The mesh in these simultaneous norms is $O(d e^{-cn/d})$. This avoids enlarging a cell by the possibly much bigger operator norm of $a$. [Trace-dual transference and the cutoff inverse](when-two-dilates-of-a-low-energy-annulus-add-to-every-residue.md)

Let $L_a$ be multiplication by $a$ in orthonormal coordinates for $q$. For $0<s<1$ the two outer balls are contained in the unit ellipsoid for $`C_s=(1-s)I+s L_a^*L_a`$, up to the preceding $1+O(b)$ enlargement. The covering estimate also holds in its quadratic norm. Assigning Voronoi cells in that norm and comparing with the entrance annulus, whose volume is $1-2^{-d/2}$ times the volume of its outer ball, gives
```math
                R_{k,r}(j)\le\frac{1+o(1)}{1-2^{-d/2}}
                                               (\det C_s)^{-1/2}.        \tag{5}
```
All relative cell errors vanish, because $d(b+d e^{-cn/d})=o(1)$.

## Reciprocal conjugates remove the dependence on the rotation

For any real operator, the squared Hilbert–Schmidt norm on each exterior power dominates the sum of the squared eigenvalue moduli there, by Schur triangularization. Expanding the determinant gives
```math
            \det C_s\ge\prod_\sigma(1-s+s|\sigma a|^2).
```
Pair each conjugate of $y$ with its inverse; none is its own inverse for a nontorsion irreducible unit. For $z=(\sigma y)^j$ put $W(z)=|1\pm z|^2/|z|$. The product of the two moduli of $a$ in this pair equals $W(z)^r$, regardless of $k$. Geometric mean convexity gives
```math
 \frac1d\ln\det C_s\ge
     \frac1d\sum_\sigma\ln(1-s+s W((\sigma y)^j)^r)
     \ge\frac rd\sum_\sigma\ln(1-s+s W((\sigma y)^j)).
```
The second inequality is convexity of the $`r`$th power on positive reals. The conjugates of $y^j$, counted with their equal multiplicities, converge weakly to uniform measure on the unit circle by Bilu: their absolute height is $jH/d=o(1)$ and their degrees tend to infinity by Northcott. The integrand is continuous on $\mathbb C^\times$ and bounded below by $\ln(1-s)$, so truncation gives the lower limit at least its circle average, without any tail hypothesis. At $s=2/3$ this mean is $\ln(4/3)$ since $W(e^{i\theta})=2\pm2\cos\theta$. This proves (2). [Circle integral and unrotated estimate](how-often-a-frequency-and-the-sum-of-two-of-its-rotates-share-an-annulus.md#a-matching-volume-bound-for-both-annuli)

To deduce (1), if a sequence of passing marks had $n^{-1}\ln|S_n(x)|\to0$, exact partition transfer and the ordinary binary growth inequality would give $H\to0$. By bounded-degree finiteness $d\to\infty$, and Smyth's theorem makes the source reciprocal eventually. Since $j\le Kd$, we have $jH=o(d)$. At $r=1,k=0$ the actual return has log $-(\ln(2/\sqrt3)+o(1))d$. Applying (2) contradicts (1). This sequence argument proves a uniform positive constant for every sufficiently large passing prime. [Ordinary growth and reduction](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#several-energy-boundaries-and-the-ordinary-binary-sums) · [Smyth's nonreciprocal gap](https://doi.org/10.1112/blms/3.2.169)

## A high-order family with exponentially small raw overlap

Let $v>1$ solve $v^3=1+v$, and take any sufficiently large prime $q$ with $y^q=v$ of full relative degree $q$. Such primes $q$ exist by the norm argument and Northcott. For each fixed $q$ use sufficiently large completely split primes of the normal closure of $\mathbb Q(y)$ at which the chosen reduction $x$ has order greater than $p^{1/3}$. This is a positive-density set for each fixed $q$; the density can depend on $q$. Since $H=\ln v<(7/16)\ln2$, these reductions meet the abundance test for all sufficiently large $p$ at each fixed $q$.

Use $j=q$, so $1+x^j=x^{3q}$. Hence $R_{3qr,r}(q)=1$ for all $r$, whereas
```math
       \limsup_{p\to\infty} R_{0,1}(q)
       \le\frac{[\cosh(\ln(1+v))]^{-q/2}}{1-2^{-3q/2}} .
```
For this fixed field, small-lift and cell comparisons apply to $1+y^q=1+v$ directly. It has determinant of absolute value one and at least $q$ eigenvalues equal to $1+v$ counting multiplicity. The eigenvalue-product bound for $s=1/2$ is the product of $\cosh(\ln|\sigma(1+v)|)$ since the sum of the logarithms vanishes. This proves the displayed exponential upper bound. The raw overlap is also positive at all sufficiently large such primes for fixed $q$: the shift $T^q$ and its inverse have bounded norm for fixed $q$, so $I+T^q$ has bounded norm and bounded inverse norm (its inverse is an integral polynomial in $T^q$ at this fixed unit). The family of its singular-value lists is compact with determinant one. For each such list there is an open region satisfying both annulus tests strictly, by a direction of norm ratio one and radial scaling into the common interior. Compactness and a vanishing mesh give the assertion.

Independently of the return test, every bit of the original width at an index $a+3qt<n$ with $0\le a<q$, $t\ge0$, is free: the resulting sums are pairwise distinct. In characteristic zero group by $a$, use independence of the first $q$ powers of $y$ over $\mathbb Q(v)$, and note $v^3>2$ on each lane. The native partition transfers when $p$ is large at each fixed $q$. Thus at least $n/3-O(q)$ specified original sites are independent. Taking $q\to\infty$ and choosing the primes sufficiently large at each $q$ gives a family passing (1) with exponentially small unrotated return even for $r=\lfloor\sqrt n/10\rfloor$ and $k=3qr\le n$. The binomial test alone has low retention in this example. The rotation is essential to detecting the relation.

## Exact returns of powers of rational functions

Let $F,G$ be integer polynomials of degree at most $D$, put $`W=\max(2,\|F\|_1,\|G\|_1)`$ and set $f=F/G$. Assume that $f(Z)f(Z^{-1})$ is a nonconstant rational function. This includes every polynomial with at least two nonzero coefficients, since the extreme Laurent coefficients of the product are nonzero. Suppose $F(x^j)G(x^j)\ne0$ in the prime field and that for some sign
```math
                  f(x^j)^r=\pm x^k,\qquad j,r\ge1,\quad k\in\mathbb Z.   \tag{5}
```
Two finite tests for exponential growth of the original binary support follow.

* At every sufficiently large prime satisfying the annulus and order hypotheses above, fix $D,C$ and $0<\delta<1$. If
```math
       d(r\ln W+\ln2)\le(1-\delta)\ln p,\qquad Drj+|k|\le Cn,          \tag{6}
```
  then $\ln |S_n(x)|/n\ge c_{D,C,\delta}>0$. The bound is uniform in the coefficients and the integer triple as long as (6) holds.
* Fix $\kappa>0$, a finite menu of the above rational functions and $0<\tau<1/3$. Outside $O(X^{1-\eta})$ primes in every dyad $X<p\le2X$, every multiplier of order at least $\kappa n$ passing (5) with $rj+|k|\le p^\tau$ satisfies $\ln|S_n(x)|/n\ge c>0$. Here $\eta,c>0$ depend on the fixed parameters. This test uses only the power relation and order. In particular the annulus can have arbitrarily few points.

To prove these assertions, let $y$ be a marked nontorsion unit, put $K=\mathbb Q(y)$ and $H=\ln M(y)$, and first suppose the equality (5) holds at $y$ in characteristic zero. For a nonreciprocal $y$, Smyth gives $H\ge\ln v$ with $v^3=v+1$, $v>1$. Otherwise inversion is an automorphism of $K$. Put $L=\mathbb Q(y^j)$ and apply inversion to (5). Multiplication yields
```math
 \zeta=f(y^j)f(y^{-j})\in\mu_r,\qquad
                    [L:\mathbb Q(\zeta)]\le2D.                         \tag{7}
```
Both denominators are nonzero by marking and conjugacy. The degree inequality follows upon clearing the Laurent equation $f(Z)f(Z^{-1})=\zeta$ by $Z^D G(Z)G(Z^{-1})$. The resulting polynomial of degree at most $2D$ is nonzero by the hypothesis on $f$. For $e=[K:L]$ the unit $\xi=N_{K/L}(y)$ satisfies $\xi^j=y^{je}$. It is nontorsion and its absolute logarithmic height is $h(\xi)=e h(y)=H/[L:\mathbb Q]$. The field $\mathbb Q(\zeta)$ is abelian. The relative height theorem of Amoroso and Zannier therefore gives $h(\xi)\ge c_{2D}>0$ since its degree over that field is at most $2D$. In particular every native equality has $H\ge c_D>0$ uniformly in the order of the root of unity, the stride, the coefficients and the power $r$. [Amoroso and Zannier, relative height theorem](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

If the equality is nonnative, subtract the two sides after clearing denominators and negative powers. This gives an integer polynomial of one-norm at most $2W^r$ and degree at most $Drj+|k|$. Its nonzero value at $y$ has integral norm divisible by $p$. Hence
```math
                 \ln p\le d(r\ln W+\ln2)+(Drj+|k|)H.                  \tag{8}
```
Under (6) this forces $H\ge\delta\ln p/(Cn)$. At an abundant annulus the original support exponent is at least $0.44H$, proving the first assertion. For $f(Z)=1\pm Z$, a native equality with reciprocal $y$ additionally forces $2k=jr$ by dividing it by its inverted equality and squaring. Thus at each unbalanced binomial hit in (6) one may use the explicit lower bound $0.44\min(\ln v,\delta\ln 2/C)$. A reciprocal source with a conjugate of modulus one can never have a native binomial hit: that conjugate gives $|1\pm z|=1$ with $|z|=1$, forcing $z$ to be a root of unity.

For the second assertion use the observed-atom lift at the original multiplier. If its largest fair-word probability is at least $e^{-un}$ for sufficiently small fixed $u>0$, the order bound gives a marked nontorsion unit with $H\ll_\kappa u$ and $d\ll_\kappa un/\ln(2+1/u)$. Throughout a dyad there are at most $X^{\gamma(u)+o(1)}$ possible minimal polynomials at these bounds, with $\gamma(u)\to0$ as $u\to0$. This is the bounded-measure polynomial count in the plane-curve estimate. Rounding $\log_2p$ down changes the width by at most one and the largest-atom entropy by at most $\ln2$. Choose $u$ so that every native equality is excluded by (7) and Smyth. [Observed-atom lift and polynomial count](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-when-two-powers-hit-a-plane-curve.md#a-polynomial-horizon-outside-a-power-saving-set-of-primes)

Write $B=(2X)^\tau$. There are $O(B^2\ln(2B))$ triples with $jr+|k|\le B$, by summing first over $rj$ and then over $k$. Fix one possible minimal polynomial, one function, one triple and one sign. The nonzero norm in (8) has log absolute value $O(B\ln X)$, since this menu is fixed. It has at most $O(B)$ prime divisors in the dyad. Every marked reduction obeying (5) occurs among those divisors. The total number of exceptional primes is at most $X^{3\tau+\gamma(u)+o(1)}$. Take $u$ small enough that $3\tau+\gamma(u)<1$. At each remaining passing mark the maximum atom is less than $e^{-un}$, so the actual support contains at least $e^{un}$ residues.

There is also an all-prime bound in which the degree $D$ of the rational function may grow, requiring just order at least $\kappa n$ and (5). Put $g(D)=(\ln\ln(16+D)/\ln(16+D))^3$. Then
```math
 \frac{\ln |S_n(x)|}{n}\gg_\kappa
 \min\left(g(D),\frac{n}{Drj+|k|},
             \frac{\ln(2+r\ln W)}{r\ln W}\right).                         \tag{9}
```
For the native case of (7), write $t=[L:\mathbb Q]$. The quantitative relative height theorem gives $H=t h(\xi)\gg t/(D(\ln(2D))^{13})$. If $t>D^2$ this is bounded below by an absolute constant for all sufficiently large $D$. If $t\le D^2$, the logarithmic Mahler measure of $\xi$ is at most $t h(\xi)=H$. Dobrowolski's bound for its degree, which is at most $t$, gives $H\gg g(D)$. Fixed small $D$ are covered by (7). This proves a native bound independent of the outer power $r$ even with growing $D$. [Quantitative relative height bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-digits-distinguish-different-polynomial-labels.md) · [Dobrowolski's measure bound](https://doi.org/10.4064/aa-34-4-391-401)

Write $u$ for the largest-atom entropy divided by $n$. When $u$ is below the threshold of the observed-atom inverse, that inverse gives $H\ll_\kappa u$ and $d\ll_\kappa un/\ln(2+1/u)$. In the nonnative case (8) implies either $u\gg_\kappa n/(Drj+|k|)$ or $u(r\ln W)/\ln(2+1/u)\gg_\kappa1$. Inverting the latter increasing function of $u$ gives the last term in (9). The support contains at least $e^{un}$ points. The hypotheses used for this estimate are entirely observable at the original multiplier.

The outer power in (5) can be genuinely necessary even for $f(Z)=1+Z$ and $j=1$. Fix $0<\tau<1/3$ and an odd prime $l\ge7$. At a prime $p\equiv1\pmod l$ choose a primitive $`l`$th root $\zeta_p$ and put $x=(\zeta_p-1)^{-1}$. Then $(1+x)^l=x^l$. For fixed $l$, on a positive relative density of primes these marks have order greater than $p^{1/3}$ and satisfy $\ln|S_n(x)|/n\ge c_\tau>0$, where the growth constant is independent of $l$. Indeed primes $p\equiv1\pmod l$ have positive relative density. The integral number $\zeta_l-1$ is nontorsion since it has a conjugate of modulus $2\sin(\pi/l)<1$. In a dyad the primes at which any such mark has order at most $(2X)^{1/3}$ divide the product of the nonzero absolute norms of $(\zeta_l-1)^a-1$ through that exponent. The log of this product is $O_l(X^{2/3})$. Removing these primes and the power-saving exceptional set above preserves positive relative density for each fixed $l$.

At every sufficiently large remaining prime, any equality $(1+x)^s=\pm x^k$ with $1\le s\le l$ and $|k|\le p^\tau$ gives $x^{2l(k-s)}=1$. The order bound forces $k=s$, and then $\zeta_p^s=\pm1$ gives $s=l$. Thus no smaller positive outer power detects a return at this stride, even when all rotations $|k|\le p^\tau$ are available. Taking $l$ to infinity and the primes sufficiently large for each $l$ gives unbounded minimal outer powers with a fixed positive original growth exponent. The density of primes in the construction can depend on $l$.
