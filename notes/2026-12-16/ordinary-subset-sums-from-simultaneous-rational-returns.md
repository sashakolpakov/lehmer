# Ordinary subset sums from simultaneous rational returns

Let $p$ be prime, let $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and $g=(\ln Y)/n$.

Suppose there are integers $1\le a,b,c\le400n$ such that both denominators below are nonzero and

~~~math
 x^b=\frac{2x^a+1}{x^a+2},\qquad
 x^c=\frac{2x^a-1}{x^a-2}.
~~~

Then **$Y>\exp(n/1500)$ at every such prime**. There is no ordering or comparability requirement on $a,b,c$. When the inner exponents differ, each return separately gives one of the reciprocal four-term patterns in the cost-six classification. Earlier two-graph results bound primitive exponents when each graph has primitive zero and pole multiplicities. The argument here gives an explicit rate and extends to any fixed family of rational functions satisfying the pole condition below, including powers of rational functions. [Cost-six classification](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md) · [Earlier two-graph theorem](../../research/lehmer-mahler-measure/two-distinct-rational-graph-witnesses-bound-the-primitive-exponents.md) · [Four-site tests with a density exception](../2026-12-12/when-two-four-site-phase-tests-share-a-remote-power.md)

## The explicit bound

If $g\le1/1500$, the bound $Y\ge n+1$ excludes $n\le255$. For $n\ge256$ the fixed-scale inverse gives a monic irreducible polynomial $P$ of a nontorsion unit $\alpha$, with $P(x)=0\bmod p$. Its degree $d$ and logarithmic Mahler measure $H$ satisfy

~~~math
 d\le\frac{\ln p}{12},\qquad \frac{1-e^{-2H}}2\le g+10^{-7},\qquad H<0.000669.
~~~

For a nonzero polynomial $F$ with integral coefficients, remove its initial monomial and write $L$ for its exponent span. If $F(x)=0$ but $F(\alpha)\ne0$, the resultant is a nonzero multiple of $p$ and has absolute logarithm at most $d\ln\|F\|_1+LH$. Each return above has coefficient one-norm at most six and span at most $800n$. Both therefore lift to $\alpha$, since $\ln p/n>(255/256)\ln 2$ and $(\ln 6)/12+800(0.000669)/((255/256)\ln 2)<1$. The denominators at $\alpha^a$ are nonzero since $\alpha^a$ is a unit. [Fixed-scale inverse](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale) · [Degree and resultant bounds](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Choose a conjugate $z$ of $\alpha$ of largest modulus $R$. Dimitrov's house bound gives $d\ln R\ge(\ln 2)/4$. Put $u=z^a$, $v=z^b$, and $w=z^c$. If $|u|\le4$, at least one of $|u+2|,|u-2|$ is at least two. The corresponding numerator has modulus at most nine. Thus $a+\min(b,c)\le\ln(18)/\ln R<17d$. The associated return supplies a nonzero polynomial through $\alpha$ with at most four terms and this span. Its constant coefficient is a sign even when the two inner exponents coincide. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545)

If $|u|>4$, both $|v|$ and $|w|$ are at most $(2|u|+1)/(|u|-2)\le9/2$. Eliminating $u$ gives

~~~math
                       4vw-5v-5w+4=0 .
~~~

The resulting polynomial $4T^{b+c}-5T^b-5T^c+4$ is nonzero, including when $b=c$. Its span is $b+c\le2\ln(9/2)/\ln R<18d$. In either case the sparse-factor inequality of Dobrowolski gives $M(P)\ge1+0.31/(18\cdot4!)$. Its logarithm exceeds $0.000717$, contradicting the upper bound on $H$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## Rational functions with separated poles

Let $f_1,\ldots,f_k\in\mathbb Q(T)$ be fixed nonconstant rational functions. Suppose that at **every** $t\in\mathbb P^1(\mathbb C)$ there are two functions $f_i,f_j$ finite at $t$ and multiplicatively independent modulo constants. The latter means that $f_i^u f_j^v$ is constant for integral $u,v$ only if $u=v=0$. For example, three functions with pairwise disjoint pole sets and every pair multiplicatively independent satisfy the hypothesis. The example above uses the coordinate functions $T,(2T+1)/(T+2),(2T-1)/(T-2)$, whose respective poles are $\infty,-2,2$. More generally the hypothesis still holds on raising each of them to any fixed positive power.

Fix $C>0$. If for positive integers $e_i\le Cn$ one can find a common parameter $t\in\mathbb P^1(\mathbb F_p)$ with

~~~math
                           f_i(t)=x^{e_i}\quad(1\le i\le k),
~~~

then $Y\ge\exp(cn)$ at every sufficiently large eligible prime, for some $c>0$ depending only on $C$ and the functions. The parameter may be any projective point where these displayed values are finite and nonzero. The statement allows repeated exponents and different powers in the defining rational functions.

To see this first in characteristic zero, the map $t\mapsto(f_1(t),\ldots,f_k(t))$ from the projective line has closed image $Z\subset(\mathbb P^1)^k$. For each multiplicatively independent pair choose an irreducible equation $G_{ij}(U,V)$ of its image in the torus, with rational coefficients cleared to integers. For any positive $u,v$, the section $G_{ij}(T^u,T^v)$ is a nonzero Laurent polynomial. Otherwise the image curve would contain, hence equal, the one-dimensional torus parametrized by $(T^u,T^v)$, giving a multiplicative dependence. Each section has at most a fixed number of terms and span $O_f(u+v)$.

By continuity and compactness there is a single $B>1$ such that for every complex $t$ some independent pair has both moduli at most $B$. Suppose $(\alpha^{e_1},\ldots,\alpha^{e_k})$ lies on $Z$ for a nontorsion algebraic unit $\alpha$. At a largest-modulus conjugate $z$ the same holds because $Z$ is defined over $\mathbb Q$. Choose a complex parameter above this point and a bounded pair there. With $d=\deg\alpha$ and $R=|z|$, the two exponents are each at most $\ln B/\ln R=O_f(d)$. The section for this pair gives a nonzero polynomial through $\alpha$ of span $O_f(d)$ with a bounded number of terms. Dimitrov's house bound and Dobrowolski's sparse-factor inequality as above therefore give $\ln M(\alpha)\ge h_f$ for some $h_f>0$, independently of the exponents.

For passage to the prime choose a fixed finite system of integral Laurent equations for $Z$ on the torus. Such equations exist since $Z$ is defined over $\mathbb Q$. Each vanishes identically after substitution of the functions, so also on their finite nonzero values after reduction at all sufficiently large primes. This includes a parameter at infinity by using the local coordinate $1/T$. On substitution of $(T^{e_1},\ldots,T^{e_k})$, each equation has bounded coefficient one-norm and span $O_f(\max_i e_i)$. Identically zero sections already vanish at any lift.

Were $g\to0$ on a sequence of these primes, the all-prime inverse would give a marked unit $\alpha$ with $d=o(n)$ and $H\le g+o(g)$. The resultant bound then lifts all the equations since $\max_i e_i\le Cn$. This contradicts $H\ge h_f$. More precisely, permit arbitrary positive exponents and let $L$ be the largest span of the nonzero sections of the fixed system, with value zero if there are none. Along any sequence with $g\to0$ and simultaneous returns, eventually at least one section fails to vanish at the marked $\alpha$. It gives $\ln p\le O_f(d)+LH$, whence $\liminf gL/n\ge\ln 2$. This last assertion uses the chosen system of equations in the definition of $L$. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## One return when the larger exponent has bounded order index at three

Fix $C>0$ and $I\ge1$. Suppose that for one $\delta\in\{1,-1\}$ and some $1\le a,b\le Cn$ there is a single return

~~~math
             x^b=\frac{2x^a+\delta}{x^a+2\delta},\qquad x^a+2\delta\ne0 .
~~~

Put $E_0=\max(a,b)/\gcd(a,b)$, and remove its full power of three to obtain $Q=E_0/3^{v_3(E_0)}$. If $Q/\operatorname{ord}_Q(3)\le I$, then **$Y\ge\exp(c_{C,I}n)$ at every sufficiently large eligible prime**, with the ratio defined as one at $Q=1$. For example, it suffices that the prime factors of $E_0$ lie in any fixed finite set, with arbitrary multiplicities. Which of $a,b$ is larger is unrestricted.

First establish the characteristic-zero assertion with $E=\max(a,b)$ in place of $E_0$. Let $\alpha$ be a nontorsion algebraic unit satisfying the return, with minimal polynomial $P$, degree $d$ and $H=\ln M(P)$. Put $s=\min(a,b)$. At a conjugate of largest modulus $R$, moving the leading term of the four-term equation to the other side gives $R^s\le5$. Hence $s\le A d$ for $A=4\ln5/\ln2$. Write $h=H/d$ for absolute logarithmic height. The displayed rational map and its inverse both satisfy $h(f(z))\le h(z)+\ln3$, by the homogeneous linear forms with coefficient row sums at most three. Thus $(E-s)H/d\le\ln3$, giving $E/d\le(A+\ln3)/H$ whenever $H\le1$.

Use bars for reduction of integral polynomials modulo three. On writing $u=T^a,v=T^b$, the host $uv+2\delta v-2u-\delta$ reduces to $(u-\delta)(v+1)$. Therefore

~~~math
 \deg\gcd(\bar P,T^a-\delta)+\deg\gcd(\bar P,T^b+1)\ge d .
~~~

This counts repeated factors with their multiplicities, since $\bar P$ divides the product. One binomial captures at least $d/2$ degrees. In fact on a hypothetical sequence $H\to0$, the smaller exponent contributes only $O(dH)$ degrees. Indeed the house–measure bound $(6+10d\ln R)H\ge1$, together with $s\ln R\le\ln5$, gives $s\le10dH\ln5/(1-6H)$ when $H<1/6$. [House–measure inequality for every signature](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

Choose a binomial capturing at least half the degree. It divides $T^m-1$ with $m$ equal to its exponent for a minus sign and twice its exponent for a plus sign. If it comes from the smaller exponent, $m\le 2Ad$, and the rank bound below already gives a fixed positive $H$. Otherwise $m=E$ or $2E$. Set $m'=m/3^{v_3(m)}$ and $J=2I$. We have $m'/\operatorname{ord}_{m'}(3)\le J$, since doubling the modulus can at most double this ratio. For each $r\mid m'$ the same upper bound holds: the kernel of reduction from the cyclic subgroup generated by three modulo $m'$ to that modulo $r$ has at most $m'/r$ elements.

For each exact irreducible power $\pi^v$ in $\gcd(\bar P,T^m-1)$ let $r$ be the multiplicative order of a root of $\pi$. Then $r\mid m'$, $\deg\pi=\operatorname{ord}_r(3)$ (degree one for $r=1$), and $v\le3^{v_3(m)}$. Consequently the period

~~~math
        l=3^{\lceil\log_3 v\rceil}r\quad\text{divides }m,
        \qquad l\le3Jv\deg\pi\le3Jd,
        \qquad \pi^v\mid T^l-1\pmod3 .
~~~

The number of distinct prime factors of each $l$ is at most $t=3+\lfloor\log_2 J\rfloor$. Indeed, if $r$ has $w\ge1$ odd prime divisors, the least common multiple of their prime-power totients, together with the totient of the two-part, is at most $\varphi(r)/2^{w-1}$. Hence $2^{w-1}\le r/\operatorname{ord}_r(3)\le J$. The primes two and three account for the two other possibilities in $l$.

Here is the divisor count needed to cover these $l$. Let $D=3Jd$ and $U=m/D$. If $U\le1$, use the one period $m$. If $m$ has $t+1$ pairwise coprime divisors $K_j\ge U>1$, every $l$ is coprime to one of them and divides the corresponding period $m/K_j\le D$. Otherwise there are at most $t$ full prime-power divisors of $m$ of size at least $U$. The product of the smaller full prime powers is less than $U^{2t+1}$, by grouping them until each group reaches $U$: each completed group has product below $U^2$ and there can be at most $t$ such groups. Extend each $l$ to a divisor $L$ of $m$ maximal under divisibility with $L\le D$. For every $q^j\parallel m/L$ with $j\ge1$, maximality gives $qL>D$ and $q^{j-1}<U$. The missing exponent at each large prime has $O(1+\ln U)$ possibilities. On the small primes the number of choices is bounded by the divisor count of an integer less than $U^{2t+1}$. The elementary divisor bound now gives $O_{J,\epsilon}(U^\epsilon)$ possible periods for each fixed $\epsilon>0$. Since each $l$ divides its covering period $L$, the binomial $T^L-1$ retains every multiplicity previously captured by $T^l-1$. [Integer divisor-cover argument for the order at two](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md#one-period-with-arbitrarily-many-prime-divisors)

Suppose $H\to0$. Since $m\le2E\le2(A+\ln3)d/H$, taking $\epsilon=1/8$ gives $O_I(H^{-1/8})$ periods. Some $L\le3Jd$ captures a fraction $y=\deg\gcd(\bar P,T^L-1)/d\gg_I H^{1/8}$. The finite-place Vandermonde estimate at three gives $H\ge3y\ln2/(2B(k+1))$ whenever $L\le Bd$ and $\ln k/(k-1)\le y\ln2/2$. Here $B=3J$; in the short-exponent branch use $B=2A$ and $y\ge1/2$. Choosing $k=O(y^{-1}\ln(2/y))$ gives $H\gg_B y^2/\ln(2/y)$. In the long branch this is $H\gg_I H^{1/4}/\ln(2/H)$, a contradiction. Thus either branch yields $H\ge h_I>0$. [Vandermonde bound for every auxiliary prime, equation (5)](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md#the-finite-gcd-test-at-any-auxiliary-prime)

To use the stripped exponent $E_0$, put $k_0=\gcd(a,b)$ and $\beta=\alpha^{k_0}$. Apply the preceding proof to $\beta$ with exponents $a/k_0,b/k_0$. We get $\ln M(\beta)\ge h_I$ and $\ln M(\beta)\le\ln6$ by the host coefficient norm. The same house and height inequalities give $E_0\le(A+\ln3/h_I)\deg\beta$. Thus $\beta$ has a nonzero rational relation with at most four sites and span at most $2(A+\ln3/h_I)\deg\beta$. The sparse division-line theorem, with fixed term count four, measure bound six and this degree multiplier rounded up, gives a uniform positive lower bound for $\ln M(\alpha)$ as well. Finally, along any sequence of eligible primes with $g\to0$ the original four-term host lifts by its coefficient one-norm at most six and span at most $2Cn$. The resulting unit cannot satisfy that measure bound. This proves the assertion for $Y$. [Sparse division-line theorem](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md)

For the finite-set example, for every fixed odd prime $q\ne3$, let $e=\operatorname{ord}_q(3)$ and $w=v_q(3^e-1)$. Then $q^{(j-w)_+}\mid\operatorname{ord}_{q^j}(3)$ by the lifting-the-exponent identity. For $q=2$ use $2^{(j-2)_+}\mid\operatorname{ord}_{2^j}(3)$. The product of these pairwise coprime powers divides $\operatorname{ord}_Q(3)$, bounding the required index solely in terms of the allowed primes. The single-return argument leaves open unbounded ternary order index.

## What the smaller power must look like at every expanding conjugate

There is also an index-free conclusion for the same single return. If $\min(a,b)/\gcd(a,b)$ is bounded and $a,b\le Cn$, the original binary sums grow exponentially at every sufficiently large eligible prime, uniformly for the prescribed bounds.

For an unscaled native return let $k$ count conjugates $z$ of $\alpha$ with $|z|>1$. Keep $s=\min(a,b)$ and $E=\max(a,b)$. On any sequence with $H=\ln M(\alpha)\to0$ there are absolute constants $c,C_1>0$ such that

~~~math
 \max_{|z|>1}|z^s-\kappa|\le C_1 e^{-c/H},\qquad
 \left|\frac{sH}{k}-\ln 2\right|\le C_1 e^{-c/H}
~~~

for all sufficiently late inputs. The sign $\kappa\in\{2,-2\}$ is common to all the expanding conjugates of an input. In particular even without any order-index condition a hypothetical sequence of slow prime marks with a single observed return at $a,b\le Cn$ must satisfy $\liminf g\min(a,b)\ge\ln2$.

To prove this let $f(z)=(2z+\delta)/(z+2\delta)$. For either $B=f$ or $B=f^{-1}$ the pole $q$ is a signed two and

~~~math
 |B(w)|^2-1=\frac{3(|w|^2-1)}{|w-q|^2},\qquad
 |B(w)-B(\infty)|=\frac{3}{|w-q|}.
~~~

For $1<|w|\le3/2$ the first identity and $1+12(t-1)\le t^{12}$ for $t\ge1$ give $|B(w)|\le |w|^{12}$. Now $d\le E+s\le2E$, and the bound on $s$ from the preceding section gives $E/s\gg1/H$ as $H\to0$. Thus $E>12s$ eventually. At each expanding conjugate $z$, one of $f,f^{-1}$ carries $z^s$ to $z^E$, forcing $|z^s|>3/2$. Use the other map at $w=z^E$. The second identity yields $|z^s-\kappa|\le3/((3/2)^{E/s}-2)$, where $\kappa$ is the value of this other map at infinity. Taking logarithms of the moduli and averaging over the $k$ expanding conjugates gives the asserted estimate. At a slow prime mark the lifted relation has $H\le g+o(g)$ and $k\ge1$, proving the liminf for the ordinary counts.

For the gcd-stripped assertion put $\beta=\alpha^{\gcd(a,b)}$ as above. The estimate excludes $\ln M(\beta)\to0$ when its smaller exponent is bounded. The height comparison then bounds the larger stripped exponent by a constant times $\deg\beta$. The same four-term sparse division-line bound as in the preceding section transfers this positive floor from $\beta$ to $\alpha$, and the all-prime inverse transfers it to the original counts. The remaining single-return case therefore needs both the smaller stripped exponent and the ternary order index to escape fixed bounds.
