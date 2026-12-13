# The first four-site parity return and the six-class sumset test

Let $\alpha$ be a nontorsion reciprocal algebraic unit, let $P$ be its minimal polynomial of degree $d$, and write $f=P\bmod 2$. Let $W$ be the least exponent span of a nonzero polynomial in $\mathbb F_2[T]$ divisible by $f$ with at most four nonzero terms. The span is the largest exponent minus the smallest. Then
```math
             \ln M(\alpha)\ge \frac{\ln(32/5)}8\frac dW .               \tag{1}
```
One can calculate $W$ from the factorization of $f$, including its multiplicities. In particular **if $W\le8d/5$, the strict six-class sumset test passes at every width at this source**. Over the larger class $W\le Cd$ for any fixed $C>0$, the ordinary binary support grows at a uniform exponential rate at every width. This uses a relation in the binary residue ring. Its four coefficients need not lift to a signed return in characteristic zero. Earlier short-power estimates prove a degree-to-span bound for up to six sites with a smaller constant. [Earlier dyadic bound](../../research/lehmer-mahler-measure/six-short-powers-and-the-frobenius-sign-product.md) · [Upper measure cutoff at a six-class failure](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md)

## Exact first span from multiplicative orders

The formula applies to every monic reciprocal $f\in\mathbb F_2[T]$ of positive degree and constant coefficient one. For a nonconstant divisor $g$ write $o(g)$ for the order of $T$ in the unit group of $\mathbb F_2[T]/(g)$, and set $R=o(f)$. The first span is the minimum of all the following available integers.

* Include $R$.
* For each monic factorization $f=gh$ with both factors nonconstant include $o(g)+o(h)$. Common factors between $g$ and $h$ are allowed.
* Include $2R/3$ if the orders of the roots of **all** irreducible factors have the same positive $3$-adic valuation.

The constant polynomial $f=1$ has first span zero. For positive degree no monomial is divisible by $f$. For an irreducible linear $f=T+1$ the first span is one.

To prove the formula remove the common power of $T$ from a word. A binomial has the form $1+T^b$, whose first possible span is $R$. Since $f$ is reciprocal, the reversal of every word divisible by $f$ is again divisible by $f$. Thus a trinomial $1+T^a+T^w$ with $2a\ne w$ gives a shorter binomial on adding its reversal. In the symmetric case $w=2a$, a root of order $r$ is a zero precisely when $r/\gcd(r,a)=3$. Write the multiplicity of each irreducible factor as $e_i$ and its root order as $r_i$. The orders $r_i$ are odd and
```math
             R=2^{\lceil\log_2(\max_i e_i)\rceil}\mathop{\mathrm{lcm}}_i r_i .
```
Indeed the roots of $T^b-1$ have multiplicity $2^{v_2(b)}$. The roots of $1+T^a+T^{2a}$ also have multiplicity $2^{v_2(a)}$, by removing this Frobenius power and differentiating the remaining polynomial. The equations $r_i/\gcd(r_i,a)=3$ require $v_3(r_i)=v_3(a)+1$ for all $i$. If they have this common positive valuation, the least $a$ satisfying both the order and multiplicity conditions is $R/3$.

Write a four-site word as $1+T^a+T^b+T^w$, with $0<a<b<w$. If $a+b=w$, it is $(1+T^a)(1+T^b)$. Otherwise adding its reversal gives, up to a monomial,
```math
            (1+T^{b-a})(1+T^{|w-a-b|}).
```
The two exponents are positive and their sum is strictly less than $w$. This polynomial is nonzero, including when the exponents coincide. Thus a least-span four-site word must already be a product of two binomials. Conversely a product of two binomials has at most four sites. The condition $f\mid(1+T^u)(1+T^v)$ means that the multiplicities of each irreducible factor of $f$ can be allocated between those two factors. If both allocated parts $g,h$ are nonconstant, $u\ge o(g)$ and $v\ge o(h)$. Using these least orders attains a span of $o(g)+o(h)$. If one allocated part is constant, the binomial of span $R$ is available. This proves the formula.

## An integral bound for two binomial factors

Suppose $f\mid(1+T^u)(1+T^v)$ and set $A=\alpha^u$, $B=\alpha^v$. Then $(1-A)(1-B)\in2\mathbb Z[\alpha]$ by division by the monic $P$. For every integer $n\ge1$ one has
```math
         (1-A^n)(1-B^n)\in 2^{1+v_2(n)}\mathbb Z[\alpha].                \tag{2}
```
Indeed write $n=2^t s$ with $s$ odd. Each of the two power differences factors into the difference at $s$ and $t$ factors of the form $1+X^{s2^j}$. Pair corresponding factors at $A$ and $B$. In characteristic two each such pair is a multiple of $(1-A)(1-B)$, since $1+X^k$ is divisible by $1-X$ there. Each of the $t+1$ products is therefore divisible by two in the original order.

Use $V_5(X)=\prod_{i=1}^4(1-X^i)^{5-i}$ of degree 20. The algebraic integer $V_5(A^2)V_5(B^2)$ is nonzero. Applying (2) at $n=2,4,6,8$ with multiplicities $4,3,2,1$ makes it divisible by $2^{25}$. On the unit circle $|V_5|\le5^{5/2}$ by Hadamard on the Vandermonde matrix at the five points $1,X,\ldots,X^4$. The maximum modulus principle, also applied to the reversed polynomial, bounds its absolute value everywhere by $5^{5/2}\max(1,|X|)^{20}$. Taking the field norm gives
```math
             2^{25d}\le5^{5d}M(\alpha)^{40(u+v)} .                       \tag{3}
```
This proves (1) when the minimum is attained by a pair of binomials. For a binomial or a symmetric trinomial giving the minimum, $\alpha^R=1\bmod 2\mathbb Z[\alpha]$ and $R\le3W/2$. The one-period bound gives $R\ln M(\alpha)\ge (d/4)\ln5$. Thus $W\ln M(\alpha)/d\ge(\ln5)/6>(\ln(32/5))/8$, using $5^7>32^3$. [One-period inequality RO3](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere)

More generally put $H=\ln M(\alpha)$. If a product of $r$ binomials $1-T^{h_j}$ of total degree $L$ is divisible modulo a prime $q$ by a divisor of $P\bmod q$ of degree at least $\delta d$, then for every integer $J\ge2$,
```math
            \frac{(J+1)LH}{3d}\ge\delta\ln q-\frac{r\ln J}{J-1}.          \tag{4}
```
No reciprocity is needed in (4). For every $i\ge1$ the same divisor occurs in $\prod_j(1-T^{i h_j})$. The multiplication matrix of that product on $\mathbb Z[\alpha]$ has nullity at least $\delta d$ modulo $q$, by the polynomial gcd formula, so its determinant is divisible by $q^{\lceil\delta d\rceil}$. Apply the same Vandermonde estimate to $\prod_j V_J(\alpha^{h_j})$, where $V_J(X)=\prod_{i=1}^{J-1}(1-X^i)^{J-i}$ has degree $J(J^2-1)/6$. The norm lower bound has exponent at least $\delta dJ(J-1)/2$ at $q$, yielding (4). For fixed $r$, $\delta>0$ and $L\le Cd$, choosing $J$ large enough gives a degree-independent positive measure bound, even when the least single period is much longer than $d$. [Auxiliary Vandermonde estimate](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

## Consequences for the original prime-field counts

Write $\Sigma_b(z)$ for all ordinary binary sums on the first $b$ powers. At a prime $p$ take $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and $x$ of order at least $n$. If there is a collision through width $a$, factoring a witnessing word and selecting an irreducible factor reducing to zero at $x$ gives a nontorsion unit with the same binary partition on the entire prefix. When the selected source is reciprocal and satisfies $W\le Cd$, every $1\le b\le a$ satisfies
```math
 \ln|\Sigma_b(x)|\ge b A\!\left(\frac{\ln(32/5)}{8C}\right),\qquad
 A(s)=\ln\Theta(1)-\ln\Theta(e^{2s}),\quad
 \Theta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}.
```
The same estimate holds at every native width by the binary theta bound. In particular a linear fraction of sites has distinct subset sums, by shattering. At $C=8/5$ equation (1) gives $H\ge5\ln(32/5)/64>\ln(1.1553551)$, since $(32/5)^5>(11553551/10^7)^{64}$. For $a\ge6$ and $m=\lfloor a/6\rfloor$ this proves $|\Sigma_{6m}(x)|^4>|\Sigma_m(x^6)|^5$ throughout this class. An input with no original collision passes directly by counting binary words. [Every-prime lifting statement](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#what-a-failed-comparison-implies-at-the-original-width) · [Finite theta bound and six-class cutoff](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width)

The parity test can also detect a dense word. If a polynomial divisible by $f$ and its reversal differ at exactly two or four positions, their sum is a nonzero parity word on those sites. Its span suffices in the definition of $W$. The remaining possibility includes parity codes with no short word of this kind. The general six-class comparison and the uniform positive fraction for unrestricted sources remain open.

For a concrete algebraic example take $P(X)=X^6-X^4-X^3-X^2+1$. Its trace polynomial is $t^3-4t-1$, with $t=X+X^{-1}$. The cubic is irreducible by the rational root test, has two roots in $(-2,2)$ and one in $(2,5/2)$ by sign changes. Its root field therefore has a real embedding where $t^2-4<0$, which rules out a square discriminant in the trace field. Thus the quadratic $X^2-tX+1$ is irreducible over that field. This proves irreducibility of $P$ over the rationals. Its expanding real root is nontorsion, and $P$ itself is a signed binary collision. Modulo two $f=\Phi_3\Phi_5$ with irreducible factors of orders three and five. The single period is 15, and the formula gives $W=3+5=8<8d/5$. The four sites at $0,3,5,8$ witness the bound. Every sufficiently large eligible scalar reduction of this fixed unit has its native binary partitions on the prescribed prefix, by the signed-word norm bound.

The separation between the two periods can grow without bound. Over $\mathbb F_2$ take $f=\Phi_U\Phi_V$ with $U=3^k$, $V=5^l$ and $k,l\ge1$. Both factors are irreducible: the orders of two modulo $3^k$ and $5^l$ are respectively $2\cdot3^{k-1}$ and $4\cdot5^{l-1}$, by lifting the first powers $2^2-1$ and $2^4-1$ at the corresponding odd primes. Here $R=UV$, $W=U+V$, and $d=2U/3+4V/5$ so $W\le3d/2$. Taking both indices to infinity gives $R/d\to\infty$. The six-class conclusion applies to every reciprocal source with one of these reductions.
