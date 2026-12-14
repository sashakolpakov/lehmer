# The worst binary growth among generators of the doubling orbit

For an odd prime $p$ let $`r=\mathop{\mathrm{ord}}_p(2)`$, $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$. For each $u$ coprime to $r$, take the first $a$ powers of $x=2^u\bmod p$. Their ordinary subset sums are the residues of the integers $\sum_{j<a}b_j2^{uj}$ with $`b_j\in\{0,1\}`$, using a positive representative for $u$. Write $Y_a(x)$ for their number and $E_a(x)$ for minus the log of the largest atom under independent fair bits. Let $F(p,x)$ be the fraction of frequencies $\xi\bmod p$ with $|\sum_{j<a}\exp(2\pi i\xi x^j/p)|\ge a-1$.

**It suffices to test the generators of the one subgroup $\langle2\rangle$ at each prime.** Fix $B>0$ and any positive integer $J$. The following frequency bounds have exactly the same admissible exponents $c>0$:

1. At all sufficiently large primes, $F(p,x)\le e^{-ca}$ for every $x$ of order at least $n$.
2. At all sufficiently large primes with $r>B(\ln p)^2$, the same inequality holds for all but at most $J-1$ of the generators of $\langle2\rangle$.

For ordinary sums a corresponding equality holds for the numerical limiting exponents. The lower limit of the $`J`$th smallest value of $a^{-1}\ln Y_a(x)$ among those generators, over the indicated primes, equals the worst limiting binary support exponent over all nontorsion algebraic units. The same holds separately for $a^{-1}E_a(x)$ and the largest-atom exponent. Both infima agree with the corresponding lower limits on the original, unrestricted eligible prime marks. In particular a positive lower bound for the subset-sum growth allowing a fixed number of exceptional generators per prime would settle the full positivity question. An explicit number of exceptions tending to infinity is allowed at the original width $a$, as proved below. The uniform lower bound is open. [Definitions of the native rates and previous two-case reduction](the-binary-growth-exponent-at-prime-roots-of-two.md#counting-ordinary-subsets-at-the-same-primes)

## A finite certificate for infinitely many generator reductions

Let $Q$ be monic integral with constant term $\pm1$. Suppose a prime $b$ divides $Q(2)>0$, and there is a unit $u$ modulo $`\mathop{\mathrm{ord}}_b(2)`$ with $Q(2^u)\ne0\bmod b$, where $b$ is odd. Then there are infinitely many odd primes $p$ for which some prime exponent $t$ satisfies

~~~math
                 Q(2^t)=0\bmod p,\qquad t\nmid p-1.                    \tag{1}
~~~

It follows that $2^t$ is a generator of $\langle2\rangle$.

Suppose instead all such $p$ lie in a finite set $S$. Enlarge $S$ to include $b$, two and the divisors of $Q(2)$. The numbers $Q(2^t)$ are odd. Choose a reference prime $`t_0\equiv u\bmod\mathop{\mathrm{ord}}_b(2)`$ larger than every member of $S$ and large enough that $Q(2^{t_0})>0$. For every odd $l\in S$ put $e_l=1+v_l(Q(2^{t_0}))$. The order of two modulo $l^{e_l}$ divides $(l-1)l^{e_l-1}$ and is thus coprime to $t_0$. Dirichlet's theorem gives unbounded primes $t$ congruent to $t_0$ modulo all those orders. The part $D$ of $Q(2^t)$ supported on $S$ is constant for large such $t$, and $b\nmid D$. Every prime divisor outside $S$ is $1\bmod t$ by the assumed failure of (1). Consequently $D\equiv Q(2^t)\equiv Q(2)\bmod t$ for unbounded $t$. This forces $D=Q(2)$, contradicting $b\mid Q(2)$.

## Producing the certificate without increasing the measure

Fix a nontorsion unit $\alpha$ with monic minimal polynomial $P$, degree $d$, and $H=\ln M(P)>0$. There is an odd prime $k$ such that $Q(T)=P(T^k)$ is irreducible and satisfies the certificate. Its log measure is exactly $H$.

For every sufficiently large prime $k$, $\alpha$ is not a $`k`$th power in $K=\mathbb Q(\alpha)$: any such root would be a unit, and the nonzero vector of $\alpha$ in the free part of the finitely generated unit group cannot be divisible by unbounded primes. For $\beta^k=\alpha$, if $g=[K(\beta):K]<k$, the relative norm gives $`\mathop{\mathrm{Norm}}(\beta)^k=\alpha^g`$. Bézout would make $\alpha$ a $`k`$th power in $K$. Thus $g=k$ and $P(T^k)$ is irreducible. Its root product gives $M(P(T^k))=M(P)$.

There are only finitely many possible primes $b$ at which a root of $P$ could have order $v$ with $\varphi(v)\le d$. Indeed $v\le2\varphi(v)^2$ and each such $b$ divides the fixed nonzero integer $`\mathop{\mathrm{Res}}(P,\Phi_v)`$ (a residue of exact order $v$ has characteristic coprime to $v$). Exclude all these primes and two. At every excluded odd $b$, freeze the valuation of $P(2^k)$ at $v_b(P(2))$ by requiring $k\equiv1$ modulo the order of two modulo $b^{1+v_b(P(2))}$. Dirichlet gives arbitrarily large primes $k$ in these classes. Since $P(2^k)\to+\infty$, it has some new prime divisor $b$. Now $y=2^k\bmod b$ has order $v$ with $\varphi(v)>d$. Some generator $y^u$ of $\langle y\rangle$ fails to be a root of $P$, which has at most $d$ residue roots. We can take $u$ coprime to $`\mathop{\mathrm{ord}}_b(2)`$: reduction of units from a modulus onto the units of any divisor is surjective. Thus $b\mid Q(2)$ but $b\nmid Q(2^u)$, as required. Here $P(2)\ne0$ since two is not an algebraic unit. Choosing $k$ large ensures $Q(2)=P(2^k)>0$.

The field basis $1,\beta,\ldots,\beta^{k-1}$ over $K$ splits an ordinary word at $\beta$ into independent words at $\alpha$, one for each residue class of positions modulo $k$. At width $kv$ the number of sums is exactly $Y_v(\alpha)^k$ and the largest atom is exactly the $`k`$th power of the largest atom at $\alpha$. Concatenation gives subadditivity of both log support and negative log largest atom, so their limiting rates per original position are unchanged.

These reductions have $r/(\ln p)^2\to\infty$. Indeed $\beta$ and two are multiplicatively independent. At the degree-one places in (1) the lattice of exponent relations between them has index $r$. Its shortest nonzero vector has length $\gg_Q\ln p$ by taking norms. If its second minimum were $O_Q(\ln p)$ on a subsequence, two independent $S$-units of height $O_Q(\ln p)$ would both equal one at the same place. The normalized logarithmic gcd there is at least $(\ln p)/\deg Q$, contradicting the Corvaja–Zannier estimate. Minkowski's second theorem gives the claim. The fixed polynomial may depend on the original unit; the exponent threshold $B$ is arbitrary. [Order argument and normalization](the-binary-growth-exponent-at-prime-roots-of-two.md#finding-prime-moduli-for-each-fixed-unit) · [Corvaja–Zannier, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7)

## Forcing several slow generators at the same prime

Take $h=\max(1,\lceil\log_2 J\rceil)$ distinct odd primes $k_i$ in the same progression as above, each with $\alpha\notin K^{k_i}$. Put $b_0=\prod_{i=1}^h k_i$ and $Q(T)=P(T^{b_0})$. The binomial irreducibility argument iterates: adjoining a root of an irreducible $T^{k_i}-\theta$ has relative norm of that root equal to $\theta$ since $k_i$ is odd. If an intermediate root were a $`k_j`$th power in its current field, its norm down to $K$ would make $\alpha$ a $`k_j`$th power in $K$. Thus $Q$ and all compositions $P(T^v)$ for $v\mid b_0$ are irreducible. They preserve $H$ and the two limiting rates. The certificate also applies to $Q$: $b_0\equiv1$ modulo all frozen periods, and by choosing $b_0$ sufficiently large, $P(2^{b_0})$ has a new prime divisor giving $y=2^{b_0}$ of order $v$ with $\varphi(v)>d$. Choose the missing generator $y^u$ as before.

Take a generator $x$ at the unbounded primes supplied by (1) for this $Q$. Set $A=\gcd(b_0,r)$ and $B_0=b_0/A$. For every divisor $e\mid B_0$, use the generators among $x^e\omega$ where $\omega$ ranges over the subgroup of order $A$. In the cyclic group with generator $x$, the exponents are $e+jr/A$, $0\le j<A$. Because $b_0$ is squarefree, $\gcd(e,r)=1$. For a prime $l\mid r$ dividing $r/A$ none of the exponents vanish modulo $l$. At each remaining prime $l\mid A$ just one residue class of $j$ is lost. Consequently each $e$ gives at least $\varphi(A)$ generators, and every one satisfies $(x^e\omega)^{b_0/e}=x^{b_0}$. Distinct $e$ give disjoint sets when $r>b_0$, since otherwise $r$ would divide the nonzero $A(e-e')$ of absolute value below $b_0$. Writing $\tau$ for the number of positive divisors, we obtain at least

~~~math
             \tau(B_0)\varphi(A)\ \ge\ 2^h\ \ge\ J
~~~

distinct generators. Each prime of $b_0$ contributes either two divisor choices or at least two residue choices. The marked polynomials for these generators are $P(T^{b_0/e})$.

For every fixed polynomial here, each reduction has precisely its native binary partition at width $a$ for sufficiently large $p$: the nonzero norm of a signed difference is at most $a^{\deg Q}e^{(a-1)H}<p$. Thus $J$ generators simultaneously attain the specified native limiting rates in the limit. Starting with each fixed $\alpha$ and then taking the infimum proves the upper bounds for the $`J`$th smallest rates. The unrestricted lower bounds follow from the native partition theorem at width $a$. [Native partition theorem](the-binary-growth-exponent-at-prime-roots-of-two.md#counting-ordinary-subsets-at-the-same-primes)

For the frequency bound, if $0<c\le\ln(6/5)$ fails on the full class, the previously recorded obstruction gives a fixed unit with $0<H<c$. If $c>\ln(6/5)$ one may take the degree-ten unit below. At every reduction of each fixed unit polynomial in the construction, the box bound gives $F(p,x)\ge C_Q a^{-\deg Q/2}e^{-aH}$. This eventually exceeds $e^{-ca}$ at all $J$ generators. This proves the stated equivalence for each $c$, including any attained endpoint. [Obstruction and box bound](one-order-interval-for-near-maximal-exponential-sums.md#how-a-failed-exponent-gives-a-fixed-polynomial)

For positivity alone, one may also impose $p\equiv1\bmod8$ and exclude every return $x^j=2$ with $0<|j|\le C\ln p$ for any fixed $C>0$. Start with a unit of arbitrarily small positive log measure and no torsion quotient of distinct conjugates, multiply it by a primitive eighth root of unity, then apply the radical construction. The field of this product contains that root of unity and its log measure is at most four times the original. Every field used in the two cases above contains this initial field, so the degree-one reductions have $p\equiv1\bmod8$. Every generator of $\langle2\rangle$ is then a square. For each resulting fixed polynomial the norm bound $\ln p\le |j|H+(\deg Q)\ln3$ excludes the indicated short returns when $H<1/(2C)$. [Twist and signed-exponent norm bound](the-binary-growth-exponent-at-prime-roots-of-two.md#a-smaller-class-sufficient-for-positivity)

## Allowing a growing number of exceptional generators

Fix $0<\lambda<\ln2$. At the original width $a$ one can discard the $g(p)$ worst generators at every sufficiently large prime, where

~~~math
    g(p)=\left\lfloor\exp\left(\lambda\frac{\ln^{(5)}p}{\ln^{(6)}p}\right)\right\rfloor .
~~~

Here $\ln^{(j)}$ means $j$ successive natural logarithms; only large $p$ matter. Both equalities of limiting binary rates hold for the $`(g(p)+1)`$st smallest values, and the same frequency exponents are admissible with $g(p)$ exceptions. The argument needs a bound on how large the realizing prime can be as $J$ grows.

Fix $P$. The progression imposed on $k_i$ depends only on $P$. Taking the first $h$ permitted odd primes in it, the prime number theorem in this fixed progression gives $k_i\ll_P i\ln(2i)$, and hence $\ln b_0\le(1+o_P(1))h\ln h$. Put $D=db_0$. The auxiliary prime $b$ is at most $Q(2)\le\exp(O_P(D))$. Take $X=\lceil\exp(\exp(D(\ln(2D))^2))\rceil$, and let $S$ consist of all primes up to $X$. The construction above produces a prime in the range

~~~math
                  X\lt p\le \exp\big(\exp(X^{C})\big)                       \tag{4}
~~~

for a constant $C$ independent of $J$.

To verify (4), use Linnik's theorem in the following form. A reduced class modulo $M$ contains a prime greater than $Y$ and at most $(2M(Y+M+1))^{O(1)}$. Indeed take an odd representative $R$ of the class with $Y<R\le Y+2M+2$ and additionally prescribe its residue modulo the least power of two greater than $R$. The combined class is reduced, its least positive member exceeds $Y$, and Linnik's least-prime bound applies. Thus the reference prime $t_0$ in the auxiliary class modulo $`\mathop{\mathrm{ord}}_b(2)`$ may satisfy $X<t_0\le X^{O(1)}$. For $e_l=1+v_l(Q(2^{t_0}))$ at the odd $l\in S$, the modulus $M$ locking all the valuations has $\ln M\ll X\ln X+\ln Q(2^{t_0})\ll_P X\ln X+D t_0$. This follows by bounding it by the product of $(l-1)l^{e_l-1}$. The fixed $S$-part $E$ is at most $Q(2^{t_0})$ and misses $b$. Take the final prime $t\equiv t_0\bmod M$ greater than $Q(2^{t_0})+Q(2)$ by the same least-prime bound. Then $t\le\exp(X^{O(1)})$ and $E\not\equiv Q(2)\bmod t$. Some $p\mid Q(2^t)$ outside $S$ must therefore satisfy $p\not\equiv1\bmod t$. The upper bound $p\le Q(2^t)\le\exp(O_P(Dt))$ gives (4). [Linnik's least-prime theorem and a quantitative refinement](https://arxiv.org/abs/0906.2749)

By (4), $\ln^{(5)}p\le\ln D+2\ln\ln(2D)+O_P(1)\le(1+o_P(1))h\ln h$. Monotonicity of $v/\ln v$ for $v>e$ then gives $\ln^{(5)}p/\ln^{(6)}p\le(1+o_P(1))h$. Hence $g(p)=o(J)$ since $\ln J=(h+O(1))\ln2$. Meanwhile $a\gg D(\ln(2D))^2$, $D\ln(2a)=o(a)$, and $a^D e^{aH}<p$. The fixed-source order argument below gives $r>b_0$ eventually. Each of the $J$ generators $y$ satisfies $y^v=x^{b_0}$ for some $v\mid b_0$, with $x^{b_0}$ a root of the original $P$. The ordinary words for $P(T^v)$ split into $v$ independent native lanes at $\alpha$, of lengths $\lfloor a/v\rfloor$ or $\lceil a/v\rceil$. Their minimum length tends to infinity uniformly. The norm test gives the same partition at $y$, proving convergence to the two limiting binary rates uniformly over the $J$ generators.

For the frequency count, the ellipsoid bound for a marked irreducible polynomial of degree $d'\le D\le a$ gives $`F(p,y)\ge(\sqrt2\,\pi\sqrt{ad'})^{-d'}e^{-(a-1)H}`$. Thus the loss beyond $aH$ in $-\ln F$ is $O(D\ln(2a))=o(a)$. The large-order argument uses the **fixed** source $\alpha$ at $x^{b_0}$: its reduction and two generate $\langle2\rangle$, and their native multiplicative independence is fixed as $J$ varies. Hence $r/(\ln p)^2\to\infty$. With $J>g(p)$ eventually, every forbidden exponent still fails after the allowed deletions. For the optional square and long-return restrictions use the fixed initial twisted source at $x^{b_0}$ to force $p\equiv1\bmod8$; the norm error $D\ln3$ is $o(\ln p)$. [Ellipsoid lower bound with explicit degree dependence](the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)

## How far apart two colliding generator choices must be

There is a pointwise restriction inside this one subgroup. Suppose the stride $u$ has a signed collision at width $a$. Take a monic unit factor $P_0$ of the trimmed return vanishing at $2^u\bmod p$, and put $d_0=\deg P_0<a$, $H_0=\ln M(P_0)\le\tfrac12\ln a$. For any nonzero integer $h$ the stride $u+h$ has **all $2^w$ sums distinct** if

~~~math
       d_0\ln w+(w-1)(H_0+d_0|h|\ln2)<\ln p.                          \tag{2}
~~~

Indeed a return $D$ at the new stride would make $p$ divide the resultant of $P_0(T)$ and $D(2^hT)$, clearing denominators by $2^{|h|\deg D}$ for $h<0$. This resultant is nonzero: the number $2^h\theta$ at a unit root $\theta$ of $P_0$ fails to be a unit at two, whereas every root of a trimmed signed return is a unit. The conjugate product bounds the logarithm of the absolute resultant by the left side of (2). In particular cyclic stride distance at most $\ln p/(2a^2)$ from a colliding stride guarantees full support at width $a$ for all sufficiently large primes, except at the stride itself. This statement also covers neighboring strides that do not generate the group.

## An order range where all the binary sums are distinct

At the original width, independently of any density estimate, every generator has full support whenever

~~~math
       r < \frac{(\ln p-a\ln2)^2}{a\ln a\,\ln2}                          \tag{3}
~~~

for sufficiently large $p$. To see this, a collision at $x=2^u$ gives a nontorsion unit factor $P_0$ as in (2): a cyclotomic factor would give $r\le2a^2<\log_2(p+1)\le r$. Write $\theta$ for a root of $P_0$. For each nonzero pair $(i,j)$ with $iu+j=0\bmod r$ the nonzero algebraic integer $\theta^i2^{\max(j,0)}-2^{\max(-j,0)}$ has norm divisible by $p$. Unit integrality allows negative $i$. Therefore

~~~math
       \ln p \le d_0\ln2+|i| H_0+d_0 |j|\ln2 .
~~~

The relation lattice has covolume $r$. Its open diamond $|i|H_0+d_0|j|\ln2<\ln p-d_0\ln2$ contains no nonzero lattice point and has area at most $4r$ by Minkowski. Since $d_0<a$ and $H_0\le\tfrac12\ln a$, (3) follows. The individual relation test applies even at larger orders whenever a suitable lattice point is known.

For a stronger density statement, fix any integer width $w(p)\ge1$ with $w(p)=o(\ln p)$ and any nonnegative $\eta(p)\to0$. Outside a set of primes of relative density zero, **every** generator at every prime with $r\le p^{2/3+\eta(p)}$ has $2^{w(p)}$ different sums. The density assertion is over all primes; the proof supplies no estimate for the proportion of primes satisfying the order cutoff.

On $X<p\le2X$ let $T$ be the maximum of $2$ and the prescribed widths and put $Y=X^{2/3}3^{-2T/3}(\ln X)^{-10}$. Primes with $r\le2T^2$ divide the product of $2^j-1$ through $j=2T^2$, whose logarithm is $O(T^4)=o(X)$. For all other primes a signed collision at width $T$ supplies a nontorsion irreducible unit factor $P_0$. There are at most $T3^T$ such candidate factors, each with degree at most $T$ and logarithmic measure at most $\tfrac12\ln T$. If $r\le Y$, pigeonholing pairs in the box $0\le i,j\le\lceil\sqrt Y\rceil$ gives a nonzero relation with both coordinates of absolute value at most $\lceil\sqrt Y\rceil$. For each candidate polynomial and possible relation take the integer norm in the preceding paragraph. No norm vanishes since a nontorsion unit and two are multiplicatively independent. There are $O(Y)$ exponent pairs. The logarithm of the product of the absolute norms is $O(3^T T^2Y^{3/2})=o(X)$, so their prime divisors account for $o(X/\ln X)$ primes in the dyad.

To pass from $Y$ to $Z=(2X)^{2/3+\sup_{X<p\le2X}\eta(p)}$, use the divisor $(p-1)/r$ of the shifted prime. It lies between $(X-1)/Z$ and $2X/Y$, two quantities of size $X^{1/3+o(1)}$. The ratio of their logarithms tends to one and the lower endpoint lies below $\sqrt X$. Ford's shifted-prime divisor bound gives $o(X/\ln X)$ primes in this remaining strip. Enlarging endpoints by fixed factors handles inclusions at the boundary. Summing the dyadic bounds proves the assertion. At $w=a$ this gives $`F(p,x)\le e^4\,2^{-(a-1)}`$ by the Fourier collision bound, since the first $a-1$ sites are dissociated as well. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Use of the shrinking divisor interval](the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md#excluding-short-congruences-at-all-these-orders) · [Fourier collision bound](when-binary-subset-sums-fill-a-cyclic-modulus-at-a-root-of-two.md#near-maximal-frequencies-at-the-original-prefix)

## Finite certificate without real conjugates

Let $V=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The polynomial $P(T)=V(-T^2)$ is irreducible of degree $20$ with no real roots. Set $Q=P(T^3)$. At $b=59$ we have $Q(2)=0\bmod59$ but $Q(2^3)=49\bmod59$, with $`\gcd(3,\mathop{\mathrm{ord}}_{59}(2))=1`$. This one comparison certifies infinitely many prime reductions of $Q$ that generate the doubling subgroup. For example $p=1093$ gives $x=2^5=32$ of order $`364=\mathop{\mathrm{ord}}_{1093}(2)`$.

~~~gp
V=T^10+T^9-T^7-T^6-T^5-T^4-T^3+T+1; P=subst(V,T,-T^2); Q=subst(P,T,T^3);
if(!polisirreducible(P)||polsturm(P)!=0||!polisirreducible(Q),error("fields"));
if(subst(Q,T,2)%59!=0||subst(Q,T,8)%59!=49||znorder(Mod(2,59))!=58,error("certificate"));
p=1093; z=Mod(32,p); if(!isprime(p)||subst(Q,T,z)!=0||(p-1)%5==0||znorder(z)!=364||znorder(Mod(2,p))!=364,error("generator"));
~~~
