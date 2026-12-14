# Counting common factors with one prescribed exponent gcd

At width $a$, take two tests of the following form. Choose $m$ positions from $0,\ldots,a-1$ and a monic binary polynomial $Q$ of degree $t$. The list for that test consists of the nonzero polynomials supported on those positions with coefficients $0,\pm1$ whose binary reductions are divisible by $Q$. Let $D_a$ be the squarefree common part over the rationals of the products of the two lists, with the monomial and all cyclotomic factors removed. An empty product is one. Each remaining irreducible factor $U$ is a monic unit polynomial. Denote by $g(U)$ the gcd of its positive exponents with nonzero coefficients. For $h\ge1$ put
```math
      N_a(h)=\#\{U\text{ monic irreducible over }\mathbb Q:
                                U\mid D_a,\ g(U)=h\}.
```
Assume $(m-t)\ln2/a\to\tau>0$ along the tested widths. In particular $\tau=(\theta/8)\ln2$ for $m=\lfloor\theta a\rfloor$ and $t=\lfloor7m/8\rfloor$. If no word in one list vanishes at a scalar, the pair of readings consisting of an ordinary binary subset sum and its binary indicator modulo $Q$ distinguishes all $2^m$ subsets. Thus its original power list has at least $2^{m-t}$ distinct subset sums. [Two divisibility tests and their ordinary gcd](two-binary-polynomial-divisibility-tests-at-each-original-width.md)

**It suffices to bound the count at one exponent gcd.** On any unbounded sequence of widths, choose a positive integer $h_a=o(a)$. If $N_a(h_a)=0$ there, every nontorsion algebraic unit has logarithmic measure at least $\tau$. If $N_a(h_a)\le B$ there for a fixed integer $B\ge0$, the following explicit gap holds even when the counts at every other gcd are unrestricted. Let $u_n$ be the $`n`$th member, counted with repetitions, of the nondecreasing list of $\varphi(j)$ for squarefree $j\ge1$, including $j=1$. Then every nontorsion unit satisfies
```math
                         \ln M\ \ge\ \tau/u_{B+1}.
```
For $B=0,1$ the gap is $\tau$ since $\varphi(1)=\varphi(2)=1$. In general $u_{B+1}\le2(B+1)$. Indeed $\varphi(j)\le j$, and the fraction of integers through $n$ divisible by a prime square is bounded by $1/4+\sum_{k\ge1}(2k+1)^{-2}<1/2$, since $(2k+1)^{-2}<1/(4k(k+1))$. The sorted list is well defined since $\varphi(j)\ge\sqrt{j/2}$ for squarefree $j$, by multiplying $(q-1)^2\ge q$ over odd prime divisors.
A gap $H_0>0$ gives at least $0.67a/\lceil\ln23/(2H_0)\rceil$ positions with distinct binary sums at every sufficiently large eligible prime. Conversely, a uniform gap gives menus with $D_a=1$ at a fixed positive mask density. The one-gcd criterion is therefore equivalent to uniform positive growth. Finding such a sequence at fixed density remains open. [Selection bound](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) · [Menus in the presence of a gap](two-binary-polynomial-divisibility-tests-at-each-original-width.md#one-ordinary-gcd-and-how-many-exceptions-it-can-have)

## Normalizing the source and keeping every stride

Start with a nontorsion unit of logarithmic measure $H$ and degree $d$. Group its distinct conjugates whenever their quotient is a root of unity. The groups have a common size $v$ by Galois transitivity. Take the product $b$ in one group. Its distinct conjugates are the products for all groups. Each is a root of unity times the $`v`$th power of a representative. Quotients between products from different groups cannot be roots of unity. Counting the exterior moduli gives $\ln M(b)=H$, and every positive power of $b$ generates $K=\mathbb Q(b)$. In the free part of the unit group of $K$ write $b=\xi\alpha^g$ with $g\ge1$, $\xi$ torsion and the class of $\alpha$ primitive. For each $n\ge1$ a positive power of $b$ belongs to $\mathbb Q(\alpha^n)$, so $\mathbb Q(\alpha^n)=K$. In particular $\ln M(\alpha)=H/g$ and $[K:\mathbb Q]\le d$. [Products of classes of conjugates](../2026-12-13/how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md#a-different-failing-polynomial-for-every-pair-of-indices) · [Primitive unit and relative norm](../2026-12-13/choosing-one-power-in-every-block-of-equal-size.md#independent-powers-in-the-converse-construction)

Let $P$ be the minimal polynomial of $\alpha$. Its exponent gcd is one. Otherwise its complex roots are invariant under a nontrivial root-of-unity rotation, whereas all positive powers of $\alpha$ have the same degree as $\alpha$. Also $P(T^h)$ is irreducible for every $h\ge1$. For any $\beta^h=\alpha$, let $e=[K(\beta):K]\le h$. The equation $N(\beta)^h=\alpha^e$ in the free unit lattice of $K$ implies $h\mid e$, proving equality. Consequently $P(T^h)$ is a single factor with exponent gcd exactly $h$ and degree $h\deg P$. The same conclusions hold for $-\alpha$, whose conjugates are disjoint from those of $\alpha$.

If $\ln M(P)<\tau$, fix $\epsilon>0$ with $\ln M(P)+\epsilon<\tau$. For all lengths $L$ larger than a constant $L_0(P,\epsilon)$ the first $L$ powers of $\alpha$ have at most $\exp((\ln M(P)+\epsilon)L)$ distinct subset sums. This follows by counting lattice points in the power-basis parallelepiped as below. For $h\le a/(L_0+1)$ split the powers of $\beta$ by their exponents modulo $h$. Each lane uses a scalar multiple of a list of at least $L_0$ powers of $\alpha$ or a conjugate. Multiplying their counts gives fewer than $2^{m-t}$ distinct sums for all sufficiently large tested widths. Both tests fail. Hence $P(T^h)\mid D_a$ **for every** such $h$, including the prescribed $h_a$. The two sources $\pm\alpha$ already prove the gap when $B\le1$. The argument applies to each member of any fixed finite family of such source polynomials by taking the largest $L_0$.

## Producing distinct factors at the same gcd

Write $w=|\mu(K)|$ for the number of roots of unity in $K$. Fix a real $T\ge1$ and let $j$ range over the squarefree positive integers coprime to $w$ with $\varphi(j)\le T$. This is a finite list. To $j$ associate the abelian Galois extension $L_j=K(\zeta_j)$, for a primitive $`j`$th root of unity. Group indices for which the fields $L_j$ are equal inside one algebraic closure. For each group use a single $L$ and $`G=\mathop{\mathrm{Gal}}(L/K)`$. Choose a unit $\gamma$ primitive modulo torsion in $L$ with $\alpha=\xi\gamma^u$ for a root of unity $\xi$ and an integer $u\ge1$.

We first adjust $\gamma$ by a root of unity within $L$. For every prime $q$ dividing an index in the group, $K$ does not contain $\zeta_q$ since $q\nmid w$. Some $\rho\in G$ moves it. On the cyclic $q$-primary roots of unity of $L$, the automorphism $\rho$ acts by an integer exponent $A$ with $q\nmid A-1$. Every $\sigma\gamma/\gamma$ is torsion, by its $`u`$th power. Write $v_\sigma$ for its $q$-primary component. The identities $v_{\rho\sigma}=v_\rho\rho(v_\sigma)$ and $v_{\sigma\rho}=v_\sigma\sigma(v_\rho)$ give
```math
                  v_\sigma^{A-1}=\sigma(v_\rho)/v_\rho .
```
Raising to $A-1$ is invertible on this finite cyclic group. Multiplying $\gamma$ by the unique $q$-primary root of unity $z_q$ with $z_q^{A-1}=v_\rho^{-1}$ kills the $q$-primary component of every $\sigma\gamma/\gamma$. Make all these adjustments simultaneously, using each $z_q$ once. The resulting $\gamma$ is still primitive modulo torsion. Absorb the correction into $\xi$.

For each such $q$ fix a generator $\lambda_q$ of the full $q$-primary group of roots of unity in $L$. For every $j$ in this group of fields and every $\omega\in\mu(K)$ take
```math
                         b_{j,\omega}=\omega\gamma\prod_{q\mid j}\lambda_q .
```
Its absolute logarithmic height is $h(\alpha)/u$ and its degree is at most $[K:\mathbb Q]\varphi(j)$. Its logarithmic Mahler measure is consequently at most $T\ln M(\alpha)$. It is primitive in the free unit lattice of $L$ and thus $X^h-b_{j,\omega}$ is irreducible over $L$ for every $h$ by the relative norm argument. This also gives irreducibility over its own field. Every positive power of $b_{j,\omega}$ generates a field containing $K$ since a further positive power is a positive power of $\alpha$.

Write $b=b_{j,\omega}$. For $\sigma\in G$ moving a primitive $`q`$th root with $q\mid j$, the ratio $\sigma b/b$ has a nontrivial $q$-primary component. Indeed $\sigma\lambda_q/\lambda_q$ has the full $q$-primary order, and the adjustment of $\gamma$ eliminates any cancellation. Every nonidentity $\sigma$ moves some such root, since $j$ is squarefree and $L=K(\zeta_j)$. Therefore $\mathbb Q(b)=L$. Any conjugate of $b$ with torsion quotient to $b$ comes from $G$, since the corresponding embedding fixes a positive power of $b$ and thus fixes $K$. If a prime $r$ divided the exponent gcd of the minimal polynomial, an entire rotation orbit of size $r$ would consist of such conjugates. All their automorphisms fix every $\zeta_q$ with $q\mid j$ and $q\ne r$, since each ratio within this orbit is an $`r`$th root of unity. If $r\nmid j$ only the identity remains. If $r\mid j$ this subgroup has order at most $r-1$ since it acts faithfully on $\zeta_r$. Both possibilities rule out the orbit. Thus each minimal polynomial has exponent gcd one.

The polynomials for different pairs $(j,\omega)$ are distinct. Conjugate units have the same height, so their values of $u$ must agree. For sufficiently divisible $N$ their $`uN`$th powers both equal the same $\alpha^N$. Any conjugating embedding thus fixes $K$. Normality over $K$ implies the two fields $L$ coincide, and hence both candidates used the same adjusted $\gamma$. If $j$ differs, take a prime dividing just one index. Only the associated candidate has the corresponding primary twist, which stays nontrivial under any automorphism. The adjusted ratio from $\gamma$ has trivial component there and all $\omega$ have order coprime to that prime. Equal indices force the automorphism to be the identity by the same calculation for every $q\mid j$. Then the two choices of $\omega$ agree.

This supplies $w$ sources for each squarefree $j$ coprime to $w$ with $\varphi(j)\le T$. There are in total at least as many sources as all squarefree $n$ with $\varphi(n)\le T$. To see this, remove the primes of $w$ from $n$ to obtain such a $j$. At most $`2^{\#\{q\text{ prime}:q\mid w\}}\le w`$ choices of removed product map to any one $j$. Now take $T=u_{B+1}$. If the asserted gap failed, at least $B+1$ distinct fixed source polynomials would all have measure below the test threshold in logarithmic units. Their $`h_a`$th substitutions would force $N_a(h_a)\ge B+1$ on every sufficiently large tested row. This proves the bound.

For an explicit twist take $\alpha=(1+\sqrt5)/2$ and a primitive cube root $\zeta$. The two conjugates $y$ of $\alpha$ have sum one and product $-1$. Multiplying $X^2+yX+y^2$ over them gives $U=X^4+X^3+2X^2-X+1$ for $\zeta\alpha$. The two signs yield different polynomials. The exact checks below include the first 33 substitutions of this example.

## A finite certificate using short residue polynomials

For each signed word $F$ in either test write
```math
           F(T)=\sum_{r=0}^{h-1}T^r F_r(T^h),\qquad
           G_{F,h}=\gcd_{r:F_r\ne0}F_r .
```
For a polynomial $P$, $P(T^h)\mid F(T)$ holds precisely when $P\mid G_{F,h}$, by uniqueness of this residue-class decomposition. Form the monic lcm of $G_{F,h}$ for each of the two lists, with empty lcm one, and take the gcd of these two lcms. Its irreducible factors are the polynomials $P$ for which some word in each list is divisible by $P(T^h)$. To count $N_a(h)$, retain only nontorsion irreducibles $P$ of exponent gcd one for which $P(T^h)$ is irreducible. Each contributes exactly one. The individual residue polynomials have degree at most $\lfloor(a-1)/h\rfloor$.

At one width suppose $dh\le a$ and there are no exceptional factors of gcd $h$ and degree at most $dh$. Then **every nontorsion unit of degree at most $d$** satisfies
```math
                 \ln M\ge\frac{(m-t)\ln2-dh\ln(6a/h)}a .
```
Normalize the source as above. Its degree $d'\le d$ and measure do not increase, and its $P(T^h)$ is absent. One test passes at a root of this polynomial. The $h$ lane lengths $L_i$ sum to $a$ and each is at least $d'$. At length $L\ge d'$ the power-basis lattice estimate bounds the number of sums by $(6L)^{d'}M(P)^L$. Indeed the translates of a centered fundamental cell around the distinct sums fit in a box of volume at most $(3L)^{d'}M(P)^{L-1}$, and the cell volume is at least $2^{-d'/2}$. The product of the $h$ bounds is at most $(6a/h)^{d'h}M(P)^a$ by the arithmetic-geometric mean. Compare with the passing bound $2^{m-t}$. [Finite cell estimate and conjugate-coordinate box](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

## Repeating a complete finite row on independent residue classes

Suppose $I_j,Q_j$ form a complete row at width $w$ over all nontorsion units, so every such input passes one of the two tests. At width $ws$ choose positions $si+r$ for $i\in I_j$ and $0\le r<s$, and use the binary divisor $Q_j(T^s)$. Divisibility by this polynomial separates into the $s$ residue classes. If a mark has irreducible minimal polynomial $R(T^s)$, integer vanishing separates into the same classes. A passing test at a root of $R$ therefore passes at the larger mark. All such marks have at least $2^{s(m-t)}$ distinct subset sums at this width. Every exponent gcd divisible by $s$ is absent from the common noncyclotomic factors. Indeed any such irreducible is $R(T^s)$ for irreducible nontorsion $R$.

For the complete width-32 row take both masks to be the full interval and
```math
 Q_1=T^{28}+T+1,\qquad Q_2=T^{28}+T^{27}+T^{25}+T^{12}+T^3+T+1 .
```
The corresponding root orders in the degree-28 binary field are $17895697$ and $89478485$. Both are divisible by 29, and $2^{28}-1$ has 29-adic valuation one. For $s=29^j$ both substituted divisors remain irreducible. In fact a root $v$ with $v^s$ of either original order has order divisible by $29^{j+1}$. If $e$ is its relative degree over the degree-28 field, the binomial expansion gives $v_{29}(2^{28e}-1)=1+v_{29}(e)$. Thus $s\mid e$ and $e\le s$ gives equality. The masks at these unbounded widths guarantee $2^{4s}$ distinct sums at every mark with full relative degree $s$ over its $`s`$th power. The gcd excluded by this construction is $a/32$. The criterion for the uniform gap requires $h_a/a\to0$. [Complete finite row](two-binary-polynomial-divisibility-tests-at-each-original-width.md#a-finite-check-of-the-readings)

```gp
Q=[x^28+x+1,x^28+x^27+x^25+x^12+x^3+x+1]; orders=[17895697,89478485];
for(j=1,2,my(F=Mod(1,2)*Q[j]);if(!polisirreducible(F)||fforder(ffgen(F,'u))!=orders[j]||valuation(orders[j],29)!=1,error("binary root order")));
if(valuation(2^28-1,29)!=1,error("initial degree"));
P=x^3-x-1; h=5; F=subst(P,x,x^h)*(1+x+x^2*subst(x+1,x,x^h));
lanes=vector(h,r,Polrev(vector(1+(poldegree(F)\h),i,polcoef(F,h*(i-1)+r-1))));
if(gcd(lanes)!=P||!polisirreducible(subst(P,x,x^h)),error("lane divisibility"));
U=x^4+x^3+2*x^2-x+1;
if(polresultant(y^2-y-1,x^2+y*x+y^2,y)!=U||subst(U,x,-x)==U,error("odd-prime twist"));
for(h=1,33,if(!polisirreducible(subst(U,x,x^h)),error("radical of twist")));
```
