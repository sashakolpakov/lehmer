# An integer from coefficient sections that excludes competitors at every width

Let $P$ be the monic minimal polynomial of an algebraic unit $\alpha$, of degree $d\ge2$, and let $H=\log M(P)$. Fix $2\le u\le d$ such that $\alpha^u$ still has degree $d$. Split the coefficients according to their exponent modulo $u$:
~~~math
 P(T)=\sum_{j=0}^{u-1}T^j P_j(T^u),\qquad
 A_u=\mathbb Z[Y]/(P_0(Y),\ldots,P_{u-1}(Y)).
~~~
The ring $A_u$ is finite; write $b_u=|A_u|$, with the zero ring counted as one. Then
~~~math
 b_u^{\binom u2}\ \mid\ [\mathbb Z[\alpha]:\mathbb Z[\alpha^u]],\qquad
 2(1-1/d)H\ \ge\
 (1-1/u)\frac{u\ln b_u}{d}
 -\frac{\ln d}{u}
 +\frac{\ln|\operatorname{disc}P|}{du}.                          \tag{1}
~~~
The integer uses the whole coefficient word. It can receive independent contributions from many primes, at arbitrary prime-power depths. No factorization of $P$ at auxiliary primes is needed to compute it.

In particular suppose $d\ge20$ and some degree-preserving stride satisfies
~~~math
       u\ge40\log_2(2d),\qquad b_u^{\,2u}\ge 2^d .                  \tag{2}
~~~
Then $P$ has **strictly larger Graeffe score than the degree-ten benchmark at every positive width**. One way to meet the second test is for half the degree of $P\bmod 2$ to lie in a factor $G(T^u)$: the remaining factor is arbitrary, and there is no bound on the number of terms of $G$. A finite collection of different primes can supply the same half-bit threshold, even if each accounts for less.

## The divisibility in the power order

The section containing the coefficient of $T^d$ is monic. The sections cannot have a common nonconstant factor over $\mathbb Q$, since such a factor $G$ would give $G(T^u)\mid P(T)$, and irreducibility would force different conjugates to have the same $u$th power. Thus $A_u$ is finite. Compute it by taking the integral power basis modulo that monic section, adjoining the multiplication matrices of the other sections side by side, and taking the cokernel by Smith normal form. If the monic section is one, the ring is zero.

For $v\mid u$, $v>1$, fix a primitive $v$th root of unity $\zeta$ and put
~~~math
 Q_\zeta(T)=\frac{P(\zeta T)-P(T)}{\zeta-1}
    =\sum_j \frac{\zeta^j-1}{\zeta-1}T^j P_j(T^u)\in\mathbb Z[\zeta][T].
~~~
The ring $\mathbb Z[\zeta][T]/(P,Q_\zeta)$ surjects onto
$(A_u\otimes\mathbb Z[\zeta])[T]/(T^u-Y)$: the two polynomials vanish there and $Y=T^u$ generates the coefficient ring together with $\zeta$. The target has $b_u^{u\varphi(v)}$ elements. The source has order the absolute field norm of $\operatorname{Res}(P,Q_\zeta)$, by the determinant of multiplication in the monic power basis. The resultant is nonzero since the $u$th powers of the conjugates are distinct and the roots are nonzero. Hence $b_u^{u\varphi(v)}$ divides this norm. The quotient by $\zeta-1$ remains integral and is essential at primes dividing $u$.

Multiply over $v\mid u$, $v>1$. For the conjugates $\alpha_i$ of $\alpha$, the diagonal factors $(\zeta\alpha_i-\alpha_i)/(\zeta-1)=\alpha_i$ contribute a unit in the total product. For $i\ne j$ the product of $\zeta\alpha_i-\alpha_j$ over $\zeta^u=1$, $\zeta\ne1$, is, up to sign, $(\alpha_i^u-\alpha_j^u)/(\alpha_i-\alpha_j)$. Writing $P_u$ for the minimal polynomial of $\alpha^u$, we obtain
~~~math
 b_u^{u(u-1)}\ \mid
 \left|\frac{\operatorname{disc}P_u}{\operatorname{disc}P}\right|
 = [\mathbb Z[\alpha]:\mathbb Z[\alpha^u]]^2 .
~~~
This proves the divisibility in (1). The Vandermonde determinant on the powered roots has squared absolute value at most $d^d e^{2(d-1)uH}$ by Hadamard, which gives the inequality there.

The divisibility exponent is sharp for every $u$, including at arbitrarily high prime-power depths. For $s\ge1$ and any integer $m>2$, take $P(T)=T^{us}+mT-1$. Its monic reciprocal $T^{us}-mT^{us-1}-1$ has exactly one root outside the unit circle and none on it, by Rouché on the circle. Every nonconstant monic integral factor of this unit polynomial must contain an outside root, so it is irreducible. Different roots of $P$ have different $u$th powers since $P(\zeta T)-P(T)=m(\zeta-1)T$ for $\zeta^u=1$. The sections give $A_u=(\mathbb Z/m\mathbb Z)[Y]/(Y^s-1)$, so $b_u=m^s$. Each $Q_\zeta=mT$ has absolute resultant $m^{us}$ with $P$, proving exact equality $[\mathbb Z[\alpha]:\mathbb Z[\alpha^u]]=b_u^{\binom u2}$.

Equality also occurs for irreducible reciprocal inputs at unbounded strides. Put $u=2^k-1$ for $k\ge2$ and take $P=T^{u+1}+aT^u+aT+1$ with even $a\ge2$. Modulo two it is $(T+1)^{u+1}$ and $P(1)=2(a+1)$ is twice an odd number, so $P(T+1)$ is Eisenstein at two. The two sections are $1+aY$ and $Y+a$, giving $b_u=a^2-1$. One has $Q_\zeta=T(T^u+a)$ and these polynomials do not vanish at any root of $P$, because $T^u=-a$ leaves $P=1-a^2$. Since $T$ is a unit modulo $P$, imposing $Q_\zeta=0$ there imposes exactly $T^u+a=0$ and $1+aT^u=0$. Thus the surjections above are all isomorphisms, proving equality in the index formula for this reciprocal family.

At each prime $p$, put $g_p=\deg\gcd_j(\overline P_j)$, taking the gcd monic. Every strided divisor $G(T^u)$ of $\overline P$ corresponds to a common divisor $G$ of the sections, by division in $\mathbb F_p[Y]$. Also $A_u/pA_u$ has exactly $p^{g_p}$ elements. Thus one may use $\sum_p (u g_p/d)\ln p$ in place of $(u/d)\ln b_u$ in the lower bound; the Smith group retains further powers of these primes. The earlier complete-congruence estimate assumes that the entire polynomial reduces to a polynomial in $T^u$. [Complete coefficient congruences at a stride](../2026-12-09/when-coefficient-congruences-force-a-power-to-drop-degree.md)

Condition (2) gives $2(1-1/d)H\ge(\ln2)/2-(\ln d+(\ln2)/2)/u\ge19(\ln2)/40$. Hence $M(P)\ge2^{19/80}>1.1763$. If $P_0$ denotes the degree-ten benchmark, its measure is below $1.1763$. At every width $n\ge1$, the score of $P$ is at least $2^dM(P)^n$, whereas the benchmark score is at most $4^{10}M(P_0)^n$. Since $d\ge20$, the comparison is strict. The proof supplies a pointwise exclusion without enumerating widths. The integer $b_u$ can equal one, and no lower bound of the size in (2) has been proved for every competing polynomial. [Score inequalities and benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

## Partial common factors, including at ramified primes

There is a second estimate when the proposed strided polynomial only shares a factor with $\bar P$. The stride $u\ge1$ now need not preserve degree. Write $D=[\mathbb Q(\alpha^u):\mathbb Q]\ge2$. At each of finitely many primes choose a monic test $F_p(Y)\in\mathbb F_p[Y]$ of degree $s_p\ge1$ and set
~~~math
 \delta_p=d^{-1}\deg\gcd(\overline P(T), F_p(T^u)),\qquad
 J_s(z)=\sum_{j\ge1}(z-js)_+ .
~~~
Then
~~~math
 2\sum_p J_{s_p}(\delta_p D)\ln p
 \ \le\ \ln|\operatorname{disc}P_u|
 \ \le\ D\ln D+2(D-1)D\,uH/d .                                     \tag{3}
~~~
Here $P_u$ has each distinct conjugate as a root once. Unlike a bound on the number of distinct residue roots, (3) includes the multiplicities in the gcd over the base field.

For the lower bound, choose any integral monic lift $F$ of the test at $p$. In a splitting field over $\mathbb Q_p$, normalize $v(p)=1$ and list the $D$ distinct conjugates $\beta_i$ of $\alpha^u$. Put $t_i=\min(1,v(F(\beta_i)))$, allowing $v(0)=+\infty$. Then $\sum t_i\ge\delta_p D$. To check this, take a finite unramified extension with sufficiently large residue field, and choose a unit $z$ in it avoiding cancellation of the terms of equal valuation in $F(\beta_i)+pz$ for all $i$. The valuations of these sums are precisely $t_i$. On the unramified integer algebra with basis $1,T,\ldots,T^{d-1}$ modulo $P$, multiplication by $F(T^u)+pz$ has nullity $\delta_p d$ modulo $p$ by polynomial gcd. Its determinant therefore has valuation at least $\delta_p d$. In the determinant over the conjugates each $\beta_i$ appears $d/D$ times. This gives the claimed bound on the sum, also at primes of inseparability.

Compute the Vandermonde on the $\beta_i$ in the monic basis $Y^{j\bmod s_p}F(Y)^{\lfloor j/s_p\rfloor}$, $0\le j<D$. In any determinant term, at level $l\ge1$ the columns with $j\ge l s_p$ contribute at least $(\sum_i t_i-ls_p)_+$ in total valuation, since at most $l s_p$ rows with $t_i\le1$ are omitted. Summing levels bounds the valuation below by $J_{s_p}(\delta_p D)$. Square the determinant and pool the primes. The upper bound in (3) uses $\log M(P_u)=DuH/d$.

In particular $J_s(z)\ge (z^2/s-z)/2$, as follows by writing $z/s$ as its integer and fractional parts. At any one prime, abbreviating its $s_p,\delta_p$ to $s,\delta$, we get
~~~math
 \frac{2us}{d}H\ \ge
 \frac D{D-1}\left(\delta^2\ln p-
            \frac{s}{D}(\delta\ln p+\ln D)\right).                    \tag{4}
~~~
If $us\le C d$ and $s\le\delta^2 D\ln2/(2\ln(2D))$, this gives the positive margin $H\ge\delta^2\ln2/(4C)$ independently of $s$. With $D=d$ the latter size condition follows from $u\ge2C\log_2(2d)/\delta^2$. This permits the test to have arbitrarily many occupied coefficients. [Earlier bound for a fixed number of terms, without a stride hypothesis](../../research/lehmer-mahler-measure/a-sparse-residue-operator-can-kill-only-a-vanishing-fraction-of-the-degree.md)
