# A relative totient obstruction and separated windows of powers

Let $p$ be an $n$-bit prime and let $x$ be a nonzero residue of order $r\ge n$. Write $`Y_m=\sum_{i=0}^{m-1}\{0,x^i\}`$ and $`s=(\ln|Y_n|)/n`$. Suppose a nontorsion algebraic unit $\alpha$ reduces to $x$ at a prime above $p$, and write

~~~math
   K=\mathbb Q(\alpha),\qquad d=[K:\mathbb Q],\qquad H=\ln M(\alpha).
~~~

We assume

~~~math
 H\to0,\qquad d\ln n=o(n),\qquad H\varphi(r)=O(\ln p).
                                                                    \tag{1}
~~~

This is the part of the [totient obstruction](a-totient-obstruction-at-minimizing-multipliers.md) where the order still has room to be close to the lower bound. Fix $`0<\delta<1`$. We allow every divisor $a\mid r$ with $a\le n^{1-\delta}$. Put

~~~math
 E=K\cap\mathbb Q(\zeta_a),\qquad e=[E:\mathbb Q].
~~~

**Theorem.** Uniformly for the indicated divisors,

~~~math
                \boxed{\displaystyle
           H\varphi(r)\ge (2-o(1))e\ln p .}                          \tag{2}
~~~

Thus at $H\varphi(r)\sim2\ln p$ every such intersection is trivial. For instance the order cannot be divisible by the conductor of any nontrivial abelian subfield of $K$ of conductor at most $n^{1-\delta}$. Below we deduce exact independence for many windows evenly spaced along the orbit.

## Inversion on the cyclotomic part

For small $H$, the involution $\iota$ of $K$ sending $\alpha$ to its inverse exists and restricts to complex conjugation on **every** abelian subfield $E$ of $K$. Here is a proof that does not require a unit-circle conjugate.

Write $P$ for the monic minimal polynomial of $\alpha$ over $E$, of degree $l$, and $b=P(0)$, a unit of $`\mathcal O_E`$. Its conjugates $P^\sigma$ over the embeddings of $E$ multiply to the rational minimal polynomial. Thus in each embedding $\ln M(P^\sigma)\le H$ and $`e^{-H}\le |\sigma b|\le e^H`$. The lower bound follows from the product of the absolute constant terms being one.

Compare $P/b$ and $Q(Z)=Z^l\overline{P}(1/Z)$. Both have coefficients in $`\mathcal O_E`$ and have constant term one. Complex conjugation commutes with all embeddings of $E$. If the polynomials differ, let $u$ be the first nonzero coefficient of their difference. At any embedding, form a polynomial $O$ with boundary modulus $`|P^\sigma|`$ by replacing each factor $Z-z$ with $`|z|<1`$ by $1-\bar z Z$ and adjusting the phase so $O(0)=M(P^\sigma)$. The two quotients of $(P/b)^\sigma$ and $Q^\sigma$ by $O$ have no poles in the closed disk, after canceling common boundary roots. Their squared boundary norms for normalized circle measure are $`|\sigma b|^{-2}`$ and $1$. They have the same constant term $1/O(0)$, and the first nonzero coefficient of their difference is $\sigma u/O(0)$. Parseval and the triangle inequality therefore give

~~~math
 |\sigma u|\le e^H\left(\sqrt{e^{2H}-e^{-2H}}+
                                  \sqrt{1-e^{-2H}}\right)<1
~~~

for sufficiently small $H$. This contradicts integrality of the nonzero norm of $u$. Hence $P/b=Q$. Applying complex conjugation on $E$ and taking $\alpha$ to $\alpha^{-1}$ respects the minimal polynomial, giving the asserted involution.

## Picking a part of the primitive roots

Fix a reduction into $`\overline{\mathbb F}_p`$ taking $\alpha$ to $x$, and let $\tau$ be the primitive $`r`$th root reducing to $x$. This exists uniquely since $r\mid p-1$. The restrictions of automorphisms fixing $E$ to $`\mathbb Q(\zeta_a)`$ form a subgroup $U$ of $(\mathbb Z/a\mathbb Z)^\times$ of index $e$. Use the monic polynomial

~~~math
     R(T)=\prod_{b\in(\mathbb Z/r\mathbb Z)^\times,\ b\bmod a\in U}
                           (T-\tau^b)\in\mathcal O_E[T],
             \qquad f=\deg R=\varphi(r)/e .
~~~

The reduction of $R$ vanishes at $x$, and the reduction of $\iota(R)$ vanishes at $x^{-1}$. These statements hold also after multiplying the indicated argument by the reduction of a root $\xi$ with $\xi^{r/a}=1$, provided $\tau\xi$ or $\tau^{-1}\xi$ respectively is primitive of order $r$. This follows by writing $\xi=\tau^u$ with $a\mid u$.

We have $r\le n^{1+o(1)}$. Indeed the [log measure lower bound (3)](the-second-term-in-the-fourth-root-bound.md) for degree $d\le n$ gives $1/H\ll(\ln n)^3$. By (1) we get $\varphi(r)\ll n(\ln n)^3$, and $r/\varphi(r)\ll\ln\ln(3r)$. Write $d'=[\mathbb Q(\alpha^r):\mathbb Q]$. Since $\alpha^r-1$ reduces to zero and is nonzero, its norm from this smaller field gives

~~~math
             \ln p\le d'\ln2+(d'/d)rH,\qquad
                   d/d'\ll\ln\ln(3n).
~~~

Here $d'\le d=o(n)$ and $rH\ll n\ln\ln(3n)$ by (1).

The absolute norm from $K$ of $R(\alpha)$ is at least $p^2$. The value is nonzero since $\alpha$ is nontorsion. The identity and the distinct embedding $\iota$ each contribute valuation at least one, by the two reductions above. Indeed $p$ is unramified in $`K(\zeta_r)`$. The minimal polynomial discriminant has absolute value at most $d^d\exp(2dH)=\exp(o(n))$ by Hadamard on the Vandermonde matrix, so $p$ is unramified in $K$. The cyclotomic field is also unramified at $p$ since $p\nmid r$.

## A relative resultant at smaller degree

Suppose $d'\le n^{1-\delta/2}$. Use the relative minimal polynomial $P$ of degree $l=d/e$ above and put $t=\lceil n^{\delta/4}\rceil$, $L=tl+f$. For each embedding $\sigma$ of $E$ form the square evaluation matrix on $1,T,\ldots,T^{L-1}$ using the roots of $P^\sigma$ with multiplicity $t$ and the roots of $R^\sigma$ with multiplicity one. At a repeated node take divided derivatives of orders $0,\ldots,t-1$. The two sets of roots are disjoint. By the confluent Vandermonde formula the absolute determinant is

~~~math
    |\mathop{\mathrm{disc}}(P^\sigma)|^{t^2/2}
    |\mathop{\mathrm{disc}}(R^\sigma)|^{1/2}
    |\mathop{\mathrm{Res}}(P^\sigma,R^\sigma)|^t .
~~~

For instance, split each repeated node into $t$ distinct nearby nodes. Divide the ordinary Vandermonde determinant by the Vandermonde factors within each cluster and pass to the limit by divided differences. The products over $\sigma$ of the two absolute discriminants are each at least one by integrality. The product of the absolute resultants is $`|N_{K/\mathbb Q}R(\alpha)|`$.

The row for order $j$ at a node $z$ has Euclidean norm at most $`L^{j+1/2}\max(1,|z|)^{L-1}`$. The exponent from one repeated root is $`\sum_{j=0}^{t-1}(j+1/2)=t^2/2`$, and every root of $R^\sigma$ is on the unit circle. Applying Hadamard, multiplying over all embeddings and dividing the logarithm by $t$ gives

~~~math
 \begin{aligned}
   2\ln p&\le\ln |N_{K/\mathbb Q}R(\alpha)|
         \\ &\le (L-1)H+\tfrac12(td+ef/t)\ln L
         \\ &\le fH+o(n).
 \end{aligned}
~~~

Indeed $td\ll n^{1-\delta/4}\ln\ln(3n)$ and $ef/t=\varphi(r)/t\le n^{1-\delta/4+o(1)}$. This proves (2) for smaller $d'$.

## A short polynomial over the intersection

Suppose $d'>n^{1-\delta/2}$. Put

~~~math
 \epsilon=\max\{n^{-1/32},\sqrt{d\ln n/n}\},\qquad
 N=\lceil(1+\epsilon)f\rceil .
~~~

There is a nonzero polynomial $`F\in\mathcal O_E[T]`$ of degree below $N$, divisible by $R$, with

~~~math
        \max_{\sigma:E\to\mathbb C}\ln\|F^\sigma\|_1
                              \ll \ln n/\epsilon .                    \tag{3}
~~~

Here $`\|\cdot\|_1`$ sums the absolute coefficients. In the product of the archimedean coefficient spaces take the lattice of all such multiples, including zero. Write $b=N-f$. Its covolume is $`|\mathop{\mathrm{disc}} E|^{b/2}`$ times the product, over all embeddings, of the Euclidean volumes of the $b$ fitting shifts of $R^\sigma$. Use real coordinates and $\sqrt 2$ times the real and imaginary coordinates for each complex pair. This formula follows by applying the shift matrices to $b$ copies of the integer lattice of $E$ in its Minkowski embedding. The tower discriminant formula gives $`\ln|\mathop{\mathrm{disc}}E|\le e\ln(2a)`$ from the cyclotomic field.

For one embedding take the $f$ by $N$ matrix evaluating at the $f$ selected roots. The shift volume equals its row volume divided by the absolute determinant in the first $f$ columns. Indeed their row spaces are complementary annihilators under the bilinear pairing, and the shifts have unit minor in the last $b$ columns by monicity. The identity follows by proportionality of complementary minors and Cauchy–Binet. The denominator is nonzero by interpolation. Its product over all embeddings is at least one, since its square is the absolute discriminant of $R^\sigma$. Each numerator is at most $N^{f/2}$ by Hadamard. Consequently the log covolume divided by the real rank $eb$ is $O(\ln n/\epsilon)$ since $b\ge\epsilon f$. Minkowski's first theorem yields (3), since the extra factors to pass to the coefficient norm are polynomial in $n$.

## Keeping the congruence classes under twists

Let $z=\ln r/\ln\ln r$ and take

~~~math
       B=\frac r{\mathop{\mathrm{lcm}}(a,\prod_{\ell\mid r,\ \ell\le z}
                                                       \ell)}
             \ge r n^{-1+\delta-o(1)},
~~~

with the product over primes. Here the product of the small primes is at most $\exp(O(z))=n^{o(1)}$ by the Chebyshev bound. For either sign, all but $o(B)$ of the $`B`$th roots $\xi$ have $\tau^{\pm1}\xi$ primitive. Indeed the small primes are already protected, and the sum of reciprocals of prime factors above $z$ is $o(1)$ by the [twist estimate](a-totient-obstruction-at-minimizing-multipliers.md#a-bound-for-the-whole-resultant).

For each embedding $\sigma$ of $K$, omit the twists at which $F^\sigma(\sigma(\alpha)\xi)=0$. Their number is the same at each embedding by Galois symmetry. Among the $d'$ distinct conjugates of $\alpha^r$ at least $d'/e$ can be represented by embeddings having the same restriction to $E$. Their arguments over all twists are distinct since their $`r`$th powers differ between representatives. The polynomial is the same for all those embeddings. Thus the number omitted per embedding is at most $Ne/d'\ll r/d'=o(B)$ since $N\ll f$, $ef=\varphi(r)$ and $d'>n^{1-\delta/2}$.

The product over all embeddings and surviving twists is a nonzero rational integer by symmetry and integrality. Its log magnitude is at most

~~~math
                     B(N H+O(d\ln n/\epsilon)).
~~~

At both the identity embedding and $\iota$, each surviving twist preserving primitivity contributes valuation at least one at $p$ by the chosen roots of $R$ and divisibility by $R$. The unramified argument above applies unchanged, since the twists lie in $`\mathbb Q(\zeta_r)`$. All other contributions are nonnegative. Dividing by $B$ and using $\epsilon\to0$, $d\ln n/\epsilon=o(n)$ and $H=o(1)$ for the ceiling error yields

~~~math
         (2-o(1))\ln p\le(1+o(1))fH+o(n),
~~~

as desired.

## Separated windows at the boundary

Suppose $H\varphi(r)\sim2\ln p$ and put $y=x^{r/a}$ and $D=\varphi(a)/e$. Thus $D=\varphi(a)$ eventually. For any $m\ge1$ satisfying

~~~math
                       D(mH+d\ln(mD))<\ln p
~~~

one has the exact direct sum

~~~math
                \left|\sum_{i=0}^{D-1} y^i Y_m\right|=|Y_m|^D .
~~~

Indeed take $\zeta=\tau^{r/a}$. Its degree over $K$ is $D$ by the cyclotomic intersection formula. If a nontrivial collision occurred, lift the row differences to ternary polynomials $`A_i`$ of degree below $m$. Some $`A_i(x)\ne0`$, hence $`\sum_{i=0}^{D-1}\zeta^i A_i(\alpha)`$ is nonzero by independence. It reduces to zero, while its log absolute norm from $K(\zeta)$ is at most $D(mH+d\ln(mD))$. This is impossible. In particular for every fixed $a\mid r$ the direct sum persists to $m=\lfloor(1-\eta)\ln p/(DH)\rfloor$ for any fixed $`0<\eta<1`$.

For the minimizing pairs of the [original prime-width theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set), suppose uniform growth fails and take $n=2^j$. Outside a set of indices of finite reciprocal sum there is a lift as in that theorem with $H\le s\to0$ and $d\ln n=o(n)$. Indeed also omit $j$ with $`j\Delta_j>1`$, using $`\sum_j\Delta_j<\infty`$, and apply its (10). Thus whenever $s\varphi(r)=O(\ln p)$, (2) applies with $s$ in place of $H$. In particular at $s\varphi(r)\sim2\ln p$ it forces $H\sim s$ and the stated window conclusions. This does not exclude larger orders or rule out the boundary when the intersections are trivial.
