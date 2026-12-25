# A bound on all degree-dropping primes from one signed relation

## The product of the exceptional primes

Let $\beta$ be a nontorsion algebraic unit. Suppose it satisfies

~~~math
      f(\beta)=0,\qquad f(X)=\sum_{i=1}^k\epsilon_i X^{s_i},\qquad
      \epsilon_i\in\{-1,1\},\quad
      0=s_1\lt s_2<\cdots\lt s_k,\quad \gcd_i s_i=1 .
~~~

Assume no proper nonempty subsum vanishes at $\beta$. Put $K_0=\mathbb Q(\beta)$ and

~~~math
   B_*=\prod_{\substack{q\ \mathrm{prime}
                 \\ \mathbb Q(\beta^q)\ne K_0}}q .
~~~

Write $`D_*`$ for the least common multiple of the orders of all root-of-unity quotients of conjugates of $\beta$, including order one. The product is finite since every prime counted is the order of such a quotient. Use $\varphi$ for Euler's totient and natural logarithms throughout.

**Theorem 1.** For every order $B$ occurring in $`D_*`$ as an actual quotient order,

~~~math
             \boxed{\displaystyle \varphi(B)\ll k^6\ln^2(2k).}         \tag{1}
~~~

In particular,

~~~math
         \varphi(B_*)\ll k^6\ln^2(2k),\qquad
                 B_*\le k^{6+o(1)},\qquad D_*\le k^{12+o(1)} .        \tag{2}
~~~

All constants are absolute. The estimates are independent of both the degree of $\beta$ and the gaps in the relation. In particular the total number of degree-dropping primes is $O(\ln(2k))$. For every $j\ge1$ coprime to $`D_*`$ the power $\beta^j$ has the full degree. We will use the prime estimate for [binary collisions](#a-larger-range-for-the-distance-between-binary-words) and then for [ordinary sums at the original multiplier](#a-bound-at-the-original-prime).

### From one quotient order to the product

An embedding sending the denominator of a quotient to $\beta$ preserves the order of that quotient. Thus we may always use a conjugate $\xi\beta$ with $\xi$ of order $B$.

For each exceptional prime $q$ put $e=[K_0:\mathbb Q(\beta^q)]$. If $e=q$, independence of $1,\beta,\ldots,\beta^{q-1}$ over $\mathbb Q(\beta^q)$ would force separate vanishing in the exponent classes modulo $q$. There are at least two classes by the normalization, so $1<e<q$. Let $v$ be the norm of $\beta$ down to $\mathbb Q(\beta^q)$. Then $v^q=(\beta^q)^e$. Taking integers $a,b$ with $ae+bq=1$ shows that $v^a(\beta^q)^b$ is a $q$-th root of $\beta^q$ in that field. It is different from $\beta$, so $K_0$ contains $\mu_q$, the group of all $q$-th roots of unity. The extension is Galois, since all roots of $X^q-\beta^q$ lie in $K_0$. Choose a nonidentity automorphism over $\mathbb Q(\beta^q)$ for each such prime. Their composition sends $\beta$ to a primitive $`B_*`$-th root of unity times $\beta$. Indeed each step supplies one primitive root of a new prime order and preserves the orders of the previous factors. Thus (1) applies to $`B_*`$ itself.

In a splitting field choose a uniform automorphism $\sigma$ fixing $`\beta^{D_*}`$. For each $`q^a\Vert D_*`$ the subgroup fixing $`\beta^{D_*/q}`$ is proper, by an actual quotient order divisible by $q^a$. Consequently $q^a$ divides the order of $\sigma(\beta)/\beta$ with probability at least $1/2$. The expected log order is at least $`(\ln D_*)/2`$, so some actual order is at least $`\sqrt{D_*}`$. This proves (2) from (1) by $\varphi(b)=b^{1-o(1)}$. For the latter elementary estimate, the number of distinct prime divisors is $O(\ln b/\ln\ln b)$ for large $b$ by comparing their product with a factorial, and each costs a factor at most two in $b/\varphi(b)$. Finally any lost degree at exponent $j$ would give a nontrivial quotient order dividing $j$.

## A relative estimate in one variable

We need a version of the [one-variable measure bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) in a cyclotomic field. Write $K=\mathbb Q(\mu_B)$ and let $A(T,U)$ have coefficients in $\mathcal O_K$, Laurent in a tuple $T$ of any length and monic of degree $d\ge1$ in $U$, with nonzero constant coefficient in $U$. Assume it is irreducible in the Laurent ring over $K$ and has no absolute factor given by a primitive character equal to a root of unity. For a polynomial $G$ let $m(G)$ be its log Mahler measure over all variables and write

~~~math
        m_K(G)=\frac1{[K:\mathbb Q]}\sum_{\sigma\in\mathrm{Gal}(K/\mathbb Q)}
                                 m(\sigma G).
~~~

For a sufficiently large absolute constant $J_0$, put $`J=\max\{J_0,\ln(3Bd)\}`$. We claim

~~~math
                \boxed{\displaystyle m_K(A)\gg (\ln J/J)^3 .}         \tag{3}
~~~

Every nonzero polynomial over $\mathcal O_K$ has $m_K\ge0$ by iterated Jensen down to a nonzero coefficient and its nonzero integral norm. Multiplying by a Laurent monomial of coefficient one leaves the measure unchanged.

For each prime $p\nmid B$ let $\sigma_p$ be the automorphism raising $B$-th roots of unity to their $p$-th powers. For a monic $G$ write $G^{[p]}$ for the monic polynomial on the $p$-th powers of the $U$-roots over the base $K(T)$, with multiplicities. For a finite list of such primes of product $N$ use

~~~math
         A_1=A(T^N,U),\qquad
         A_p=(\sigma_p^{-1} A)^{[p]}(T^{N/p},U).
~~~

Base powers are coordinatewise. The [power formula](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products) gives $m_K(A_p)=p m_K(A)$ and $m_K(A_1)=m_K(A)$. The coefficientwise congruence $a^p\equiv\sigma_p(a)\bmod p\mathcal O_K$ holds because $\mathcal O_K=\mathbb Z[\zeta_B]$ for a primitive $B$-th root $\zeta_B$. Reduction of the elementary symmetric functions of the powered roots gives $A_p\equiv A_1\bmod p$. Hence $p^d$ divides their $U$-resultant in the base Laurent ring by subtraction of the corresponding $d$ rows in the Sylvester determinant.

These polynomials are pairwise coprime over $K(T)$. In fact the product of the distinct monic Galois conjugates of $A$ has rational algebraic integer coefficients and is irreducible over $\mathbb Q$ by transitivity. It is outside the cyclotomic exception by hypothesis. The [common base argument](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#a-common-base-for-the-resultants) applied to that product gives pairwise nonzero resultants. The corresponding polynomials have the $A_b$ above as factors.

For squarefreeness we need to exclude only the primes giving coincident powers among the $d$ roots of $A$ itself. Indeed coefficient conjugation preserves the nonvanishing of the powered discriminant and base substitution is injective. As in the same common base argument, these exclusions cost $O(\ln(2d))$ primes outside $B$. To verify this, take a root $u$ over $K(T)$ and put $e=[K(T,u):K(T,u^p)]$. A collision gives $2\le e\le p$ by transitivity. Full loss $e=p$ requires $p\mid d$. If $1<e<p$, the preceding norm argument gives $\mu_p\subset K(T,u)$. For any list of these latter primes outside $B$, the joint cyclotomic degree over $K(T)$ equals $\prod_p(p-1)$ by coprimality of the conductors with $B$ and pure transcendence. This product divides $d$, giving the count including at most one prime two.

Give $A_1$ multiplicity $r$ and the $j$ selected good prime lists multiplicity one. With $D=d(r+j)$ the [confluent determinant estimate (5)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#the-two-estimates) becomes

~~~math
      dr\sum_p\ln p
          \le \tfrac d2(r^2+j)\ln D
                     +(D-1)\left(r+\sum_p p\right)m_K(A).             \tag{4}
~~~

Indeed the square of the determinant on the root lists is, up to sign, the product of discriminants and squared resultants with the indicated multiplicities. The determinant uses Taylor rows divided by the derivative factorials. After removing $\prod_p p^{2dr}$ the square remains a nonzero Laurent polynomial over $\mathcal O_K$, so its averaged log measure is nonnegative. The Taylor row of order $a$ at $u$ has norm at most $D^{a+1/2}\max(1,|u|)^{D-1}$. Integrating Hadamard's inequality over the base torus and averaging over embeddings proves (4).

Take $r=\lceil2J/\ln J\rceil$, $j=r^2$. There are at least $j$ good primes in $[J,100rJ]$ for large enough $J_0$ by the prime number theorem, since all exclusions including primes dividing $B$ together cost $O(J)$. The left side of (4) is at least $2dj J$. Its first right term is at most $(1+o(1))dj J$ since $\ln D\le J+O(\ln J)$. The coefficient of the measure is $O(dj^2rJ)$. This proves (3).

## A pair of factors determines a rotation

Take a primitive $B$-th root $\xi$ with $\beta\xi$ conjugate to $\beta$. Use the following two equations on the $k$-dimensional torus,

~~~math
      F_0(Z)=\sum_i\epsilon_i Z_i,\qquad
      F_B(Z)=\prod_{\mathop{\mathrm{ord}}\zeta=B}
                                 \sum_i\epsilon_i\zeta^{s_i} Z_i .
~~~

Both vanish at $Z_i=\beta^{s_i}$. The second polynomial is integral by Galois invariance and integrality. Its coordinate exponents are at most $B$ and its coefficient one-norm is at most $k^B$. Apply the [simultaneous model and separating direction (1)–(2)](../2026-12-24/a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) with $t=(k+1)(B+1)$ and $C=1$. The exponents after specialization of $F_0$ are distinct as required.

Thus we have a free character group $G$ with labels $g_i$, a homomorphism $\ell:G\to\mathbb Z$ satisfying $\ell(g_i)=s_i$, and a surjection $v:G\to\mathbb Z$ taking distinct values at the labels. The two polynomials after substitution $Z_i=Y^{g_i}$ have a common rationally irreducible Laurent factor through the point $Y^g=\beta^{\ell(g)}$. Also

~~~math
                 \ln\big(2+\max_i |v(g_i)|\big)\ll k\ln(2t).
~~~

Write $F=\sum_i\epsilon_i Y^{g_i}$ and use $U$ as last coordinate in a basis adapted to $v$, so that $Y^g$ has $U$-exponent $v(g)$. Choose a $K$-irreducible factor $A$ of the common factor vanishing at the point, where $K=\mathbb Q(\mu_B)$ as above. Every factor of $F$ has a single top monomial in $U$, since the product of their leading coefficients is a Laurent monomial in the other variables. Normalize each by multiplying by a Laurent monomial and a scalar so its lowest $U$-exponent is zero and it is monic in $U$. All nonunit factors have positive $U$-degree since a factor of span zero would divide the leading monomial. They have coefficients in $\mathcal O_K$. Indeed at each finite place the Gauss norms of all normalized factors are at least one and their product is one since the top coefficient of $F$ has sign $\pm1$. In particular

~~~math
     1\le d=\deg_U A\le \max_i v(g_i)-\min_i v(g_i),\qquad
                    \ln(3Bd)\ll k\ln(2kB).
~~~

There is no torsion binomial absolute factor of $A$. If one existed, transitivity over $K$ would make all absolute factors torsion binomials up to units. One would vanish at the point. On specializing $Y^g\mapsto X^{\ell(g)}$ it would then vanish identically, since $\beta$ is nontorsion. This contradicts $F\mapsto f\ne0$.

For $\zeta\in\mu_B$ let $\tau_\zeta$ multiply $Y^g$ by $\zeta^{\ell(g)}$, renormalizing any resulting factor as above. The translates of $A$ by these rotations are distinct. Otherwise $\tau_\omega A=A$ for some $\omega$ of prime order $q\mid B$. Before renormalization this would mean that all monomials of $A$ have the same $\ell$-value modulo $q$. The specialization $a(X)$ of $A$ is nonzero, vanishes at $\beta$ and thus is a monomial times a polynomial in $X^q$ in the Laurent ring. Since $a\mid f$, each part of $f$ in one exponent class modulo $q$ would be divisible by $a$, by grouping its cofactor by those classes. At least two parts are nonempty, contradicting the subsum hypothesis.

The substituted $F_B$ is a product of rotations of $F$. Since $A$ is prime in $K[G]$, it divides one of these factors. Consequently $A$ and $\tau_\eta A$ both divide $F$ for some primitive $B$-th root $\eta$. All their $K/\mathbb Q$ conjugates are also factors, each with the same averaged log measure as $A$. Indeed the rotation multiplies coordinates on the integration torus by unit phases in every embedding, and monic renormalization here costs only a root of unity times a Laurent monomial. By (3) and $m_K(F)=m(F)\le\tfrac12\ln k$ from Parseval and Jensen, at most

~~~math
                     C\ln k\,(J/\ln J)^3
~~~

distinct normalized factors of that measure can divide $F$, counting even the two orbits together. Other factors have nonnegative averaged log measure as shown above.

The map

~~~math
     \sigma\ \longmapsto
              \ (\sigma A,\ \sigma\tau_\eta A)
                  =(\sigma A,\ \tau_{\sigma(\eta)}\sigma A)
~~~

is injective on $\mathrm{Gal}(K/\mathbb Q)$. All rotations of the first entry are distinct, so the pair determines $\sigma(\eta)$, which determines $\sigma$. Thus

~~~math
      \varphi(B)\ll \ln^2(2k)\,(J/\ln J)^6,\qquad
                        J\ll k\ln(2kB).                               \tag{5}
~~~

The elementary estimate $\varphi(B)\ge\sqrt{B/2}$ follows by checking prime powers. Taking logarithms in (5) first gives $\ln B\ll\ln(2k)$ by absorbing $6\ln\ln(2kB)$ when $B$ is large compared with $k$. Hence $J\ll k\ln(2k)$ and $J/\ln J\ll k$, proving (1).

## A larger range for the distance between binary words

Let $\alpha$ be any nontorsion algebraic unit of degree $d$, let $h(\alpha)$ denote its absolute logarithmic Weil height and let a nonzero Laurent polynomial with $k$ signed terms vanish at $\alpha$. Here signed means all nonzero coefficients are $1$ or $-1$. This includes the difference between two binary words of equal reading. Let $M$ be the difference of the largest and smallest occupied exponents and set

~~~math
            R=M/d\ge1,\qquad Q=1/(M h(\alpha)) .
~~~

**Theorem 2.** For each fixed $C>0$, at sufficiently large $Q$,

~~~math
       \boxed{\displaystyle
         R\le C Q/\ln Q\quad\Longrightarrow\quad
                              k\gg_C Q^{5/3}/\ln Q .}                  \tag{6}
~~~

The [block bound (1)](../2026-12-24/a-stronger-distance-bound-for-binary-collisions-by-blocks.md#how-many-positions-have-to-change) gave this conclusion for $R-1\ll Q^{1/3}/\ln Q$. For all $R,Q$ we obtain

~~~math
               Q\ll (k\ln(2k))^{3/5}+R\ln(2R).                       \tag{7}
~~~

If $R=o(Q)$ and $Q\to\infty$, then $k\ge Q^{5/3-o(1)}$.

Choose an inclusion-minimal nonempty vanishing subsum, shift the least exponent to zero, and divide the exponents by their gcd $g$. This gives a relation $f(\beta)=0$ as in Theorem 1 with $\beta=\alpha^g$, with $k'\le k$ terms and span $M'\le M/g$. Since $\deg\beta\ge d/g$ and $h(\beta)=g h(\alpha)$,

~~~math
               M'/\deg\beta\le R,\qquad Q'=1/(M'h(\beta))\ge Q .
~~~

We may assume $k\le Q^2$ in proving (6) and the assertion for $R=o(Q)$. By (2) there are $O(\ln(2Q))$ exceptional primes for $\beta$. Among all remaining primes with $f(\beta^q)=0$ there are at most $R$ in total. Indeed each costs a factor of degree $\deg\beta$ in $f$, and different primes give different minimal polynomials by their different absolute heights. Thus, under the hypothesis of (6), for fixed $A>2C+2$ the interval $[AQ,2AQ]$ contains $\gg_C Q/\ln Q$ odd primes with $f(\beta^q)\ne0$ by the prime number theorem.

Set $t=\lceil Q^{1/3}/\ln Q\rceil$. Apply the [block inequality (5)](../2026-12-24/a-stronger-distance-bound-for-binary-collisions-by-blocks.md#assembling-the-blocks) to $f$ using multiplicity lower bound one. We may decrease $Q'$ to $Q$ since the exponential on the left increases with the parameter and both terms on the right decrease for parameters at least two. We obtain

~~~math
     \sum_{\substack{q\ \mathrm{odd\ prime}\\f(\beta^q)\ne0}}
             q\exp\big(-(2+1/t)q/Q\big)
           \le \frac{3k^2}{2tQ}+tk\ln(2Qt).                            \tag{8}
~~~

The left side is $\gg_C Q^2/\ln Q$. Either term on the right supplying half this lower bound gives (6). For (7) take $C=1$. If $R>Q/\ln Q$ then $Q\ll R\ln(2R)$. Otherwise invert (6), using $\ln Q\ll\ln(2k)$ for large $Q$ in this case. Bounded $Q$ costs an absolute constant.

For the last assertion fix $0<\epsilon<1$. Use instead primes between $\delta Q\ln Q$ and $2\delta Q\ln Q$, with $\delta=\epsilon/12$. When $R=o(Q)$ at least $c_\epsilon Q$ primes here give nonzero readings. The left side of (8) is then $\gg_\epsilon Q^{2-6\delta}\ln Q$. If $k\le Q^{5/3-\epsilon}$ its right side is $O(Q^{2-\epsilon}\ln Q)$, which is impossible for sufficiently large $Q$.

## A bound at the original prime

Let $p>2^{N-1}$ be an odd prime and let $x$ have order at least $N$ in $\mathbb F_p^\times$. Suppose that on the first $m$ positions, $1\le m\le N$, all readings with digits from $0$ to $m^4$ are distinct. We can always take $m=1$. Suppose also that $x$ satisfies one signed relation of $k$ terms and span $M\le N$. Then $M\ge m$ by shifting and injectivity. Write $u=M/m$ and put

~~~math
             s=\frac1N\ln\left|\sum_{i=0}^{N-1}\{0,x^i\}\right| .
~~~

With absolute constants,

~~~math
       \boxed{\displaystyle
              s\gg\frac1{u\big((k\ln(2k))^{3/5}+u\ln(2u)\big)} .}    \tag{9}
~~~

In particular for $u\ll k^{3/5}/\ln^{2/5}(2k)$ the bound is $\gg u^{-1}(k\ln(2k))^{-3/5}$, with the constant depending on the specified comparison. The estimate concerns the full $N$ positions of the original multiplier.

To prove (9) suppose it fails along a sequence where the product of $s$ and the displayed denominator tends to zero. Then $s\to0$ and $s\ln k\to0$. The [common lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives a nontorsion algebraic unit $\alpha$ of degree $d$, reducing to $x$, with

~~~math
               H=d h(\alpha)\le s,\qquad
                       d\ln(1/s)\ll N s^{4/3}.
~~~

In particular $d\ln k=o(N)$. Shift the signed relation to an integral polynomial of degree $M$. A nonzero value at $\alpha$ would have absolute norm divisible by $p$ with log at most $d\ln k+MH=o(N)$, impossible since $\ln p>(N-1)\ln 2$. Hence it vanishes at $\alpha$.

The [digit-box packing argument](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) gives $d\gg m$. Indeed the readings at $\alpha$ are distinct by reduction, and counting unit-size boxes of sufficiently small diameter in each embedding gives $(1+m^4)^m\le(Cm^5)^d e^{mH}$ by the integral norm. This yields the claim for $m\ge2$ and $d\ge1$ suffices at $m=1$. Now $1\le R=M/d\ll u$ and $Q=d/(MH)\gg1/(us)$. Applying (7) contradicts the assumed failure of (9).

This yields a positive rate from a bounded number of terms at bounded relative span. Neither of those two bounds is guaranteed at an arbitrary input. An absolute positive rate with no extra hypotheses remains open.
