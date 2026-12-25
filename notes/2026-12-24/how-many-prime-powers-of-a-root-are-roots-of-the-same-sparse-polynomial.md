# How many prime powers of a root are roots of the same sparse polynomial?

Here the powers tested have prime exponents $p$. The span of the exponents of the polynomial can be arbitrarily large.

## A bound for the primes

Take a nonzero integral Laurent polynomial $`F(X)=\sum_{i=1}^k c_i X^{s_i}`$ with distinct exponents and all $`c_i\ne0`$. Write $`L=\sum_i|c_i|`$. Let $\alpha$ be a nontorsion algebraic unit with $F(\alpha)=0$, and let $b\ge1$ be its multiplicity as a root of $F$. For any real $Y\ge2$ we have, with an absolute implied constant,

~~~math
  \boxed{\displaystyle
   \sum_{\substack{p\le Y\ \mathrm{prime}\\ F(\alpha^p)=0}}\ln p
        \ll b k\ln(2kY)+k\ln L .}                                    \tag{1}
~~~

In particular if $L\le k^C$, $Y\le k^C$ and $p\ge k^\epsilon$, there are $`O_{C,\epsilon}(bk)`$ such primes. For simple roots this is linear in the number of terms. The factor $b$ in (1) will cancel in the [height estimate](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md).

The argument replaces the potentially huge $`s_i`$ by exponents in one direction of size at most $\exp(O(k\ln(2kY L)))$. To keep $\ln L$ outside the factor $b$, we use a parameter depending on $\ln L$ and absorb the extra logarithm as specified below.

## One hypersurface for all the vanishings

Write $\mathcal P$ for the primes on the left of (1). Use the [simultaneous model and separating direction](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) for the equations

~~~math
             \sum_{i=1}^k c_i Z_i^m=0,\qquad
                         m\in\{1\}\cup\mathcal P ,
~~~

at the point $\alpha^s$. Use parameter $t=\max(2,k,Y,\ln L)$ and $C=1$. When $m=1$ the assigned exponents $`s_i`$ are distinct. The images of the $k$ coordinates in the free quotient are therefore distinct. Use the separating direction as the last coordinate on the quotient character group. Write $Z$ now for the other variables, possibly absent, and $T$ for the last. We obtain

~~~math
   A(Z,T)=\sum_i c_i Z^{u_i} T^{a_i},\qquad a_i\text{ distinct},\qquad
           D=\max_i a_i-\min_i a_i,\qquad
                          \ln(2D)\ll k\ln(2t).
~~~

There is a primitive irreducible integral Laurent polynomial $P$ dividing $A$ and all $A(Z^p,T^p)$ for $p\in\mathcal P$, where powers in a tuple are coordinatewise. An integral monomial substitution into one variable sends $A$ to $F$ and $P$ to a Laurent polynomial vanishing at $\alpha$. This last polynomial is nonzero because $P$ divides $A$.

Multiply $P$ by a Laurent unit to make its least $T$-exponent zero. Its $T$-degree $d$ satisfies $1\le d\le D$. Indeed any factor independent of $T$ would divide a single monomial times a constant by the leading term of $A$. Thus $P$ is irreducible over $\mathbb Q(Z)$ as a polynomial in $T$. Its multiplicity $`b_0`$ in $A$ is at most $b$ by the monomial substitution.

We will repeatedly use

~~~math
                 P\nmid P(Z^p,T^p)\qquad(p\ge2).                      \tag{2}
~~~

Otherwise evaluating at the marked point and iterating the power map would make every $\alpha^{p^j}$ a root of $F$. These are distinct by nontorsion.

## A prime divisor of a transverse derivative

Call a prime bad if two distinct roots of $P$ over $\mathbb Q(Z)$ have ratio a $p$-th root of unity. We have

~~~math
                      \sum_{p\ \mathrm{bad}} \ln p\ll\ln(2d).         \tag{3}
~~~

To see this fix one root $w$ and put $K=\mathbb Q(Z,w)$. By conjugacy, at every bad prime $p$ the field $E=\mathbb Q(Z,w^p)$ is strictly smaller than $K$. If $p\nmid d$, adjoining $w$ to $`E(\mu_p)`$ has degree dividing $[K:E]$ in the sense that, after the Galois base extension $`E(\mu_p)/E`$, its degree is $`[K:K\cap E(\mu_p)]`$. It is also one or $p$, since the extension splits $X^p-w^p$ with group acting by multiplication by $p$-th roots of unity. Hence $`K\subseteq E(\mu_p)`$. In particular $K/E$ is abelian, so a nontrivial conjugate of $w$ over $E$ belongs to $K$, and its ratio to $w$ gives a primitive $p$-th root of unity in $K$.

For any finite list of these primes not dividing $d$, the product of their $p-1$ is thus at most $d$ by the degree of the compositum of the cyclotomic fields, unchanged under pure transcendental extension. For $p\ge3$ we have $p\le(p-1)^2$. Adding $p=2$ and the primes dividing $d$ proves (3).

For $p\in\mathcal P$ outside (3), take **any** integral Laurent polynomial $B$ such that $P\mid B$ and $P\mid B(Z^p,T^p)$. Write $B=P^a W$ where $a\ge1$ is the exact multiplicity, assuming $B\ne0$. By (2), $P\mid W(Z^p,T^p)$. Rotating $T$ by all $p$-th roots of unity gives

~~~math
                \prod_{\zeta^p=1}P(Z,\zeta T)
                                \ \big|\ W(Z^p,T^p).                  \tag{4}
~~~

Indeed the factors are pairwise coprime over $\overline{\mathbb Q(Z)}$ by the choice of $p$. Their product is rational integral by Galois invariance and integrality. It is primitive over $\mathbb Z[Z^{\pm1}]$ in $T$. Its leading coefficient is a signed power of the leading coefficient of $P$, itself a monomial times an integer by the leading coefficient of $A$. No rational prime divides the entire product, since reduction at a prime of the cyclotomic integers over that prime leaves each factor nonzero. Gauss's lemma gives (4) integrally.

Reduce (4) modulo $p$ using $`1-\zeta_p`$ for a primitive $p$-th root of unity $`\zeta_p`$. Each factor becomes $P$, and the right side becomes $W^p$. Consequently $\overline P\mid\overline W$ in the Laurent ring over $`\mathbb F_p`$, even if $\overline P$ has repeated factors. This is where all $p$ rotations matter. In particular, writing $`\partial=T\,d/dT`$, we have

~~~math
                \partial^a B\in(P,p)
                      \quad\text{in the integral Laurent ring}.       \tag{5}
~~~

In the product rule every summand still contains a factor $P$ or a factor $W$. Multiplying $B$ by any monomial preserves the hypotheses and the conclusion.

## Specializing the other variables and splitting at large gaps

Use all nonempty subsums $B$ of $A$. Choose a tuple of roots of unity $\xi$ for $Z$ and a nonzero root $\beta$ of $P(\xi,T)$ so that the following tests hold.

* For $`m\in\{1\}\cup\mathcal P`$, if $B(\xi^m,\beta^m)=0$ then $P\mid B(Z^m,T^m)$.
* For each subsum with exact positive multiplicity $a$ along $P$, we have $(\partial^a B)(\xi,\beta)\ne0$.

Indeed each test requires avoiding the zeros of a nonzero resultant in the other variables when the tested polynomial is coprime to $P$ over $\mathbb Q(Z)$. For the derivative this coprimality follows from separability and nonzero constant term of $P$, by reducing the derivative modulo $P$ in characteristic zero. Clear monomials first. Keep also the leading and constant coefficients of $P$ nonzero. These are finitely many open conditions. Tuples of roots of unity are Zariski dense by induction on the number of variables, so one can choose $\xi$ fulfilling them and then take any root. The same tests hold if the subsum is multiplied by a monomial, by the product rule. When $Z$ is absent the tests already hold by irreducibility.

Write $h$ for absolute logarithmic Weil height. Split $A$ at each gap $g$ between consecutive ordered $`a_i`$ with

~~~math
                             g h(\beta)>\ln L .                       \tag{6}
~~~

At every cut, for every $`m\in\{1\}\cup\mathcal P`$, both sides vanish separately at $(\xi^m,\beta^m)$. Indeed their sum vanishes. Divide the left sum by $`\beta^{m a_i}`$ for its last exponent $`a_i`$. At any place with $`|\beta|_v\ge1`$ the result has modulus at most $L$ at infinity and one at a finite place. For $`|\beta|_v<1`$ use the negative of the right sum to gain the additional factor $`|\beta|_v^{mg}`$. Since the roots of unity have modulus one everywhere, a nonzero value would give $0\le\ln L-mg h(\beta)$ by the product formula. Here places have their usual local degree weights divided by the global degree. The same proof works for nonunit $\beta$.

Subtract successive prefixes. Every block $B$ therefore satisfies both divisibilities used for (5) at every prime in $\mathcal P$. At least one has multiplicity $`a\le b_0`$ along $P$, since their sum has multiplicity $`b_0`$. Choose that block and shift its least $T$-exponent to zero. With $D'$ its resulting degree,

~~~math
                  1\le D'\le D,\qquad D'h(\beta)\le(k-1)\ln L .       \tag{7}
~~~

The second inequality sums the gaps inside this block. This step controls the cost of evaluating the derivative even for extremely long polynomials.

## Counting the prime factors

By the second test, $w=(\partial^a B)(\xi,\beta)\ne0$. Let $`c_-,c_+`$ be the nonzero extreme integer coefficients of $A$ in the $T$-ordering, before the monomial factors. At any place above a prime $`p\nmid c_-c_+`$ the number $\beta$ is a unit, since it solves $A(\xi,T)=0$ with unit extreme coefficients. Thus (5) gives $`|w|_v\le p^{-1}`$ at every place above any such good $p\in\mathcal P$.

Everywhere we have the bound $`\max(1,|\beta|_v)^{D'}`$ for $`|w|_v`$ with an additional factor $L D^a$ at infinity. By the product formula and (7),

~~~math
         \sum_{\substack{p\in\mathcal P\ \mathrm{good}\\p\nmid c_-c_+}}
                     \ln p
         \le \ln L +a\ln D+D'h(\beta)
         \le b\ln D+k\ln L .
~~~

The primes removed cost at most $O(\ln(2D))+2\ln L$ by (3). Finally $b\le k-1$, since the first $k$ logarithmic derivatives of orders $0,\ldots,k-1$ at $\alpha$ have an invertible Vandermonde matrix on the $k$ distinct exponents. If $\ln L>k$ we have $b\ln((\ln L)/k)\le\ln L$. Thus $b\ln(2t)\ll b\ln(2kY)+\ln L$, proving (1).
