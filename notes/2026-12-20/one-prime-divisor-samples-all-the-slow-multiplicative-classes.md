# One prime divisor samples all the slow multiplicative classes

Write $X=2^n$ and choose a prime $p$ uniformly in $(X/2,X]$. For $x\in\mathbb F_p^\times$ let

~~~math
 S_n(x)=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},
 \qquad L_n(x)=\frac{\ln |S_n(x)|}{n},
 \qquad I_p(x)=\frac{p-1}{\mathop{\rm ord}_p(x)}.
~~~

Fix $0<a\le1/1000$. Call $x$ slow if its order is at least $n$ and $L_n(x)<a$. Let $q$ be the first prime at least $X^{1/1024}$. Consider just the event

~~~math
        B_p=\{\text{some slow }x\text{ satisfies }q\mid I_p(x)\}.
~~~

Equivalently $p\equiv1\bmod q$ and some slow $x$ is a $`q`$th power. Each prime counts once.

## The finite comparison

On the slow multipliers at $p$, draw an edge when $x^i=y^j$ for some signed nonzero integers $|i|,|j|\le n^8$. Let $C_p$ be the number of connected components. Then

~~~math
       \boxed{\displaystyle
       q(q-1)\Pr(B_p)=\mathbb E C_p+O(2^{-n/1200}).}                 \tag{1}
~~~

The error is absolute, even if the mean grows. More precisely, let $R_p$ be the number of slow multipliers with $q\mid I_p(x)$, and $C_p(t)$ the number of components of size $t$. Then

~~~math
       \sum_{t\ge1}
         \left|q(q-1)\Pr(R_p=t)-\mathbb E C_p(t)\right|
                                  \ll 2^{-n/1200}.                   \tag{2}
~~~

This includes all radicals and all root-of-unity twists that actually pass the binary test at this width. The distribution on the right counts each visible component once. A component may contain many roots, and a finite-width condition may select only some of them.

Let $h$ be the infimum of the positive log Mahler measures of algebraic units. We obtain

~~~math
 \boxed{\displaystyle
     h>0\quad\Longleftrightarrow\quad
     \text{for some }0\lt a\le1/1000,\quad
                 \liminf_{n\to\infty} q^2\Pr(B_p)<\infty .}           \tag{3}
~~~

Thus an upper bound by **any fixed multiple** of $q^{-2}$ along an unbounded sequence would suffice. The unconditional bound proved below is

~~~math
             \Pr(B_p)\le q^{-2}
                      \exp\!\left(O\!\left(\frac{n}{\ln n}\right)\right).
                                                                        \tag{4}
~~~

Closing the gap between (4) and (3) remains open. The proof uses the [zero-free half-plane of Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3) through a [prime ideal estimate with explicit degree dependence](prime-ideal-counts-at-exponential-degrees.md).

## The list of roots and the edges

Use the list of monic irreducible polynomials of nontorsion units of degree at most $n$ and log measure $H<(\ln2)/68$. Retain precisely the polynomials whose **native** rate $L_n$, evaluated at a root in characteristic zero, is less than $a$. Denote the set of all their roots by $\mathcal A$. It is invariant under the absolute Galois group. The [degree inequality (4)](the-algebraic-list-at-one-prescribed-prime-power.md#degree-from-ordinary-supports) shows that every degree in $\mathcal A$ is at most

~~~math
                     m=\lfloor n/8192\rfloor ,
~~~

since $(\ln8192)/8192>1/1000$. By the [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), $|\mathcal A|\le\exp(O(n/\ln n))=X^{o(1)}$. The same upper bound holds for the number of slow multipliers at **every** prime under consideration by the [all-prime lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime), using the original degree cap $n$.

Outside at most $O(e^{0.47n})$ primes, slow multipliers are exactly the scalar reductions of $\mathcal A$, with distinct roots staying distinct. This follows from the same lift and [simultaneous preservation of low rates](the-algebraic-list-at-one-prescribed-prime-power.md#simultaneous-preservation-of-low-rates). We may exclude a further $X^{o(1)}$ primes so that all the edge equalities lift. Indeed test all $\alpha^i-\beta^j$ in the definition of an edge for $\alpha,\beta\in\mathcal A$ and exclude divisors of their nonzero norms from $\mathbb Q(\alpha,\beta)$. Each log absolute norm is polynomial in $n$ by the degree and height bounds, including for negative powers since these are units. Discriminants and indices of the list members can be excluded at the same cost.

Two nontorsion units are on the same rational multiplicative line modulo torsion if nonzero signed powers agree up to a root of unity. For two members of $\mathcal A$ on one line their classes generate a rank-one group modulo torsion in the unit group of their joint field. Take a unit representing a generator. Its absolute logarithmic Weil height is $\gg1/(n^2(\ln n)^3)$ by the [Dobrowolski bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1), since the field degree is at most $n^2$. The two integer exponents of this generator are therefore $O(n^2(\ln n)^3)$. Torsion has order at most $2n^4$ by $\varphi(v)\ge\sqrt{v/2}$. Cross multiplication and killing torsion give an edge for large $n$. Conversely every edge implies dependence. Thus, after fixing a place at $p$, each component consists of exactly the visible members of one line. Here visible means that the root reduces into $\mathbb F_p$. One can equivalently use fixed roots of Frobenius since the distinct conjugates stay distinct.

## One field for every candidate on a line

Orient a line by choosing one of its two positive rays in the rational vector space of units modulo torsion tensored with $\mathbb Q$. For a representative $\alpha$ on that ray put $K_\alpha=\mathbb Q(\alpha^v)$, where $v$ kills all roots of unity occurring as quotients of conjugates. Every positive power of $\alpha^v$ generates the same field, by counting conjugates. This stable field is independent of the representative because suitable powers of representatives agree. It is the field fixed by the stabilizer of the oriented line. Indeed a conjugate on that ray has the same positive absolute height, so it differs by a root of unity, and the converse follows by taking the $`v`$th power.

Write $r=[\mathbb Q(\alpha):K_\alpha]$. The $r$ conjugates over $K_\alpha$ differ from $\alpha$ by roots of unity. The norm to $K_\alpha$ is therefore a unit on the same ray with absolute height $r$ times that of $\alpha$. Take $\gamma$ representing a primitive generator on this ray of the units of $K_\alpha$ modulo torsion. Every positive power of $\gamma$ generates $K_\alpha$, by the common-power property. For any member $\alpha$ of $\mathcal A$ on the underlying line, allowing the opposite orientation, we have

~~~math
       \alpha^r=\eta\gamma^s,\qquad
       \eta\in\mu(\mathbb Q(\alpha)),\qquad
       H(\alpha)=|s|H(\gamma),\qquad 1\le r\le m .                     \tag{5}
~~~

The measure identity follows by multiplying absolute heights by degrees. In particular $0<|s|\ll(\ln n)^3$ by Dobrowolski. This construction of $\gamma$ works on every line of nontorsion units, independently of the finite list. It shows that the minimum positive log measure on the line is attained.

We treat $k=1,2$ oriented lines at a time, with distinct underlying lines if $k=2$. Use the base field $K=\mathbb Q(\gamma_1,\ldots,\gamma_k)$, of degree at most $m^k$. It is the field of the stabilizer of this ordered tuple. Put

~~~math
        T=\mathop{\rm lcm}(1,\ldots,2m),\qquad
        E=K(\mu_{T^2},\gamma_1^{1/T},\ldots,\gamma_k^{1/T}).
~~~

Every candidate on the selected lines is in $E$. In (5), $\varphi(\mathop{\rm ord}(\eta))\le m$, so each prime power dividing the order is at most $2m$. Thus $\eta^T=1$, and $r\mid T$. Taking an $`r`$th root of $\eta$ in $\mu_{T^2}$ proves the assertion. The extension $E/K$ is Galois with group $G$ of order at most $T^{2+k}$.

On a degree-one prime of $K$, Frobenius acting on these finite lists determines which candidates are visible. The number visible on each line depends only on the cyclic subgroup generated by this action. The size can be zero. This handles the possibility that $\gamma_i$ itself fails the rate test.

## Independence of the large prime divisor

For this and the next section allow any prime

~~~math
                     n^6\le q\le X^{1/900}.
~~~

Set $F=K(\mu_q,\gamma_1^{1/q},\ldots,\gamma_k^{1/q})$. We claim

~~~math
        \mathop{\mathrm{Gal}}(EF/K)=G\times J,\qquad
        J=\mathop{\mathrm{Gal}}(F/K),\qquad |J|=(q-1)q^k.               \tag{6}
~~~

First, the root discriminant of $K$ is $O(n^k)$. Each generator of degree $d$ has polynomial discriminant at most $d^d\exp(2(d-1)H(\gamma_i))$ in absolute value, by Hadamard on the Vandermonde matrix. These root discriminant bounds multiply on adjoining the two generators. Indeed the relative different divides the derivative of the relative minimal polynomial evaluated at the generator, which in turn divides the evaluated derivative of its absolute minimal polynomial. Taking absolute norms and using the discriminant tower formula gives the assertion.

There is a prime of $K$ above $q$ of ramification index one. Otherwise the different exponents, at least $e-1$ at index $e$, would give root discriminant at least $\sqrt q$. The extension $E/K$ is unramified there since its defining radicals are of units of orders prime to $q$, and $q\nmid T$. Over the corresponding unramified completion of $E$, the translated cyclotomic polynomial $\Phi_q(1+Z)$ is Eisenstein. Thus $[E(\mu_q):E]=q-1$. The degree of $E(\mu_q)$ over $K$ is prime to $q$, since all prime factors of $[E:K]$ divide $T\varphi(T^2)$ and are at most $2m$.

Suppose that the $\gamma_i$ were dependent modulo $`q`$th powers in $E(\mu_q)$. Taking the norm and using Bézout descends a dependence to $K$. Multiples of a nonzero dependence vector modulo $q$ give a nonzero one with integer representatives $|b_i|\le 3\sqrt q$. For $k=2$ place all $q$ multiples in a square with side $q$ divided into $\lfloor\sqrt{q-1}\rfloor^2$ equal boxes and subtract two in one box. For $k=1$ use $b_1=1$. Write

~~~math
                 w^q=\prod_i\gamma_i^{b_i},\qquad w\in K .
~~~

The unit $w$ is nontorsion by the distinct-line assumption for $k=2$ and nontorsion of the generator for $k=1$. By the absolute height inequality,

~~~math
     0\lt H(w)\le [K:\mathbb Q]\sum_i
           \frac{|b_i|H(\gamma_i)}{q\,[\mathbb Q(\gamma_i):\mathbb Q]}
                             \ll n/\sqrt q .
~~~

This contradicts Dobrowolski at degree at most $n^2$. Consequently the radical extension over $E(\mu_q)$ has degree $q^k$. Indeed a proper subgroup of the group of $k$ independent root rotations would fix a nontrivial monomial in the radicals modulo $`q`$th powers of the radicals, giving the excluded dependence. This proves (6) by the degree formula.

At an unramified degree-one prime of $K$ over $p$, the condition that $p\equiv1\bmod q$ and each reduced $\gamma_i$ be a $`q`$th power is exactly that Frobenius have identity component in $J$. The polynomials $Z^q-\gamma_i$ have distinct roots in the residue closure, and in the presence of $\mu_q$ one scalar root gives them all. For each visible candidate on line $i$, (5) makes its index condition equivalent to the condition for $\gamma_i$, because $r,s$ and the torsion order are prime to $q$. Thus all members of a visible component pass or fail together.

## Comparing the means for every component size

Uniformly in the last range of $q$ the field $EF$ and all its subfields satisfy the degree and discriminant bounds in the prime ideal estimate. Indeed $\ln T=(2+o(1))m$ by the prime number theorem, so

~~~math
     |G|\le T^4\le X^{1/650},\qquad
     d'=[EF:\mathbb Q]\le m^2 T^4 q^3\le X^{1/200}
~~~

for large $n$. A rational basis of algebraic integers can be selected from monomials in the $\gamma_i$ with exponents below their degrees, roots of unity, and $`(Tq)`$th roots of the $\gamma_i$ with exponents below $Tq$. All conjugate moduli of the basis elements are $\le\exp(O(n))$, since $H(\gamma_i)\le(\ln2)/68$. The embedding determinant gives $\ln|\Delta_{EF}|\ll d'(n+\ln d')\le X^{1/150}$. Subfields inherit both bounds. Ramification of $EF$ can only lie over the discriminant of $K$ and primes dividing $Tq$, since adjoining the indicated roots of units is unramified elsewhere. In the bit interval this excludes only polynomially many primes per tuple orbit.

For a conjugation-invariant function $f$ on $G$ of absolute value at most one depending only on the generated cyclic subgroup, write $\langle f\rangle$ for its uniform group mean. Let $A(f)$ denote the sum of $f(g)$ over degree-one primes of $K$ in the bit interval unramified in the complete calculation, divided by the number of rational primes in that interval. Here $(g,j)\in G\times J$ is Frobenius. For $A_0(f)$ retain only $j=1$. We have

~~~math
       A(f)=\langle f\rangle+O(X^{-1/65}),\qquad
       |J|A_0(f)=\langle f\rangle+O(X^{-1/65}).                       \tag{7}
~~~

To see this, expand $f(g)=\sum_{D\ni g} b_D$ over cyclic subgroups of $G$. For a cyclic subgroup $C$ write $f(C)$ for the common value at generators. Then

~~~math
       b_D=\sum_{C\supseteq D,\ C\ {\rm cyclic}}
                    \mu(|C|/|D|)f(C).
~~~

Here $\mu$ is the Möbius function. Inversion holds because the subgroups of a cyclic group correspond to divisors. Average the expansion over conjugation. The average of $\mathbf1_{g\in D}$ becomes $|D|/|G|$ times the number of fixed cosets of $g$ on $G/D$. The sum of absolute coefficients of these fixed-coset functions is at most $|G|^2$, using at most $|G|$ cyclic subgroups. Each fixed-coset count summed at degree-one primes of $K$ counts degree-one primes of $E^D$ by the Frobenius action on embeddings. With the additional condition $j=1$, multiplication by $|J|$ instead gives the fixed-coset count on $`(G\times J)/(D\times\{1\})`$, corresponding to $`(EF)^{D\times\{1\}}`$.

Each resulting normalized count is $1+O(X^{-1/50})$ by the [prime ideal estimate (1)](prime-ideal-counts-at-exponential-degrees.md). Discarding ramified primes or the exceptional primes in the list and edge calculation preserves this error, since the number above any one prime is at most $X^{1/200}$ and $e^{0.47n}=X^{0.47/\ln2}$. Each fixed-coset function has group mean one by transitivity. The bound $X^{-1/50}|G|^2\ll X^{-1/65}$ proves (7).

Let $Z_p$ count components with at least one member satisfying $q\mid I_p(x)$, and $Z_p(t)$ count those of size $t$. For any function $w$ on positive integers of absolute value at most one we get

~~~math
 \begin{aligned}
    q(q-1)\,\mathbb E\sum_t w(t)Z_p(t)
         &=\mathbb E\sum_t w(t)C_p(t)+O(X^{-1/100}),
     \\ q^2(q-1)\,\mathbb E[Z_p(Z_p-1)]
         &=\mathbb E[C_p(C_p-1)]+O(X^{-1/100}).
 \end{aligned} \tag{8}
~~~

For the first line use $k=1$ in (7) with $f(g)$ equal to $w$ of the number of fixed candidates on the underlying line, taking zero for an empty set. Sum over Galois orbits of oriented lines meeting the list in at least one orientation. For a fixed Frobenius at $p$, the fixed oriented lines of each orbit correspond to degree-one primes of the stabilizer field $K$. In this correspondence the action on the candidates is exactly the Frobenius action above that prime, up to conjugacy. Indeed an embedding of $K$ fixed by Frobenius identifies the line with its image, and extending that embedding to $EF$ gives the stated action by restriction. Each visible line has **both** orientations fixed since at least one representative is fixed. Divide by two. For the second line use $k=2$, test nonempty fixed sets on both lines, sum over orbits of ordered tuples, and divide by four. There are at most $(2|\mathcal A|)^k=X^{o(1)}$ orbits. The discarded primes can also be restored on the graph side by the every-prime bound on the number of vertices, even after multiplication by $q^3$. This proves (8).

## From the first two moments to one event

Return to the first prime $q\ge X^{1/1024}$. Off the exceptional primes, $R_p$ is the sum of the sizes of all the components counted by $Z_p$. If $Z_p=0$ or $1$, then $w(R_p)=\sum_t w(t)Z_p(t)$ with $w(0)=0$. For $Z_p\ge2$ the error is at most $2Z_p(Z_p-1)$. By (8) its expected value after multiplication by $q(q-1)$ is at most

~~~math
            2\mathbb E[C_p(C_p-1)]/q+O(X^{-1/100})
                      \le X^{-1/1024+o(1)} .
~~~

The exceptional primes again contribute less than the error in (2). Taking the supremum over $w$ proves (2). The choice $w(t)=1$ for $t\ge1$ gives (1), and the every-prime vertex bound gives (4).

If $h>0$, take $a<h$ in the given range. The lift excludes every slow multiplier. If $h=0$, (5) implies that for any fixed $a>0$ there are arbitrarily many distinct Galois orbits of lines of units having $H<a$. Indeed each orbit has a positive minimum. Take any fixed number $b$ of these orbits and one representative $\gamma$ of minimum measure in the stable field of each. They have native rate below $a$ for large $n$ by the [box estimate](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial). For one representative the Galois orbit contains at most two roots per line, since its conjugates have equal height and no two distinct ones have torsion quotient. The mean number of visible conjugates tends to one by the prime ideal estimate in its field. The different orbits give disjoint components off the exceptional primes, so $\liminf_n\mathbb E C_p\ge b/2$. Sending $b$ to infinity proves (3).

In particular the upper estimate in (3) asks for control of the **first moment** of the ordinary component count. The double occurrences, which could obscure that mean in a probability of existence, have already been bounded in (8).
