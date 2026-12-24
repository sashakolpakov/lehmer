# All fields of minimal degree among the root-of-unity twists

## The list of fields

Let $K$ be a number field, $`\mu_\infty`$ the group of all roots of unity and $`\mu_m`$ its subgroup of order $m$. For a number field $E$ write $`w_E=|\mu_\infty\cap E|`$ and put $`w=w_K`$. Suppose $`z\in K(\mu_\infty)`$ is a nontorsion unit with some positive power in $K$. Define

~~~math
          a=\min\{j\ge1:z^j\in K^\times\mu_\infty\}.
~~~

Choose a twist $`x\in z\mu_\infty`$ with $x^a=\lambda\in K$. Then $a\mid w$ and $a$ is the minimum of $[K(y):K]$ for $`y\in z\mu_\infty`$. In fact every such degree is a multiple of $a$. The polynomial $T^a-\lambda$ is irreducible over $K$.

**Theorem.** The distinct fields $E=K(y)$ at this minimum have the following complete list.

* There are exactly $a$ ordinary fields, each cyclic over $K$,

~~~math
                  K(x\eta),\qquad \eta\in\mu_{aw}/\mu_w ,             \tag{1}
~~~

where one uses representatives of the cosets.
* Extra fields require $`a=2a_0`$ with $`a_0`$ odd and $\mathrm i\notin K$. In this case let $2^t$ be the exact power of two dividing $`w_{K(\mathrm i)}`$, so $t\ge2$. Choose a primitive $2^{t+1}$-st root $\xi$ and set $\zeta=\xi^2$. The extra fields exist exactly when $\lambda\zeta$ is a square in $K(\mathrm i)$. If so, there are exactly $`a_0`$ of them. With $w'=w/2$ they are

~~~math
             K(x\xi\eta),\qquad \eta\in\mu_{a_0 w'}/\mu_{w'} .         \tag{2}
~~~

Every field in the list contributes exactly $`w_E`$ twists of minimum relative degree. Thus their total number is

~~~math
                          \boxed{\sum_E w_E}.                        \tag{3}
~~~

Indeed the twists in a field containing $y$ are exactly $`y(\mu_\infty\cap E)`$, and minimality means that each generates that same field over $K$. The sum allows the fields to contain different groups of roots of unity.

This applies to the [minimal twists at sharp dyadic drops](equal-degrees-at-sharp-drops-in-the-coset-count.md#all-twists-of-minimal-degree). When the family consists of all minimal twists, each generating a field containing $K$, their common absolute degree is $ka$ for $k=[K:\mathbb Q]$. In the increasing linear part of the [coset score (2)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles), the slope is then $`2\sum_E w_E/(ka)`$.

## The minimal power and the cyclic extension

The exponents $j\in\mathbb Z$ with $`z^j\in K^\times\mu_\infty`$ form the subgroup $a\mathbb Z$. For any twist $y$, all its conjugates over $K$ differ by roots of unity. Thus its relative norm is $y^{[K(y):K]}$ times a root of unity, giving the asserted divisibility by $a$. In particular $[K(x):K]=a$ by $x^a=\lambda$.

Work in a finite cyclotomic extension of $K$ containing $x$ and $`\mu_a`$. Its group over $K$ is abelian. For an automorphism $\sigma$ put $`c_\sigma=\sigma x/x\in\mu_a`$ and write $`u_\sigma`$ for an integer giving the powering action on $`\mu_a`$. Commutation with any $\tau$ gives

~~~math
                   c_\sigma^{u_\tau-1}=c_\tau^{u_\sigma-1}.
~~~

Consequently $`x^{u_\tau-1}/c_\tau`$ is fixed by every $\sigma$. We obtain $`a\mid u_\tau-1`$ for every $\tau$, so $`\mu_a\subset K`$. The extension $K(x)/K$ is cyclic since its group acts by multiplication by these roots. The same argument applies to every $x\eta$ with $\eta^a\in K$.

## The roots a minimum field can acquire

Take any minimum twist $y$, put $E=K(y)$, and let $G$ be the Galois group of $E/K$. This is an abelian extension of degree $a$ since $E$ lies in a cyclotomic extension of $K$. We use the following constraint. For $\sigma\in G$ of order $p^h$ with $p$ prime and $h\ge1$, put $`c=\sigma y/y\in\mu(E)=\mu_\infty\cap E`$. Then

~~~math
       c^{p^{h-1}}\notin
              \{\sigma\omega/\omega:\omega\in\mu(E)\}.                \tag{4}
~~~

Otherwise $y^{p^{h-1}}/\omega$ belongs to the fixed field of $\sigma$. Its norm down to $K$ would put $y^{a/p}$ in $`K^\times\mu_\infty`$, violating minimality. In (4) only the $p$-primary component of $c$ matters. Indeed $`y^{p^h}/\prod_{j=0}^{p^h-1}\sigma^j y`$ is a root of unity with quotient under $\sigma$ equal to $c^{p^h}$. On the prime-to-$`p`$ component raising to $p^h$ is invertible.

Suppose $p\mid a$ and first take $p$ odd, or $p=2$ with $\mathrm i\in K$. We claim the $p$-power roots of unity in $E$ are already in $K$. Otherwise some $\sigma$ of order $p^h$ acts nontrivially on their cyclic group of order $p^v$. Indeed $`\mu_p\subset K`$, so the image lies in the group of powering automorphisms congruent to one modulo $p$, a $p$-group. Write $u$ for the exponent of $\sigma$ there. We have $u\equiv1\bmod p$, and $u\equiv1\bmod4$ in the case $p=2$. The sum

~~~math
                       1+u+\cdots+u^{p^h-1}
~~~

has $p$-adic valuation $h$, by factoring successively into sums of $p$ terms, each of valuation one by the binomial theorem. The product of all $\sigma^j c$ for $`0\le j<p^h`$ is one. Thus the $p$-component of $c$ has order at most $p^h$. Its $p^{h-1}$-st power lies in $`\mu_p`$, which is contained in the image of $\omega\mapsto\sigma\omega/\omega$ on $`\mu_{p^v}`$ because this image is nontrivial. This contradicts (4).

The only possible growth at a prime dividing $a$ now has $p=2$, $\mathrm i\notin K$ and $\mathrm i\in E$. Then $`a=2a_0`$ with $`a_0`$ odd by $a\mid w$. Let $\sigma$ be the unique involution of $G$. The $2$-power roots of unity in $E$ are exactly those in $K(\mathrm i)$ since $[E:K(\mathrm i)]$ is odd and adjoining more has degree a power of two. On $`\mu_{2^t}`$ the odd part of $G$ acts trivially. Thus the fixed subgroup for $\sigma$ has order two. Its quotient map $\omega\mapsto\sigma\omega/\omega$ on $`\mu_{2^t}`$ has image the squares, of index two. By (4) the $2$-component of $c$ must be primitive of order $2^t$. Since $\sigma c=c^{-1}$, the involution acts by inversion on $`\mu_{2^t}`$.

In particular this growth is impossible in (1), since there the quotients of a generator are in $`\mu_a`$ and their $2$-components have order at most two. Thus in every field in (1), at each prime dividing $a$ the roots of prime-power order are exactly those in $K$. If two representatives in (1) give the same field, their ratio belongs to this field and to $`\mu_{aw}`$. It therefore belongs to $`\mu_w`$, since the primes outside $a$ have unchanged exponents in $aw$. This proves distinctness.

## Exhaustion and the extra fields

Write $y=x\rho$ with $`\rho\in\mu_\infty`$. Since $\rho^a=y^a/\lambda\in E$, the component of $\rho$ of order coprime to $a$ belongs to $E$. Remove it from $y$ without changing the generated field, by minimality. For every prime dividing $a$ where the roots of prime-power order are unchanged, the corresponding component of $\rho^a$ belongs to $K$.

If all are unchanged, the resulting $\rho$ belongs to $`\mu_{aw}`$, giving (1). Otherwise we are in the case of the involution just analyzed. The odd component of $\rho$ belongs to $`\mu_{a_0 w'}`$. The $2$-component has order at most $2^{t+1}$ because its square belongs to $`\mu_{2^t}`$. Its order must be exactly $2^{t+1}$, since otherwise it could be removed in $E$, giving an ordinary field. Its ratio to the chosen $\xi$ belongs to $K(\mathrm i)$, so we can take $y=x\xi\eta$ with $`\eta\in\mu_{a_0 w'}`$.

For every such choice, $`y^a=\lambda\zeta^{a_0}\eta^a`$ generates $K(\mathrm i)$ over $K$, since $`\eta^{a_0}\in K`$ and $`\zeta^{a_0}`$ is primitive. If $[K(y):K]=a$ then $`y^{a_0}`$, whose square is in $K(\mathrm i)$, must itself lie there by odd degree. Conversely this membership gives degree at most $`2a_0`$, hence equality. Equivalently $\lambda\zeta$ is a square in $K(\mathrm i)$, since $`a_0`$ is odd and $\eta^a$ is a square in $K$. This condition is independent of the primitive $\xi$ chosen. The odd-primary result for primes dividing $`a_0`$ gives distinctness in (2) by the same ratio argument as for (1). This proves the list.

## What the unit condition imposes

When (2) occurs, $\zeta+\zeta^{-1}\in K$ by the inversion action. Using

~~~math
                    (1+\zeta)^2=\zeta(2+\zeta+\zeta^{-1})
~~~

and the two square classes of $K^\times$ that become squares in $K(\mathrm i)$, we obtain

~~~math
             \lambda=\pm(2+\zeta+\zeta^{-1})v^2,\qquad v\in K^\times.
~~~

Conversely this identity with $\zeta+\zeta^{-1}\in K$ implies the square condition. Since $\lambda$ is a unit, the ideal generated by $2+\zeta+\zeta^{-1}$ is a square of a principal ideal. In particular every prime of $K$ above two has ramification index divisible by $2^{t-1}$. Indeed in the cyclotomic field $(1+\zeta)^{2^{t-1}}$ is two times a unit, by taking the product over the primitive $2^t$-th roots and noting that their corresponding factors differ by units. Thus $(2+\zeta+\zeta^{-1})^{2^{t-2}}$ is two times a unit as well.

There is a separate restriction on the factors in (3) at primes $q\nmid a$. Every field on the list is unramified over $K$ at finite primes away from $a$. In (1) use the discriminant of $T^a-(x\eta)^a$ with unit constant term. In (2) use $K(\mathrm i)/K$ and then the polynomial $`T^{a_0}-y^{a_0}`$ over $K(\mathrm i)$, again with a unit. Hence for $q\nmid a$, if $`q^j\mid w_E`$ then every prime of $K$ above $q$ has ramification index divisible by $\varphi(q^j)$, by total ramification in the prime-power cyclotomic field.

## A unit with eight minimal twists

Take $K=\mathbb Q(\sqrt7)$ and $x=\sqrt2/(3+\sqrt7)$. Then $x^2=8-3\sqrt7$ is a nontorsion unit and $K=\mathbb Q(x^8)$. No twist of $x$ is in $K$, since its ratio to $x$ would square into $`\mu(K)=\{1,-1\}`$ and none of the four possibilities works. Thus $a=2$.

The ordinary fields are $K(\sqrt2)$ and $K(\sqrt{-2})$. The extra field is $K(\mathrm i)$, as seen from $x\exp(\pi\mathrm i/4)=(1+\mathrm i)/(3+\sqrt7)$. Their numbers of roots of unity are respectively two, two and four. Indeed all three fields are biquadratic, and among their quadratic subfields the only imaginary quadratic field with additional roots of unity is $\mathbb Q(\mathrm i)$ in the last field. A cyclotomic subfield of degree four would have to be $`\mathbb Q(\mu_8)`$ or $`\mathbb Q(\mu_{12})`$ by the biquadratic Galois group, and neither occurs. Formula (3) therefore counts exactly the eight elements $`x\mu_8`$.

All eight are reciprocal. The automorphism of $`K(\mu_8)`$ sending $\sqrt7$ to $-\sqrt7$ and inverting the eighth roots of unity fixes $\sqrt2$ and sends $x$ to $1/x$. This example concerns the field classification. Its log Mahler measure exceeds the small thresholds of the coset problem.
