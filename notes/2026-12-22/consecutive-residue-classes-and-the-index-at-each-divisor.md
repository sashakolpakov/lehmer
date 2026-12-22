# Consecutive residue classes and the index at each divisor

Let $\beta$ be an algebraic unit of degree $d$, with monic minimal
polynomial $P$. Fix $q\ge2$ such that $\beta^q$ still has degree $d$.
Write

~~~math
 O=\mathbb Z[\beta],\qquad L=\mathbb Z[\beta^q],\qquad
 L_a=\sum_{i=0}^{a-1}\beta^iL,\qquad J_a=[O:L_a]\qquad(1\le a\le q).
~~~

Thus $`J_1`$ is the index at stride $q$ and $`J_q=1`$. Any translate of
the consecutive classes has the same index, since multiplication by
$\beta$ is invertible and $\beta^q L=L$. For $m>1$ dividing $q$ put

~~~math
 D_m=\frac{\left|\prod_{P(y)=0}\prod_{\mathop{\mathrm{ord}}(\zeta)=m}
                                      P(\zeta y)\right|}{\Phi_m(1)^d},
~~~

where $`\Phi_m`$ is the cyclotomic polynomial. These are the primitive
rotation resultants of [the stride loss formula](loss-on-iterating-several-strides.md#combining-losses-on-one-word)
with their diagonal factors removed.

## Two finite divisibilities

All the $`D_m`$ are positive integers. For every $1\le a\le q$ and
every $m>1$ dividing $q$,

~~~math
 \boxed{\displaystyle
 J_a^{\binom q2}\ \mid\ J_1^{\binom{q-a+1}2},
 \qquad
 J_{q-1}^{q\varphi(m)}\ \mid\ D_m.}                                  \tag{1}
~~~

In particular the index remaining when just one class is omitted
must be paid for at **each** divisor. The quadratic exponent in the
first assertion is sharp. Neither statement needs a limit or a
restriction on the primes dividing the indices.

To see integrality, replace $P(\zeta y)$ in the product by
$(P(\zeta y)-P(y))/(\zeta-1)$. This gives the displayed quotient in
absolute value and uses algebraic integers. The product is rational
by Galois invariance. No two distinct conjugates have the same
$`q`$th power by the degree hypothesis. The Vandermonde determinant
on the power bases of $O$ and $L$ gives

~~~math
          J_1^2=\prod_{m\mid q,\ m>1}D_m .                           \tag{2}
~~~

Indeed removing the diagonal in the product over the nonidentity
$`q`$th roots leaves the absolute product over ordered pairs of distinct
roots $y,z$ of $(y^q-z^q)/(y-z)$.

## A direct calculation for one omitted class

Write $`P(T)=\sum_{i=0}^{q-1} T^i P_i(T^q)`$ and put
$A=\mathbb Z[Y,Y^{-1}]$, $`I=(P_0(Y),\ldots,P_{q-1}(Y))`$. Then

~~~math
          J_{q-1}=|A/I|,\qquad |O/IO|=J_{q-1}^q,                    \tag{3}
~~~

with $Y$ acting on $O$ by $\beta^q$. Indeed $O$ has the presentation
$A[T]/(T^q-Y,P(T))$. Before imposing $P$, the powers through $T^{q-1}$
form a free basis. Quotienting additively by the first $q-1$ lanes
leaves the last coordinates of $T^jP(T)$ for $`0\le j<q`$ as relations.
These coordinates are exactly $`P_{q-1-j}(Y)`$. Modulo $I$ the entire
relation $P(T)$ disappears, proving the second formula.

For a primitive $`m`$th root $\zeta$, work in the tensor product
$`O\otimes_{\mathbb Z}\mathbb Z[\zeta]`$. The element

~~~math
 \frac{P(\zeta\beta)-P(\beta)}{\zeta-1}
       =\sum_{i=0}^{q-1} \frac{\zeta^i-1}{\zeta-1}\beta^i P_i(\beta^q)
~~~

lies in the extension of $I$. The quotient by this element has order
$`D_m`$ by the determinant of multiplication. The quotient by $I$ has
order $`J_{q-1}^{q\varphi(m)}`$ by (3), proving the second divisibility.
The tensor product keeps all pairs of embeddings even if the two
fields have nontrivial intersection.

There is a further compatibility across different strides. Write
$`B_q=J_{q-1}`$ and use $`B_m`$ for the analogous index at stride $m$.
Then $`B_q^{q/m}\mid B_m`$ for every $m>1$ dividing $q$. Each coefficient
group modulo $m$, evaluated at $\beta^m$, is a sum of coefficient
groups modulo $q$ evaluated at $\beta^q$ and multiplied by powers of
$\beta$. Thus the ideal in $O$ at stride $m$ is contained in the one at
stride $q$. Apply the second part of (3) to both.

## A bound using all the divisors

Fix an arbitrary prime $\ell$ and give a pair of distinct $`q`$th
roots $z,u$ weight

~~~math
             c(z,u)=\frac{v_\ell(D_m)}{\varphi(m)},
                         \qquad m=\mathop{\mathrm{ord}}(z/u).
~~~

Order the $`q`$th roots arbitrarily as $`z_1,\ldots,z_q`$. At every
$t>a$ choose any $a-1$ indices $`U_t`$ from $1,\ldots,t-1$. Then

~~~math
 \boxed{\displaystyle
        q v_\ell(J_a)\le
        \sum_{t=a+1}^q\ \sum_{\substack{i\lt t\\ i\notin U_t}}
                  c(z_t,z_i).}                                      \tag{4}
~~~

In particular one can drop the $a-1$ heaviest earlier pairs at each
step. For $a=q-1$ one may leave any single pair. For $a=1$ the
right side equals $`qv_\ell(J_1)`$ by (2). Under a uniform ordering
and uniform choices of the omitted pairs, every pair has the same
probability of being kept. The number kept is $\binom{q-a+1}2$.
Averaging (4) proves the first divisibility of (1).

### Proof of the bound

Take a primitive $`q`$th root $\xi$ and extend scalars from $A$ to
$S=\mathbb Z[\xi,T,T^{-1}]$ with $Y=T^q$. This is a free extension
of rank $q\varphi(q)$. In the new presentation of $O$ use the
variable $w$ with $\beta=Tw$ and set $g(w)=P(Tw)$. Put

~~~math
 R_t=S[w]\Big/\prod_{i=1}^t(w-z_i),\qquad
 G_t=R_t\Big/\left(gR_t+\sum_{j=0}^{a-1}S w^j\right).
~~~

The last quotient is of $S$-modules. Since $T$ is invertible, $`G_q`$
is the scalar extension of $`O/L_a`$ and has order
$`J_a^{q\varphi(q)}`$. All $`G_t`$ are quotients of it, and $`G_t=0`$ for
$t\le a$.

For $t>a$ the kernel of $`G_t\to G_{t-1}`$ is generated over $S$ by
the class of $`e(w)=\prod_{i<t}(w-z_i)`$. Indeed the kernel before
quotienting is $S e(w)$ and the imposed relations map onto the
relations at $t-1$. In $`R_t`$ we have $`we(w)=z_t e(w)`$, so $`g(z_t)`$
kills the class. Set

~~~math
            h_i(w)=\frac{g(w)-g(z_i)}{w-z_i}\in S[w].
~~~

Another annihilator of the class is $`\prod_{i<t,\ i\notin U_t}h_i(z_t)`$.
To see this, multiply $e(w)$ by the product, replace each $`h_i(z_t)`$
by $`h_i(w)`$ using the eigenvalue identity in $`R_t`$, and reduce modulo
$`gR_t`$. The result is

~~~math
          \prod_{i\in U_t}(w-z_i)
          \prod_{\substack{i\lt t\\ i\notin U_t}}(-g(z_i)).
~~~

This has degree at most $a-1$ in $w$ and therefore vanishes in $`G_t`$.
No root difference has been inverted.

The ring $`S/(g(z_t))`$ is free of rank $d\varphi(q)$ over $\mathbb Z$,
by the change of variable $`T\mapsto T/z_t`$ and the unit constant term
of $P$. In this ring multiplication by $`h_i(z_t)`$ has absolute
determinant

~~~math
                    D_m^{\varphi(q)/\varphi(m)},
                \qquad m=\mathop{\mathrm{ord}}(z_i/z_t).
~~~

Indeed in each embedding of $\mathbb Z[\xi]$ its conjugate values are
the divided differences in the proof of integrality, multiplied by
units of absolute value one. The ratio $`z_i/z_t`$ runs over every
primitive $`m`$th root equally often. Determinants multiply, so the two
annihilators bound the valuation of the kernel order by
$`\varphi(q)\sum_{i<t,\ i\notin U_t}c(z_t,z_i)`$. Summing over $t$
and dividing by $\varphi(q)$ proves (4).

### Sharpness

For any integer $b>2$ take $P(T)=T^q+bT-1$. Its monic reciprocal
has exactly one root outside the unit circle and none on it by
Rouché's theorem applied to the term $-bT^{q-1}$. A nonconstant
monic integer factor with all roots inside would have a nonzero
constant term of absolute value less than one, so $P$ is irreducible.
Here $\beta^q=1-b\beta$ and $L=\mathbb Z[b\beta]$. In the power basis,

~~~math
 L_a=\bigoplus_{i=0}^{q-1} b^{\max(0,i-a+1)}\mathbb Z\beta^i,
                 \qquad J_a=b^{\binom{q-a+1}2}.
~~~

Each displayed generator is in $`L_a`$. Conversely, reducing a product
$\beta^j(b\beta)^k$ with $`j<a`$ and $j+k\ge q$ preserves the factor
$b^k$, where $k\ge q-a+1$. This proves equality. Each primitive
divided difference is $b\beta$, giving $`D_m=b^{q\varphi(m)}`$.
This example concerns the index inequalities only.

## Ordinary binary sums in a prime cycle

Let $p$ be a prime, $P(x)=0$ in $`\mathbb F_p`$, and $N\ge1$. For
$1\le a\le q$ let $`Y_a`$ be the set of sums of subsets of the powers
$x^i$ with $`0\le i<N`$ and $`i\bmod q<a`$. Write $H=\ln M(P)$ and
assume

~~~math
                      (N-1)H+d\ln N<\ln p.                           \tag{5}
~~~

This holds eventually at $N$-bit primes for fixed $P$ with $`H<\ln2`$.
For $`1\le j<q`$ put $`K_j=J_j/J_{j+1}`$ and let $`n_j`$ count the
positions in residue class $j$ in the word. Then

~~~math
 \boxed{\displaystyle
       \frac{|Y_a|}{|Y_1|}\ge
                    \prod_{j=1}^{a-1}\min(n_j+1,K_j).}              \tag{6}
~~~

In particular if $`\lfloor N/q\rfloor+1\ge J_1`$, then

~~~math
       \frac{|Y_a|}{|Y_1|}\ge\frac{J_1}{J_a}
              \ge J_1^{\,1-\binom{q-a+1}2/\binom q2}.
~~~

For $a=q-1$ the gain is at least $`B_q^{\binom q2-1}`$. Even without the
length condition on $`J_1`$, (6) gives the lower bound
$`\min(\lfloor N/q\rfloor+1,B_q)^{a-1}`$, since each added lane maps
onto one new copy of $A/I$ in (3).

To prove (6), first count at $\beta$. In the finite additive group
$`L_{j+1}/L_j`$ of size $`K_j`$, multiplication by $\gamma=\beta^q$
is an automorphism. The orbit of $`v=\beta^j\bmod L_j`$ generates this
group. If $`E_s`$ consists of the binary sums on its first $s$ iterates,
then $`E_{s+1}=E_s+\{0,\gamma^s v\}=\gamma E_s+\{0,v\}`$. Equality of
two successive sizes gives $`E_s=\gamma E_s`$ and $`E_s+v=E_s`$, so $`E_s`$
is already the whole group. Thus $`|E_s|\ge\min(s+1,K_j)`$. Distinct
cosets give disjoint translates of the sums on the first $j$ lanes.
Multiply the gains from $j=1$ to $a-1$.

Finally a nonzero difference of two full binary sums at $\beta$ has
absolute norm at most $N^d\exp((N-1)H)$. If it vanished at $x$ its
norm would be divisible by $p$, contrary to (5). Hence all the counts
agree after reduction.

The bound measures the growth forced by the power order indices.
It gives no uniform exponential estimate when the indices are small
or the added lanes have too few positions to fill their quotients.
