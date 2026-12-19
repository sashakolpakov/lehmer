# Lifting the addition and multiplication tables of binary dilates

An ordinary binary sumset $B$ at a prime can have many dilates whose sum is small. We prove that if the joint sum has log size below twice that of $B$ by a specified margin, the scalars of **all** the dilates admit a common lift to a number field preserving both sums and products of pairs. There is no restriction on the number of scalars. The proof uses the actual bit length at every prime.

The application to [roots along addition chains](#root-constraints-from-addition-chains) lets us replace the $k$ classes in a stride test by $O(\ln k)$ dilates. A single set of binary sums on **all** sites suffices for arbitrarily many strides, with a fixed interval of growth rates independent of the list.

## A joint sum in the prime cycle

Take a prime $p$, put $n=\lceil\log_2p\rceil$, and let $y$ have multiplicative order at least $n$. Write

~~~math
     B=\left\{\sum_{i=0}^{n-1}\epsilon_i y^i:
                    \epsilon_i\in\{0,1\}\right\},\qquad
     S=\ln |B|,\quad \rho=S/n,\quad 0<\rho\le 10^{-30}.
~~~

Take **any** $D\subseteq\mathbb F_p^\times$ containing $1,y$. Let

~~~math
     T=\sum_{a\in D}a\cdot B,\qquad
     t=\frac1{10^5\rho},\qquad d_0=\left\lfloor
                    \frac{4n\rho}{\ln(1/\rho)}\right\rfloor .
~~~

Each scalar dilate $a\cdot B$ contributes one independent summand. For a nontorsion algebraic unit $v$ write $H(v)=\ln M(v)$, its log Mahler measure. Denote the least such measure in degrees at most $d$ by $H_d$, taking infinity for an empty set.

**Theorem 1.** Suppose

~~~math
                        \ln|T| < (2-2e^{-t})S.                         \tag{1}
~~~

Then a nontorsion algebraic unit $\beta$ reducing to $y$, of degree $d\le d_0$, satisfies

~~~math
                  H(\beta)+\frac{d}{4n}\ln(1/\rho)\le \rho .          \tag{2}
~~~

There is a map $a\mapsto\widehat a$ from $D$ to $\mathbb Q(\beta)^\times$ with $\widehat 1=1$, $\widehat y=\beta$, reducing to the original scalars under a **single** reduction on the ring they generate with their inverses. In particular it is injective. Simultaneously for all $a,b,c,d'\in D$,

~~~math
 \begin{aligned}
     a+b=c+d'&\quad\Longleftrightarrow\quad
                 \widehat a+\widehat b=\widehat c+\widehat{d'},
     \\ ab=cd'&\quad\Longleftrightarrow\quad
                 \widehat a\widehat b=\widehat c\widehat{d'} .
 \end{aligned}                                                        \tag{3}
~~~

In the additive assertion one may include zero with image zero. More generally, every integral linear relation on the scalars with coefficient vector of Euclidean norm at most $e^t$ is preserved.

### What divisibility in the multiplication table forces

Form the finitely generated abelian group $\Gamma$ on symbols $[a]$ for $a\in D$, written additively, with relations

~~~math
              [1]=0,\qquad [a]+[b]=[c]+[d']\quad(ab=cd').
~~~

Use the free quotient $\Gamma/\Gamma_{\mathrm{tors}}$. Let $r$ be the largest positive integer dividing $[y]$ there, with infinity for the zero vector. This is an integer matrix calculation. Under (1),

~~~math
                \boxed{\displaystyle rH_{d_0}<\rho .}                 \tag{4}
~~~

Indeed (3) gives a homomorphism from $\Gamma$ to the multiplicative group of the field. Thus $[y]$ cannot be torsion. Divisibility in the free quotient gives $\beta=\xi\gamma^r$ where $\xi$ is a root of unity and $\gamma\in\mathbb Q(\beta)^\times$. Since $\beta$ is a unit, $\gamma$ is a unit too. Summing positive logs of absolute values at all embeddings of $\mathbb Q(\beta)$ gives $rH(\gamma)\le H(\beta)$, since each conjugate of $\gamma$ occurs at least once. This proves (4).

For example, if $[y]$ vanishes in the free quotient, then

~~~math
                         |T|\ge |B|^{2-2e^{-t}}.                       \tag{5}
~~~

The same lower bound holds whenever $r\ge C\rho(\ln(2n)/\ln\ln(5n))^3$, with an absolute $C$, by the [degree bound](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). This conclusion applies at every prime, even if the table contains modular equalities that do not hold for any original choice of integer representatives.

## One saturated lattice for the whole table

For a list of residues write $\Lambda$ for its integer kernel and use the greatest-rank minimizing sublattice of $\Lambda$ for the cost

~~~math
                     (w-\mathop{\mathrm{rank}} M)v+\ln\det M
~~~

at threshold $v$, where $w$ is the list length and the determinant is Euclidean covolume in the span. We use the [variational and projection facts](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#from-a-single-small-class-to-the-whole-word). In particular any isometric embedding of a minimizer into another kernel lands in the minimizer there at equal or higher threshold, and every rank-$`j`$ sublattice of the projected kernel off a minimizer has determinant at least $\exp(jv)$. These facts hold for arbitrary lists.

Use $|D|$ lists of $4n$ positions, labelled by $a\in D$, carrying $a y^i$ for $0\le i<4n$. Denote the corresponding basis labels by $e_a$, so that $\sum V_a(Y)e_a$ is evaluated as $\sum a V_a(y)$. Use one kernel of this total reading and call its minimizer at $t$ the lattice $M$.

For the lists shortened to $n$ positions each, the log support is $\ln|T|$. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives minimum cost at $u=\ln\sqrt2$ at most $48\ln|T|$. Use four copies of that minimizer on successive blocks as a trial for $M$. Raising the threshold multiplies the cost by at most $t/u$, since an integer lattice has determinant at least one. Thus

~~~math
              \ln\det M\le 4(t/u)48\ln|T|
                    \le (384/u) t\rho n<\ln p .                       \tag{6}
~~~

The minimizer is primitive in the kernel, and the index in its ambient saturation divides $p$. Since this index is at most the determinant, $M$ is saturated. In particular all integer vectors in its rational span are modular relations.

The estimate (6) is where the joint sum matters. Estimating the lists separately would introduce a factor $|D|$.


### The base list

Take the small-threshold minimizer $N$ at $150\rho$ on the $n$ powers of $y$. Let $F$ be the monic polynomial gcd of its rows. By [the full gcd estimate (9)](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#the-small-threshold-in-one-class), $N$ is nonzero, $F$ is integral of degree at most the codimension $d_N\le d_0$ and has unit constant term. Moreover

~~~math
           \ln M(F)+\frac{d_N}{4n}\ln(1/\rho)\le \rho ,
~~~

where $M(F)$ denotes Mahler measure. Every irreducible factor of $F$ vanishing at $y$ is nontorsion. All fitting shifts of $N$ in each list belong to $M$. Therefore its rational span contains every multiple of $F$ fitting in any one list. To see this, $N$ uses both endpoints by isometric inclusion of shifts, since a missing endpoint would allow a shift of $N$ into itself. Divide the rows by $F$ and reduce modulo a divided row of largest degree $n-1-\deg F$. Shifts of the other divided rows span the quotient by coprimality. The remaining multiple of that largest row needs shifts by at most $3n$. The argument includes a constant divided row.

### Getting a fraction for every ratio

For every ordered pair $a,b\in D$ with $a\ne b$, consider the minimizer at $t$ on just their two lists shortened to $n$ positions. The sum map on their binary readings has a fiber of size at least

~~~math
                     |B|^2/|T|>|B|^{2e^{-t}}.
~~~

Here $0\in B$ gives $a\cdot B+b\cdot B\subseteq T$. Count distinct pairs of values, fixing one binary representative for each value. Subtract a fixed representative pair from the others in the fiber. These differences are modular relations of norm at most $\sqrt{2n}$. By the [projected Gaussian count](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) with $s=2n$, there are at most $\exp(80nt e^{-2t})\le |B|^{2e^{-t}}$ projections off the pair minimizer. This uses $40t e^{-t}\le\rho$ for our $t$.

Hence two distinct pairs have the same projection. Subtracting gives signed polynomials $f,g$ of degree below $n$ such that

~~~math
                  f e_b-g e_a\quad\text{belongs to the pair minimizer},
           \qquad b f(y)=a g(y)\ne0.                                 \tag{7}
~~~

The membership follows by primitivity in the pair kernel. The two entries of a pair determine each other in a fiber, which gives nonvanishing. If $a/b=c/d'$ with $c,d'\in D$, the same relation on the lists $d',c$ and **every shift by $0,\ldots,3n$** belongs to $M$. Indeed relabelling and shifting the pair multiplies the modular reading by a nonzero scalar, so is an isometric embedding of its kernel. In particular this applies to the original pair.

For $a\ne1$ take (7) with $b=1$ to fix a representation $f_a e_1-g_a e_a$. For $a=1$ use $f_1=g_1=1$. We have $f_a(y)/g_a(y)=a$ for every $a$.

### Scalar identities before choosing a field

Consider all relations $\sum_a c_a a=0$ with integer coefficients of Euclidean norm at most $e^t$. The vector $\sum_a c_a e_a$ and each of its shifts in the lists belong to $M$. Indeed any nonzero projection off $M$ in the kernel has length strictly greater than $e^t$ by greatest rank. Include $Y e_1-e_y$ and its fitting shifts, which also have norm below $e^t$. Finally include the vectors in (7) for every matching pair of ratios, with their shifts.

For any one of the unshifted generators $V=\sum_a h_a(Y)e_a$, reduce each coefficient modulo $F$. This is allowed in the rational span of $M$ by the base-list assertion above. In the following formula the $h_a$ may be the original coefficients. With $J$ their nonzero indices, the polynomial

~~~math
                  R_V=\sum_{a\in J} h_a f_a
                              \prod_{b\in J,\ b\ne a} g_b              \tag{8}
~~~

has remainder modulo $F$ whose shifts by $0,\ldots,n$ on the base list belong to that span.

Here are the degree details. Multiply $V$ by the remainder of $\prod_{b\in J}g_b$ modulo $F$, then reduce each entry modulo $F$. For each $a$, use the relation $g_a e_a=f_a e_1$ modulo the span, multiplied by the remainder of $h_a\prod_{b\ne a}g_b$. Reducing again gives exactly the remainder of (8) on the base list. All multipliers used for actual row operations have degree below $n$. The original vectors have degrees below $n$ and all their shifts through $3n$ are available. Thus even allowing the extra $n$ shifts, every operation fits inside $4n$. The proof does not bound the degree of the unreduced product in (8).

Let $Q$ be the monic gcd of $F$ and all the $R_V$. It is integral as a monic divisor of $F$. Modulo $F$ the remainders generate the ideal of $Q$, so rational linear combinations of their shifts by less than $\deg F$ recover $Q$ modulo $F$. As the needed multiples of $F$ also fit, $Q e_1$ lies in the span. Saturation now gives $Q(y)=0\bmod p$.

Choose a root $\beta$ of a monic irreducible factor of $Q$ vanishing at $y$. This proves (2) by the base-list estimate. Set

~~~math
                         \widehat a=f_a(\beta)/g_a(\beta).
~~~

Both numerator and denominator reduce to nonzero residues, so reduction at $\beta\mapsto y$ extends to the ring generated by these fractions and their inverses. Evaluating (8) proves all the claimed linear relations. Taking $V=Y e_1-e_y$ gives $\widehat y=\beta$. For two equal ratios with different numerator and denominator, use the same $f,g$ in (7). The evaluated equations give equality of the two lifted ratios since $g(\beta)$ reduces to a nonzero residue. Ratios equal to one need no equation. Clearing denominators proves preservation of the products in (3). Reduction gives both reverse implications.

## Root constraints from addition chains

Choose a finite nonempty set $\mathcal K$ of strides $k\ge2$. For each $k$ choose a residue $z_k$ with $z_k^k=y$ and an addition chain from $1$ to $k$. This means that each entry after the first is the sum of two earlier entries, possibly equal. Form $D$ from $1$ and all $z_k^i$ at the chain entries $i$, taking each scalar just once. Thus $y\in D$. Let $L$ be the lcm of the strides.

Under (1), the product identities give $\widehat{z_k}^k=\beta$. Equivalently $[y]=k[z_k]$ in $\Gamma$, so $L\mid r$ in the free quotient. In particular

~~~math
     \boxed{\displaystyle
           LH_{d_0}\ge\rho \quad\Longrightarrow\quad
                    |T|\ge |B|^{2-2\exp(-1/(10^5\rho))}.}             \tag{9}
~~~

Reading the binary expansion of $k$ after the leading one uses at most two new entries per digit, by doubling and adding one when necessary. The number of additional lists for this stride is at most $1+2\lfloor\log_2 k\rfloor$. Neither the width nor the allowed rate depends on this number.

For example, let $z^{2^J}=y$ and use

~~~math
                 D=\{1,z,z^2,z^4,\ldots,z^{2^J}\}.
~~~

For all sufficiently large $n$, choosing $J=\lceil3\log_2\ln n\rceil$ proves (9) for this set. Indeed $2^J\ge(\ln n)^3$ exceeds the threshold following (5). Thus $O(\ln\ln n)$ dilates suffice to get the stated growth at every prime. More precisely, with $\eta=10^{-30}$, for every such $y,z$ of order at least $n$,

~~~math
     \ln|T|\ \ge
        \ \min\left\{\eta n,\big(2-2\exp(-1/(10^5\eta))\big)\ln|B|\right\}.
                                                                         \tag{10}
~~~

For $\rho>\eta$ use $B\subseteq T$. If $\rho$ is below a fixed positive constant, (10) alone still allows both rates to tend to zero.

### Exact cutoff with all positions and a fixed interval

Fix $0<\eta\le10^{-30}$ and the chains as above. On inputs of actual bit length $n$ with $y$ of order at least $n$, impose $\eta/3\le\rho\le\eta$. There is a sharp alternative at $Lh=\eta$, where $h$ is the infimum of log measures of nontorsion units.

* If $Lh\ge\eta$, (9) holds for every choice of roots at every such input.
* If $Lh<\eta$, there are arbitrarily large primes with permitted inputs and choices of roots for which $\ln|T|/\ln|B|\to1$.

For the second assertion apply the [normalization argument](one-binary-set-and-the-least-common-multiple-of-all-successful-strides.md#realizing-all-the-intersections) with exponent $L$. It gives a fixed unit $\gamma$ with all powers retaining degree and $\theta=H(\gamma^L)\in[\eta/2,\eta)$. Take $y$ the reduction of $\beta=\gamma^L$ and $z_k$ the reduction of $\gamma^{L/k}$ at arbitrarily large primes admitting such a scalar reduction of $\gamma$. The norm and support estimates there apply at $n$ itself since $\theta<\ln2$. In particular $y$ has order at least $n$ and $\ln|B|\ge n\theta$.

The full sum $T$ comes from words in $\beta$ with digits in a **fixed finite set** of algebraic integers in $\mathbb Q(\beta)$, the subset sums of the chain entries lifted to powers of $\gamma$. Scaling at the conjugates and using the norm as in the [embedding count](independent-shifts-in-a-direct-sum-inside-the-binary-support.md#a-common-set-for-every-mask) gives $\ln|T|\le n\theta+O(\ln(2n))$. This proves the asserted limit and puts $\rho$ in the required interval. It also proves that the reverse direction works with all the $z_k$ taken from a single common modular root.

### One doubling sequence and the remaining bound

For $J\ge1$, let $c_J$ indicate the existence of a permitted input in the fixed interval with $y=z^{2^J}$ and

~~~math
                 \left| B+\sum_{i=0}^J z^{2^i}\cdot B\right|
                                < |B|^{3/2}.                          \tag{11}
~~~

Here one may retain repeated scalars in the sum, since this only enlarges it for the upper-cutoff argument and still gives a fixed alphabet for the converse. Then

~~~math
               c_J=\mathbf 1_{\{2^J h<\eta\}},\qquad
               \sum_{J\ge1}c_J u^J=\sum_{2^J h<\eta,\ J\ge1} u^J.
~~~

A single $J$ excluding (11) would give $h\ge 2^{-J}\eta$ and hence [uniform exponential growth](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). At a bit-length cutoff $n\le N$ the series defined by the existence tests has degree at most

~~~math
                3\log_2\ln N-3\log_2\ln\ln N+O(1),
~~~

by (4) and the degree bound following (5). A bound independent of $N$ remains open. Compared with the [simultaneous intersection test](one-binary-set-and-the-least-common-multiple-of-all-successful-strides.md#a-simultaneous-test-in-the-prime-cycle), this formulation keeps the whole word, the same fixed interval and only one comparison of support sizes for each length of the doubling sequence.
