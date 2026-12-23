# The rank of all linear readings of the binary partition

## Linear forms of the bits

At width $n$ take the partition of $`\{0,1\}^n`$ given by an input minimizing the number of distinct ordinary subset sums over $n^3$-bit primes and multipliers of order at least $n^3$. Write $`D_n`$ for its number of parts and put

~~~math
       S=\ln D_n,\quad s=r(n)=S/n,\quad\ell=\ln(1/s),\quad
                     \Delta(n)=r(n)-r(2n).
~~~

Take the vector space of rational linear forms on the bits which are constant on every part, allowing a different constant on each part. Its dimension $`a_n`$ is the codimension of the rational span of the within-part differences. Equivalently it counts the maximum number of linearly independent rational statistics one can recover from the single modular reading.

**Theorem.** For all sufficiently large $n$ and sufficiently small $s$, at every minimizing input,

~~~math
       \boxed{\displaystyle a_n\ell\ll s^\rho n\Delta(n)}            \tag{1}
~~~

for an absolute $\rho>0$. In fact there is **one monic recurrence of order at most the right side divided by $\ell$**, up to a constant, satisfied by the coefficient lists of all the forms. Its constant term is a unit. The recurrence can be constructed from collisions supported on a shorter prefix.

For $`n_i=2^i`$, $`s_i=r(n_i)`$, any $`0\le\eta<\rho`$ and a sufficiently small fixed cutoff $`s_0`$ this gives

~~~math
    \sum_{\substack{i\ge J\\s_i\le s_0}}
        \frac{a_{n_i}\ln(1/s_i)}{n_i s_i^{1+\eta}}
                         \ll_\eta s_J^{\rho-\eta}
~~~

by [integration over the intervals of decrease](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-summation-and-its-limit). Thus even if the relative decreases have infinite sum, the normalized rank has finite sum with this additional weight.

## Shorter prefixes of the same winner

By the [unit transfer](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) fix a minimizing minimal polynomial $P$ of a nontorsion unit giving exactly this binary partition. At width $w$ write $S(w)$ for its binary log count, $`\Lambda_P(w)`$ for its relation lattice and use the notation $`B_t,M_t`$ of the [relative determinant estimate](the-determinant-loss-on-passing-to-an-additive-image.md#a-relative-estimate). Abbreviate

~~~math
     B(w)=B_u(\Lambda_P(w)),\qquad u=\ln\sqrt2,\qquad
     M(w)=M_u(\Lambda_P(w)).
~~~

Let $G(w)$ be the primitive gcd of $M(w)$ with positive leading coefficient. Put

~~~math
       H=H_{G(n)},\quad X=S-nH,\quad Y=B(n)-nH,\quad
                      k=n-\mathrm{rank}\,M(n).
~~~

Here $`H_F=\ln M(F)`$ denotes log Mahler measure. The [native estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [ordinary codimension bound (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) give

~~~math
      k\ell\ll s^\rho X,\qquad
      0\lt X\asymp Y\ll n\Delta(n),\qquad H\le s .                       \tag{2}
~~~

Decrease $\rho$ so that $\rho\le1/48$. For $n/2\le w\le n$, let $`F_w`$ be the primitive gcd of all binary differences at $P$ in the first $w$ positions. As observed in the [gcd construction](three-position-relations-on-the-binary-partition.md#what-the-first-closure-remembers), $`F_w`$ is monic with unit constant term, $`P\mid F_w`$, and its binary partition at $w$ is the same as at $P$. Indeed $S(w)\le S$ ensures a collision. We claim

~~~math
    \boxed{\displaystyle
       (\deg F_w)\ell\ll \left(s^\rho+\frac{n-w}{n}\right)X .}        \tag{3}
~~~

This uses no minimizing property at $w$.

The function $B(w)$ is concave from zero by using the two translates of an optimizer in one more position. Their sum is a trial there and their intersection is supported in the overlap. Apply [submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) with the padding costs canceled. Also $B(w)-wH$ is nondecreasing through $n$ by the [leading coefficient argument](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale). Consequently

~~~math
          \frac wnY\le B(w)-wH\le Y .
~~~

By nesting $G(n)\mid G(w)$, so the fitted excess at $P,w$ is at most $O(Y)$ by the native estimate at $w$. This applies because $S(w)/w\le2s$. The fitted excess at $`F_w,w`$ is at most that at $P,w$ by equality of counts and nesting. Now (1) of the relative determinant estimate gives, at $t=\ell/5$,

~~~math
       B_t(\Lambda_{F_w}(w))\le B_t(\Lambda_P(w))+O(s^{1/48}X).
                                                                        \tag{4}
~~~

Here $t\le\ln(w/S(w))/4$ for sufficiently small $s$.

Intersect $M(n)$ with the first $w$ positions. This removes exactly $n-w$ ranks. Indeed the optimizer at $\lfloor n/2\rfloor$ is nonzero by $B(n)\le48S$ and monotonicity. Its last coordinate is active by translation and uniqueness. Its translates into $n$ places supply distinct pivots in every removed position by nesting. Each successive rank-one orthogonal quotient has length at least $e^H$, by Jensen on the residual with nonzero integral leading coefficient divisible as a polynomial by $G(n)$ over the reals. Thus the intersection gives

~~~math
      B_t(\Lambda_P(w))\le wH+Y+(t-u)k .
~~~

On the other hand $`B_u(\Lambda_{F_w}(w))\ge B(w)`$, and the slope from $u$ to $t$ in that kernel is at least $`\deg F_w`$. Subtraction in (4) gives

~~~math
    (t-u)\deg F_w\le (t-u)k+(1-w/n)Y+O(s^{1/48}X),
~~~

proving (3).

## Reaching the full span inside the original positions

Put $b=\lceil S/\ln2\rceil$, $w=n-b$. Let $V$ be the rational span in $w$ sites of the binary differences at $P$. Its codimension is at most $b$. In fact any independent set of coordinate images modulo $V$ has all its binary sums distinct at $P$, hence cardinality at most $S(w)/\ln2$. Such a set can be chosen to span the quotient.

Divide $V$ by $`F_w`$ over $\mathbb Q$. The resulting space has gcd one, maximum degree $`w-1-\deg F_w`$ and codimension at most $b$ in the polynomial space through that degree. As in the [shift span argument](three-position-relations-on-the-binary-partition.md#what-the-first-closure-remembers), adding the one-place translate reduces codimension by at least one until the space is full. Therefore $V+TV+\cdots+T^bV$ contains the entire space of fitting multiples of $`F_w`$ in $n$ places. Every translate used is in the span of binary differences at the original width.

A recoverable linear form with coefficients $`c_i`$ annihilates all these multiples. Thus for $`F_w=\sum_{j=0}^d f_j T^j`$ we have

~~~math
                \sum_{j=0}^d f_j c_{l+j}=0\qquad (0\le l\lt n-d).
~~~

The first $d$ coefficients determine the rest. Since $b/n\ll s$, (3) gives $`a_n\le d\ll s^\rho X/\ell`$, proving (1).

## The first collision

Let $q$ be the least degree of a nonzero ternary difference vanishing at $P$ in these $n$ places. The first $q$ binary positions have no collision, so $q\le S/\ln2$. A useful stronger bound is

~~~math
                        q\ll X.                                     \tag{5}
~~~

Indeed all $2^q$ readings remain different modulo $G(n)$, a multiple of $P$. The [shift excess comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) bounds $`E_{G(n)}(n)`$ by $O(X)$. If $q\ge\deg G(n)$, monotonicity of this excess and the [zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) give $q\ln2\le qH+O(X+k)$. Otherwise $q\le k$. Both prove (5). This controls the shortening used in the [integer three-position test](three-position-relations-without-padding-the-words.md).
