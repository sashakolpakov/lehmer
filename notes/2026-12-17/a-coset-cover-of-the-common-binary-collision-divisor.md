# A coset cover of the common binary collision divisor

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and $`g=(\log Y)/n`$. Select any nonempty family of nonzero signed collision polynomials on these positions, with coefficients in $`\{-1,0,1\}`$ and vanishing at $`x`$. Modulo two their signs disappear. Form their common monic gcd $`C`$ in $`\mathbb F_2[T]`$, and let $`w`$ be their maximum number of occupied positions.

For a fixed finite set $`S`$ of odd primes, project nonzero residual roots onto multiplicative cosets of $`G_S`$, the roots of unity in $`\overline{\mathbb F}_2`$ with order supported on $`S`$. Represent each coset by its unique element $`a`$ of order prime to $`S`$. Both criteria below give a positive exponent on the original word. They allow the centers and their orders to vary with the prime.

## A criterion at the degree visible in a binary factor

For each nonconstant monic reciprocal $`D\mid C`$ with constant term one, count its roots with multiplicity. Compute $`d_{\rm obs}(D)`$ as follows. Start from $`T_0=S\cup\{2\}`$ and twice adjoin the prime divisors of $`\ell-1`$ for all primes $`\ell`$ in the current set, producing $`T_1,T_2`$. Count the roots of $`D`$ in the cosets of $`G_{T_1\setminus\{2\}}`$. Let $`b`$ be the gcd of the positive counts, and let $`(b)_{T_2}`$ be its part supported on $`T_2`$. Then $`d_{\rm obs}(D)=\deg D/(b)_{T_2}`$.

Fix $`A>0`$ and $`\delta>0`$. Suppose each such $`D`$ has at least a fraction $`\delta`$ of its roots in a list of $`h`$ cosets of $`G_S`$ with

~~~math
       h^2\le A\left(1+\frac{d_{\rm obs}(D)}
                              {(\log(2d_{\rm obs}(D)))^{|S|+1}}\right).
       \tag{1}
~~~

Then $`Y\ge\exp(cn)`$, for $`c=c(S,A,\delta)>0`$, on a density-one set of primes at all sufficiently large primes. If $`w`$ is bounded by a fixed constant this holds at every sufficiently large prime, with $`c`$ also allowed to depend on that constant. A divisor may use its own list. One can replace $`h^2`$ by $`|A_1|^2+\sum_{a\in A_0}(t_a)_S`$ for any splitting of that list, where $`t_a=[\mathbb F_2(a):\mathbb F_2]`$.

For example take $`S=\{3\}`$. Then $`T_1=T_2=\{2,3\}`$. When one coset contains exactly one root, $`d_{\rm obs}(D)=\deg D`$. A positive share may lie in as many as a fixed constant times $`\sqrt{\deg D}/\log(2\deg D)`$ different cosets. If the divisor is also squarefree, the bound improves to a constant times $`\sqrt{\deg D/\log(2\deg D)}`$ by the bounded-multiplicity endpoint. These tests place no upper bound on the common period of the covered roots. [Coset concentration, observable degree and bounded-multiplicity endpoint](residual-root-mass-in-many-cosets-of-smooth-order-roots.md)

## A criterion using the gcd without checking each factor

Let $`m`$ be the least degree of a nonzero signed collision on the whole word. The first $`m`$ sites have $`2^m`$ distinct subset sums. A collision exists since $`2^n>p`$. Fix $`0<\eta<2\log2`$ and suppose $`m\ge2`$. If all but at most

~~~math
                         (2\log2-\eta)\frac{m}{\log m}                  \tag{2}
~~~

of the nonzero roots of $`C`$, **counted with multiplicity**, lie in at most $`h`$ cosets of $`G_S`$, then bounded $`h`$ implies the same positive growth conclusions, with constants depending also on $`h,\eta`$. Thus an unbounded number of exceptional roots is possible. More generally, along a sequence with $`g\to0`$ under the same prime or weight hypotheses, one must have $`h\to\infty`$, with

~~~math
                     g\ge\left(\frac9{32}-o(1)\right)
                            \left(\frac{\log\log h}{\log h}\right)^3.    \tag{3}
~~~

If the cosets may be split as above, the stronger bound with constant $`9/4`$ and $`J=|A_1|^2+\sum_{a\in A_0}(t_a)_S`$ in place of $`h`$ holds. A different bound allowing any number $`B`$ of exceptions, without condition (2), is

~~~math
          g\ge\left(\frac94-o(1)\right)
                    \left(\frac{\log\log Z}{\log Z}\right)^3,\qquad
          Z=1+\min_{A_0,A_1}(B+J).                                    \tag{4}
~~~

Here $`B`$ counts all nonzero roots outside the selected lists and the minimum ranges over disjoint center lists. Along a sequence with $`g\to0`$ one has $`Z\to\infty`$, so only large arguments of the logarithms occur. In particular bounded $`Z`$ already suffices for a positive exponent.

The smooth-order primes can also be chosen separately for each divisor in (1), or for each observed gcd in (2) and (4). Fix an upper bound $`s_0`$ on their number. Use $`L(2,S)J`$ in place of $`J`$ (and $`L(2,S)h^2`$ in place of $`h^2`$), where $`L`$ is the explicit valuation product in the concentration theorem. In (3) use $`h_{\rm eff}=h\sqrt{L(2,S)}`$ in place of $`h`$. For this varying-set version, bounded $`h_{\rm eff}`$ suffices for exponential growth. In (4) the minimum can then be taken over all sets of at most $`s_0`$ odd primes as well. The constant $`9/4`$ still applies to this minimized $`Z`$. For one odd prime $`\ell`$, the cost for $`h`$ arbitrary cosets is at most $`2^\ell h^2`$, and at most $`\ell h^2`$ whenever $`\ell^2\nmid 2^{\ell-1}-1`$. These statements use uniformity in $`S`$ after the cost adjustment. [Uniformity over the smooth-order primes](residual-root-mass-in-many-cosets-of-smooth-order-roots.md#allowing-the-primes-in-the-smooth-orders-to-vary)

## Transfer to the original word

Suppose $`g\to0`$ along primes tending to infinity. The all-prime inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, log measure $`H\le(1+o(1))g`$ and degree $`d_0/n\le(1+o(1))g/\log(1/g)`$. It is eventually reciprocal by the nonreciprocal measure gap. Outside one exceptional set of $`O(\sqrt X)`$ primes through $`X`$, a witness with these bounds lifts every signed collision on the original word. For bounded $`w`$ the lifting of the selected relations works at all primes. More generally it works along any sequence with $`\limsup g\log w/\log(1/g)<\log2`$. In fact the norm of any nonvanishing selected word at a root of $`P`$ would be a nonzero multiple of $`p`$, of log absolute value at most $`d_0\log w+(n-1)H<\log p`$. In every case with transfer, $`D=P\bmod2`$ divides $`C`$. [All-prime inverse bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Exact transfer at almost all primes](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime) · [Short-period criterion and reciprocity](short-period-factors-of-the-unsigned-collision-gcd.md#why-the-same-divisor-governs-the-selected-supports)

Apply the coset descent to $`P`$ with $`q=2`$, obtaining degree $`d`$ and log measure $`H'\le H`$. Necessarily $`d\to\infty`$ since bounded-degree nontorsion units have a positive measure gap. Assertion 1 and the observable degree bound of the concentration theorem contradict (1) along such a sequence. In the squarefree example $`d_{\rm obs}(D)=d_0`$ forces $`d=d_0`$, so the improved endpoint indeed concerns the original squarefree reduction.

For (2), $`m\to\infty`$ along any slow sequence. Otherwise a collision of bounded degree has bounded weight, lifts at all primes as above, and gives bounded $`d_0`$. At a complex root $`\alpha`$ of $`P`$ the first $`m`$ sites are dissociated because native equalities reduce to equalities at $`x`$. With an absolute constant $`C_1`$ this gives

~~~math
                m\log2\le (m-1)H+\tfrac12 d_0\log(C_1m).
~~~

Indeed choose independent fair bits on these sites and take their algebraic sum. Write all its real embedding coordinates, using the real and imaginary parts at one embedding from each complex pair. Record the floor of twice each coordinate. Equal records give absolute value less than one in every embedding of a difference, forcing that algebraic integer to be zero by its norm. The joint entropy of the records is thus $`m\log2`$. At an embedding with conjugate $`\beta`$ the variance of each real coordinate is at most $`m\max(1,|\beta|)^{2(m-1)}`$. The rounded record has variance bounded by an absolute constant times one plus that variance. For an integer-valued variable of variance $`V`$ its entropy is at most $`\tfrac12\log(2\pi e(V+1/12))`$, by adding independent uniform noise of length one and using the Gaussian maximum entropy inequality. Summing the coordinate entropy bounds proves the display.

Hence $`d_0\ge(2\log2-o(1))m/\log m`$. Under (2) a fixed positive fraction of $`D`$ lies in the chosen cosets. The endpoint theorem forces $`J(\log(2d))^{|S|+1}/d\to\infty`$, since a bounded subsequence would give a fixed positive lower bound on $`H`$. In particular $`\log d\le(1+o(1))\log J`$. Louboutin's degree bound gives $`H'\ge(9/4-o(1))(\log\log d/\log d)^3`$. Eventual monotonicity gives the stated estimate in $`J`$. Taking $`J=h^2`$ gives (3), including the factor of eight. [Louboutin's bound, Smyth, section 4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

For (4) choose minimizing lists. If $`B\ge d/2`$ then $`Z\ge d/2`$. Otherwise at least half of $`D`$ is covered since $`d_0\ge d`$, and the same endpoint bound applies to $`J`$. Thus $`Z(\log(2d))^{|S|+1}/d\to\infty`$ on either alternative. Applying Louboutin's bound gives (4).

The unresolved case includes collision gcds with a reciprocal divisor for which the roots stay dispersed among the projected cosets. It remains open whether a cover of this size must occur, or growth follows from dispersion, at the remaining multipliers.
