# A uniform gap from the index of Frobenius in the residual unit group

Fix an auxiliary prime $`\ell`$ and an integer $`D\ge1`$. Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit. Suppose its roots modulo $`\ell`$ lie in the group $`\mu_T`$ of $`T`$th roots of unity, where $`\ell\nmid T`$ and

~~~math
             [(\mathbb Z/T\mathbb Z)^\times:\langle\ell\rangle]\le D .
~~~

Then $`\ln M(P)\ge c(\ell,D)>0`$. The order $`T`$, its prime divisors, the number of different root orders and all multiplicities may vary. For reciprocal $`P`$ the same conclusion holds with $`\langle\ell,-1\rangle`$ in place of $`\langle\ell\rangle`$. We use the trivial group when $`T=1`$.

Call a unit power-stable if no two distinct conjugates have a root of unity as their quotient. Take $`\nu=1`$ for the first subgroup and $`\nu=2`$ for the reciprocal version. As the power-stable degree $`d`$ tends to infinity,

~~~math
 \ln M(P)\ \ge\ \frac{\ln\ell}{2\{1+D(\nu+\lfloor\log_2D\rfloor)\}}
                       -o_{\ell,D}(1).                                    \tag{1}
~~~

In particular, if $`\ell`$ generates the unit group modulo $`T`$, the lower limit is at least $`(\ln\ell)/4`$. This exceeds the degree-ten benchmark's log measure for both $`\ell=2`$ and $`\ell=3`$. For reciprocal polynomials at three, generation by $`3`$ and $`-1`$ together gives $`(\ln3)/6`$, still above the benchmark. Every winner of the powered coefficient score is power-stable. These exclusions apply to all sufficiently large winning degrees. [Power stability and benchmark comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

## An estimate for moving sets of prime divisors

Fix $`K\ge0`$ integral and $`\epsilon>0`$. At each degree choose a set $`S`$ of at most $`K`$ primes different from $`\ell`$. From an order $`t`$ remove all prime powers supported on $`S`$, leaving $`b(t)`$. Count all roots of $`P\bmod\ell`$ whose orders satisfy

~~~math
 b(t)\le X_d=\frac{\sqrt d}{(\ln d)^{(K+1)/2+\epsilon}},\qquad
 [(\mathbb Z/t\mathbb Z)^\times:G_t]\le D,                               \tag{2}
~~~

where $`G_t=\langle\ell\rangle`$, or $`G_t=\langle\ell,-1\rangle`$ when $`P`$ is reciprocal. If these roots have total multiplicity $`\delta d`$, then for power-stable $`P`$,

~~~math
             \ln M(P)\ge \frac{\delta\ln\ell}{2(1+KD)}
                             -o_{\ell,D,K,\epsilon}(1).                   \tag{3}
~~~

The primes in $`S`$ may depend on the polynomial. An earlier bound for fixed $`S`$ works without an orbit-index assumption. A rotation estimate also treats many distinct roots at one densely occupied order. Here a bounded number of discriminants controls arbitrarily many orders and repeated roots together. [Fixed sets of prime divisors](a-measure-gap-for-residual-orders-supported-on-finitely-many-primes.md) · [Rotation estimate at one order](../2026-12-13/rotations-of-residue-roots-with-many-different-return-times.md)

Write $`H=\ln M(P)`$ and $`D_s=\mathrm{disc}(P^{[s]})`$, retaining all conjugates after powering. Power stability makes this a nonzero integer for every $`s`$. Hadamard's bound on the complex Vandermonde matrix gives

~~~math
                  v_\ell(D_s)\ln\ell\le d\ln d+2s(d-1)H .               \tag{4}
~~~

Normalize the local valuation by $`v_\ell(\ell)=1`$. Each conjugate at a residual value of multiplicity $`u`$ has distance valuation at least $`1/u`$ from the unique root of unity of prime-to-$`\ell`$ order lifting that value. Indeed, over an unramified extension containing the residue roots, the translated degree-$`u`$ Hensel factor is monic with all lower coefficients divisible by $`\ell`$. A root of valuation less than $`1/u`$ would give a unique term of lowest valuation.

Consider one $`G_t`$-orbit on primitive roots of order $`t`$ contributing to (2). It has size $`f\ge\varphi(t)/D`$ and constant multiplicity $`u`$ by Frobenius, and by reciprocity when inversion is included. For $`s\mid t`$ its $`s`$th powers land on at most $`\varphi(t/s)`$ values. Within a group of conjugates with the same powered residue, their $`s`$th powers are within distance valuation at least $`1/u`$ of the same lifted root of unity. If the group sizes are $`b_i`$, the ordered distinct pairs in this orbit contribute at least

~~~math
 \frac1u\sum_i b_i(b_i-1)\ge uf\,\frac{f}{\varphi(t/s)}-f
~~~

to $`v_\ell(D_s)`$ by Cauchy–Schwarz. Pairs from different orbits can be discarded even when their images coincide.

Choose $`a=\epsilon/(K+1)`$ and $`L=(\ln d)^{1+a}`$. For each $`q\in S`$ let $`m_q`$ be the smallest positive power of $`q`$ at least $`L`$. Assign every eligible order divisible by some $`m_q`$ to one such $`q`$. Let the assigned mass be $`\delta_qd`$. Put $`s_q=m_q/q`$ for $`q\le(\ln d)^{a/2}`$ and $`s_q=m_q`$ otherwise. For an assigned order $`t`$ one has $`s_q\mid t`$, $`s_q/\ln d\to\infty`$ uniformly, and

~~~math
        \frac{\varphi(t)}{s_q\varphi(t/s_q)}\ge 1-o(1).
~~~

For small $`q`$ the ratio is one since $`q`$ still divides $`t/s_q`$. For large $`q`$ it is at least $`1-1/q`$. Summing the orbit bound, with $`\sum f\le d`$, gives $`v_\ell(D_{s_q})/(s_qd)\ge (1-o(1))\delta_q/D-1/s_q`$. Applying (4) shows $`\delta_q\ln\ell\le2DH+o(1)`$.

All other eligible roots have $`S`$-parts lying in one group of order at most $`L^K`$. Their prime-to-$`S`$ parts have at most $`\sum_{b\le X_d}\varphi(b)\ll X_d^2`$ possible values. Thus the remaining mass $`\delta_0d`$ occupies at most $`B\ll L^K X_d^2`$ distinct values. Choose a power $`n`$ of $`\ell`$ between $`L`$ and $`\ell L`$. Then $`nB/d\ll(\ln d)^{-\epsilon}`$.

At a residue of multiplicity $`u`$, repeated $`\ell`$th powering increases a positive difference valuation $`v`$ to at least $`\min(\ell v,1+v)`$ at each step. The ordered pairs there contribute at least $`u(u-1)\min(1/u,1/n)`$ to $`v_\ell(D_n)/n`$. This is at least $`(1-1/n)u-n/4`$ since $`u(1-u/n)\le n/4`$. Apply (4) to these remaining residues and use $`\ln d/n=o(1)`$ to obtain $`\delta_0\ln\ell\le2H+o(1)`$. Adding this inequality to the at most $`K`$ assigned inequalities proves (3). [Local discriminant bounds with multiplicities](a-measure-gap-for-residual-orders-supported-on-finitely-many-primes.md#two-estimates-on-powered-discriminants)

## From the common exponent to a gap in every degree

Let $`G=(\mathbb Z/T\mathbb Z)^\times`$. The dimension of $`G/G^2`$ over $`\mathbb F_2`$ is at most $`\nu+\lfloor\log_2D\rfloor`$. Indeed the specified subgroup has at most $`\nu`$ generators and index at most $`D`$. By the Chinese remainder theorem every odd prime factor of $`T`$ contributes at least one dimension, and so does $`2`$ when $`4\mid T`$. Choose these primes for $`S`$, omitting $`2`$ when it divides $`T`$ just once. Every order $`t\mid T`$ then has $`b(t)\le2`$. The reduction of units modulo $`T`$ onto units modulo $`t`$ is surjective, so the orbit index at $`t`$ is at most $`D`$. Apply (3) with $`\delta=1`$, which proves (1).

For an arbitrary unit, partition its conjugates into classes whose pairwise ratios are roots of unity. All classes have the same size $`e`$ by Galois symmetry. Their products form the conjugates of one power-stable unit because each product is a root of unity times the $`e`$th power of any member, so products of different classes cannot have torsion quotient. Their measure is $`M(P)`$ because the moduli within a class agree. The new conjugates still reduce into $`\mu_T`$, and inversion preserves the new orbit when the old one was reciprocal. Apply (1) if the descended degrees tend to infinity. At bounded descended degree there are only finitely many possibilities of bounded measure, by the coefficient bounds. Each nontorsion measure exceeds one by Kronecker's theorem. This proves the uniform positive gap. [Signed relations and ordinary subset sums](long-signed-relations-with-one-frobenius-orbit-at-each-order.md)
