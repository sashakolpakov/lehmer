# The multiplicity of one endpoint ratio on a connected set of generators

## From one occurrence to a positive fraction of primes

Let $p$ have $n$ bits, $X=2^n$, and let $x$ have order at least $n$ modulo $p$. Write

~~~math
 S_j(x)=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|,\qquad
 Q_{j,x}(t)=
 \frac{\displaystyle\sum_{\sum_{i\lt j}a_i x^i=x^j} t^{\#\{i:a_i\ne0\}}}
      {\displaystyle\sum_{\sum_{i\lt j}a_i x^i=0} t^{\#\{i:a_i\ne0\}}}
          \quad (a_i\in\{-1,0,1\}).
~~~

At an algebraic unit use equality in its field. The function $`Q_{j,x}`$ is rational. Put $B\ge2$ integral, $`1/2\le q<1`$, and use the vertices

~~~math
         Q_{n,x}(1/B)\ge q,\qquad S_n(x)<\sigma n,                  \tag{1}
~~~

where $\sigma>0$ is a sufficiently small absolute constant. For every $`B\ge B_0`$ with $`B_0`$ absolute the second condition is automatic by [sparse activity (3)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#sparse-activity) and the binary Sauer bound. Indeed the largest fraction of sites with distinct binary readings is $O(1/B)$ and then $`S_n(x)/n\ll\ln(B)/B`$. At $B=2$ the ratio counts ordered pairs of ordinary subsets by the difference of their sums.

Join two vertices if $x^a=y^b$ for integers with

~~~math
          1\le |a|,|b|\le Y=X^{1/3}\exp(-n/\sqrt{\ln n}).
~~~

A set of primes is excluded at each $n$, independent of $B,q$, of size at most

~~~math
                        X\exp(-2n/\sqrt{\ln n}).                    \tag{2}
~~~

**Theorem.** At all remaining sufficiently large primes, if even **one** vertex has rational function $`Q_{n,x}=F`$, then at every sufficiently large bit length $N$ a positive fraction of its primes have $\gg N$ vertices with exactly this function $F$. The vertices at each such prime $p'$ generate one and the same subgroup of order in $(\sqrt{p'},(p'-1)/2]$. Every pair is joined, even with exponents at most $N$. The fraction, the implied constant and the starting bit length may depend on the original occurrence.

There is a converse with a length bound. Fix one component and one multiplicative subgroup and count only its generators in the component. For any $L\ge2$, all except at most

~~~math
                    \boxed{\displaystyle
                         O\left(n\,\frac{\ln^{24}(2L)}L\right)}       \tag{3}
~~~

of them have functions in the following **finite list**. Use integers $1\le m\le L$ and roots $\beta$ of

~~~math
          T^m-\sum_{i\lt m}a_i T^i,\qquad a_i\in\{-1,0,1\}.
~~~

Retain only nontorsion units with $`H(\beta)=\ln M(\beta)<1/8`$ and

~~~math
      \min\left(\frac{S_m(\beta)}m,\frac{S_{m+1}(\beta)}{m+1}\right)
                  <\sigma,\qquad Q_{m,\beta}(1/B)\ge q.              \tag{4}
~~~

Enter $`Q_{m,\beta}`$ in the list. Every function on the list has the positive-fraction conclusion above. For $`B\ge B_0`$, a row of length $m$ gives a fraction $\gg1/m$ of the primes and $\gg N/(m^2\ln(2m))$ generators at each of them, with absolute constants.

Thus a **single rational number** occurring at $\ge cn$ generators of a subgroup in one component must occur on this list for $L\ll c^{-1}\ln^{24}(2/c)$, $`0<c\le1`$. The generators need only agree at $1/B$. Also (3) bounds the total number whose ratios in lowest terms have denominator greater than $(B+2)^L$, since coloring each zero in $B$ ways makes that the upper bound on the denominator for the whole list.

## How large one component can be

At the primes in the theorem each component is a clique with exponents $O(n)$. It contains at most $O(n)$ generators of any one subgroup. This upper bound does not require agreement of the ratios. In particular if the order of the subgroup is at most $\lfloor Y\rfloor^2$, all its generators passing (1) belong to a single component. Indeed write one as the $u$-th power of the other, where $u$ is invertible modulo the order. If the order exceeds $\lfloor Y\rfloor$, among the residues $ju$ for $0\le j\le\lfloor Y\rfloor$ two have positive circular spacing at most the order divided by $\lfloor Y\rfloor+1$. For smaller orders use $u$ reduced modulo the order.

Put $R=B/(2(1-q))$. As $R\to\infty$ the bound on the number of generators and the bound on both exponents witnessing adjacency can each be taken to be

~~~math
             \boxed{\displaystyle
             n\exp\left[-\left(12^{-1/3}-o(1)\right)
                                    R^{1/3}\ln R\right].}            \tag{5}
~~~

The [fixed-color test](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-integer-test-at-the-next-power) still works when restricted to one component. Its construction under failure gives generators related by exponents at most $n$. It can meet (1) even at $B=2$ by choosing the unit of sufficiently small log measure and then the row sufficiently long. The open step for some **fixed** large $B$ is to replace the linear bound by $o(n)$ for generators at the same ratio above $1/2$, in probability over primes along a subsequence. The finite list here depends on the proposed linear fraction $c$.

## Lifting all the equalities together

Set $u=\ln\sqrt2$. At a vertex, the normalized minimum cost $b$ at price $u$ in the [lattice profile theorem (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) satisfies $b\le48\sigma$. Use $\sigma$ sufficiently small throughout. We obtain a nontorsion unit $z$ reducing to $x$, with $\deg z\le n$ and $`H(z)\le b<1/8`$. Also

~~~math
                 S_{2n}(z)\le2S_n(z)\le4nb.
~~~

The second inequality uses equality of minimum costs at $u$ and the binary comparison. All conjugates of all possible units of these degrees and measures together number $\exp(O(n/\ln n))$ by the [polynomial count (1)](../2026-12-20/a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md). Work at a single place over each prime, choosing the conjugates reducing to the required residues.

For each candidate satisfying $`S_{2n}(z)\le192\sigma n`$, exclude every prime dividing the nonzero norm of a difference between two distinct binary values through width $2n$. Each norm has log absolute value at most $2nH(z)+n\ln(2n)$, so the number of primes excluded is at most $\exp((384\sigma+o(1))n)$. Thus **all** binary equalities through $2n$ lift. In particular $`Q_{n,x}=Q_{n,z}`$, since a signed return or a signed representation of $x^n$ is a binary equality through $n+1$ positions.

For every pair $z,w$ of candidates, without a support constraint, exclude the prime divisors of the nonzero norms of $z^a-w^b$ through the indicated exponent bound $Y$, including both signs. These log absolute norms from $\mathbb Q(z,w)$ are $O(n^2Y)$ since all conjugates of the units and their inverses have modulus at most $\mathrm e$. Thus at most $\exp(O(n/\ln n))Y^3$ primes are excluded. Together these exclusions satisfy (2) for sufficiently small $\sigma$. Taking $a=b=1$ shows that all candidate lifts at a residue are identical.

## Counting only generators of the specified order

The lifted powers agree on every edge, so the units $`z_i`$ for a component lie on one algebraic line. We recall the [common-line description (6)–(7)](the-buchstab-factor-in-counting-slow-multipliers.md#the-integers-attached-to-the-list). It uses only this line condition and the bounds on the degrees and measures here. There is a nontorsion unit $\alpha$ of degree $d$ and for each vertex a root of unity $`\zeta_i`$, a nonzero integer $`u_i`$ and positive integers $`t_i\mid f_i`$ with

~~~math
 \begin{aligned}
   z_i^{f_i}&=\zeta_i\alpha^{u_i},
       & \deg z_i&=df_i,\qquad H(z_i)=|u_i|H(\alpha),
   \\ \beta_i&=z_i^{t_i},
       &[\mathbb Q(z_i):\mathbb Q(\beta_i)]&=t_i,
   \\ |u_i|,\ \mathop{\mathrm{ord}}\zeta_i,\ f_i/t_i
          &\le W=C\ln^6(2d).
 \end{aligned}                                                       \tag{6}
~~~

In particular any two lifted units have equal powers with nonzero exponents of absolute value at most $nW^3/d$. Indeed use the two exponents $`f_i u_j`$ and $`f_j u_i`$ times the product of the two torsion orders. This proves the clique assertion after reduction.

Fix the order $A$ of the subgroup to be counted. For a fixed pair $`(u_i,\zeta_i)`$ the right side of the first identity in (6) reduces to a fixed element $y$. For generators $`x_i`$ of order $A$,

~~~math
                 \gcd(f_i,A)=A/\mathop{\mathrm{ord}}_p(y)=g
~~~

is fixed. Hence every $`f_i`$ is a multiple of $g$, and for each such $`f_i`$ there are at most $g$ choices of $`x_i`$ in the subgroup. Consequently among $`f_i\le U`$ there are at most $U$ generators for this pair, regardless of the number of roots available at any individual exponent. There are $O(W^3)$ pairs. With $U=n/d$ this bounds the total by

~~~math
                          O(nW^3/d).                                 \tag{7}
~~~

This cancellation uses the common order. It does not assume any lower bound on the order of a quotient of two generators.

## Reducing the row length

By (6) the powers $`1,z_i,\ldots,z_i^{t_i-1}`$ are independent over $`\mathbb Q(\beta_i)`$. Write $`n=m t_i+j`$ with $`0\le j<t_i`$. Then $m\ge1$, and the [residue class product (8)](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) gives

~~~math
 \begin{aligned}
        Q_{n,x_i}&=Q_{n,z_i}=Q_{m,\beta_i},
        \\ S_n(x_i)&=(t_i-j)S_m(\beta_i)+jS_{m+1}(\beta_i).
 \end{aligned}                                                       \tag{8}
~~~

The second identity gives the strict minimum in (4) by dividing by $n$. Also $`H(\beta_i)=H(z_i)`$ by the degree ratio. Since the endpoint ratio is positive, $`\beta_i`$ is a root of a polynomial in the displayed list.

If $m>L$ then $`f_i\le Wt_i<Wn/L`$. The count above with this upper bound yields $O(nW^4/L)$, which gives (3) when $d\le L$. For $d>L$ use (7) and $\ln^{18}(2d)/d\ll\ln^{18}(2L)/L$. This proves (3). In particular a single vertex always supplies some finite row satisfying (4), even without a multiplicity assumption.

## A finite bound at fixed colors

For any nontorsion unit $z$ of log measure $H$ we have, at every length $j$ and every real $B\ge2$,

~~~math
 \boxed{\displaystyle
 Q_{j,z}(1/B)\le\exp\left(
     -s+\frac2B\sum_{k=1}^\infty(\cosh(s e^{-kH})-1)
                         \right)\qquad(s>0).}                        \tag{9}
~~~

The geometric sequence enters through a majorization of the coefficients of one real linear functional. Use all conjugates of $z$ of modulus greater than one and write $`\lambda_i`$ for their inverses. In $`\ell^2(\mathbb N_0)`$ let $V$ be the complex span of the sequences $`(\lambda_i^k)_{k\ge0}`$, and let $P$ be orthogonal projection onto $V$. Put $`a=\|Pe_0\|^2`$. The Gram matrix of these sequences is $`G=(1/(1-\lambda_i\overline{\lambda_l}))_{il}`$, invertible by the Vandermonde determinant. Thus

~~~math
          1-a=\frac{\det(G-\mathbf1\mathbf1^*)}{\det G}
                       =\prod_i|\lambda_i|^2=e^{-2H} .
~~~

The first equality uses the squared norm of the projection, $`\mathbf1^*G^{-1}\mathbf1`$. The second follows by factoring $`\lambda_i`$ and $`\overline{\lambda_l}`$ from each row and column of the numerator matrix.

Set $`c=Pe_0/a`$. The sequence is real since $V$ is invariant under conjugation, and $`c_0=1`$. Write $b=1-a$. We claim that $`(c_k^2)_{k\ge1}`$ is majorized by $`(b^k)_{k\ge1}`$. Both totals are $b/a$. The backward shift preserves $V$, so

~~~math
                  c_k^2\le a\sum_{l\ge k}c_l^2 .
~~~

Indeed evaluation at zero on $V$ has squared norm $a$. If $`k_1<\cdots<k_h`$ are positive indices and $`U_j=\sum_{l=1}^j c_{k_l}^2`$, then $`U_j-U_{j-1}\le a(b/a-U_{j-1})`$. This gives $`U_h\le b+\cdots+b^h`$. In particular for any $s>0$,

~~~math
       \sum_{k\ge1}(\cosh(s c_k)-1)
                   \le \sum_{k\ge1}(\cosh(s b^{k/2})-1).
~~~

For example, applying the partial sum bound to the entries above any threshold $v>0$ gives the comparison for positive parts $`(c_k^2-v)_+`$. Integrate against the nonnegative second derivative of $u\mapsto\cosh(s\sqrt u)-1$ and use equality of totals.

There is an additive map $\ell:\mathbb Z[z]\to\mathbb R$ with $`\ell(z^{j-k})=c_k`$ for every $k\ge0$. Indeed write $c$ as a linear combination of the geometric sequences in $V$, apply the corresponding combination of embeddings to the input multiplied by $z^{-j}$, and take the real part. The unit property ensures all negative powers are in the ring.

Use Fourier inversion on the additive character torus of $\mathbb Z[z]$. Write $`\theta_i`$ for the angle of a uniform character at $z^i$. Multiply the weight of every word of sum $w$ by $e^{s\ell(w)}$. The target count is now multiplied by $e^s$. The factor for site $i$ changes from $`B+2\cos\theta_i`$ to $`B+2\cos(\theta_i-\mathrm i s c_{j-i})`$. We have

~~~math
        |B+2\cos(\theta-\mathrm i v)|
                       \le B+2\cos\theta+2(\cosh v-1).
~~~

Indeed split off $B-2$ and use $`|2+2\cos(\theta-\mathrm i v)|=2\cosh v+2\cos\theta`$. After taking absolute values and expanding the product, each site replaced by the last constant increment costs at most that increment divided by $B$ relative to the original integral. The original integral counts zero sums and contains the contribution with all replaced sites empty. Thus

~~~math
          e^s Q_{j,z}(1/B)
                \le\prod_{k=1}^j\left(1+\frac2B(\cosh(s c_k)-1)\right).
~~~

Taking logs for a positive ratio and applying majorization proves (9).

### The rate for a family

For $`q\le Q_{j,z}(1/B)`$ and $s>\ln(1/q)$, the decreasing integrand in the geometric sum gives

~~~math
               BH\le\frac{2\int_0^s(\cosh v-1)\,dv/v}
                                     {s-\ln(1/q)}.                    \tag{10}
~~~

At $s=2\ln(1/q)$ this is $(2+o(1))(1-q)$ as $q\to1$, including fixed $B=2$. If instead $B\to\infty$, apply [the exterior power bound (1)](the-missing-fraction-of-one-exterior-power-at-every-prime.md#a-bound-proportional-to-the-deficit) with $t=1/B$ and $k=n$. Its unit has degree at most $n$ and log measure at most $1/8$ eventually. By the exclusion with exponents one it equals our lift $`z_i`$ at the chosen place, up to the choice of conjugate. Hence in all cases with $R\to\infty$,

~~~math
             H(\alpha)\le H(z_i)\le(1+o(1))/R .
~~~

In particular $d$ tends to infinity by finiteness at bounded degree and measure. The [real-weight determinant bound (2) and (4)](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) gives

~~~math
          H(\alpha)\ge(9/4-o(1))(\ln\ln d/\ln d)^3.
~~~

Indeed the class product of $\alpha$ has degree at most $d$ and nonzero integral discriminant. Inverting the last bound gives $\ln d\ge(12^{-1/3}-o(1))R^{1/3}\ln R$. The factor $W^3$ in the clique and generator bounds costs only $O(\ln\ln d)$ in the logarithm. This proves (5).

## Realizing every row on the finite list

Fix $\beta,m$ on the list. At bit length $N$ use positive integers $r$ with $r/N$ in a closed interval inside $(1/(m+1),1/m)$. For $`B\ge B_0`$ take the full interval

~~~math
           [\,1/(m+3/4),\ 1/(m+1/4)\,].
~~~

Otherwise take an interval of positive length near the endpoint giving the strict inequality in (4). For this second choice we require

~~~math
 ((m+1)\theta-1)S_m(\beta)+(1-m\theta)S_{m+1}(\beta)<\sigma
                       \qquad(\theta=r/N).
~~~

Such an interval exists by continuity. In the first choice the support condition is automatic once the ratio is verified.

There is an absolute $`C_1`$ such that whenever $r$ has no prime divisor at most $`C_1m`$, a root $z$ of $z^r=\beta$ has degree $r$ over $K=\mathbb Q(\beta)$. In fact if this degree is $e$ and $g=\gcd(e,r)$, the [norm argument (7)](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) produces a unit in $K$ whose logarithmic Weil height is that of $\beta$ divided by $r/g$. Thus its log Mahler measure is at most $H(\beta)/(r/g)$. Its degree is at most $m$ and it is nontorsion. The same determinant bound used above, together with bounded-degree finiteness, bounds its log measure below by $`c_1/m`$ for an absolute $`c_1>0`$. Thus $`r/g\le C_1m`$, forcing $r/g=1$ and $e=r$.

For each such $r$ preserve the whole binary partition of $z$ through $(m+1)r$ positions. By independence over $K$ the log count there is $`rS_{m+1}(\beta)\le2\sigma N`$. Indeed $`S_{m+1}\le S_m+\ln 2\le2S_m`$, and if the second rate in (4) is smaller we use $(m+1)/m\le2$. Every nonzero difference norm has log modulus $`O_\beta(N\ln N)`$ by the embedding bound, so excluding the prime divisors in the $N$-bit interval over all these $r$ costs $`O_\beta(N\ln N)e^{4\sigma N}=o(2^N/N)`$ primes. At a remaining prime where $\beta$ reduces to $y$ and $x^r=y$, this preserves the partition by [monic division and the norm test](one-ratio-of-three-digit-counts-shared-by-many-generators.md#removing-the-exceptional-primes-for-all-these-products). Now (8) gives the required function and support condition.

By the [degree-one prime count](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval) with $C=1$, a fraction $\gg1/m$ of the $N$-bit primes have a reduction $y$ of $\beta$ which is a square of order above $\sqrt{p'}$. Indeed $`H(\beta)<1/8`$ leaves a fixed proportion of degree-one prime ideals in the field of $\sqrt\beta$, whose degree is at most $2m$. At each such prime use only $r$ coprime to $p'-1$. The $x$ are then distinct generators of $\langle y\rangle$, since their exponents $r$ are smaller than the order of $y$. All pairs satisfy the graph condition.

Here are the quantitative details of the coprimality step. If the interval for $r/N$ has length $a>0$, fix a large integer $`U\ge C_1m`$. By inclusion and exclusion the number of $r$ there avoiding every prime through $U$ is

~~~math
      aN\prod_{\ell\le U,\ \ell\ \mathrm{prime}}(1-1/\ell)
                 +O_U(1)\gg aN/\ln(2U).
~~~

For the product bound put $s=1/\ln U$ for $U\ge2$. Replacing $\ell^{-1}$ by $\ell^{-1-s}$ changes the log product by at most $`2s\sum_{\ell\le U}\ln\ell/\ell\le4`$. The last bound follows by counting prime factors in $U!$ and using $\lfloor U/\ell\rfloor\ge U/(2\ell)$. The reciprocal of the changed product is at most $`\sum_{k\ge1}k^{-1-s}\le1+1/s`$.

By the [Brun–Titchmarsh average](one-ratio-of-three-digit-counts-shared-by-many-generators.md#choosing-the-same-subgroup-at-a-positive-fraction-of-primes) the mean over $N$-bit primes $p'$ of the sum of $1/\ell$ over primes $`U<\ell\le N`$ dividing $p'-1$ is $O(1/U)$. The number of additional exclusions is at most $N$ times this sum. Thus the fraction of primes losing half the available $r$ is $O(\ln(2U)/(aU))$. Take $U$ sufficiently large for this to be smaller than half the supplied fraction. When $`B\ge B_0`$ we have $a\gg1/m^2$, so $`U=\lceil C_2(2m)^5\rceil`$ works with absolute $`C_2`$ large enough. This yields both quantitative claims and completes the proof.
