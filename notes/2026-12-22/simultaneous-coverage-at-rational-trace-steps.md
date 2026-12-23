# Simultaneous coverage at rational trace steps

We ask one subset of positions to give prescribed sums at several generators of the same trace cycle. We can use just six residue classes of positions modulo a suitable integer. The threshold for reaching every tuple is the largest of the individual thresholds up to a bounded number of positions. We also give a bound for the joint support at every length, with no restriction on the denominator primes.

## A finite obstruction

Let $q$ be an odd prime, $`n=\lfloor\log_2 q\rfloor`$ and $N=(q-1)/2$. Put $`C_0=2`$, $`C_1(X)=X`$ and $`C_{j+1}=XC_j-C_{j-1}`$. Write $`\Psi_q`$ for the minimal polynomial of $2\cos(2\pi/q)$. Use an integer $2\le b\le 2^q$ coprime to $q$ and a residue $y$ modulo $b$ with $`\Psi_q(y)=0`$. The traces $`C_j(y)`$ are periodic modulo $q$ in the index, with $`C_{-j}(y)=C_j(y)`$. Let $`S_n(y;b)`$ be the natural logarithm of the number of distinct binary subset sums of $`C_1(y),\ldots,C_n(y)`$.

For $L\ge7$ put

~~~math
         J_L(m)=\{1\le j\le m:j\equiv\pm1,\pm2,\pm3\pmod L\}.
~~~

For an integer $t\ge7$ use the first $t$ positive odd integers $`k_1,\ldots,k_t`$ coprime to $t$, requiring $`k_t<q`$. Consider the following two conditions on a single input.

~~~math
 \begin{aligned}
   q S_n(y;b)&\le 3 n\ln b ,
   \\ \left\{\left(\sum_{j\in A} C_{2j/k_i}(y)\right)_{i=1}^t:
                     A\subseteq J_t(N)\right\}&=(\mathbb Z/b)^t .
 \end{aligned}                                                        \tag{1}
~~~

Divisions in subscripts use inverses modulo $q$. One set $A$ must work in **all** coordinates.

**Finite criterion.** Uniform exponential growth for ordinary binary powers holds if and only if there is a fixed $t\ge7$ such that at infinitely many prime periods no input satisfies (1). In the failure direction the sets $A$ can even be required to have size $`\lfloor |J_t(N)|/2\rfloor`$.

In fact the second condition forces $`t\ln b\le |J_t(N)|\ln2\le (3q/t+6)\ln2`$. With the first one this gives

~~~math
         \frac{S_n(y;b)}n\le
                 \left(\frac{9}{t^2}+\frac{18}{t q}\right)\ln2 .     \tag{2}
~~~

Under uniform growth the [prime-period test (1)](a-binary-trace-at-prime-order.md#a-finite-test) bounds the left side below by an absolute positive constant on infinitely many prime periods. Indeed one can project to any prime dividing $b$. The roots of $Z^2-yZ+1$ modulo that prime have order $q$ by $`\Phi_q(Z)=Z^N\Psi_q(y)`$ and coprimality, so that prime is $\pm1$ modulo $q$. This proves one implication by taking $t$ sufficiently large. The other will follow from exact simultaneous coverage.

## The joint count and the coverage threshold

Fix a nontorsion reciprocal unit $\alpha$ of degree $2d$ whose positive log Mahler measure $H$ is minimal among nontorsion units of degree at most $2d$. Assume $2d$ is least among ties. Write $2s$ for the number of its conjugates on the unit circle and put $\tau=\alpha+\alpha^{-1}$.

Take a nonempty list of distinct reduced positive fractions $`r_i/k_i`$ for $1\le i\le h$. Write

~~~math
     W=H\sum_i r_i,\qquad D=d\sum_i k_i,\qquad
     V_i(m)=\exp(mr_iH)m^{s k_i}.
~~~

Consider any nonzero quotient ring $R$ of $`\mathbb Z[\tau]/(\Psi_q(\tau))`$, write $`B=|R|`$, and let $y$ be the image of $\tau$. This includes the full ring and every cyclic reduction used in the [prime-period construction (7)](a-binary-trace-at-prime-order.md#one-trace-for-each-prescribed-prime-period). Take $q$ prime to every $`r_i k_i`$ and write $`a_i=r_i/k_i\bmod q`$. Set

~~~math
           U(A)=\left(\sum_{j\in A} C_{a_i j}(y)\right)_{i=1}^h,
             \qquad Y_m=\#\{U(A):A\subseteq\{1,\ldots,m\}\}.
~~~

**Uniform joint support.** For $W\le1/100$ and every $m\ge1$,

~~~math
       \boxed{\displaystyle
       \ln Y_m=\sum_i\min(\ln V_i(m),\ln B)+O(D\ln(2D)).}              \tag{3}
~~~

The implied constant is absolute. In particular the losses at the individual saturation points add.

**Exact simultaneous coverage.** Suppose a fixed integer $L$ satisfies

~~~math
            L\ge7,\qquad \gcd(L,\prod_i k_i)=1,\qquad LW\le1/50.     \tag{4}
~~~

There are constants $C,c>0$ depending only on the unit, list and $L$. At all sufficiently large prime periods, uniformly over $R$, if $`\min_i V_i(m)\ge CB`$ then

~~~math
    \boxed{\displaystyle
      \{U(A):A\subseteq J_L(m),\ |A|=u\}=R^h
            \qquad\text{for every integer }|u-|J_L(m)|/2|\le cm .}    \tag{5}
~~~

Thus one can prescribe all bits outside $`J_L(m)`$ and still attain any tuple, with any remaining count in the stated range. For each target and each total count within $cm/2$ of $m/2$ there are at least $`2^{m-|J_L(m)|-1}`$ full words giving that target. Indeed at least half the assignments off $`J_L(m)`$ have count within $cm/2$ of their own midpoint for large $m$, by the variance bound for fair bits.

The first width giving joint coverage, using the full interval or just $`J_L(m)`$, is

~~~math
        \boxed{\displaystyle
          \max_i\frac{\ln B-sk_i\ln\ln B}{r_i H}+O_{\alpha,\mathrm{list},L}(1).}
                                                                     \tag{6}
~~~

This holds with unrestricted counts and also if one requires every count in the indicated central range including a nearest integer to half the available sites. For necessity, projection to each coordinate requires $`V_i(m)\gg_{\alpha,\mathrm{list}} B`$ by the native upper bound below. Inverting this and the sufficient bound gives (6). We will see that $B$ tends uniformly to infinity.

## The different fields behind one word

For each $i$ choose $`\beta_i`$ with $`\beta_i^{k_i}=\alpha^{r_i}`$. The [degree calculation at a rational step](the-exceptional-traces-in-one-cyclic-quotient.md#transfer-for-every-bounded-numerator) gives

~~~math
    [\mathbb Q(\beta_i):\mathbb Q]=2dk_i,\qquad
        \ln M(\beta_i)=r_i H,\qquad
        P_{\beta_i}(X)=P_{\alpha^{r_i}}(X^{k_i}) .
~~~

Here $`P_\xi`$ denotes a monic minimal polynomial. Indeed every positive power of $\alpha$ generates the full field by the minimality and tie rule applied to the norm down to the power field. This norm is nontorsion since a positive power of it is a positive power of $\alpha$. Its log measure is at most $H$ by multiplication over each fiber. Next if $e$ is the relative degree of $`\beta_i`$ over $\mathbb Q(\alpha)$, its relative norm has $`k_i`$th power $`\alpha^{r_i e}`$. Combining that norm and $\alpha$ by Bézout gives a unit in $\mathbb Q(\alpha)$ of log measure at most $`H\gcd(k_i,r_i e)/k_i`$ and positive measure. Minimality forces $`k_i\mid e`$, proving the assertion.

The conjugates of $`\beta_i`$ include $`2sk_i`$ on the unit circle and occur in reciprocal pairs. Distinct fractions have disjoint sets of conjugates even after taking any common positive power, by their distinct absolute logarithmic heights $`r_i H/(2dk_i)`$. Within a factor, raising the conjugates to $L$ preserves distinctness when $`\gcd(L,k_i)=1`$. Indeed equality would imply equality of the underlying conjugates of $\alpha$ after powering, and then equality of two $`k_i`$th roots by coprimality.

Put $`O_i=\mathbb Z[\beta_i]`$, $`D_i=\mathbb Z[\beta_i+\beta_i^{-1}]`$. Each $`D_i`$ maps onto $R$ with the generator sent to $`C_{a_i}(y)`$. To check this, work in the free quadratic algebra over $R$ with $Z^2-yZ+1=0$. There $Z^q=1$ by the cyclotomic identity and $`P_\alpha(Z)=0`$ by reciprocity and the minimal polynomial of $\tau$. Thus $`P_{\beta_i}(Z^{a_i})=P_{\alpha^{r_i}}(Z^{r_i})=0`$. The trace is in $R$, and applying $`C_{a_i^{-1}\bmod q}`$ to it recovers $y$, proving surjectivity.

For every prime $p\mid B$ a residue field of $R$ has size $p^f$ with $f\le d$ since $R$ is generated by $y$. For sufficiently large $q$ we have $p\ne q$, since in characteristic $q$ all roots of $`\Phi_q`$ are one and $y=2$ would require $q$ to divide the nonzero integer $`P_\tau(2)`$. Over this residue field, $Z$ has order $q$ and Frobenius sends it to itself or its inverse. Thus $p^f\equiv\pm1\pmod q$ and every prime divisor of $B$ tends uniformly to infinity.

## Proof of the uniform count

Before reduction, count tuples of sums in $`\prod_i D_i`$ using one word. Put $`P=\prod_i P_{\beta_i}`$. This is a squarefree monic reciprocal integer polynomial of degree $2D$ and log measure $W$. The proof of the [native trace count (1)](the-binary-trace-count-through-saturation.md#keeping-the-reflected-term-in-the-rounding-error) applies to this combined list of roots. Here are the checks for the lower bound.

* Use one root of modulus above one from each off-circle inverse pair, and all their inverses for the diagonal contraction in the rounding argument. Its determinant has absolute value $e^{-W}$. Distinctness gives the same Vandermonde independence. Reflection in each trace leaves the error in twice the corresponding image of the contracting body, by (4) of the linked proof.
* The neutral pairs belong to the same squarefree root list. The nonzero integral discriminant of $P$ permits the same deletion of close pairs with cost $O(D\ln(2D))$ in log count. The retained real trace rows use orthogonal coefficient vectors on distinct pairs. The distance estimate against the contracting rows and triangular rounding therefore use precisely the same dimension and measure bounds, with $d,H$ there replaced by $D,W$.
* Every retained evaluation of a word is determined by its native tuple, by conjugating the corresponding component. Thus the volume argument gives native log support at least $`mW+s\sum_i k_i\ln m-O(D\ln(2D))`$.

The [individual fiber bound (3)](the-binary-trace-count-through-saturation.md#an-upper-bound-on-every-fiber) shows that passage to $R$ in component $i$ costs at most

~~~math
                 (\ln V_i(m)-\ln B)_++O(d k_i\ln(2d k_i))
~~~

in log multiplicity. A joint fiber is contained in a product of component fibers, so we may sum the costs. For the upper bound each component has log support at most $\ln B$ and at most $`\ln V_i(m)+O(d k_i\ln(2d k_i))`$ even before reduction. This proves (3).

## Six residue classes give exact joint readings

Use the product of the real embedding spaces of the $`O_i`$ with a final real count coordinate. Write

~~~math
       v_j=((\beta_i^j)_{i=1}^h,1),\qquad
       \mathcal L=\prod_i O_i\times\mathbb Z.
~~~

All $`v_j`$ for integral $j$ belong to $\mathcal L$. On the integer interval $[-m,m]$ use the three lists

~~~math
              I_b=\{j:|j|\le m,\ j\equiv b\pmod L\},
                               \qquad b=1,2,3.
~~~

Taking absolute values maps their disjoint union bijectively onto $`J_L(m)`$, since no two of $1,2,3$ are opposite modulo $L$ and none is its own opposite. The relative trace in each component maps $`\beta_i^j`$ to $`\beta_i^j+\beta_i^{-j}`$, preserving the intended positive trace index. The count coordinate is unchanged.

Let $`G_b`$ be the integral span on the corresponding infinite list, $`G_{23}=G_2+G_3`$ and $`G=G_1+G_{23}`$. Each is a full lattice of finite index in $\mathcal L$. Indeed the eigenvalues of the shift $S$ by $L$ are one and all the conjugates of the $`\beta_i`$ raised to $L$. They are distinct by (4) and the degree calculation, and each initial column has a nonzero component at every eigenvalue. The Vandermonde determinant proves spanning. The shift preserves each lattice in both directions.

For an embedding $\sigma$ of $`O_i`$ write

~~~math
    R_{i,\sigma}(m)=
       \begin{cases}
          \max(|\sigma\beta_i|,|\sigma\beta_i|^{-1})^m
                          & |\sigma\beta_i|\ne1,
          \\ m             & |\sigma\beta_i|=1.
       \end{cases}
~~~

Use radius $m$ in the count. Write $`H_b=\frac12\sum_{j\in I_b}v_j`$ and $`H'=H_1+H_2+H_3`$. We prove that for a fixed $`c_0>0`$, every point of $G$ within $`c_0`$ times these radii of $H'$ is a binary sum on the three lists for large $m$.

### Bounded approximation and thickness

On each individual list every real point within some fixed positive multiple of the radii of its midpoint can be approximated by a binary sum to **bounded absolute error** in all coordinates. This is the [expanding box argument (3)](one-complementary-pair-for-simultaneous-powers-and-derivatives.md#the-lattice-and-its-expanding-boxes) for simple roots, including the extra root one for the count. For clarity, the roots for this argument are those of $(X-1)P$, powered by $L$ and still distinct. Their log measure with multiplicity is $LW\le1/50$. In the progression variable the two endpoints are $\pm m/L+O(1)$ and the original residue contributes fixed nonzero factors in every coordinate. Thus the two endpoint normalizations give the radii above.

More explicitly, on the positive half use the reciprocals $\lambda$ of all expanding eigenvalues and the inverses $\mu$ of all neutral eigenvalues including one. The symbol

~~~math
  \prod_\lambda\frac{1-z/\lambda}{1-\bar\lambda z}
                  \prod_\mu\frac{1-z/\mu}{1-rz/\mu}
~~~

has constant coefficient one and squared tail norm at most
$`e^{2LW}(2/(1+r))^{2\#\{\mu\}}-1`$. For $r$ sufficiently close to one this is below $211/5000-1/128^2$. The [triangular rounding inequality (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) therefore rounds small real inputs to signs with bounded output errors. Indeed in reverse digit order the input error is the convolution of the symbol with coefficients bounded by $300$. Dividing the symbol by $1-z/\xi$ for any listed $\xi$ cancels that zero, leaving absolutely summable coefficients. Extracting the coefficient at the last index bounds the unnormalized error at $1/\xi$ in forward order.

For the real inputs one can interpolate the small normalized expanding targets at the $\lambda$ with a polynomial of bounded degree. Adjust the neutral targets by adding a multiple of $`\prod_\lambda(z-\lambda)`$, using a polynomial of the remaining degree. The evaluation rows on the $\mu$ have Gram matrix divided by their length tending to the identity by geometric summation. Hence a right inverse has entries bounded by a constant over the length. Neutral targets of a sufficiently small constant times that length cost small coefficients, and the construction respects conjugation. Use the negative half with the inverse shift for the contracting targets and zero neutral targets. Each half contributes bounded error at the opposite nonneutral end. Passing from signs to bits gives the claimed approximation.

The finite binary sums on the **two infinite lists** $2,3$ together contain a translate of every finite subset of $`G_{23}`$. We check the assumptions of the [thickness lemma for two lists](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#a-sum-of-two-sets-of-finite-subset-sums).

First each list has positive upper density on a sequence of finite sets whose relative change under any fixed translation tends to zero. In fact the bounded approximation requires at least a constant times the product of the radii in distinct sums by volume comparison. All sums are in a constant enlargement of that box about zero. Its $`G_{23}`$ points form the desired sequence since every radius grows and a lattice cell is bounded.

Second each list is Bohr dense in $`G_b`$, meaning dense after mapping by any finite tuple of circle characters into the closure of the group's image. Use the [two-sided character argument](one-complementary-pair-for-simultaneous-powers-and-derivatives.md#one-finite-set-for-all-bounded-corrections) on $`G_b`$. We specify the hypotheses here because the fields for different fractions need not agree.

* A character tending to one on both tails has real functional lifts supported on the contracting and expanding subspaces, respectively. Indeed dual iterates tend to zero modulo the dual lattice by testing on a finite generating set from the list. The nearest lattice corrections eventually follow the dual shift exactly by discreteness. Subtracting the pulled-back corrections gives the two lifts. Their difference is integral on $`G_b`$ and zero on every neutral direction.
* If $s>0$, every irreducible factor of the powered shift has a neutral root. A rational functional vanishing there vanishes on all its conjugate eigenspaces, so the two lifts agree and the character is trivial. If $s=0$, project $`G_b`$ off the count coordinate onto the expanding and contracting sum $`V_h`$, obtaining a full lattice $\Gamma$. The splitting is rational by separation of the eigenvalue one. Each such character factors through the map to $`V_h/\Gamma`$ given by retaining only the contracting component, equivalently the negative of the expanding component modulo $\Gamma$. This follows by using the difference of the two lifts as a torus character.
* In the latter case the fair two-sided bit law on that torus has full support. Use the contracting representation on the positive tail and the expanding one on the negative tail. Both series converge absolutely. The two attractors have interior by [self-affine rounding (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md), since both contracting determinants in absolute value equal $e^{-LW}>48/49$ and the projected starting vectors are cyclic. The image of the two-sided bit space is compact with interior and invariant under the shift in both directions. Every nonzero dual orbit is infinite, so the shift is ergodic by Fourier expansion. The image is therefore the whole torus.
* For a finite tuple of characters take any weak limit of the fair finite sums on its compact image closure. All Fourier coefficients vanish except possibly those whose characters tend to one on both tails, by the product formula for independent bits. Hence the law is invariant by their common kernel. In the neutral case this gives Haar measure. In the other case the quotient by that kernel is a continuous image of the preceding torus, using finitely many generators of the surviving character subgroup. Its distribution has full support there. Invariance under the kernel gives full support on the original image closure as well.

The lemma now applies, as the two generating subgroups have finite index and sum to $`G_{23}`$.

### Exact correction in the product lattice

Choose a fixed finite set $E$ on the first list whose binary sums give every coset of $`G/G_{23}`$. This works since that list generates the quotient and the shift $S$ acts periodically on the finite quotient, so each chosen generator occurs repeatedly. Let $`C_1`$ bound the cost of changing the bits on $E$ and let $`C_2`$ bound the first list's approximation error, both in maximum norm. Put

~~~math
              F_0=\{u\in G_{23}:\|u\|_\infty\le C_1+C_2\}.
~~~

By thickness choose a translate $`u_0+F_0`$ represented on one fixed finite collection of sites of lists two and three. This includes a baseline representing $`u_0`$.

For large $m$ these sites and $E$ are available. Approximate the second and third midpoints separately, and impose the baseline on the fixed sites. This changes their combined reading by a bounded amount. Subtract the resulting reading from the prescribed point of $G$. With $`c_0`$ sufficiently small the remainder fits inside the first list's approximation box, since all radii grow. Approximate there, then change the bits on $E$ to put the remaining error in $`G_{23}`$. The error belongs to $`F_0`$. Switching the baseline to the representation of $`u_0`$ plus this error completes the target exactly. The bound defining $`F_0`$ was independent of the cost of imposing the baseline.

## Tracing and reducing the joint box

Let $\Pi$ take relative traces in all components and keep the count coordinate. The image lattice $\Pi G$ contains

~~~math
                     2M\prod_i D_i\times M\mathbb Z,
                           \qquad M=[\mathcal L:G],
~~~

since $M\mathcal L\subseteq G$. Its count projection is all of $\mathbb Z$ by the generators. Every point of $\Pi G$ in a sufficiently small fixed multiple of the box about $\Pi H'$ is attained. Here the two radii above any trace embedding coincide, so use their common value. To see the assertion, lift the deviation in each trace field by taking half of it in the corresponding full field, and add this to the ordinary midpoint, including the desired count. This gives a real lift with a fixed margin. Subtract any integral lift in $G$ and round the difference in the kernel by $G\cap\ker\Pi$, a full lattice of that kernel by rationality. The resulting error is bounded while all radii grow. The exact correction just proved applies.

Fix a count $u$ as in (5), choosing $c$ sufficiently small. Start with any point of $\Pi G$ of that count. In each coordinate independently we can add $`2M D_i`$ without leaving this lattice. All prime divisors of $B$ eventually exceed $2M$, so each such translate maps onto $R$ under the individual surjection. The possible lifts of a prescribed residue in that translate form a coset of an ideal of $`D_i`$ of index at most $`B[D_i:2M D_i]`$.

At the trace embeddings of component $i$ the product of the radii counted with real dimensions is $`V_i(m)`$. The [scaled norm and successive minima argument](exact-coverage-by-a-fixed-number-of-traces.md#the-lattice-and-the-box) puts a lift in the required box whenever $`V_i(m)\ge CB`$ with $C$ sufficiently large. In detail the scaled covolume is a fixed multiple of the index divided by $`V_i(m)`$. The scaled shortest vector is at least the same ratio without the fixed multiple raised to the power $`1/(d k_i)`$, by divisibility of the norm by the index. Minkowski's second theorem bounds the covering radius by a fixed multiple of that power. Taking the lifts independently now gives (5) using a single binary subset. This proves the coverage theorem.

## Returning to the finite obstruction

Suppose uniform exponential growth fails and fix $t\ge7$. Use the [record-unit construction](a-binary-trace-at-prime-order.md#an-interval-of-steps-at-every-prime-divisor) to choose $H$ so small that $2t^2 H\le1/50$. At every large prime $q$ its cyclic quotient has a generator $y$ as above and order $b$ with $`2\ln b=qH+o_\alpha(q)`$. At $`n=\lfloor\log_2 q\rfloor`$, (3) with the single fraction one gives

~~~math
                 S_n(y;b)=nH+O_\alpha(\ln(2n)).
~~~

Hence the first condition of (1) holds eventually. For the fractions $`2/k_i`$ in that test put $L=t$. Their total log measure is $W=2tH$, so (4) holds. At $m=N$ we have $`\ln V_i(m)\ge(q-1)H`$, exceeding $\ln b$ by a quantity tending to infinity. Thus (5) gives the second condition of (1), even with the indicated exact count. This proves the equivalence. The existence of an absolute bound on the attainable simultaneous interpolation in (1) remains open.

## Simultaneous projections in a growing family

There is also a version with many choices of the columns. Fix $t\ge7$ and $H$ with $2t^2 H\le1/100$. Use the same record unit, modulus $b$ and trace as above. Put $M=\lfloor (q-1)/(2t)\rfloor$. Form an array with one row for every subset $A$ of $[1,M]$ and one column for every $k\le q/(\ln q)^2$ coprime to $2t$. Its entry is

~~~math
                       \sum_{j\in A} C_{2tj/k}(y)\bmod b .
~~~

There are $`\gg_t q/(\ln q)^2`$ distinct steps up to sign. For **any** $t$ different columns the number of distinct row projections is at least

~~~math
                          b^t\exp(-O_{\alpha,t}(q/\ln q)).
~~~

Indeed take the corresponding fractions $2t/k$ in (3). Their total measure is $2t^2H$ and $D\le dtq/(\ln q)^2$. Each $`\ln V_i(M)`$ is at least $`qH-O_t(H)`$, larger than $\ln b$. Thus the estimate is uniform over all column choices. For any fixed finite pool of these denominators prime to seven and $14t^2H\le1/50$, the projections onto any $t$ columns even give **every** tuple eventually using the same rows restricted to the central count on $`J_7(M)`$. Apply (5) to the finitely many choices and take the largest starting period. The claim of exact coverage here is only for a fixed pool.
