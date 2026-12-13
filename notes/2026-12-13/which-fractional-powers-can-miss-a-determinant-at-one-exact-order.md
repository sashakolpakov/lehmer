# Which fractional powers can miss a determinant at one exact order

Let $`Q=\ln p`$, $`k=n/Q`$, and $`G(v)=(\ln v)^{3/2}/\sqrt{\ln\ln v}`$ for $`v\ge e^2`$. Write $`A_n(z)`$ for the ordinary binary subset sums of the first $`n`$ powers of $`z`$. Call $`z`$ marked if its order exceeds $`\sqrt p`$ and there are no nonzero $`c,d\in A_n(z)`$ with $`cA_n(z)-dA_n(z)=\mathbb F_p`$. This includes every eligible multiplier missing the half determinant. All statements below hold simultaneously for $`k_0\le k\le Q`$ on one set of primes of density one, with $`k_0`$ an absolute constant.

Choose a single reduction place on all algebraic integers above $`p`$. Each marked $`z`$ has a unit lift $`\gamma_z`$ at that place from the degree and measure estimate, with degree at most $`D=CQ/G(k)`$ and log Mahler measure at most $`h=C/k`$. There are absolute $`C_0,C_1>0`$ such that **every** relation between marked multipliers satisfying

```math
   y^a=z^b,\qquad a b\ne0,\qquad
   |ab|(|a|+|b|)\le T_p:=p\exp(-C_0Q/\ln Q)                            \tag{1}
```

lifts to $`\gamma_y^a=\gamma_z^b`$. The same choices work in all equations and on paths of any length. The exponents may share arbitrary factors with each other or the group order. In the graph on all marked multipliers with an edge for each relation in (1), every connected component contributes at most $`C_1Q/G(k)`$ elements of **any** one exact order, including $`p-1`$. The other marks on the connecting paths can have different orders. [Degree and measure of a marked lift](the-degree-cost-of-missing-a-determinant-on-several-prime-directions.md) · [Earlier all-prime criterion for transferring short edges](../2026-12-09/which-short-power-relations-lift-among-slow-generators-of-the-same-order.md)

## A simultaneous sieve for the products of the exponents

Set $`S=\ln X`$ in a dyad $`X<p\le 2X`$ and use the full catalogue through degree $`2\ln(2X)`$ and Mahler measure two. It contains all the required labels, for all the stated widths. Its cardinality is at most $`\exp(C_2S/\ln S)`$. For any two polynomials in the catalogue and nonzero integers $`a,b`$ form the product of $`\alpha_i^a-\beta_j^b`$ over conjugate pairs for which this difference is nonzero. The product is a nonzero rational integer, with the empty product equal to one. Indeed the factors are algebraic integers, even for negative exponents, and the set of pairs is Galois invariant. For polynomials of degrees $`d_1,d_2`$ and log measures $`H_1,H_2`$, its log absolute value is at most

```math
      d_1d_2\ln2+|a|d_2H_1+|b|d_1H_2 .
```

This follows by bounding each factor by twice the product of the two maxima with one. Those bounds also hold for omitted pairs, since the maxima are at least one. A unit and its inverse have the same Mahler measure. If any nonzero difference vanishes at our place above $`p`$, the rational prime divides the product. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Divide positive exponent sizes into dyadic rectangles $`A\le |a|<2A`$, $`B\le |b|<2B`$. Apart from factors polynomial in $`S`$, the dyadic prime cost for a pair of labels and a rectangle is at most $`AB(A+B)`$. There are $`O(S^2)`$ rectangles meeting (1), each with $`AB(A+B)\le 2X\exp(-C_0 S/\ln S)`$ for all sufficiently large $`X`$. Summing over the two labels, the rectangles, and both signs costs $`o(X/\ln X)`$ primes if $`C_0>2C_2+2`$. At every remaining prime, a congruence in (1) implies equality for **any** pair of these conjugates above its specified residues. All roots of each reduced monic polynomial are attained at the common place by its complex conjugates. This proves the simultaneous assertion, allowing exponents and labels chosen after seeing the prime.

Each lifted component belongs to a multiplicative group of rank one modulo roots of unity: every edge identifies the two nonzero classes up to a rational factor. The uniform rank-one exact-order theorem bounds the number of residues of any prescribed order from this group by $`O(D)`$. Its constant is absolute here because the measure cap is bounded. The theorem applies to one reduction place for all vertices. [Exact-order count at bounded multiplicative rank](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

For example at a marked center $`x`$ only $`O(Q/G(k))`$ same-order marks $`z`$ can obey $`z^b=x^a`$ within (1). At an arbitrary center, the same bound holds if $`|a|\le A,1\le b\le B`$ with $`2(AB)^3\le T_p`$. Indeed eliminating $`x`$ between two such branches gives an edge with absolute exponents $`|a_1 b_2|,|a_2 b_1|\le AB`$. This works also for all signed branches of larger individualized rectangles whenever the pairwise products obey (1). The small-order count handles all components at orders bounded by a fixed power below the prime. The component bound here applies at every high order. Bounding the total contribution of distinct components at $`p-1`$ remains open. [Count for all components below the largest orders](how-many-half-determinants-can-fail-at-orders-approaching-the-prime.md)

## The prime divisors allowed in a family of powers

Put $`F(Q)=(\ln Q/\ln\ln Q)^3`$ for sufficiently large $`Q`$. Let $`x`$ be any nonzero residue. There is an absolute $`C_3`$ such that, if $`L\ge \max(2,C_3F(Q)/k)`$, at most

```math
                    1+\frac{\ln D}{\ln L}                              \tag{2}
```

primes $`L<\ell\le (T_p/2)^{1/3}`$ have $`x^\ell`$ marked. If $`x`$ itself is marked, the bound improves to $`\ln D/\ln L`$. Thus outside this many prime exponents every eligible tested power has a fixed row covering the whole prime field. For roots $`z_\ell^\ell=x`$ at most one exponent above $`\max(D,C_3 F(Q)/k)`$ in the same range admits a marked root, and none does if the center is marked. The statements are uniform across centers and allow marked images of different orders.

For the power test let $`\gamma_i`$ be the chosen unit lift at each marked $`x^{\ell_i}`$. Then $`\gamma_i^{\ell_j}=\gamma_j^{\ell_i}`$ by (1). For all marked roots in the second test one instead has $`\gamma_i^{\ell_i}=\gamma_j^{\ell_j}`$ by (1). In either case their classes belong to one rational line. Take any unit on that line from this finite family and choose its least power field $`K`$ by killing torsion quotients of conjugates. All the family members have this same least power field inside their own fields, because two of their positive powers coincide. Let $`\Delta=[K:\mathbb Q]`$ and $`e_i=[\mathbb Q(\gamma_i):K]\le D/\Delta`$. Relative conjugates of $`\gamma_i`$ are torsion multiples of $`\gamma_i`$. Consequently its relative norm $`\eta_i`$ down to $`K`$ has class $`e_i[\gamma_i]`$ modulo torsion and satisfies $`\mathbb Q(\eta_i^j)=K`$ for all positive $`j`$. [Relative norm and least power field, formula (3)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

The intersection of this rational line with the unit lattice of $`K`$ modulo torsion has a primitive generator $`[\theta]`$. Write $`[\eta_i]=j_i[\theta]`$ with $`j_i`$ a nonzero integer. A positive power of $`\eta_i`$ is a power of $`\theta`$, so $`\theta`$ generates $`K`$. By the power rule for absolute logarithmic Weil height,

```math
     [\gamma_i]=\frac{j_i}{e_i}[\theta],\qquad
     |j_i|\ln M(\theta)=\ln M(\gamma_i)\le h .                        \tag{3}
```

Dobrowolski's lower bound gives $`\ln M(\theta)\gg 1/F(Q)`$ uniformly through $`\Delta\le 2Q`$, with bounded degrees covered separately. Thus $`|j_i|\le C_3F(Q)/k`$. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

More generally, consider any finite marked branches $`z_i^{b_i}=x^{a_i}`$ as in the arbitrary-center assertion and put $`v_i=a_i/b_i`$. The cross relations give a single nonzero rational constant $`\lambda`$ with $`j_i/e_i=\lambda v_i`$ at every branch. Here $`\theta`$ and the $`e_i,j_i`$ are constructed on their common line exactly as above. For a prime $`q>L`$ all $`j_i`$ are units at $`q`$. Write $`m_q=\max_i v_q(v_i)`$ using the ordinary prime valuation, also for fractional values. Then every $`j`$ satisfies

```math
              \prod_{q>L} q^{m_q-v_q(v_j)}\ \mid\ e_j,
               \qquad e_j\le D/\Delta .                                \tag{4}
```

Indeed $`v_q(e_i)+v_q(v_i)=-v_q(\lambda)`$ is independent of $`i`$ and at least $`m_q`$. The product has finite support and nonnegative exponents. Thus (4) restricts an arbitrary selected collection of weighted fractions, including repeated primes and unequal denominator sizes. For positive integral power exponents it says that the part above $`L`$ of their least common multiple, divided by the part above $`L`$ of each individual exponent, is at most $`D/\Delta`$.

For powers the exact equality between the lifts gives $`\ell_j j_i e_j=\ell_i j_j e_i`$. Since the primes are distinct and exceed all $`|j_i|`$, it follows that $`\ell_i\mid e_j`$ for each $`i\ne j`$. Fix one $`j`$. All the other counted primes have product at most $`e_j\le D`$, giving (2). With a marked center the equality $`\gamma_i=\gamma_x^{\ell_i}`$ instead forces $`\ell_i\mid e_x`$ for every counted prime, giving the improvement.

For roots one has $`\ell_i j_i e_j=\ell_j j_j e_i`$. It follows that $`\ell_j\mid e_j`$ for each $`j`$ if there is any other counted prime: applying the displayed identity shows that $`\ell_j\mid j_i e_j`$. Thus each of these primes is at most $`D`$. In particular at most one exponent above $`\max(D,C_3F(Q)/k)`$ can have a marked root, and none can if the center is marked. For the center claim the equality $`\gamma_i^{\ell_i}=\gamma_x`$ gives $`\ell_i\mid e_i`$ once $`\ell_i>|j_x|`$. [Families of actual missed power preimages](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md)

## The joint effect of the width and the group order

There are absolute constants $`k_1,C_4,c_4>0`$ such that, on the same density-one set after intersection with the growing-rank sieve, the number of marked elements of **one exact order** $`M`$ satisfies

```math
  \sqrt p\lt M\le p^{1-C_4 k^{-1/12}},\quad k_1\le k\le Q
  \quad\Longrightarrow\quad
  E_n(M)\ll \frac{Q}{G(k)}\exp\!\left(-c_4 k^{1/3}\ln(2k)\right).       \tag{5}
```

The same right side bounds the contribution of a single component of (1) at every high order. For each fixed $`\epsilon>0`$ it bounds the full count throughout $`M\le p^{1-\epsilon}`$ for sufficiently large $`k`$ depending on $`\epsilon`$. The width in (5) increases as its order range approaches the prime.

Indeed for each marked lift the norm unit $`\eta`$ of least power degree $`\Delta`$ has $`\ln M(\eta)=\ln M(\gamma)\le C/k`$, by (3) or directly by the relative norm formula. Therefore $`\ln(2\Delta)\gg k^{1/3}\ln(2k)`$ once $`k`$ is large. This follows by inversion of Dobrowolski's bound, since $`t/\ln t`$ is increasing for large $`t=\ln(2\Delta)`$. Also $`\Delta\le2Q`$, so the existence of a mark implies $`k\ll F(Q)`$.

Take the integer $`j=\lfloor c_5 k^{1/12}\rfloor`$ with sufficiently small absolute $`c_5>0`$, increasing $`k_1`$ so $`j\ge5`$. If there are any marks, then $`j\ll F(Q)^{1/12}=o(\sqrt{\ln Q})`$. The growing-rank sieve puts all chosen lifts from any subgroup of size at most $`p^{1-2/j}`$ in one group of rank below $`j`$. Choosing $`C_4`$ large enough includes the whole order range of (5). In any bin $`u\le\Delta<2u`$ of least power degrees, the height packing and exact-order fiber count bound the number of marks by

```math
         \frac{D}{u}\big(C_6 j^6\ln(3u)\big)^{C_7j^4}
```

with absolute constants. In every occupied bin, $`\ln u\gg k^{1/3}\ln(2k)`$. It follows that $`j^4[\ln(2j)+\ln\ln(3u)]\le c_8\ln u`$ with $`c_8`$ as small as needed by the choice of $`c_5`$. Indeed $`\ln u/\ln\ln(3u)`$ increases and is at least an absolute multiple of $`k^{1/3}`$ here. Each bin therefore costs $`O(D/\sqrt u)`$. Summing the dyadic bins from the minimum permissible degree gives (5). Inside one component the rank is at most one, so the same degree-bin argument applies without any restriction on $`M`$. [Growing-rank sieve and packing bound with explicit dependence](how-many-half-determinants-can-fail-at-orders-approaching-the-prime.md#tracking-the-rank-in-the-exact-order-count)
