# Arbitrary masks of powers with unique mixed sums

## A finite restriction on slow growth

Take the [simultaneous direct sums](simultaneous-direct-sums-at-many-transverse-strides.md#two-multipliers-at-one-prime). If uniform exponential growth fails, we can impose the following further conditions at the same primes. They use arbitrary sets of exponents in place of consecutive terms of a progression.

To recall the parameters, fix $`0<\delta<1`$. There are arbitrarily large $b$, with $B=b-1$ or $B=2(b-1)$, and $b$ multipliers $`x_i`$ of order between $\sqrt p$ and $(p-1)/2$, on a positive proportion of primes in each sufficiently large dyadic interval. Write

~~~math
 W_v(x)=\sum_{0\le l\lt v}\{0,x^l\},\qquad
 W_i=W_n(x_i),\quad M=|W_i|,\quad m=\lceil\log_2 M\rceil .
~~~

Here $n$ is the largest width up to the bit length with $M^B\le p^{1-\delta}$ and is common to the multipliers. At fixed $b$ as $p\to\infty$,

~~~math
      M^B=p^{1-\delta+o(1)},\qquad
      |W_i+x_i^m W_i|=M^{1+\rho+o(1)}
~~~

for a fixed $\rho>0$ that can be taken arbitrarily small in choosing the family.

**Theorem.** Put

~~~math
             T=p^{\delta/B}\exp(-\sqrt{\ln p}),\qquad
             U=\exp((\ln\ln p)^2).
~~~

One can color the integers in $[0,T]$ with at most $`C_B`$ colors, where $`C_B`$ depends only on $B$. The coloring is common to all ordered pairs $i\ne j$. For every monochromatic set $E$ of at most $B$ distinct exponents and **arbitrary** integer twists $`|k_e|\le U`$, the map

~~~math
       \boxed{\displaystyle
           W_i^E\longrightarrow\mathbb F_p,\qquad
            (w_e)\longmapsto\sum_{e\in E} x_i^{k_e}x_j^e w_e}         \tag{1}
~~~

is injective. In fact the coloring can be fixed on all nonnegative integers before choosing the prime.

There are two further uniform conclusions, allowing an increase of $`C_B`$.

* In any set of $L$ available positions in $[0,T]$, for each $2\le s\le B$ at most $`C_B L^{s-1}`$ of its $s$-element subsets fail (1) for even one pair and choice of twists.
* For any prescribed set $E$ of at most $B$ nonnegative exponents, at most $`C_B`$ positive integers $q$ with $qE\subset[0,T]$ have a failure on $qE$. In particular every such $E$ in $`[0,T/(1+C_B)]`$ has a dilation by $`q\le 1+C_B`$ that works for every pair and every twist.

The constants may be very large. The first conclusion also works with $`C_s`$ for a single ordered pair. The selection of the primes need not depend on the sets tested.

## Unequal lengths on arbitrarily many positions

There is a second conclusion on the initial positions of each color. Let $E\subset[0,L]$ be monochromatic, allow $`0\le v_e\le n`$, and put $`M_e=|W_{v_e}(x_i)|`$. Write $`P_B`$ for the product of the largest $`\min(B,|E|)`$ of the $`M_e`$. For $0\le L\le T$, $`|k_e|\le \min(U,L)`$ and every ordered pair $i\ne j$,

~~~math
      P_B\ \le\ \left|\sum_{e\in E}
              x_i^{k_e}x_j^e W_{v_e}(x_i)\right|
              \ \le\ P_B\exp(C(L+1)).                                \tag{2}
~~~

The constant $C$ here may depend on the chosen family. For $`|E|\le B`$ the count is exactly $`P_B`$. For every $L=o(n)$ the log count is $`\ln P_B+o(\ln M)`$ uniformly, including when the number of positions grows. In particular one color contains $`\gg_B L`$ positions in the first $L$ sites on which **every** selection of $B$ full words gives $M^B$ distinct sums, and taking all the sites of the color together gives at most $M^{B+o(1)}$.

The same lower and upper bounds in logarithms hold for Shannon entropy when the inputs are independent uniform elements of their respective sets of distinct readings. Condition on the inputs outside the chosen largest sets for the lower bound, using (1). The upper bound follows from support size.

## A selection lemma over number fields

Let $K$ be a number field and let $y\ne0$ have degree $D$ over $K$. Suppose no two distinct conjugates over $K$ have quotient a root of unity. For each $s\le D$, every increasing list of exponents $`e_1,\ldots,e_s`$ with dependent powers $`y^{e_j}`$ over $K$ satisfies one of a list of at most $`C_s`$ equations

~~~math
               \sum_{l=1}^s a_l e_l=c,\qquad
               a_l\in\mathbb Z,\quad\sum_l a_l=0,\quad
               c\in\mathbb Z\setminus\{0\}.                           \tag{3}
~~~

Moreover for the whole list at this $s$ there is a coloring of $\mathbb Z$ with at most $`C_s`$ colors such that no monochromatic tuple satisfies any of the equations. This includes $s=D$, even when the conjugates are reciprocal pairs and their multiplicative rank is only $D/2$.

Take any $s$ of the conjugates $`\lambda_i`$. Their classes in the group they generate modulo torsion are distinct. This group is free abelian of finite rank. Choose a homomorphism to $\mathbb Z$ giving distinct values $`h_i`$ on the classes, by avoiding finitely many proper hyperplanes. Order the rows by increasing $`h_i`$. Dependence of the powers gives

~~~math
              \det(\lambda_i^{e_j})_{1\le i,j\le s}=0.
~~~

The diagonal product is distinguished by strict rearrangement. Its value under the homomorphism is strictly larger than for any other permutation. In a minimal vanishing subsum of the determinant containing the diagonal term, divide by this term. The vector of ratios for the other terms lies in a multiplicative group of rank at most $s-1$, since it is the image of the exponent lattice and is unchanged by a common translation. Keep the permutation signs as coefficients. The [Evertse–Schlickewei–Schmidt unit equation theorem](https://annals.math.princeton.edu/2002/155-3/p04) bounds the number of possible ratio vectors solely in terms of $s$. A subsum of two terms is already impossible by strict rearrangement.

There are only boundedly many possible subsums. In each choose one other term indexed by $\sigma$. Apply the homomorphism to its ratio to the diagonal. The possible integers

~~~math
                  \sum_i h_i(e_{\sigma(i)}-e_i)=c
~~~

are strictly negative and belong to a list of bounded size. This proves (3). The use of the extreme term avoids the affine independence hypothesis of the [earlier circuit count](../2026-12-13/how-many-shapes-of-sparse-rational-dependence-can-a-small-unit-have.md#selecting-conjugates-for-independent-groups-of-columns). Here we bound the number of equations, which may contain many different dependence patterns.

For the coloring take a real $\xi$ modulo one with $`\|c\xi\|\ge\eta_s`$ for every listed $c$, where $`\|\cdot\|`$ is distance to the nearest integer. This is possible for a small positive $`\eta_s`$ depending only on the list size, since each forbidden arc preimage has measure $`2\eta_s`$. Color $e$ by the bins of all $`h_i e\xi`$ modulo one, with bin lengths less than $`\eta_s/(2s)`$. For a monochromatic tuple the sum of the $s$ differences in the last display times $\xi$ has distance less than $`\eta_s/2`$ to an integer. Thus no equation holds.

Each equation has at most $L^{s-1}$ solutions on a set of size $L$, by fixing all positions except one with nonzero coefficient. A dilated fixed tuple can meet each equation at most once, because $c\ne0$. These are the two counting assertions over the number field.

## All masks at the same primes

Use the fixed conjugates $`\alpha_i`$ in the [tower construction](simultaneous-direct-sums-at-many-transverse-strides.md#a-tower-of-fields-with-the-exact-dimensions). For a pair put $`K=\mathbb Q(\alpha_i)`$, $`y=\alpha_j`$. Then $[K(y):K]=B$ and no distinct conjugates have torsion quotient. Refine the colorings above over all ordered pairs and $s\le B$. The number of colors still depends only on $B$, since $b\le B+1$. Independent powers remain independent after multiplying each by an arbitrary nonzero scalar from $K$.

We check that all these independent sets give injections at once. In a dyadic interval $(X,2X]$ use the common maximal length $v$ from the [reduction estimate](simultaneous-direct-sums-at-many-transverse-strides.md#the-cost-of-simultaneous-reductions) for pairs. We have $`v\ll_\alpha\ln X`$, $n\le v$ and

~~~math
         |W_v(\alpha_i)-W_v(\alpha_i)|^B\ll_\alpha X^{1-\delta}.
~~~

For a tuple of size $s\le B$ of independent powers, a modular collision requires divisibility by $p$ of the absolute norm from $K(y)$ of a nonzero algebraic integer

~~~math
                \sum_{e\in E} c_e\alpha_i^{k_e} y^e,\qquad
             c_e\in W_v(\alpha_i)-W_v(\alpha_i).
~~~

Subtract the smallest exponent first, since its power is invertible. Thus if $`T_*,U_*`$ are the largest cutoffs in this dyadic interval, we need at most $`(1+T_*)^{s-1}`$ exponent lists and $`(1+2U_*)^s`$ twist lists. At fixed parameters each log norm is $`O_\alpha(v+U_*+T_*)`$ by the triangle inequality at each embedding. The total number of excluded primes for all the pairs and sizes is therefore at most

~~~math
       O_\alpha\left(
        X^{1-\delta}(1+T_*)^{B-1}(1+2U_*)^B
                    (1+(U_*+T_*)/\ln X)\right)=o(X/\ln X).
~~~

Indeed $`T_*\ll X^{\delta/B}\exp(-\sqrt{\ln X})`$ and $`\ln U_*=o(\sqrt{\ln X})`$. This additional exclusion preserves a positive proportion. Every remaining failure at these primes requires dependence over $K$, so (3) and the coloring prove all assertions about (1).

## Recovering independence without colors

In fact (2) holds for **every** $E\subset[0,L]$ with one change. Replace $`P_B`$ by the maximum product of the $`M_e`$ over the sublists whose $y^e$ are linearly independent over $K$. Call this product $P(E)$. Multiplying by the twists preserves independence. If $E$ is monochromatic, (1) and its proof give $`P(E)=P_B`$.

For the lower bound retain a maximizing sublist and set all the other inputs to zero. All independent sublists have the injectivity property by the simultaneous reduction argument. This also gives the entropy bound by conditioning. For the upper bound assume $E$ is nonempty. Process the positions in decreasing order of $`v_e`$ and retain a position whenever its multiplier is outside the span of the earlier retained ones. This gives a basis for the span of the multipliers, of size $s\le B$. At every prefix the procedure has retained the largest possible number of independent positions there. By monotonicity of $`M_e`$ in $`v_e`$ this basis attains $P(E)$.

Label the selected lengths $`v_1,\ldots,v_s`$. Express every other multiplier in this basis by Cramer's rule, using one invertible $s$-row minor from the $B$ embeddings over $K$. Such a minor exists by separability. Each rejected multiplier uses only basis elements retained before its rejection, by uniqueness of coordinates.

Here are details on uniformity in $E$. Work in one fixed normal closure of $K(y)$ over $\mathbb Q$. Each entry in the system has modulus at most $`\exp(O_\alpha(L+1))`$ in every embedding, and is an algebraic integer since the generators are units. The nonzero determinant $\Delta$ and all replacement determinants have the same upper bound in all embeddings. The positive integer $`D=|\mathrm{Norm}(\Delta)|`$ from the normal closure is at most $`\exp(O_\alpha(L+1))`$ and $D/\Delta$ is integral with the same bound on conjugates, by taking the product of the remaining conjugates. The coefficients are in $K$, so multiplying by $D$ puts all of them in its ring of integers, with the same exponential bound. One denominator works for all the positions.

In the $`l`$th coordinate, after multiplication by $D$, the possible sums are algebraic integers of $K$. At an embedding sending $`\alpha_i`$ to $z$ their moduli are at most

~~~math
    \exp(O_\alpha(L+1))R_z(\max(1,v_l)),\qquad
    R_z(w)=\begin{cases}
           w,& |z|=1,
           \\ \max(1,|z|)^w,& |z|\ne1 .
           \end{cases}
~~~

Indeed each of the additional words contributing to this coordinate has length at most $`v_l`$, and at most $L+1$ terms occur. As in the [fixed-unit packing estimate](simultaneous-direct-sums-at-many-transverse-strides.md#selecting-the-widths-and-the-primes), distinct coordinate values have maximum embedding distance at least one. The product of the radii $`R_z(\max(1,v_l))`$ is at most a fixed constant times the number of binary readings of length $`v_l`$, including when this length is zero. That count transfers exactly. Packing in each coordinate and multiplying the bounds gives $`P(E)\exp(O_\alpha(L+1))`$. Reduction can only decrease the support, proving (2).

For $L\le c n$ with $c>0$ sufficiently small in terms of the fixed family, the entire independence test is visible in the finite counts. Use all words of length $n$ and zero twists on a sublist $J$. If the sublist is dependent, (2) with the replacement gives at most $`M^{|J|-1}\exp(C(L+1))<M^{|J|}`$ readings since $`\ln M=nh+O_\alpha(\ln n)`$ with $h>0$. Independence gives exact equality with $`M^{|J|}`$. Thus the maximum defining $P(E)$ can itself be taken over sublists tested by equality of ordinary counts in the given prime cycle.

Thus a uniform positive exponent for the original single shift need only be proved for families satisfying (1) and (2), with all the conditions of the direct sum construction. Excluding such slow families remains open.
