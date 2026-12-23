# Independent letters inside short trace collisions

One binary block can carry several letters, each of which affects just one prescribed trace sum at **every translation**. Repeating the same block at equally spaced centers then gives all tuples of residues. Each column uses at most $b^{1+1/t}$ possible strings of letters to reach $b$ residues. The block length can stay fixed while the period goes to infinity.

We give a finite criterion for uniform exponential growth using these blocks. It uses no separate estimate for the binary support at a distinguished generator. The multiplicity required of each block gives a bound on the first simultaneous collision and a direct estimate for the largest atom.

## The finite problem

Take $t\ge7$ integral, $q$ a sufficiently large odd prime, $`n=\lfloor\log_2 q\rfloor`$, and

~~~math
       k_i=1+14ti,\quad a_i=2/k_i\bmod q\quad(1\le i\le t),
       \qquad a_0=1.
~~~

Require $`q>2k_t`$. Take $2\le b\le2^q$ coprime to $q$ and a residue $y$ modulo $b$ with $`\Psi_q(y)=0`$, where $`\Psi_q`$ is the minimal polynomial of $2\cos(2\pi/q)$. In $\mathbb Z/b$ put $`C_0=2`$, $`C_1=y`$, $`C_{j+1}=yC_j-C_{j-1}`$. Then $`C_{-j}=C_j`$ and $`C_{j+q}=C_j`$.

Choose an integer $B$ satisfying
$10t^2\le B\le n$ and $B\equiv 7t\pmod{14t}$. Set $L=B/7$ and use the positions

~~~math
        I=\{7,14,\ldots,B\}\ \cup
        \{j\in[-B,B]\cap\mathbb Z:j\equiv1,2,3\pmod{14t}\},
        \qquad |I|=L+3L/t.
~~~

For $A\subseteq I$ and an integer center $h$ write

~~~math
                  T_i(A,h)=\sum_{j\in A}C_{a_i(h+j)}.
~~~

Take finite nonempty alphabets $`U_1,\ldots,U_t`$. For each tuple $`u\in\prod_i U_i`$ choose a collection $`\mathcal F_u`$ of subsets of $I$. Require the following properties.

1. All the subsets in all these collections have one common size. For every tuple,
   $`|\mathcal F_u|\ge2^{|I|-6L/t^2}`$.
2. For every $h$, $`T_0(A,h)`$ is constant on the union. For $1\le i\le t$ there are functions $`f_{i,h}`$ such that $`T_i(A,h)=f_{i,h}(u_i)`$ for all $`A\in\mathcal F_u`$. The map from $`u_i`$ to $`(f_{i,0}(u_i),f_{i,1}(u_i))`$ is injective. It suffices to check the equalities at $h=0,1$ since each sequence satisfies the recurrence with coefficient $`C_{a_i}`$.
3. Put
   $m=\lfloor (1+1/(4t))q/4\rfloor$, $J=\lfloor m/B\rfloor-1$ and require $J\ge0$. For each $1\le i\le t$ require
   $`|U_i|^{J+1}\le b^{1+1/t}`$ and

~~~math
       \boxed{\displaystyle
       \left\{\sum_{l=0}^{J} f_{i,lB}(u_l):u_0,\ldots,u_J\in U_i\right\}
                     =\mathbb Z/b.}                                  \tag{1}
~~~

These conditions imply simultaneous coverage with one subset of positive positions through $m$. Choose the letter strings independently in (1), take any block realizing the tuple at each center, and replace $lB+j$ by $`|lB+j|`$. The multiples of seven occupy disjoint intervals $(lB,(l+1)B]$ across blocks. Since $7\mid B$, every other position stays nonzero modulo seven even after sign change. For the three signed classes the shifted lists at neighboring centers are disjoint since $B$ adds $7t$ modulo $14t$, and centers two or more steps apart have disjoint open intervals of radius $B$. Their positions are all $1,2,3$ modulo $7t$, so there is no zero or opposite pair. Consequently taking absolute values is injective. Each block is a substitution on a bounded interval preserving the size and the sum at generator one.

**Theorem.** Uniform exponential growth of ordinary binary powers is equivalent to the existence of a fixed $t\ge7$ for which infinitely many prime periods admit no such data. In the failure direction, for each $t$ one fixed $B$ and the same alphabets and collections work at every sufficiently large prime period. Even the first individual collision times of the $t$ columns can be required to form a strictly increasing arithmetic progression.

Here uniform exponential growth means an absolute positive lower bound on log support per bit for ordinary binary sums of the first $`\lceil\log_2 p\rceil`$ powers of every multiplier of order at least that length at every sufficiently large prime $p$.

## Short common collisions and a large atom

Choose any collection and fix the bits off the multiples of seven by averaging. Among the remaining $L$ bits a proportion at least $2^{-6L/t^2}$ gives the same readings at all centers in every column. In particular on the first $\lfloor 6L/t^2\rfloor+1\le L$ positions of this class, after fixing all other bits by averaging, at least two words agree. Translating the starting position to zero gives one nonzero ternary vector $c$ satisfying

~~~math
           \sum_{j=0}^{\lfloor 6L/t^2\rfloor} c_j C_{a_i(h+7j)}=0
              \qquad(0\le i\le t,\ h\in\mathbb Z).                  \tag{2}
~~~

For each prime $p\mid b$ the trace $`C_{7}`$ modulo $p$ has exact period $q$ as a generator, and $p\equiv\pm1\pmod q$. Indeed $Z^2-yZ+1$ has roots of order $q$ by the cyclotomic identity $`\Phi_q(Z)=Z^{(q-1)/2}\Psi_q(y)`$, and Frobenius permutes the two roots. The same large atom on $L$ bits at generator one works on **any** translated list of $L$ positions of step seven. Tile the first $n$ terms of the trace with coefficient $`C_{7}`$ by such lists, projecting to $p$. A shorter last list has at least the same peak probability by conditioning on the unused bits. Independence gives

~~~math
           -\ln\max_x\Pr\left(\sum_{j=1}^n b_j C_{7j}=x\bmod p\right)
               \le \left\lceil\frac nL\right\rceil
                            \frac{6L\ln2}{t^2}\le\frac{12n\ln2}{t^2},     \tag{3}
~~~

where the $`b_j`$ are independent fair bits. The [prime-period test with the largest atom](../2026-12-22/a-binary-trace-at-prime-order.md#a-finite-test) now proves one implication by taking $t$ large enough.

## Two upper bounds for the number of columns

Every finite input above satisfies, with an absolute implied constant,

~~~math
   \boxed{\displaystyle
       7t^3\ln b\le6m\ln2,\qquad
       t\ll \frac{\ln(3B)}{\ln\ln(3B)}.}            \tag{4}
~~~

Indeed the collections are disjoint by the two-center injectivity. Their multiplicities give $`\prod_i |U_i|\le 2^{6L/t^2}`$. Raise this to the power $J+1\le m/B$ and apply (1) to obtain the first bound.

For the second bound we may assume $t\ge C\sqrt{\ln(3B)}$ with a sufficiently large absolute $C$, since the complementary range already satisfies it. Fix $p\mid b$ and choose a root $z$ of $Z^2-yZ+1$ over $`\mathbb F_{p^2}`$. In the dense family on the $L$ multiples of seven above, every difference of binary words as a polynomial in increasing order of positions vanishes at

~~~math
                       z_i=z^{7a_i},\qquad 1\le i\le t .
~~~

Indeed equality at all centers gives both exponential sums separately by using two consecutive centers, since $`z^{a_i}\ne z^{-a_i}`$. We obtain a single monic integer polynomial $G$ satisfying

~~~math
       G(z_i)=0\bmod p\quad(1\le i\le t),\qquad
       \deg G\ll L/t^2,\qquad \ln M(G)\ll1/t^2.                       \tag{5}
~~~

To prove this, the powers with exponents $0,\ldots,L-1$ of the tuple $`(z_1,\ldots,z_t)`$ under coordinatewise powering have an atom of probability at least $2^{-6L/t^2}$ in the additive group. The same lower bound holds on each prefix of length $w$ by conditioning. By the [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) the minimizing integer relation lattice $`\Lambda_w`$ of greatest rank $`r_w`$ at threshold $\ln\sqrt2$ satisfies

~~~math
           (w-r_w)\ln\sqrt2+\ln\det\Lambda_w\le48(6L/t^2)\ln2.
~~~

For $L/2\le w\le L$ these lattices have rank at least $L/3$. Apply the [minimizing spans argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The same two isometries of kernels by padding and shifting apply because each $`z_i`$ is nonzero. Thus the codimensions decrease weakly. They are $O(L/t^2)$ so two consecutive ones coincide, and the earlier span consists of all real multiples of a primitive integer polynomial $G$ in degrees below $w$, with $`\deg G=w-r_w`$. Saturation holds here since each minimizing lattice is primitive in the kernel and its saturation index in $\mathbb Z^w$ is a power of $p$ bounded by its determinant, less than $p$ by $\ln p\ge B\ln2-O(1)$. Indeed the quotient by the kernel is a subgroup of the additive group of the tuple. Hence $G$ itself is a relation.

Echelon a lattice basis by increasing highest index. After Gram–Schmidt each residual polynomial remains divisible by $G$ over the reals with leading coefficient a nonzero integer. Jensen and Parseval give norm at least $M(G)$ on every residual. Thus $`r_w\ln M(G)\le\ln\det\Lambda_w`$, proving the measure bound. Since $`M(G)<2`$, we can normalize $G$ to be monic, proving (5).

For each $`z_i`$ choose a monic irreducible factor $`F_i`$ of $G$ vanishing there modulo $p$. It is neither $X$ nor cyclotomic. A root of unity reducing to order $q$ would have order divisible by $q$ and degree at least $q-1$. We claim the $`F_i`$ are all distinct. If $`F_i=F_j=F`$ for $i\ne j$, take a root $\gamma$ of $F$ and the two monic minimal polynomials of $`\gamma^{k_i},\gamma^{k_j}`$. They have disjoint roots since the two absolute logarithmic heights are distinct. Both polynomials vanish at $z^{14}$ modulo $p$, by divisibility after substitution. Their product $P$ has nonzero integral discriminant divisible by $p$. Its degree $D$ is at most $2\deg G$, and $`\ln M(P)\le(k_i+k_j)\ln M(G)\ll 1`$ by (5). Bounding the Vandermonde determinant by its row norms now gives

~~~math
         \ln p\le \ln|\mathop{\mathrm{disc}} P|
          \le D\ln D+2(D-1)\ln M(P)
          \ll (L/t^2)\ln(3B)\ll B/C^2.
~~~

This contradicts $\ln p\ge B\ln2-O(1)$ for $C$ sufficiently large. Consequently the [univariate measure bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives

~~~math
     \frac1{t^2}\gg \ln M(G)\ge\sum_{i=1}^t\ln M(F_i)
                \gg t\left(\frac{\ln\ln(3B)}{\ln(3B)}\right)^3 .
~~~

Here one uses eventual monotonicity and a fixed constant for small degrees. This proves (4).

## Choosing the columns and the local letters

Suppose uniform growth fails. Choose a [strict degree record and its cyclic quotients](../2026-12-22/a-binary-trace-at-prime-order.md#an-interval-of-steps-at-every-prime-divisor). Take a nontorsion reciprocal unit $\alpha$ of degree $2d$ whose positive log measure $H$ is minimal through that degree, with $2d$ least among ties. Choose the record so that

~~~math
               14t^2(2t+1)H\le1/50.
~~~

At all sufficiently large prime periods take the resulting $b,y$ with $`2\ln b=qH+o_\alpha(q)`$. Write $`\beta_0=\alpha`$ and choose $`\beta_i^{k_i}=\alpha^2`$ for $1\le i\le t$. We use the [degree and reduction facts for rational steps](../2026-12-22/simultaneous-coverage-at-rational-trace-steps.md#the-different-fields-behind-one-word). Every positive power of $\alpha$ has degree $2d$. For $i\ge1$ the minimal polynomial of $`\beta_i`$ is $`P_{\alpha^2}(X^{k_i})`$ of degree $`2dk_i`$, and $`\ln M(\beta_i)=2H`$. The shift by $14t^2$ preserves distinctness of its roots since $`\gcd(14t^2,k_i)=1`$. Different columns, including column zero, have distinct absolute logarithmic heights, so the powered root sets are disjoint. Each ring $`O_i=\mathbb Z[\beta_i]`$ has the involution $\iota$ sending $`\beta_i`$ to $`\beta_i^{-1}`$. Its subring $`D_i=\mathbb Z[\beta_i+\beta_i^{-1}]`$ maps onto $\mathbb Z/b$ with its generator sent to $`C_{a_i}`$.

In the real embedding spaces of the rings, retaining conjugate symmetry, take

~~~math
    v_j=((\beta_i^j)_{i=0}^t,1),\qquad
    \mathcal L=\prod_{i=0}^t O_i\times\mathbb Z .
~~~

For an embedding with $`\lambda=\sigma\beta_i`$ let $`\rho=|\ln|\lambda||`$ and use the radius $`R_\sigma(x)=e^{x\rho}`$ for $\rho>0$, $`R_\sigma(x)=x`$ for $\rho=0$. Use radius $x$ in the count. All constants from here on may depend on $t$ and the fixed unit.

Reserve the positions $I'\subset I$ congruent to $1,2,3$ modulo $14t^2$. Let $G$ be the lattice generated by $`v_j`$ on these three infinite classes. It has fixed finite index $M$ in $\mathcal L$. For all sufficiently large $B$, every point of $G$ within $`c R_\sigma(B)`$ in each coordinate of the midpoint $`\frac12\sum_{j\in I'}v_j`$ is a binary sum on $I'$, with fixed $c>0$. This is the [ordinary box before taking traces](../2026-12-22/simultaneous-coverage-at-rational-trace-steps.md#six-residue-classes-give-exact-joint-readings), with modulus $14t^2$ for the classes. Its coprimality hypothesis holds for every $`k_i`$, and its total measure bound is exactly the displayed choice of $H$.

Choose a lattice point $x\in G$ within bounded distance of this midpoint. The sums on $I\setminus I'$ lie in a box of radii $`O(R_\sigma(B))`$ by geometric summation. Partition it into boundedly many cells of coordinate diameters at most $`cR_\sigma(B)/4`$, and sort also by coset modulo $G$. There is one cell and coset containing at least

~~~math
           2^{|I|-|I'|-O(1)}\ge 2^{|I|-6L/t^2}
~~~

choices of the free bits, since $`|I'|=3L/t^2+O(1)`$. Fix one sum $x'$ there. For any of these choices of sum $x''$ and any $w\in M\mathcal L$ with coordinate magnitudes at most $`cR_\sigma(B)/4`$, the vector $x+x'-x''+w$ lies in the attainable box in $G$. Hence $x+x'+w$ has the stated multiplicity on $I$.

Take as letters

~~~math
      U_i=\{w\in M O_i: |\sigma w|\le K R_\sigma(B/2)
                                    \text{ for all }\sigma\},          \tag{6}
~~~

with a modification on neutral coordinates. There use $\eta B$ in place of $`K R_\sigma(B/2)`$, where $`0<\eta<c/4`$ is fixed. We will choose $K$ sufficiently large independently of $B$. For large $B$ these radii are within the preceding allowances. Set the variation in component zero and the count to zero, and use the letters as the remaining components of $w$. For each tuple take all words with sum $x+x'+w$ as $`\mathcal F_u`$. This fixes the count and gives the multiplicities above. The lattices are fixed, so enclosing fundamental cells in a bounded enlargement of the box gives

~~~math
                       \ln |U_i|\le 2BH+O(\ln B).                     \tag{7}
~~~

Indeed $`\sum_\sigma \rho=2\ln M(\beta_i)=4H`$ with complex embeddings counted separately.

At center $h$ a variation $`w_i`$ contributes the reduction of
$`\beta_i^h w_i+\beta_i^{-h}\iota w_i`$. This gives the required independence. For two different letters with difference $v$, the two native values $v+\iota v$ and $`\beta_i v+\beta_i^{-1}\iota v`$ cannot both vanish since $`\beta_i^2\ne1`$. Their nonzero members survive reduction for all sufficiently large $q$, since each is fixed in $`D_i`$, the list is finite, and the kernel of reduction has index $b\to\infty$. This proves injectivity of the pair.

## Gluing overlapping intervals in a lattice

Fix one column, abbreviate $`\beta=\beta_i`$ and $`\Gamma=M O_i`$, and let $T$ be multiplication by $\beta$. This is a lattice automorphism. We claim that with fixed $K$ sufficiently large in (6), every $`z\in M D_i`$ satisfying

~~~math
       |\sigma z|\le
       \begin{cases}
           e^{JB\rho} & \rho>0,
           \\ \eta JB/2 & \rho=0
       \end{cases}                                                     \tag{8}
~~~

has $2z$ expressible as the sum of the native trace variations from letters at centers $0,B,\ldots,JB$, for all sufficiently large $B$ and $J\ge1$.

First write $`z=\sum_{l=-J}^J T^{lB} d_l`$ with real embedding vectors $`d_l`$. Put all expanding targets at $l=J$, all contracting targets at $l=-J$ and split neutral targets equally among all $2J+1$ terms, pulling each contribution back by $T^{-lB}$. Thus $`d_l`$ has coordinate magnitudes at most one off the circle and $\eta B/4$ on the circle.

For $`-J\le l<J`$ let $`p_l`$ be the partial sum through $l$. Round $`p_l`$ to a point $`p'_l`$ of $\Gamma$ by first applying $T^{-lB-\lfloor B/2\rfloor}$, rounding in the fixed lattice, and undoing the power of $T$. Set $`p'_{-J-1}=0`$ and $`p'_J=z`$ exactly. Then

~~~math
          v_l=T^{-lB}(p'_l-p'_{l-1})\in\Gamma,\qquad
                      z=\sum_{l=-J}^J T^{lB}v_l .
~~~

Each rounding error is pulled by at most $\lceil B/2\rceil$ steps in either neighboring term. Thus $`v_l-d_l`$ has coordinate magnitudes bounded by $C e^{\rho B/2}$ with $C$ independent of $B,J$. This is the reason for staggering the centers by $B$ while allowing sites out to distance $B$ on both sides.

Since $\iota z=z$, add the reflected identity and combine opposite centers. At zero take letter $`v_0`$, and for $l>0$ take $`v_l+\iota v_{-l}`$. These belong to $`U_i`$ by the bounds just proved, taking $K\ge2(1+C)$ and $B$ sufficiently large. Their trace variations sum to $2z$. This proves the claim.

## Reaching all residues and locating the first collisions

The elements $2z$ in (8) reduce onto every residue when $J=\lfloor m/B\rfloor-1$ and $q$ is sufficiently large. Indeed multiplication by $2M$ is invertible modulo $b$ since every prime divisor of $b$ is at least $q-1$. The desired lifts $z$ form a coset in $`M D_i`$ of an ideal of $`D_i`$ of index $`b[D_i:M D_i]`$. The product of the radii in (8) over embeddings of the trace field is at least $e^{2JBH}$ for large $J$. For fixed $B$,

~~~math
                2JBH-\ln b=\frac{qH}{8t}+o(q)\longrightarrow\infty.
~~~

The [scaled lattice covering estimate](../2026-12-22/exact-coverage-by-a-fixed-number-of-traces.md#the-lattice-and-the-box) therefore puts a representative in (8). In detail, after scaling by the radii the covolume is a fixed constant times the index divided by their product. The shortest vector has length at least a constant times the $1/[\mathbb Q(\beta+\beta^{-1}):\mathbb Q]$ power of that ratio by the integral norm. Minkowski's second theorem then makes the covering radius tend to zero. The fixed contributions from $x+x'$ only translate the target. This proves (1).

By (7) choose $B\equiv 7t\pmod{14t}$ so large that $`\ln|U_i|\le(1+1/(4t))2BH`$ for every $i$ as well as all previous requirements. Then

~~~math
     (J+1)\ln|U_i|\le(1+1/(4t))^2 qH/2
                                    \le (1+1/t)\ln b
~~~

eventually. This fixes the block independently of $q$.

Finally let $\ell$ be the least degree of a nonzero ternary polynomial vanishing at $\alpha^2$. This is finite by the [ordinary binary count](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums), since $`2H<\ln2`$. Let $`J_q(a_i)`$ be the first length at which binary sums of $`C_{a_i},C_{2a_i},\ldots`$ collide. By the [first collision formula (3)](../2026-12-22/the-rational-series-of-first-collisions-in-a-prime-cycle.md#the-parity-of-the-first-time), for the fixed odd denominators $`k_i\ge3`$,

~~~math
                   J_q(a_{i+1})-J_q(a_i)=7t\ell .
~~~

The parity correction is the same for every column. This proves the optional first-time assertion and finishes the equivalence. A uniform upper bound on the number of columns admitting the stated assignments remains open.

## The same letters at every width

For the constructed examples put $`s=\tfrac12\#\{\text{unit-circle conjugates of }\alpha\}`$. For any width $r\ge B$, use the same expression as in (1) with $J=\lfloor r/B\rfloor-1$, and call its cardinality $`Y_i(r)`$. Uniformly in $q,r$ with the unit, $t,B$ fixed,

~~~math
     \ln Y_i(r)=\min(2rH+s k_i\ln r,\ln b)+O(1).                     \tag{9}
~~~

The joint cardinality is exactly the product since all letter choices combine. Up to width $(q-1)/2$ the letters also give subsets of distinct positive positions as before.

For large $r$ the box (8) has product of trace radii comparable to $`V=e^{2rH}r^{s k_i}`$, with all radii tending to infinity. It contains at least a constant times $V$ points of $`M D_i`$ by counting fundamental cells. Distinct points with the same reduction after doubling have difference of absolute norm at least $b$, since $2$ is invertible. Scaling by the box radii and packing by this separation bounds the number in one fiber by $O(1+V/b)$, as in the [trace fiber estimate (3)](../2026-12-22/the-binary-trace-count-through-saturation.md#an-upper-bound-on-every-fiber). Gluing gives the lower bound in (9). The upper bound follows by counting all trace sums through $r$ at $`\beta_i`$ by the same reference. Bounded widths cost only a bounded adjustment.

The scaled covering estimate also gives $`Y_i(r)=b`$ once $V\ge C'b$ for a sufficiently large fixed constant $C'$. Thus the first width giving all tuples with this block rule is

~~~math
               \max_{1\le i\le t}
                  \frac{\ln b-s k_i\ln\ln b}{2H}+O(1).
~~~

This agrees up to a bounded error with the width for unrestricted words. The second estimate in (4) still allows the number of columns to diverge with the length of a local block.
