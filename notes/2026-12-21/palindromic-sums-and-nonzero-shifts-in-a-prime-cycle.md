# Palindromic sums and nonzero shifts in a prime cycle

## A bound for the largest fiber in every multiplicative coset

Let $p$ be an $n$-bit prime and let $x$ have order $r\ge n$ in $`\mathbb F_p^\times`$. Write

~~~math
 B=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln |B|,\quad s=S/n,\quad
 L=\ln(1/s),\quad \eta=\frac{\ln L}{L},\quad m=\lfloor(n-1)/2\rfloor .
~~~

Consider two sets of **distinct residues**,

~~~math
 P=\{0,1\}+\sum_{i=1}^m\{0,x^i+x^{-i}\},
 \qquad Q=\sum_{i=1}^m\{0,x^i-x^{-i}\}.
~~~

We work at sufficiently large $n$ and sufficiently small $s$. All constants are absolute. We have

~~~math
             \boxed{\quad\ln|P|,\ \ln|Q|=S/2+O(\eta S).\quad}        \tag{1}
~~~

There are constants $`c,\tau_0>0`$. Take any $`\sqrt s\le\tau\le\tau_0`$ and write $D=c\tau L/s$. Allow $A,C$ independently to be $P$ or $Q$, and $1\le k\le e^D$ integral. Write $k\cdot A$ for the sum of $k$ copies of $A$. For $a\ne0$ put

~~~math
    N(a)=\max_{A,C,k,z}\#\{(b,b')\in(k\cdot A)\times(k\cdot C):
                                               b+a b'=z\}.
~~~

For each $u\ne0$, distinct **integer** positions $i,j$ with
$\ln N(u x^i),\ln N(u x^j)> n e^{-D}$ satisfy

~~~math
       \boxed{\displaystyle |i-j|\ge
              (1-O(\eta+\tau))\frac{\ln p}{s}.}                     \tag{2}
~~~

In particular the fraction in a period is at most $(1+O(\eta+\tau))s/\ln p$. For $u=1$, every nonzero $j$ with $`|j|<(1-O(\eta+\tau))(\ln p)/s`$ satisfies

~~~math
     \ln N(x^j)\le n e^{-D},\qquad
            \ln|A+x^j C|=S+O(\eta S).                              \tag{3}
~~~

For the fiber bound take $\tau$ fixed to get error $n\exp(-c' L/s)$, or take $\tau=\sqrt s$ to get spacing $(1-o(1))(\ln p)/s$. If $`n e^{-D}<\ln2`$, all the indicated maps in (3) are injective.

The [ordinary two-row estimate](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#separation-and-the-interval-starting-at-zero) allowed whole intervals of exceptional positions. For palindromes a large fiber forces the lifted slope to be fixed by inversion of the generating unit. With different signs in the two rows the lift changes sign under the same involution. This separates individual positions. There is no hypothesis of minimizing the binary count. See also the [reflection laws at near-minimizers](the-size-of-every-shifted-reflection-of-one-random-mask.md#the-scalar-projection-formula) and the [earlier palindromic collision test](../2026-12-16/when-differences-of-palindromic-binary-sums-realize-every-slope.md).

## Two thresholds on the full list

For any list of $b$ residues use its lattice $\Lambda$ of integral relations. At parameter $t$ take the minimizer $`M_t`$ of greatest rank in

~~~math
      K_t=\min_{M\subseteq\Lambda}
              (\ln\det M+t(b-\mathop{\mathrm{rank}}M)).
~~~

Covolumes are measured in the spans. Put $`u_0=\ln\sqrt2`$ and $`v=u_0+L/2`$. For the full list defining $B$, the [support and projection estimates (1), (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) give

~~~math
       K_v=S+O(\eta S),\qquad
       \mathop{\mathrm{codim}} M_t\ll S/L\quad(t\ge1000s).              \tag{4}
~~~

Use the higher threshold $w=\tau L/s$. By (4) and the trial $`M_v`$,

~~~math
                      K_w\le K_v+O(wS/L)\ll\tau n.
~~~

Choose $`\tau_0`$ sufficiently small for the [common-field theorem](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width) at this threshold. Thus there is a nontorsion algebraic unit $\beta$ reducing to $x$ at a fixed prime above $p$ in $F=\mathbb Q(\beta)$, of degree $`d\le 2K_w/w\ll S/L`$. The full single-row minimizer at $w$ vanishes at $\beta$. By nesting this holds also at $v$. Consequently

~~~math
                   H=d h(\beta)=\ln M(\beta)\le K_v/n
                                        \le(1+O(\eta))s,             \tag{5}
~~~

where $h$ denotes absolute logarithmic Weil height. Indeed the log determinant of a rank-$`b`$ lattice of relations at $\beta$ is at least $bH$ by Gram–Schmidt and Jensen on an echelon basis, as in the [height proof](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#the-height-of-a-multiplier). The cost at $v$ is therefore at least $n\min(v,H)$.

By [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169), $\beta$ is reciprocal for small $s$. Let $\iota$ be the involution of $F$ sending $\beta$ to $\beta^{-1}$.

## A large fiber forces a symmetric slope

Use the joint list of the first $n$ powers and their multiples by $a$. Let $M$ be its minimizer at $`t_0=w/2`$ and project orthogonally off its real span. Its cost is at most $`2K_w<\ln p`$ by the two separate trials. Thus $M$ is saturated in the integer coordinate lattice. Indeed the index in that saturation is either one or $p$, by primitivity in the relation lattice, and cannot exceed the determinant.

For a pair in one fiber of the map defining $N(a)$, multiply both entries by $x^m$ and choose coefficient representatives from their defining sets. The two polynomials have coefficients of absolute value at most $k$, are supported on $[0,2m]$ and are respectively symmetric or antisymmetric about $m$. All projected pairs lie in a translate of the projected joint relation lattice $\Gamma$ and a ball about zero of radius $k\sqrt{2n}$. Every rank-$`b`$ sublattice of $\Gamma$ has determinant at least $`e^{bt_0}`$ by lifting it and adjoining $M$.

Here and below let $`\Theta_\Gamma(t)=\sum_{y\in\Gamma}e^{-\|y\|^2/(2t^2)}`$. A translate gives no larger sum by Poisson summation. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) applied to $`e^{-t_0}\Gamma`$ shows that the log number of distinct projections is at most

~~~math
    nk^2 e^{-t_0}+\ln\Theta_\Gamma(e^{t_0/2})
       \le n e^{2D-t_0}-2n\ln(1-\exp(-c_0 e^{t_0}))
       \le n e^{-D}.                                                \tag{6}
~~~

Here $`c_0>0`$ is absolute and we can take $c=1/8$ in $D=cw$.

If $\ln N(a)>n e^{-D}$, subtract two distinct pairs with the same projection. Their difference $`(b,c_1)`$ belongs to $M$ by saturation and $`b(x),c_1(x)`$ are both nonzero, since the pairs consist of distinct residue pairs in one fiber.

The joint cost at $w$ is strictly below $`2K_w`$. At any parameter $t$ from $w/2$ through $w$ this relation persists by nesting. Both single minimizers at $t$ are saturated, so the joint rank is at least one larger than their rank sum. The saving $`2K_t-K_t^{\rm joint}`$ is nonnegative and piecewise linear, with derivative at least one wherever differentiable in this interval. Hence the saving at $w$ is strictly positive.

By the [common-field height proof](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#the-height-of-a-multiplier), the lifted ratio of the two generators satisfies

~~~math
       \ell(a)=-b(\beta)/c_1(\beta),\qquad
       d h(\ell(a))\le 2K_w,\qquad
                      \iota\ell(a)=\pm\ell(a).                       \tag{7}
~~~

Indeed every relation of the joint minimizer at $w$ descends to the one-dimensional quotient over $F$ used there. The two evaluations at $\beta$ are nonzero by their reductions. Each transforms under $\iota$ by the same $\beta^{-2m}$ with the sign of its own symmetry.

If two exceptional positions in (2) existed with $`|i-j|H+4K_w+d\ln 2<\ln p`$, then $\beta^{j-i}=\ell(u x^j)/\ell(u x^i)$. Otherwise their difference would have numerator divisible by the chosen prime ideal and height times $d$ strictly below $\ln p$. Applying $\iota$ now gives $\beta^{2(j-i)}=\pm1$, impossible. This proves (2) by (5). For $u=1$ one can compare directly with the fixed lift $1$ at position zero, proving the first part of (3).

The separation persists under products. Let $R$ consist of all $a$ with $\ln N(a)>n e^{-D}$. In the set of products of at most $h$ members of $R$ or their inverses, including the empty product, positions on **any** $u x^j$ have spacing at least

~~~math
           \frac{\ln p-4hK_w-d\ln2}{H}
                 \ge (1-O(h\tau+\eta))\frac{\ln p}{s}                \tag{8}
~~~

when $h\tau$ is sufficiently small. Multiply the lifts in (7) for one representation of each residue. Their heights times $d$ are at most $`2hK_w`$ and the involution still preserves each up to sign. The preceding argument gives (8). In particular no such product equals a nonzero short shift $x^j$ inside the stated spacing. This allows factors arising from unrelated large fibers.

The spacing conclusion of (8) also allows the centered products $x^{-i}(1+x^i)^2$ for $1\le i\le n$, with nonzero reduction. Use their lifts $2+\beta^i+\beta^{-i}$, fixed under $\iota$. The height times $d$ is at most $d\ln4+2iH$. In (8) one may therefore replace $`2K_w`$ per factor by $`\max(2K_w,d\ln4+2nH)=O(\tau n)`$ without changing the last bound there. This permits mixing the [translated products](short-product-relations-at-one-translate-of-the-powers.md#distinct-products-and-a-test-inside-one-subgroup) with slopes given only by large fibers.

## Counting the two folded sets

For $A=P$ or $Q$, the set $x^m(A+xA)$ uses digits from $-2$ to $2$ on at most $n+1$ sites. By the [fixed digit estimate (1)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) its log count is at most $S+O(\eta S)$, allowing a factor five for the extra site. Apply the fiber bound with $j=1$, for which $n e^{-D}=o(\eta S)$, to get

~~~math
                      2\ln|A|\le S+O(\eta S).
~~~

For the lower bounds we prove $`\ln|P+Q|\ge S-O(\eta S)`$. Pair the sites $m+i,m-i$ for $1\le i\le m$ in the original $n$-site coefficient space. On each pair use the matrix

~~~math
                    T_i=\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
~~~

Leave the other sites unchanged, and denote this transformation by $T$. Reading $`T\{0,1\}^n`$ gives $x^m(P+Q)$ with at most one extra bit. We detail how the [projected mean argument (4)–(7)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#many-projected-values-near-any-admissible-mean) applies to this transformation.

Let $\pi$ project orthogonally off the single-row $`M_{u_0}`$ and let $l$ be its rank as a projection. We have $1\le l\ll S/L$, and $`\max_i\|\pi e_i\|^2\le2000s`$ by the [coordinate bound (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-low-threshold-activates-every-coordinate). For each $z$ in

~~~math
    U=\{z\in\mathrm{im}\,\pi:\ \|z\|_\infty\le1/4,\quad
                                       \|z\|_2\le e^v\sqrt l\}
~~~

choose independent bits $X$ with means $\mathbf1/2+T^{-1}z$. The means belong to $[1/4,3/4]$ because $`T_i^{-1}=T_i/2`$. The mean of $\pi TX$ is $\pi T\mathbf1/2+z$, and the expected squared deviation is at most $l/2$ since $`\|T\|\le\sqrt2`$.

Every atom of the reading of $TX$ has mass at most $`\exp(-K_{u_0}+O(\eta S))`$. To see this, put $V(t)=1-\cos t$. A bit at phase $t$ has characteristic function of modulus at most $\exp(-3V(t)/16)$. For phases $a,b$ at a pair of sites we have

~~~math
            V(2a)+V(2b)\le4(V(a+b)+V(a-b))
~~~

by $V(t+t')\le 2(V(t)+V(t'))$, and $V(2a)\le4V(a)$ at a single site. Thus the product is at most $`\exp(-(3/64)\sum_i V(2\theta_i))`$ in the original phases. Doubling permutes the characters. Apply Fourier inversion and the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/s\rfloor$ and threshold $\sqrt s$, using $`K_{\sqrt s}=K_{u_0}+O(S/L)`$ by (4). This proves the atom claim. The same bound holds for projected atoms since $`M_{u_0}`$ is saturated.

As in the [section volume estimate](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#many-projected-values-near-any-admissible-mean), $U$ has volume at least $\exp(vl-O(l\ln L))$. Its proof uses just the displayed coordinate bound and $e^{2v}=2/s$. Pack centers in $U$ with separation greater than $2\sqrt l$. By maximality the balls of radius $2\sqrt l$ cover $U$, giving at least $\exp(vl-O(l\ln L))$ centers. At each center the probability within $\sqrt l$ of the corresponding mean is at least $1/2$. These disjoint balls therefore supply at least

~~~math
                    \exp(K_{u_0}+vl-O(\eta S))
~~~

distinct projections within $2e^v\sqrt l$ of the common center $\pi T\mathbf1/2$. Those giving any one residue lie in a translate of $\pi\Lambda$, where $\Lambda$ is the original single-row kernel. Their log count is at most

~~~math
  2l+\ln\Theta_{\pi\Lambda}(e^v)
        \le K_{u_0}+(v-u_0)l-K_v+O(l)
~~~

by the [projected Gaussian estimate (6)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-cost-of-identifying-projections). Subtracting and removing the possible extra bit gives $`\ln|P+Q|\ge K_v-O(\eta S)`$. Since $`\ln|P+Q|\le\ln|P|+\ln|Q|`$, this proves (1). Combining it with the fiber estimate proves the rest of (3).

## Full palindromic coverage at larger orders

Here is a converse test with no exceptional primes. Write $`P_t`$ for $P$ with radius $t$ in place of $m$ and let $`h_{2n}`$ be the least positive log Mahler measure of an algebraic unit of degree at most $2n$. Without assuming $s$ small, for $r\ge6n$ we have

~~~math
       P_{1024b}=\mathbb F_p,\qquad
                 b=\max(8n,\lceil2\ln p/h_{2n}\rceil).              \tag{9}
~~~

Thus the sufficient radius is $O(n(\ln n/\ln\ln n)^3)$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md). This removes the extra logarithmic factor in the [earlier coverage bound](../2026-12-16/a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md) in this order range.

Apply the [binary block lemma](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) to the vectors $(x^j,x^{-j})$ for $1\le j\le1024b$, in consecutive blocks of length $b$. Each block generates the plane by two consecutive columns, and the kernels are identical by diagonal rescaling. If their joint binary sums cover the plane, adding the two coordinates proves (9). Otherwise, since $1024/4>240$, the lemma gives a rank-$`i`$ sublattice of the dual of one block kernel of determinant less than $2^{-i}$.

Use the [two-mark determinant argument](../2026-12-16/a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md#finding-a-prefix-with-short-integer-representatives) at penalty $\lambda=\ln2$. For clarity, the failing dual gives cost strictly below $2\ln p$ at width $b$, by taking its orthogonal kernel in the original lattice of determinant $p^2$. Thus the codimension remains positive at every preceding width. Indeed a full minimizing span contains all its shifts in larger minimizing spans. Each codimension is at most $`2\ln p/\lambda<2n`$. After width $2n$ they are nonincreasing by padding and shifting a nonzero minimizing span. The last consecutive equality therefore gives a width $b-D\le w'\le b$ and a primitive polynomial $G$ of degree $`1\le D<2n`$ whose fitting multiples span the minimizer there. The width bound follows by counting the strict decreases after the equality. As in that determinant argument, the log volume $V$ of these $w'-D$ shifts satisfies

~~~math
      (b-2D)\ln M(G)+D\lambda\le V+D\lambda<2\ln p .
~~~

At least one of $x,x^{-1}$ is a root of $G$ modulo $p$. Otherwise both evaluations on the cofactor coordinates are independent by the first two columns, so saturation in the block kernel would cost an additional $2\ln p$. Since $b\ge8n$, we obtain $`\ln M(G)<2\ln p/b<\ln2`$. Thus $G$ has unit leading and constant coefficients.

If a factor through a marked root is cyclotomic, its conductor is at least $r$. Put $v'=\min(w',r)\ge6n$. The first $v'-D$ shifts annihilate a list of $v'$ distinct complex roots of unity. By the [cycle determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), their log volume exceeds $(v'-D)\ln2/3$. Later shifts cannot decrease the volume since each introduces a unit leading coefficient. This makes $V+D\lambda>2\ln p$, impossible. A nontorsion factor now contradicts $`\ln M(G)<2\ln p/b\le h_{2n}`$, proving (9).

Consequently uniform exponential growth of the original binary sums is equivalent to the existence of an absolute positive integer $C$ such that, at arbitrarily large bit lengths, every input of order at least $6n$ has **even one repeated value** of

~~~math
                  (a,b')\longmapsto a+x b',\qquad a,b'\in P_{Cn}.
~~~

Under growth the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives $`\inf_n h_{2n}>0`$, so (9) gives full coverage for some fixed $C$. If growth fails, fix $C$ and take a reciprocal nontorsion unit $\alpha$ with log measure $`0<H_0<\ln2/(2C+10)`$, by the same theorem and Smyth's bound. At every large bit length it has a [degree-one reduction](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) $x$. Its order exceeds $6n$ by the norm bound on $\alpha^j-1$ for $1\le j\le6n$. A collision of distinct pairs would lift after multiplication by $x^{Cn}$ since its polynomial has degree at most $2Cn+1$ and coefficient sum in absolute value $`O_C(n)`$. Its nonzero norm would have logarithm at most $`(2Cn+1)H_0+O_\alpha(\ln n)<\ln p`$. In the lifted equality the two centered differences are fixed under $\alpha\mapsto\alpha^{-1}$. Subtraction forces both to vanish, contrary to distinctness after reduction. The test leaves open whether such a fixed $C$ exists.
