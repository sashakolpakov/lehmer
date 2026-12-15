# Which expanding conjugates are needed at a slow two-width prime

Let $`p`$ be an odd prime and $`x`$ a nonzero residue. Let $`Y_j`$ count distinct subset sums on $`1,x,\ldots,x^{j-1}`$. Put $`Q=\log p`$, $`n=\lceil\log_2p\rceil`$, $`Y=Y_n`$, $`g=(\log Y)/n`$, $`m=\lceil Q/g\rceil`$ and $`v=\log(1/g)`$. Unspecified logarithms are natural. The conclusions here apply separately on each of the following four sets of multipliers.

* $`n^{\lceil\log_2\log_2(2n)\rceil}Y_m\ge p`$.
* $`Y_m^B\ge p^{B-1}`$ for $`B=2^{\lfloor n^2/\lceil\log_2Y\rceil^2\rfloor}`$.
* With $`L=\lceil\log_2 n\rceil`$, the missing fraction at width $`m+L^2`$ is at most $`\exp(-gL^2/2)`$.
* The missing fraction at width $`\lceil(Q+2(\log2)L^2)/g\rceil`$ is at most $`2^{-L^2}`$.

Each of these tests detects witnesses to a failure of the absolute gap. The last two have integer formulations using $`p`$ and the indicated two counts. [Tests at the predicted width](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md) · [Tests at the corrected widths](near-full-prime-support-after-a-logarithmic-correction-to-the-predicted-width.md)

Along any passing sequence with $`p\to\infty`$ and $`g\to0`$ one has

~~~math
 \liminf \frac{g^{1/3}}{\log(1/g)}
       \left(\log(ng)-\frac{\pi^2}{2e\,g}\right)
       \ge \frac1{\sqrt[3]{12}}.                                       \tag{1}
~~~

In particular the leading constant in $`g\log n`$ is at least $`\pi^2/(2e)`$, three times the constant obtained by bounding one of three rows. The improvement comes from keeping the number of relations in a Gaussian sum. The signature of the algebraic source yields a larger gain. Take the monic unit polynomial $`D`$ supplied by the modular inverse at $`F=T-x`$, with collision entropy measured at width $`n`$. A marked factor means any monic irreducible factor of this particular $`D`$ whose reduction vanishes at $`x`$. There is at least one. Whenever $`g\log n\le(\log2)v`$ and $`g`$ is sufficiently small on a passing sequence, every such marked factor $`P`$ is nontorsion. Let $`r`$ be its number of conjugates strictly outside the unit circle, counting the two members of a complex pair separately. Uniformly in $`r`$,

~~~math
      g\log n+22(\log2)^2r\ \ge\ (\log2)v-O(1).                        \tag{2}
~~~

In particular, if one can choose a nontorsion marked factor with bounded $`r`$ on a passing sequence, then $`\liminf g\log n/\log(1/g)\ge\log2`$. Equivalently the sequence has $`g\ge(\log2-o(1))\log\log n/\log n`$. This includes marked Salem factors, which have $`r=1`$. If $`g\log n`$ stays bounded along a slow passing sequence, all the marked factors have at least $`[v-O(1)]/(22\log2)`$ expanding conjugates. [Modular inverse defining the polynomial](../../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself)

## Exact transfer for the marked factors

Write $`K_j(P)`$ for the number of native binary sums on $`j`$ powers of a complex root of $`P`$, $`d=\deg P`$, $`H=\log M(P)`$, and $`z=d/n`$. The inverse gives $`H=O(g)`$ and $`d=O(ng/v)`$, since the fair collision entropy $`E`$ is at most $`ng`$. We need a leading coefficient in the degree estimate at the upper edge of the range of (2).

In the inverse proof a subspace $`V_t`$ at some $`n\le t\le2n`$ consists of polynomial multiples of a generator divisible by $`D`$. Orthogonal projection off $`V_t`$ takes at most $`\exp(Ct(1+w)e^{-2w})`$ values on each modular binary fiber at width $`t`$, where $`w=(\log2)Q/(8E)\gg1/g`$. Pad the original words by zeros. Equal projections have the same native endpoint at any marked factor. Therefore

~~~math
  \log K_n(P)\le ng+n\varepsilon(g),\qquad
                  \varepsilon(g)=O(\exp(-c/g))
~~~

for an absolute $`c>0`$. This uses support sizes and applies to every factor of $`D`$ that is marked at $`x`$. Each complete group of $`d`$ consecutive powers is an integral basis of the power order. The binary sum of $`k`$ such groups has at least $`(1+k)^d`$ points by the discrete cube form of Brunn–Minkowski. In particular $`z\log(1/z)\le g+\varepsilon(g)`$. For sufficiently small $`g`$ this yields

~~~math
                  z\le\frac{g+\varepsilon(g)}{v+\log v-1}.             \tag{3}
~~~

Indeed $`z=o(1)`$ and $`y\log(1/y)`$ is increasing there. At the proposed upper bound $`y`$, the factor $`\log(1/y)=v+\log(v+\log v-1)-\log(1+\varepsilon(g)/g)`$ exceeds $`v+\log v-1`$. [Cube growth on consecutive bases](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints)

When $`g\log n\le(\log2)v`$, (3) gives $`z\log n\le(\log2)(1-\tfrac12\log(v)/v)`$ eventually. A signed width-$`n`$ word not divisible by $`P`$ has nonzero integral resultant with $`P`$, of absolute value at most $`n^d e^{(n-1)H}`$. The log of this upper bound is less than $`Q`$, since $`H=O(g)`$, $`1/n=O(g)`$ and $`Q/n=\log2+O(1/n)`$. It cannot vanish at $`x`$. Thus $`Y_n=K_n(P)`$ with identical binary partitions. The native atom bound gives $`H\le-\tfrac12\log(1-2g)=g+O(g^2)`$. For a multiplier of order at least $`n`$, the earlier reflected-resultant theorem reaches a coefficient $`2\log2`$ in $`g\le(2\log2-\eta)\log\log n/\log n`$ for its selected nontorsion source. Here (3) works at any order and treats every marked factor of the specified $`D`$. [Earlier transfer, (1)–(4)](the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#lifting-the-signed-differences) · [Native atom bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

## What a later count forces

Let $`j`$ be the tested width and $`\delta_j=Q-\log Y_j`$. In all four tests $`j\ge m`$ and $`\log j=\log n+v+O(1)`$. For the first, third and fourth tests $`\delta_j=O((\log n)^2)`$ and $`g(j-m)=O((\log n)^2)`$. For the third, $`g\ge(\log2)/n`$ implies $`Y_j/p\ge1-e^{-gL^2/2}\gg1/n`$. In the second test $`j=m`$ and $`\delta_m\le Q/B`$, with $`B\ge\tfrac12\exp((\log2)^3/(4g^2))`$.

Remain in the range $`g\log n\le(\log2)v`$. Cyclotomic factors in this range would give $`\log Y_j\le\log K_j(P)\le d\log(6j)`$ by the conjugate box bound. By (3) this is at most $`Q-cn\log(v)/v`$ for an absolute $`c>0`$, since $`zv=O(g)`$. This contradicts each upper bound on $`\delta_j`$. For the three tests with polynomial-in-$`\log n`$ error estimates use $`v\le\log(n/\log2)`$ to compare them with $`n\log(v)/v`$. For the test with exponent $`B`$, $`1/B=o(\log(v)/v)`$. Thus $`H>0`$, and Voutier's bound $`H>2/\log^3(3d)`$ implies $`d\ge\exp(c'g^{-1/3})/3`$ with $`c'>0`$. In particular

~~~math
              \frac gd\,(Q-\log Y_m)\longrightarrow0 .                \tag{4}
~~~

Indeed $`Y_j\le 2^{j-m}Y_m`$ and $`\log n=O(v/g)`$, so every fixed power of $`\log n`$ divided by $`d`$ vanishes. For the test with $`B`$, $`(g/d)Q/B\to0`$ because $`\log Q=O(v/g)=o(1/g^2)`$. [Conjugate box bound](a-two-width-support-test-for-geometric-subset-sums.md#a-support-deficit-at-the-second-width) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

At width $`m`$ the box bound, with $`m-1<Q/g`$, gives

~~~math
   \frac gd(Q-\log Y_m)\ge \frac Qd(g-H)-g\log(6m).                    \tag{5}
~~~

## The rank factor in the power-row Gaussian estimate

At a nontorsion unit $`\alpha`$ of degree $`d`$ with log measure $`H`$, choose any integer $`a\ge1`$. There is an integer $`k=ae_0`$ with $`e_0=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$, by the divisibility iteration starting at $`k=a`$. Write $`\beta=\alpha^k`$, $`b=d/e_0`$, $`J=\lfloor n/k\rfloor`$ and $`s=\log M(\beta)=aH`$. Set $`\Theta(t)=\sum_{z\in\mathbb Z}\exp(-tz^2)`$. If $`J\ge b`$, then the following holds at finite width.

~~~math
                K_n(P)\ge
       \Theta(1/a)^{e_0J}\Theta(e^{2s}/a)^{d-e_0J}.                    \tag{6}
~~~

Let $`\nu_J`$ be the fair law at $`\beta`$ on $`J`$ positions. For $`a`$ copies of the same row, denote the collision probability by $`C_J`$. The squared Fourier factor per position is $`|\cos(\pi y)|^{2a}\le e^{-\pi^2 a\|y\|^2}`$, with circle distance $`\|y\|`$. By Poisson summation the characteristic function of the integer Gaussian with masses proportional to $`e^{-z^2/a}`$ dominates this last quantity. Indeed in the dual sum at the nearest representative $`y\in[-1/2,1/2]`$, pairing translated terms with indices $`h,-h`$ gives $`\cosh(2\pi^2ahy)\ge1`$. The majorant is positive. Integrating the product of these majorants over the native dual torus therefore gives

~~~math
    C_J\le \Theta(1/a)^{-J}
       \sum_{z\in\mathbb Z^J:\ \sum_i z_i\beta^i=0}
                           e^{-\|z\|_2^2/a}
        \le \Theta(1/a)^{-J}\Theta(e^{2s}/a)^{J-b}.
~~~

For the second bound the $`J-b`$ coefficient shifts of the minimal polynomial of $`\beta`$ are an integral basis of the relations, by monic division. Each successive Gram–Schmidt length is at least $`e^s`$ because its square is a consecutive Gram determinant ratio and each ratio is at least the squared Mahler measure. Express a lattice vector in its integral basis. Sum over its first coefficient while keeping the later coefficients fixed, and continue in increasing Gram–Schmidt order. Each one-dimensional translated Gaussian is bounded by its sum at integer center, by Poisson summation. This leaves $`J-b`$ theta factors. [Scalar Gaussian comparison and the power-row decomposition](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Gram–Schmidt estimate on the relation lattice](the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#the-critical-angular-scale-for-varying-sources)

Partition the first $`kJ`$ powers into $`a`$ groups of $`e_0`$ rows, each row a scalar copy of the $`\beta`$-word. Within one group the directions are independent over $`\mathbb Q(\beta)`$, hence the collision probability for $`a`$ independent copies of the group is $`C_J^{e_0}`$. Hölder on the product of all $`a`$ groups' squared Fourier transforms bounds the original word's collision probability through width $`kJ`$ by $`C_J^{e_0}`$. Its support is at least the inverse collision probability, giving (6). For example at the golden ratio, $`n=12`$, $`a=2`$, one has $`e_0=1`$, $`J=6`$, $`s=2\log((1+\sqrt5)/2)`$ and the right side is approximately $`192.84`$. Exact enumeration of the distinct sums gives $`609`$.

For (1), restrict to any subsequence on which its displayed expression is bounded above. Then $`g\log n\le\sigma+o(1)`$ for $`\sigma=\pi^2/(2e)`$. All previous estimates, including (4) and (5), apply. Set $`a=\lfloor1/(2g)\rfloor`$. Estimate (3) gives $`n\ge ad`$, as needed for $`J\ge b`$. Since $`H\le g+O(g^2)`$, we have $`s=aH\le1/2+O(g)`$ and $`\pi^2a e^{-2s}\ge\sigma/g-O(1)`$. The Jacobi identity $`\Theta(t)=\sqrt{\pi/t}\,\Theta(\pi^2/t)`$ gives the two inequalities

~~~math
  \log\frac{\Theta(1/a)}{\Theta(e^{2s}/a)}
          \ge s-C\exp(-\sigma/g),\qquad
  \log\Theta(e^{2s}/a)\ge \tfrac12\log(\pi a)-s\ge v/2-O(1).
~~~

The rounding loss $`(n-kJ)H\le kH\le ds=O(d)`$, and $`e_0 J\le n/a=O(ng)`$. Formula (6) at the exactly transferred width now gives

~~~math
                    ng\ge nH+(d/2)v-O(d)-Cng e^{-\sigma/g}.             \tag{7}
~~~

Insert this into (5). The left side tends to zero by (4), $`Q/n\to\log2`$, and $`g\log(6m)\le\sigma+o(1)`$. Hence $`(ng/d)\exp(-\sigma/g)\gg v`$. Equivalently,

~~~math
                   \log(ng)\ge \sigma/g+\log d+\log v-O(1).
~~~

Louboutin's asymptotic estimate implies $`g^{1/3}\log d\ge(12^{-1/3}-o(1))v`$. Indeed $`g^{1/3}\log d\ge((9/4)^{1/3}-o(1))\log\log d`$, and Voutier's estimate gives $`\log\log d\ge v/3-O(1)`$. This proves (1). [Louboutin's estimate in Voutier, introduction](https://arxiv.org/pdf/1211.3110#page=2)

## Counting expanding conjugates

For an integer $`u\ge1`$ with $`ud\le n`$ and $`uH\le2^{-22r}`$ the power-row argument gives

~~~math
                   ng\ge nH+d\log(u+1)-(1+\log2)d .                     \tag{8}
~~~

In detail, take $`k=ue_0`$ with $`e_0=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$, set $`b=\lfloor n/k\rfloor`$ and $`\beta=\alpha^k`$. The powered source has log measure $`uH`$ and at most $`r`$ expanding conjugates. Positive volume of its binary attractor on the expanding space gives $`K_b(\beta)\ge e^{buH}`$. The finite sum of the $`u`$ groups has at least $`K_b(\beta)^{e_0}((u+1)/2)^d`$ points. The discarded incomplete period costs at most $`kH\le duH\le d`$, giving (8). [Positive volume and the explicit threshold](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#a-quantitative-threshold-for-a-growing-number-of-expanding-conjugates)

If $`H>2^{-22r}`$, then $`22r\log2>\log(1/H)\ge v-O(g)`$ and (2) follows. Otherwise take $`u=\lfloor\min(n/d,2^{-22r}/H)\rfloor`$. By (3), $`n/d\ge1/g`$ eventually, so $`\log(u+1)\ge v-22r\log 2-O(g)`$. Insert (8) into (5) and apply (4). One has $`g\log(6m)=g\log n+o(1)`$. Replacing $`Q/n`$ by $`\log2`$ in a nonnegative quantity bounded by $`v`$ incurs $`O(v/n)=o(1)`$. If $`v-22r\log2\le0`$, the conclusion already holds. These estimates prove (2). For bounded $`r`$ the complementary range $`g\log n>(\log2)v`$ already satisfies the claimed lower limit. Neither (1) nor (2) supplies a positive absolute lower bound on the unrestricted $`g`$.
