# The square root threshold for all short two-term denominators

Take all reciprocals of $1+x^j$ up to a common cutoff. At what cutoff do the corresponding dilates of the ordinary binary sums cover the prime cycle? We obtain a sharp transition on the square root scale. It holds for bounded doubling at small rate and also in a growing degree range. A simultaneous approximation problem for characters has the same transition. Both results allow arbitrary omissions from the list of denominators, with a totient weight that counts a shared factor just once.

## The threshold

Let $p$ be an $n$-bit prime, $b=\ln p$, and $x$ a multiplier of order at least $n$. Put

~~~math
 A=\sum_{\ell=0}^{n-1}\{0,x^\ell\},\qquad S=\ln|A|,\qquad
 A_J=A+\sum_{j\in J}(1+x^j)^{-1}A .
~~~

Use positive indices $`j<n/2`$, so all denominators are nonzero. Suppose along a sequence with $n\to\infty$ that $x$ is the reduction of a nontorsion algebraic unit $\theta$ of degree $d$, with $H=\ln M(\theta)$ its log Mahler measure, and

~~~math
             0\lt H\le 1/400,\qquad d=o(\sqrt{nH}),\qquad
             \text{either }d=O(1)\text{ or } H=o(1).                  \tag{1}
~~~

These assumptions apply in particular to **every** input with $S\le n/400$ and $`\ln(|A+A|/|A|)\le K`$ for any fixed $K$, at sufficiently large $n$ depending on $K$, by the [finite list of lifts](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts). They also apply when $S=o(n)$ and

~~~math
       \ln(|A+A|/|A|)=o\left(\frac{\sqrt n\,(\ln\ln n)^{3/2}}
                                               {(\ln n)^{3/2}}\right),
~~~

by the [ordinary lift](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle) and [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The [all-prime bound (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the same degree estimate give $S\gg n(\ln\ln n/\ln n)^3$ before the lift. Thus the log doubling times $\ln(8n)$ is $o(S)$ as required there. In both ranges the degree bound and positivity at bounded degree give $nH\gg n(\ln\ln n/\ln n)^3$. This last estimate also holds directly under (1), since $d\le n$ eventually.

Write $`[m]=\{1,\ldots,m\}`$. The least $m$ with $`A_{[m]}=\mathbb F_p`$ exists eventually and satisfies

~~~math
    \boxed{\displaystyle
       m=(\pi/2+o(1))\sqrt{\frac{b-S}{H}}
         =(\pi/2+o(1))\sqrt{n\left(\frac bS-1\right)} .}              \tag{2}
~~~

One gets the same asymptotic using only $`m/3<j\le m`$. The second expression uses only the original support size. For comparison, the [near-minimal row count](near-minimal-coverage-by-two-term-reciprocals-with-growing-doubling.md#the-statement-at-one-prime) can use far fewer rows by going out to much larger exponents.

For a more general statement, fix $C>0$, take $m=\lfloor C\sqrt{n/H}\rfloor$ and $J\subseteq[m]$. Put

~~~math
 \mathcal D(J)=\{s\ge1:\ j/s\text{ is an odd positive integer for some }j\in J\},
 \qquad L(J)=\sum_{s\in\mathcal D(J)}\varphi(2s),\qquad
             G(J)=b-nH-HL(J).
~~~

For every fixed $\epsilon>0$, uniformly in the subfamily, eventually

~~~math
 \boxed{\begin{aligned}
   \ln|A_J|&= b-G(J)_++o(n),
   \\ G(J)\le-\epsilon n
      &\ \Longrightarrow\ A_J=\mathbb F_p .
 \end{aligned}}                                                       \tag{3}
~~~

Define the least simultaneous error, writing $`\|t\|`$ for distance to the nearest integer and $`y_*=1`$, $`y_j=(1+x^j)^{-1}`$, by

~~~math
  \rho(J)=\min_{\xi\in\mathbb F_p^\times}
        \max_{\substack{j\in J\cup\{*\}\\0\le\ell\lt n}}
                   \|\xi y_j x^\ell/p\| .
~~~

For $`0<\eta\le n^{-4}`$ let $`B_J(\eta)`$ consist of all frequencies, including zero, satisfying the simultaneous error bound $\eta$. Then uniformly

~~~math
          \boxed{\begin{aligned}
           d\ln(1/\rho(J))&=G(J)_++o(n),
           \\ \ln|B_J(\eta)|&=(G(J)+d\ln\eta)_++o(n).
          \end{aligned}}                                               \tag{4}
~~~

In fact when $G(J)\le-\epsilon n$ the error exceeds $n^{-4}$, and when $G(J)\ge\epsilon n$ it is exponentially small in $n/d$. Thus the first cutoff $m$ with $\rho([m])>n^{-4}$ also satisfies (2).

## A polynomial identity for the common denominator

Write $`u_j(X)=1+X^j`$ and

~~~math
         V_J(X)=\prod_{s\in\mathcal D(J)}\Phi_{2s}(X),
                    \qquad h=\lfloor\log_2 m\rfloor.
~~~

This is the monic least common multiple of the $`u_j`$ for $j\in J$, of degree $L(J)$. In the polynomial ring over the integers,

~~~math
      2^h\ \in\ \left(V_J,\ V_J/u_j\ (j\in J)\right).                \tag{5}
~~~

First group indices by $`t=\mathop{\mathrm{ord}}_2 j`$ and let $`V_t`$ temporarily denote the least common multiple in that group. For each nonempty group the polynomials $`V_t/u_j`$ generate the unit ideal. They have no common zero in characteristic zero. In residue characteristic $\ell$, the order of a root of $`\Phi_a`$ is the part of $a$ prime to $\ell$, by the [cyclotomic reduction formula](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-consecutive-interval-of-denominators). Thus at any common candidate root the indices $a$ of the vanishing factors are ordered by divisibility. They have the same 2-adic valuation $t+1$. A member $`u_j`$ containing the largest of them contains every smaller one in that chain, since each ratio is odd. Hence $`V_t/u_j`$ does not vanish there. This suffices over the integers since a nonzero integer belongs to the ideal by rational Bézout, and any maximal ideal containing that integer has positive residue characteristic.

The different $`V_t`$ share no cyclotomic factor. Put $`W=\prod_{a<t}V_a`$ and take an odd common multiple $D$ of all the odd parts of the indices $j$. Then $`V_t`$ divides $1+X^{2^tD}$ and $W$ divides $1-X^{2^tD}$. Thus $`2\in(W,V_t)`$. Equivalently $`2/(WV_t)`$ is an integral polynomial combination of $1/W$ and $`1/V_t`$. Combining nonempty groups in increasing order uses at most $h$ such steps. The one-group identity gives $`1/V_t`$ as a polynomial combination of $`1/u_j`$ in that group. Multiplying through by $`V_J`$ proves (5), which is immediate for the empty list.

In fact for nonempty $J$ with $g$ occupied groups the ideal in (5) intersects $\mathbb Z$ in $2^{g-1}\mathbb Z$. The proof used just $g-1$ combining steps. Conversely $`V_t(1)=2`$ for each occupied group since $1+X^{2^t}$ divides $`V_t`$ and $`V_t`$ divides $1+X^{2^tD}$. Thus $`V_J(1)=2^g`$ and every $`(V_J/u_j)(1)=2^{g-1}`$. Evaluation at one proves necessity.

## The norm uniformly over all subfamilies

Write $N$ for the field norm from $\mathbb Q(\theta)$ and $`V=V_J(\theta)`$. We prove

~~~math
       \sum_{s\le m}
         \left|\ln|N\Phi_{2s}(\theta)|-H\varphi(2s)\right|=o(n),
              \qquad \ln|NV|=HL(J)+o(n).                              \tag{6}
~~~

Here $`m^2H\asymp_C n`$ and $d=o(mH)$. First let $`a_j=\ln|Nu_j(\theta)|`$. Then

~~~math
                       \sum_{j\le m}|a_j-jH|=o(m^2 H).                \tag{7}
~~~

Indeed $`0\le a_j\le jH+d\ln2`$. Reflect each conjugate outside the disk by taking its reciprocal, and call the resulting list $w$. Thus $`jH+d\ln2-a_j`$ is the sum of the nonnegative losses $`\ln(2/|1+w^j|)`$. Partition $[m]$ into intervals of length at most $l=\lceil\sqrt{dm}\rceil$, using at most $\lceil m/l\rceil$ intervals. In each interval omit for each $w$ one index $`j_0`$ of largest loss. Its loss is at most $mH+d\ln2$. For each other $j$ with $`r=|j-j_0|`$,

~~~math
                  |1-w^r|\le |1+w^j|+|1+w^{j_0}|\le2|1+w^j| .
~~~

Each distance occurs at most twice for that $w$, and

~~~math
       \sum_w\ln(4/|1-w^r|)=d\ln4+rH-\ln|N(1-\theta^r)|
                              \le d\ln4+rH .
~~~

Thus the total loss is $O((m/l+1)(d(mH+d)+ld+l^2H))=o(m^2H)$. This gives (7).

To pass to the individual factors put $`c_s=\ln|N\Phi_{2s}(\theta)|\ge0`$ and $`c_s^0=H\varphi(2s)`$. Both arrays satisfy the same summation rule

~~~math
                 a_j=\sum_{s:\ j/s\ {\rm odd\ integer}} c_s,
             \qquad jH=\sum_{s:\ j/s\ {\rm odd\ integer}} c_s^0 .
~~~

For a fixed integer $D\ge2$ let $P$ be the product of the odd primes up to $D$. Define

~~~math
   \widehat c_s=\sum_{r\mid\gcd(P,s)}\mu(r)a_{s/r}
              =\sum_{\substack{v\mid s,\ v\ {\rm odd}\\(v,P)=1}}c_{s/v}
~~~

and define $`\widehat c_s^0`$ in the same way using $jH$. For fixed $D$ the sum of $`|\widehat c_s-\widehat c_s^0|`$ through $m$ is $`o_D(m^2H)`$ by (7). All extra terms are nonnegative and have $v>D$, so

~~~math
      \sum_{s\le m}(\widehat c_s-c_s)
          \le\sum_{u\le m/D}(m/u)c_u
          \ll D\sum_{j\le m/D}a_j
          \ll m^2H/D+md .
~~~

For the middle inequality each $u\le m/D$ occurs at least $m/(3Du)$ times through its odd multiples. The same bounds hold for $c^0$. Let $D$ tend to infinity after the width limit to prove (6). This truncated inversion avoids a logarithmic loss in the degree range.

For the full segment, $\mathcal D([r])=[r]$, also obtained from $`r/3<j\le r`$ by multiplying any smaller $s$ repeatedly by three. The degree rule just used gives

~~~math
      \sum_{s\le r}\varphi(2s)
          =\sum_{\substack{a\le r\\a\ {\rm odd}}}\mu(a)
                       \sum_{v\le r/a}v
          =\frac{4}{\pi^2}r^2+O(r\ln(2r)),                            \tag{8}
~~~

since $`\sum_{a\ {\rm odd}}\mu(a)/a^2=8/\pi^2`$ by the Euler product.

## The upper estimate for the sumset and the first character

Put $O=\mathbb Z[\theta]$, $`\Lambda=O+\sum_{j\in J} u_j(\theta)^{-1} O`$. Equation (5) gives

~~~math
       V^{-1}2^hO\subseteq\Lambda\subseteq V^{-1}O,\qquad
                       \ln[\Lambda:O]=HL(J)+o(n).                     \tag{9}
~~~

Indeed $dh\ln2=O(d\ln n)=o(n)$. Reduction is defined on $\Lambda$ since all the denominators reduce to nonzero values, and it is surjective since $1\in O$.

For each embedding $\sigma$ put
$`R_\sigma=\max(1,|\sigma\theta|)^n`$ and
$`Q_\sigma=\max(\{1\}\cup\{|1+(\sigma\theta)^j|^{-1}:j\in J\})`$. Then

~~~math
            \sum_\sigma\ln Q_\sigma\le d(d\ln 2+mH)=o(n).             \tag{10}
~~~

For each factor the product over the other embeddings is at most $2^d e^{mH}$ and the total absolute norm is at least one. All sums over embeddings count a complex pair twice.

Lift the sumset, then multiply through by $V$. The resulting algebraic integers have embedding bounds $`n(m+1)|\sigma V|R_\sigma Q_\sigma`$. By [norm packing (4)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) their log count is at most the log product of these radii plus $O(d)$, since the product exceeds one. This proves the upper estimate in (3). The same estimate for the base gives $S\le nH+O(d\ln n)$. All equalities of the base sums lift, since a nonzero difference would have log absolute norm at most $`nH+d\ln n<b`$ and be divisible at the reduction prime. The [volume estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) therefore gives $S\ge nH$, so $S\sim nH$.

Let $`P_0`$ denote the reduction kernel in $\Lambda$. In the real embedding space with one plane per complex place, use the Euclidean dual lattice $`P_0^*`$. Its log covolume is

~~~math
                   -b-\ln\mathop{\mathrm{covol}}(O)+\ln[\Lambda:O].
~~~

Here $`\ln\mathop{\mathrm{covol}}(O)=O(d\ln(2d))`$ by the Vandermonde determinant, its square being a nonzero integer in absolute value before the factor $2^{-1}$ per complex pair in the volume. More explicitly Hadamard bounds the log of the absolute Vandermonde by $(d/2)\ln d+(d-1)H$.

For $`\eta<1/2`$ use intervals and disks of radii $`\eta/(dR_\sigma Q_\sigma)`$ to form a symmetric convex body. Its log volume is $d\ln\eta-nH+o(n)$ by (10). If $G(J)\ge\epsilon n$, Minkowski's convex body theorem therefore gives a nonzero $`\xi'\in P_0^*`$ in this body with

~~~math
                   d\ln(1/\eta)=G(J)-o(n).
~~~

Choose the subtracted quantity positive and large enough to dominate the absolute errors in (9)–(10), the covolume and volume estimates and $d\ln2$. The functional $z\mapsto\langle \xi',z\rangle$ modulo one on $\Lambda$ descends to a character of $`\mathbb F_p`$. Its absolute pairing with every lifted generator is at most $\eta$ by the radii. The character cannot be trivial, since then these pairings vanish, including those on the first $d$ base powers which span the real space. This proves the lower estimate on $d\ln(1/\rho(J))$ in (4) whenever $G(J)\ge\epsilon n$.

Moreover, for every $`0<\eta\le n^{-4}`$ some translate of half this body contains at least its own volume divided by $`\mathop{\mathrm{covol}}(P_0^*)`$ lattice points, by averaging over a fundamental cell. Subtracting one such point puts all the differences in the original body. Their characters are distinct by the same spanning argument, since their pairwise differences also lie in the body. This gives $`\ln|B_J(\eta)|\ge G(J)+d\ln\eta-o(n)`$ and zero frequency gives the other lower bound.

## An integral test for short phases

We use the [short relation construction (11)](near-minimal-coverage-by-two-term-reciprocals-with-growing-doubling.md#a-short-relation-and-a-short-character) directly at $\theta$. Let $P$ now be the monic minimal polynomial of $\theta$ and take

~~~math
                      v=\lceil 10d\ln(8n)/H\rceil=o(n).
~~~

In the lattice of integer multiples of $P$ of degree below $v$ minimize $`\ln\det \Gamma-\mathop{\mathrm{rank}}(\Gamma)\ln\sqrt3`$ over sublattices $\Gamma$. Determinants denote Euclidean covolumes in the span. Each rank-$`r`$ orthogonal quotient of a minimizer by a primitive sublattice has determinant at most $(\sqrt3)^r$, by comparing with the kernel. There exists in $\Gamma$ a polynomial

~~~math
       B=PG,\quad G\in\mathbb Z[X],\qquad
       P\nmid G,\quad \|B\|_2\le\sqrt3\,v .                            \tag{11}
~~~

For clarity the [shift determinant bound](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) gives
$`\ln\det \Gamma+(v-\mathop{\mathrm{rank}}\Gamma)\ln\sqrt3\le vH+(d/2)\ln v+d\ln\sqrt3`$. This is strictly below $2vH$. If all members were divisible by $P^2$, integer elimination into rows of distinct leading degrees and then Gram–Schmidt in increasing degree would give $`\ln\det \Gamma\ge2H\mathop{\mathrm{rank}}\Gamma`$ by Jensen and Parseval. Each orthogonalized row retains its nonzero integral leading coefficient and the factor $P^2$. Since $`2H<\ln\sqrt3`$ this is impossible. The short basis argument in the linked construction gives a basis of lengths at most $`\sqrt3\,v`$ from the quotient bounds. Thus a basis member gives (11).

Let $w$ be a row length with $w\ge v+m$. Consider real arrays $`\mu_{j,\ell}`$, $`j\in J\cup\{*\}`$, $`0\le\ell<w`$, satisfying the three conditions below.

* For some nonzero $\xi\bmod p$ we have $`p\mu_{j,\ell}\in\mathbb Z`$ and $`p\mu_{j,\ell}\equiv\xi y_j x^\ell\bmod p`$.
* All shifts of $B$ starting at $0,\ldots,w-v$ pair to zero with each row.
* For $j\in J$ and $`0\le\ell<w-j`$ we have $`\mu_{*,\ell}=\mu_{j,\ell}+\mu_{j,\ell+j}`$.

Writing $`U=\max|\mu_{j,\ell}|`$, these conditions imply

~~~math
           (w-v)H+\ln|NV|+d\ln(1/U)
                                \le b+O(d\ln n).                      \tag{12}
~~~

Indeed put $`B(X)/(X-\theta)=\sum_{r=0}^{v-2} c_rX^r`$ and

~~~math
       Z_j(l)=\sum_{r=0}^{v-2} c_r p\mu_{j,l+r}\in O
                        \qquad (0\le l\le w-v).
~~~

The second condition gives $`Z_j(l)=\theta^l Z_j(0)`$ by subtraction at successive indices. The third gives $`Z_*(0)=u_j(\theta) Z_j(0)`$, so $V$ divides $`2^h Z_*(0)`$ in $O$ by (5). Each $`\sigma c_r`$ has absolute value at most $`v\|B\|_\infty`$ by synthetic division from the leading end if $`|\sigma\theta|\le1`$ and the constant end otherwise. Applying this at $l=0,w-v$ gives

~~~math
        |\sigma Z_*(0)|\le p U n^{O(1)}
                          \max(1,|\sigma\theta|)^{-(w-v)} .
~~~

The discriminant of $P$ and the absolute norm of $B'(\theta)$ are nonzero and smaller than $p$ in absolute value. For the discriminant use Hadamard as above, and for the derivative its log absolute norm is at most $vH+O(d\ln n)=o(n)$ by (11). Thus over $`\overline{\mathbb F}_p`$ the algebra $O/pO$ after scalar extension splits into coordinates at the distinct roots of $P$ modulo $p$. In a coordinate $x'\ne x$, $`Z_*(0)`$ reduces to $\xi B(x)/(x-x')=0$. At $x$ it reduces to $\xi B'(x)\ne0$. Hence multiplication by $`Z_*(0)`$ has rank one modulo $p$, so its nonzero integer determinant is divisible by $p^{d-1}$. Also $p\nmid NV$, since each $`|Nu_j(\theta)|\le 2^d e^{mH}<p`$ and $V$ divides their product. We obtain

~~~math
       (d-1)b+\ln|NV|-dh\ln 2
           \le\ln|N Z_*(0)|\le db+d\ln U+O(d\ln n)-(w-v)H.
~~~

This proves (12).

For (4), if $\rho(J)\le n^{-4}$, take $w=n$ and the centered phases realizing the minimum. All required equalities hold modulo one, and their lifts are exact since $`\|B\|_1\le\sqrt3\,v^{3/2}`$ and $`3n^{-4}<1`$. Thus (12) and (6) give $d\ln(1/\rho(J))\le G(J)+o(n)$. This is impossible for $G(J)\le-\epsilon n$. If $\rho(J)>n^{-4}$ the left side is already $o(n)$. Together with the character construction for every fixed $\epsilon>0$, this proves the first line of (4) uniformly.

For the second line, map each frequency in $`B_J(\eta)`$ to $`Z_*(0)`$ using its centered phases, mapping zero to zero. The difference between the arrays from two distinct frequencies still satisfies the three conditions, with a nonzero difference frequency. Thus the points are distinct, and the absolute norm of each nonzero difference is at least $`p^{d-1}|NV|2^{-dh}`$. Their embedding bounds are $`p\eta n^{O(1)}\max(1,|\sigma\theta|)^{-(n-v)}`$. Scaling by these radii and packing as above gives

~~~math
        \ln|B_J(\eta)|
         \le\big(b+d\ln\eta-(n-v)H-\ln|NV|\big)_++O(d\ln n).
~~~

This proves (4) by (6).

## Exact coverage at a negative margin

First suppose $H=o(1)$. Divide the positions in every row into $1024$ consecutive blocks of width $w=\lfloor n/1024\rfloor$, discarding the final unused positions. Use the same block of positions in all rows at once. The blocks so obtained have identical integer kernels $\mathcal L$ since all their generators differ by a common power of $x$ from the first block.

If coverage fails, by the [binary block lemma (3)](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) there is a rank-$`r`$ sublattice of $`\mathcal L^*`$ with determinant strictly below $3^{-r/2}$, since $1024/3>240$. We explain why this supplies the three conditions of (12), using the [quotient pairing argument](near-minimal-coverage-by-two-term-reciprocals-with-growing-doubling.md#a-short-relation-and-a-short-character).

Take a least-rank minimizer $Z$ of $`\ln\det Z+\mathop{\mathrm{rank}}(Z)\ln\sqrt3`$ in the dual. Its determinant is less than one, and all positive rank-$`r`$ orthogonal quotients by primitive sublattices have determinant strictly below $3^{-r/2}$ by comparison with the kernel. Its short basis has lengths $n^{O(1)}$, since its rank is at most $(m+1)w$. Some member $\mu$ is nonintegral. As $\mathcal L$ is the kernel of a surjective linear form modulo $p$, its dual is generated by the integer lattice and the coefficient vector divided by $p$. This gives the first condition of (12).

The lattice $Z$ annihilates any sublattice of $\mathcal L$ with the quotient bounds $(\sqrt3)^r$. Otherwise quotient both by their pairing kernels. The resulting positive rank square pairing has nonzero integral determinant, whose modulus is strictly below one by the product of the quotient volumes. Insert the minimizing lattice from (11) at all positions that fit to obtain the second condition. The third condition comes from relations with three coefficients of magnitude one, of Euclidean length $\sqrt3$. Since $v+m=o(n)$, (12) applies. In particular $`\ln|NV|\le b+o(n)`$ because $U\le n^{O(1)}$. This contradicts $G(J)\le-\epsilon n$ by (6) and $nH=o(n)$.

It remains to cover the bounded degree case. There are only finitely many units under consideration by the coefficient bounds, so fix one. Use normalized coordinates $`T_n`$ dividing by $`1,n,|\sigma\theta|^n`$ at contracting, neutral and expanding embeddings respectively, with maximum norm across the real lines and complex planes. By the [fixed-unit box (4)](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts) the lifted binary row contains a translate of all $z\in O$ with $`\|T_n z\|\le c_\theta`$ for some $`c_\theta>0`$.

By (9) the lattice $`T_n P_0`$ has log covolume at most $G(J)+o(n)\le-\epsilon n/2$. Hence every residue has a representative $z\in\Lambda$ with $`\|T_n z\|\le c_\theta/2`$. Indeed Minkowski supplies a nonzero point of this lattice of norm $`O_\theta(e^{-\epsilon n/(2d)})`$. Its first $d$ multiples by powers of $\theta$ are a real basis of the embedding space, still in the lattice and with norms tending to zero. Round in this basis.

Write $`z=a+\sum_{j\in J} b_j/u_j(\theta)`$ with $`a,b_j\in O`$. Move each fraction modulo $O$ into a fixed bounded fundamental cell of $O$ multiplied by $\theta^{\lfloor n/2\rfloor}$, compensating in $a$. This is again a fundamental cell since $\theta$ is a unit in $O$. Both the adjusted fractions and their adjusted numerators have normalized norms $`O_\theta(1/n)`$. Indeed neutral factors $`u_j(\theta)`$ have modulus at most two there, and at the other embeddings the distance of the middle index from both endpoints exceeds $n/3$ even after shifting by $j\le m=o(n)$. There are $o(n)$ fractions, so the adjusted $a$ and all numerators lie in the central box. Applying the same binary translation in each row covers every residue after one overall translation, proving (3).

## Completing an arbitrary subfamily

We obtain the lower cardinality bound in (3) by adding larger indices with little overlap in their cyclotomic factors. Fix $`0<\epsilon<1`$ and suppose $G(J)>-\epsilon n$, the other case being settled. Take $D$ a sufficiently large fixed integer in terms of $C$. Among $`Dm<j\le 2Dm`$ there are at least $Dm/8$ indices with

~~~math
         \varphi(2j)\ge Dm/2,\qquad
         \sum_{\substack{s\le m\\s\mid j}}\varphi(2s)\le64m .
~~~

Indeed by (8) the totients sum to $(12/\pi^2+o(1))D^2m^2$, and each is at most $2Dm$. Thus at least $Dm/4$ indices pass the first test for large $n$. For the second the total over the interval is at most $`\sum_{s\le m}2s(2Dm/s)=4Dm^2`$.

Adjoin such indices one by one, forming a list $I$, until $G(J\cup I)\le-\epsilon n$. Each step adds at least $Dm/2$ to $L(J\cup I)$ since $j$ itself is new, as no other index in this interval is an odd multiple of $j$. Each adds at most $2Dm$ by the degree rule. The available increase in $HL$ therefore exceeds $b+\epsilon n$ for large enough $D$, and at the stopping point $`|I|=O_C(m/D)`$. The shared factors cost at most $`64m|I|`$ in degree, so

~~~math
       HL(I)\le G(J)+\epsilon n+2DmH+O_C(n/D).
~~~

Apply the exact coverage assertion already proved to $J\cup I$, using a larger fixed cutoff constant. Ruzsa's triangle inequality gives

~~~math
                     p|A|\le |A_J+A|\,|A_I| .
~~~

Indeed $`A_J`$ plus the extra rows covers the field, and negatives of the rows are their translates. A maximal disjoint collection of translates of $A$ from the presentation of $`A_J`$ has at most $`|A_J|/|A|`$ members. Enlarging each such translate to a translate of $A-A+A$ covers $`A_J+A`$. The base packing bound with radii tripled gives $`\ln|A-A+A|\le S+O(d\ln n)`$, so $`\ln|A_J+A|\le\ln|A_J|+o(n)`$. Apply the upper estimate to $`A_I`$ to obtain

~~~math
            \ln|A_J|\ge b-G(J)-\epsilon n-O_C(n/D)-o_{C,D}(n).
~~~

Let $D$ grow and $\epsilon$ decrease after the width limit. This completes (3).

Finally (8) gives $G([r])=b-nH-(4/\pi^2)Hr^2+o(n)$ for $r\le m$, and likewise for $`r/3<j\le r`$. Take $C$ large enough to contain both sides of the proposed transition. At any fixed relative distance below or above the threshold the margin has order $n$, since $b-nH\asymp n$. This proves (2) and its character analogue.

## A question involving short denominators only

At each fixed $K$ restrict to the inputs with $S\le n/400$ and $`\ln(|A+A|/|A|)\le K`$. The starting width may depend on $K$. Is there an absolute $C$ such that $`A_{[\lfloor C\sqrt n\rfloor]}=\mathbb F_p`$ throughout these inputs at all sufficiently large widths? One may equivalently ask for $\rho([\lfloor C\sqrt n\rfloor])>n^{-4}$, allowing a change of the absolute constant.

Indeed under a uniform positive log measure gap, (2) supplies such a constant in both questions. Conversely every fixed nontorsion unit of log measure below $1/400$ supplies inputs for some fixed $K$ at arbitrarily large widths by the [fixed-source reduction](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#the-obstruction-in-purely-finite-terms). Either proposed constant would therefore force $H\ge(\ln2)/(1+4C^2/\pi^2)$ on all these units. By the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) this gives uniform exponential growth of ordinary binary sums. The existence of the common constant remains open.
