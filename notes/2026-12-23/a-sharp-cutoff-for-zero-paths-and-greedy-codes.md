# A sharp cutoff for the number of zero paths and the size of a greedy code

## The two counts separately

At an $n^3$-bit prime take a multiplier $x$ of order at least $n^3$. Minimize the number of distinct subset sums on the first $n$ powers over all such pairs. At **any** winner use

~~~math
    A_v=\sum_{i=0}^{v-1}\{0,x^i\},\quad S_v=\ln |A_v|,\quad
    A=A_n,\quad S=S_n,\quad s=r(n)=S/n,\quad \ell=\ln(1/s).
~~~

Write $r(v)$ for the analogous minimum rate at each other length, with its own primes. Put $`C_v=A_v-A_v`$ and use the overlap **including zero** and the gapped overlap

~~~math
       D=x^{-n}C_n\cap C_n,\qquad b=\ln |D|,\qquad
       J_h=x^{-n-h}C_n\cap C_n .
~~~

Let $`K_h`$ count the translates of $x^{-n}A+x^h A$ by elements of $`A_h`$ kept greedily in any order, skipping each translate meeting an earlier retained one. Thus $`J_h`$ gives the [zero paths in the graph for this code](a-greedy-code-and-the-zero-paths-at-one-cut.md#the-packing-and-the-two-state-counts). A bound on the ratio alone allows both counts to be exponentially large at the crossing. We bound each count.

**Theorem.** For some absolute $c>0$, assume $n$ sufficiently large, $s$ sufficiently small and

~~~math
                        r(8n)>(1-c)s .                                 \tag{1}
~~~

Put $\lambda=(S-b)/n$, which is positive in this range. Uniformly for $0\le h\le n$,

~~~math
  \boxed{\begin{aligned}
      \ln |J_h|&=(b-h\lambda)_+ + O(b/\ell),
      \\ \ln K_h&=(h\lambda-b)_+ + O(b/\ell).
  \end{aligned}}                                                       \tag{2}
~~~

Here $`u_+=\max(u,0)`$. In particular **both** counts are $\exp(o(b))$ at the crossing $h=\lfloor b/\lambda\rfloor$ as $s\to0$. Beyond any fixed relative margin above the crossing we have $`\ln|J_h|\ll s^\eta b`$ for an absolute $\eta>0$. This does not assert that $`J_h`$ consists of zero alone.

At dyadic lengths $n=2^i$, (1) can fail at only $O(\ln(2j))$ indices $i\le j$ on a small-rate tail, by summing $\ln(r(n)/r(8n))$ as in the [one-length test (7)](a-greedy-code-and-the-zero-paths-at-one-cut.md#a-test-with-only-one-inserted-length). No assumption about a limiting speed of decay is needed. This extends a [profile at the leading constant](the-first-injective-shift-of-ordinary-subset-sum-differences.md#a-threshold-in-one-prime-cycle) to the present minimizing inputs. We also give a formula for [an arbitrary list of delays](#an-arbitrary-list-of-delays).

## Two separated copies of the ordinary word

We first prove an estimate **without** (1). Use the algebraic lift with minimal polynomial $P$ of the [ordinary winner](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), and write $`F_v`$ for the polynomial gcd of the [weighted optimizer](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) at width $v$ and price $u=\ln\sqrt2$. Write $`H_B`$ for the log Mahler measure of $B$. Put $`Z=2S-S_{2n}`$. We claim, for every integer $n\le q\le 2n$,

~~~math
 \boxed{\displaystyle
       \ln |A+x^q A|\ge
         \min\{2S,\ S+q H_{F_{4n}}\}-O(s^\eta Z).}                    \tag{3}
~~~

The only use of $4n$ here is to choose one divisor for all the separations. In fact the proof uses the larger height $`H_{F_{q+m}}`$ when $q\ge m$, with $n\le m\le n+2k$ as below.

Work in the algebraic kernel throughout the proof. Binary partitions through $4n$ transfer by the [norm test](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), so the left side is the log count for $f(\alpha)+\alpha^q g(\alpha)$ at a root $\alpha$ of $P$, with independent binary polynomials of length $n$. Write $M$ for the ordinary optimizer at width $n$, $k$ for its codimension, $G$ for its gcd, and $`X=S-nH_G`$. We have $`0<X\ll Z`$, $k\ll s^\rho Z$ and $`\ln(|5A|/|A|)\ll s^\rho Z`$ by the [ordinary estimates (5)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). Take $\eta>0$ sufficiently small throughout.

### The cost of the pair kernel

At each width $v\ge n$ fix the **same** $q$. Let $`R_v`$ minimize the weighted cost in the pair kernel at this separation, with greatest rank in ties. Write

~~~math
      C(v,q)=\mathcal H_{2v}(R_v)+u(2v-\mathop{\mathrm{rank}}R_v).
~~~

We have

~~~math
      C(n,q)=\ln|A+x^q A|+O(k+s^{1/48}X).                             \tag{4}
~~~

To see this, apply the [common metric for every image (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) to $P(T^2)$ at width $2n$. In even and odd positions its integer kernel is the direct sum of two copies of the scalar kernel for $P$. Its ordinary optimizer is $M\oplus M$. Indeed the intersection of any trial with the first block and its projection onto the second have ranks adding to its rank and covolumes whose product is at most its covolume. This follows by extending a basis of the intersection and projecting off its span, then onto the second block. Thus the costs add as a lower bound and the greatest possible optimal rank is twice the scalar one. The gcd is $G(T^2)$ by substitution in a polynomial gcd identity, the log measure is $`H_G`$ by angular averaging, the codimension is $2k$ and the native excess is $2X$.

The pair kernel contains this direct sum. The common metric formula with digit bound one therefore gives the log count as the minimum of the log absolute minor sum over lattices between $M\oplus M$ and the pair kernel, to the error in (4). The weighted optimizer contains $M\oplus M$ by single-block inclusion and containment of the scalar ordinary optimizer. On the whole restricted family, [comparison (4) of the weighted cost with minors](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) costs $O(k)$, including the price term. This proves (4).

By the [pair recurrence lemma](the-two-projections-of-a-pair-recurrence.md#the-graph-on-a-quotient), take $m\in[n,n+2k]$ at which the pair codimension agrees with the next one. Padding the trial at $n$ with two zeros per extra site costs $1+2u$ per step, so

~~~math
                  C(m,q)\le C(n,q)+O(k).
~~~

Thus it suffices to prove the lower bound at $m$. There is no need for the pair count to minimize anything over units, or to control its excess at the new width.

### The two alternatives for the projection

Put $`W=R_m^\perp`$. Its dimension is at most $2k$. For a rational subspace $V$ let $\mathcal V(V)$ be the volume of the projected unit cube, normalized by the covolume of the projected integer lattice. The weighted estimate just used gives

~~~math
                    C(m,q)=\ln\mathcal V(W)+O(k).
~~~

Indeed the pair kernel in characteristic zero is saturated, and so is $`R_m`$ by optimality. Complementary minors then give the normalized projection volume as its absolute minor sum.

Use the two recurrence spaces from the lemma. Both projections of $W$ are $`V_A`$ and the two subspaces on a single channel are $`V_C`$, for monic $`C\mid A\mid F_m`$. Here $A$ in a polynomial subscript or divisibility denotes the projection polynomial. On the quotient by $`V_C`$ the two coordinates are related by an invertible linear map $L$. Write $p(L)$ for the product of moduli of its eigenvalues outside the unit circle, with multiplicities. The [volume inequality for two projections](volume-growth-in-a-pair-of-projections.md) gives

~~~math
  \ln\mathcal V(W)\ge
        \ln\mathcal V(V_A)+\ln\mathcal V(V_C)+\ln p(L)-O(k).            \tag{5}
~~~

The first term is at least $S-O(k)$ since $P\mid A$. In fact for either recurrence polynomial with a nontorsion root, the log normalized volume is at least $S-O(k)$. Remaindering identifies the projected lattice with the power basis lattice and the projected cube with the recurrence zonotope. Translating its initial unit cell by distinct integer remainders gives disjoint cells inside twice that zonotope, since $m$ exceeds the degree. The number of remainders is at least the count at the chosen nontorsion root in the first $n$ positions, which is at least $e^S$ by minimality. The log cost of doubling is $O(k)$. Without a nontorsion root, the normalized volume is still at least one.

If $C$ has a nontorsion root, (5) already gives $2S-O(k)$. Otherwise, when $q\ge m$, the lemma gives

~~~math
      \ln p(L)\ge q H_{F_{q+m}}\ge q H_{F_{4n}}
~~~

because $q+m\le4n$ and the later weighted gcd divides the earlier one. This proves (3) except for $`n\le q<m`$. In this short range $A+x^q A$ together with the missing $q-n$ positions covers the full word of length $n+q$, so its log size is at least $`S_{2n}-O(k)`$. The [lower comparison (6) at twice the width](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum) gives $`S_{2n}\ge S+n H_{F_{2n}}-O(s^\eta(Z+n(H_{F_n}-H_{F_{2n}})))`$. If $`n(H_{F_n}-H_{F_{2n}})\le Z`$ the error is acceptable. Otherwise $`nH_{F_{4n}}\le nH_{F_{2n}}\le S-Z`$ already. Since $`(q-n)H_{F_{4n}}=O(k)`$, (3) follows in both cases.

## Separating the two counts

Assume (1). We use the [slope comparison for the crossing](a-greedy-code-and-the-zero-paths-at-one-cut.md#a-slope-away-from-the-exceptional-lengths), choosing $c$ as small as necessary. It gives $`H_{F_{4n}}=H_{F_n}=:H`$. Also, with $Y=S-nH$,

~~~math
         Z=b+O(s^\eta b),\qquad Y=Z+O(b/\ell),\qquad
                 H=\lambda+O(b/(n\ell)).                              \tag{6}
~~~

Indeed the first assertion follows from the ordinary overlap estimate. The other two follow from the [upper and lower comparisons (6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum) since the weighted heights at $n,2n$ agree. In particular $`b< S/4`$ on decreasing $c$.

We record the resulting estimates throughout $n\le v\le4n$,

~~~math
          S_v=S+(v-n)H+O(b/\ell),\qquad
          \ln|jA_v|-S_v\ll s^\eta b\ln(2j)\quad(j\ge1).               \tag{7}
~~~

For the lower estimate, $`S_{4n}\ge S+3nH-O(s^\eta b)`$ by the same slope comparison and the chord error is $O(s^\eta b)$ throughout. For the upper, use the [volume increment (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) at $`F_n`$ from $n$ to $v$, in at most two steps. Its excess at the start is $O(Y)$ and remains $O(Y)$ by concavity. The volume at $n$ has log $S+O(s^\eta b)$ and the binary log count at $v$ exceeds the log volume there by at most $k\ln2$. The alphabet estimate uses the [covering proof of (6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), covering the positions with at most four length-$`n`$ blocks. This proof uses only the original group.

For $q=n+h$ put $`B_h=x^{-n}A+x^h A`$ as before. The [zero-path fiber bounds](a-greedy-code-and-the-zero-paths-at-one-cut.md#proof-by-disjoint-translates) and (3) give

~~~math
 \begin{aligned}
        \ln|J_h|&=2S-\ln |B_h|+O(s^\eta b)
            \\ &\le (S-(n+h)H)_++O(s^\eta b).
 \end{aligned}                                                        \tag{8}
~~~

By (6) this proves the upper half for $`J_h`$, including the stronger error beyond a fixed relative margin. Conversely $`|B_h|\le\exp S_{2n+h}`$ and $`0\in J_h`$. Now (7) gives the lower half. Finally the [packing formula (1)](a-greedy-code-and-the-zero-paths-at-one-cut.md#the-packing-and-the-two-state-counts) and (7) give

~~~math
               \ln K_h-\ln|J_h|=h\lambda-b+O(b/\ell).
~~~

This proves (2).

## An arbitrary list of delays

For every $r\ge1$ and $`0\le t_1\le\cdots\le t_r\le n`$, take independent choices from the same overlap $D$ and put $`h_i=t_i-t_{i-1}`$ for $i\ge2$. Still assuming (1), we have

~~~math
 \boxed{\displaystyle
      \ln\left|\sum_{i=1}^r x^{t_i}D\right|
       = b+\sum_{i=2}^r\min(h_i\lambda,b)
                + O\left(rb\left(\frac1\ell+s^\eta\ln(2r)\right)\right).} \tag{9}
~~~

This applies to repeated delays and to growing lists, for instance $\ln(2r)\le s^{-\eta/2}$. We first bound the size of **every** fiber at each addition.

Write $`jC_a`$ for a sum of $j$ copies of $`C_a`$. For $n\le a\le2n$ and $0\le h\le n$ define

~~~math
       B_{a,h}=x^{-a} A_a+x^h A,\qquad
       J_{a,h}(j)=x^{-a-h}(jC_a)\cap(jC_n).
~~~

We claim

~~~math
        \ln |J_{a,h}(j)|
           \le (b-h\lambda)_+ + O\big(b/\ell+s^\eta b\ln(2j)\big).    \tag{10}
~~~

First $`\ln |B_{a,h}|\ge \ln|B_h|+S_{a+n+h}-S_{2n+h}-O(s^\eta b)`$. Indeed write $`B_{a,h}=B_h+E`$ with $E$ the sums on $[-a,-n)$, and let $V$ be the full block on $[-n,n+h)$. A maximal disjoint family of translates of $`B_h`$ by elements of $E$ has at most $`|B_{a,h}|/|B_h|`$ members. The corresponding translates of $`V+B_h-B_h`$ cover $V+E$. Since $`B_h\subseteq V`$, this costs at most $`|3V|`$ per translate, giving the claimed comparison by (7). Thus

~~~math
        S_a+S-\ln |B_{a,h}|\le 2S-\ln |B_h|+O(b/\ell).
~~~

Choose one representation of each value of $`B_{a,h}`$. Add $x^h z$ to its first summand and subtract it from the second for every $`z\in J_{a,h}(j)`$. This injection costs at most $`|(2j+1)A_a|\,|(2j+1)A|`$ by central symmetry. Combining (7) and (8) gives (10).

At step $i\ge2$ put $`a=n+t_{i-1}-t_1`$. Relative to the cut $`t_{i-1}`$, the previous sumset is contained in $`x^{-a}((i-1)C_a)`$ by using only negative representatives. The next set is contained in $`x^{h_i} C_n`$. In any fiber of addition subtract one pair from all the others. Dividing the second-coordinate differences by $`x^{h_i}`$ then gives distinct members of $`J_{a,h_i}(2r)`$. Thus the log increase is at least $`b-(b-h_i\lambda)_+`$ up to the error in (10).

For the upper estimate, first bound $`\ln|D+x^hD|`$. Every element has signed representations with coefficients at most two in modulus on each of $[-n,h)$ and $[0,n+h)$. Choose one representation of each ordinary sum on $[-n,n+h)$ as a sum on those two intervals by allocating the common positions only once. Add the element to the first entry and subtract it from the second. The same injection gives

~~~math
       \ln |D+x^h D|\le 2\ln|5A_{n+h}|-S_{2n+h}
                       \le b+h\lambda+O(b/\ell).
~~~

The bound $2b$ also holds. Now the preceding sum at step $i$ has $`x^{t_{i-1}}D`$ as a summand. A maximal disjoint family of translates of that summand by the remaining sum shows that the log increase is at most

~~~math
                \ln |3D+x^{h_i}D|-b.
~~~

Here $D=-D$. Moreover $`\ln|5D|\le b+O(s^\eta b)`$ by the [overlap alphabet bound (7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). Adding two extra copies of the summand $D$ to $`D+x^{h_i}D`$ therefore costs $O(s^\eta b)$ by the same disjoint translate argument. This completes the upper estimate and the proof of (9).

For two delays we also get

~~~math
        \ln |D\cap x^h D|=(b-h\lambda)_+ +O(b/\ell).
~~~

The upper bound follows from $`D\cap x^{-h}D\subseteq J_h`$, after rescaling the intersection. For the lower, take the second entries of a largest fiber of $A+x^n A$. Their set $U$ has log size at least $Z$ and $U-U\subseteq D$. The output set of $U+x^hU$ is contained in a translate of $D+x^hD$. Subtracting a fixed pair in a largest fiber now gives at least $`|U|^2/|D+x^hD|`$ distinct elements in the intersection. Use (9) and the zero element.

## All intermediate shifts at once

Define $`I_h=\bigcap_{j=0}^h x^{-j} D`$. At the same winners as in (2), decreasing the absolute $c$ if necessary, for **every** $h\ge0$ we have

~~~math
           \ln |I_h|=(b-h\lambda)_+
                          +O\left(\frac{b\ln\ell}{\ell}\right).        \tag{11}
~~~

For $h\le n$ the upper bound follows from $`I_h\subseteq J_h`$. For $h>n$ use $`I_h\subseteq I_n`$. Both give the stronger upper error $O(s^\eta b)$ beyond any fixed relative margin above the crossing.

Only $h\le b/\lambda$ needs a lower bound. Then $v=n-h\ge n/2$. Use the [backward assertion (11)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings) at $v$. Its hypothesis $v\ge C Y/s$ holds since (1) gives $`Z<2cS`$ and $Y\ll Z$. Thus the ordinary and weighted gcds at $v$ both have log measure $H$. The binary count at $v$ is at most $vH+O(b)$ by the [recurrence volume upper bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) applied at $`F_n`$, whose shift excess through $n$ is $O(Y)$. Hence the ordinary native excess at $v$ is $O(b)$ and the [ordinary codimension bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`k_v\ll b/\ell`$, since $`S_v/v\le2s`$.

Apply the [weighted volume estimate](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) at $v$ using $`F_v`$. Its log volume there equals $`S_v+O(b/\ell)`$ and the shift excess there is $O(b)$ by nonnegativity of the projection log volume. Its degree $`d_v\le k_v`$ satisfies $`d_v\ln(2+b/d_v)\ll b(\ln\ell)/\ell`$. Therefore the [upper increment bound (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) to length $n$ gives

~~~math
                     S\le S_v+h H+O(b(\ln\ell)/\ell).
~~~

By the [common orbit construction (6)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-gap-that-works-for-every-shift-at-once), which is a fiber count in any prime cycle, $`\ln|I_h|\ge 2S_v-S_{2n-h}`$. Indeed subtract a fixed pair from a largest fiber of $`A_v+x^n A_v`$. Its second-coordinate differences have representations on both $[0,v)$ and $[-n,-h)$ and so stay in $D$ through $h$ shifts. Now (6)–(7) give (11).

## A bound at every separation without minimizing over units

There is a version of (3) that works for **every nontorsion algebraic unit** $\alpha$ with sufficiently small $s=S/n$, at **every integer** $q\ge0$. In this section $A$ and $`S_v`$ refer to ordinary binary sums at $\alpha$ and $`S=S_n`$. Let $P$ be its minimal polynomial and put $`H_P=\ln M(P)`$ and $`Z=2S-S_{2n}`$. Then

~~~math
   \boxed{\displaystyle
        \ln|A+\alpha^q A|\ge
              \min\{2S,S+qH_P\}-O\left(\frac{Z}{\ln(1/s)}\right).}     \tag{12}
~~~

In particular when $`qH_P\ge S`$, the two independent blocks give at least $`|A|^2\exp(-O(Z/\ln(1/s)))`$ distinct sums. The loss is measured against the actual overlap at separation $n$, even when $Z$ is very small compared with $S$.

To prove it, use (4) and (5) in the algebraic reading. Neither argument through (5) needs minimality over units. The [native bounds (1), (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give $k\ln(1/s)\ll X\ll Z$, so the cost of the comparison and padding is $O(Z/\ln(1/s))$. In the notation of (5) the projection polynomial is divisible by $P$. If $P\mid C$ both log volumes are at least $S-O(k)$, since the cell argument uses the original unit itself. Otherwise the [pair recurrence lemma on the original modes](the-two-projections-of-a-pair-recurrence.md#the-action-on-the-scalar-modes) gives $`\ln p(L)\ge qH_P`$, whether or not the windows overlap and irrespective of the other factors of $C$. This gives (12) for positive $q$, and the case $q=0$ is immediate. At an ordinary minimum the same proof gives the smaller error $O(s^\eta Z)$.

For any prime $p$ and root $x$ of $P$ modulo $p$ with $d=\deg P$, the conclusion holds on reduction whenever

~~~math
               d\ln(2n)+(q+n)H_P<\ln p.
~~~

Indeed the difference of two outputs has coefficient one-norm at most $2n$ and degree below $q+n$. Its nonzero algebraic norm would have absolute value below $p$, so no extra equality is possible. Taking the second block zero preserves $S$ too. If $q\ge n$ this test also preserves $`S_{2n}`$ by the same bound, so all quantities in (12) other than the height can then be read at the prime.

## Remaining estimate

The cutoff describes how the two counts compensate one another. To prove uniform exponential growth one still needs to prevent the small-rate regime itself, for instance by bounding the sum in the [one-block code criterion (8)](a-greedy-code-and-the-zero-paths-at-one-cut.md#one-sparse-block-per-dyadic-length-suffices-for-boundedness).
