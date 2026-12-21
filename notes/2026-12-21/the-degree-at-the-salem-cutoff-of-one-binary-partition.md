# The degree at the Salem cutoff of one binary partition

At an $m$-bit prime use a multiplier $y$ of order at least $m$. Write $S$ for the log number of distinct binary sums on $1,y,\ldots,y^{m-1}$ and $s=S/m$. Let $L$ be the integer span of the differences of binary words with the same reading. Define

```math
 r=m-\mathop{\mathrm{rank}} L,\qquad V=\ln\mathop{\mathrm{covol}} L,\qquad
                 U=r-\frac{2(S-V)}{\ln m}.
```

All logarithms are natural. We first give a criterion covering **all** signatures and then give a sharper degree formula in the Salem range.

## One length and one rank per degree

Fix a sufficiently small absolute $\rho>0$. For each integer $D\ge2$ set $m=D^D$. Test the inputs

```math
                   r=D,\qquad U\le2D,\qquad s\le\rho .                \tag{1}
```

The second condition is just $e^{2V}\le e^{2S}m^D$, an integer comparison involving a Gram determinant and the ordinary binary count.

**Theorem.** At every sufficiently large $D$ the following assertions hold.

* Every input in (1) comes from a nontorsion unit of **degree exactly $D$**, of log measure $H\le s$. Its partition of the binary words agrees exactly with the one at $y$.
* Every nontorsion unit of degree $D$ with $H\le\rho/2$ gives inputs in (1) at $2^{m-o(m)}$ distinct $m$-bit primes. Its reductions can be required to have order greater than $p^{1/3}$. At all of these inputs

```math
                       H\le s\le H+\frac{D\ln(8m)}m .               \tag{2}
```

In particular uniform exponential growth is equivalent to eventual emptiness of (1) at some fixed $\rho>0$. It also suffices that for some fixed $\eta>0$ and all sufficiently large $D$, at most $2^{(1-\eta)m}$ primes of that length admit such an input. Indeed failure of the growth bound gives nontorsion units of arbitrarily small positive log measure by the [fixed-unit reduction](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question). Their degrees are unbounded by finiteness in bounded degree and bounded measure, so the second assertion contradicts the proposed prime bound. Conversely a uniform growth bound makes (1) empty for sufficiently small $\rho$. One may restrict to even $D$ since a sufficiently small measure forces reciprocity.

For the proof, the [saturation argument (5)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime) only needs

```math
                2V+r\ln m=2S+U\ln m<\ln p
```

and a rank small enough to exclude torsion. Here $2D\ln m=o(m)$, and $r=D$ is smaller than the degree of a root of unity of order at least $m$, since $`\varphi(q)\ge q/(1+\log_2 q)`$. Hence the argument gives a nontorsion unit of degree $d\le D$ reducing to $y$ with identical partition and $H\le s$. Now $\ln m=D\ln D\ge C dH\ln(2d)$ for the absolute constant of the [uniform integral rank theorem](a-uniform-width-for-the-rank-of-the-binary-relations.md), on taking $\rho$ small enough. This gives $d=r=D$.

Conversely take any nontorsion unit of degree $D$ and log measure at most $\rho/2$. Apply the [uniform count of large-order reductions](one-short-word-for-every-simultaneous-list-of-slow-prime-strides.md#large-order-reductions) with bit length $m$. Its hypotheses hold since $D\le\lfloor\ln m\rfloor^2$ and $`H<(\ln2)/68`$. The partition transfers by the norm bound $`mH+D\ln(2m)<\ln p`$. The rank theorem gives $r=D$ and identifies $V$ with the log volume of all fitting shifts of the minimal polynomial. Thus

```math
                       V\le mH+\tfrac12 D\ln m
```

by the [power-row Hadamard bound](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors). Also $mH\le S\le mH+D\ln(8m)$ by the [contracting volume estimate](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) and norm packing. For the latter, every coordinate has size at most $`m\max(1,|z|)^m`$ at a conjugate $z$ and distinct readings have nonzero integral norm of their difference. This proves (1) and (2).

## The exact number off the circle from a single length

In (1) write $h$ for the number of off-circle conjugates of the unit in the theorem. There is an absolute threshold for $\rho$ such that at every sufficiently large $D$,

```math
       \boxed{\displaystyle
           h=\text{the nearest even integer to }
                      U+\frac{U}{D}-\frac12 .}                        \tag{3}
```

This applies even if $h$ grows as fast as $D$. In particular one can select a specified number of off-circle conjugates before finding any lift. If more than one lift had been obtained, its monic minimal polynomial would be the same since the rational relation space is the full space of fitting multiples of that polynomial.

In fact for any fixed $a>1/2$ take $m=\lceil D^{aD}\rceil$ and decrease $\rho$ in terms of $a$. All the assertions about (1) and (2) still hold by the same proof. Formula (3) becomes rounding to the nearest even integer of

```math
                      U+\frac{U}{aD}-\frac1{2a}.
```

To prove this, set $`W=\sum_{|z_i|\ne1}\ln(1/u_i)`$ with $`u_i=|\ln|z_i||`$ at the conjugates $`z_i`$ of the lift. The integral rank theorem gives $`V=F_m`$ in the notation of the [permanent estimate (1)](the-permanent-of-the-contracting-power-rows.md), by complementary minors. Apply that estimate and the [binary count comparison (11)](keeping-both-ends-in-the-fourier-rounding-estimate.md) to get

```math
                  (U-h)\ln m=D\ln D-W+O(D\ln\ln(3D)).                \tag{4}
```

Since $`\sum u_i=2H`$, the arithmetic-geometric mean inequality and the [paired determinant bound (2)](the-permanent-of-the-contracting-power-rows.md#a-bound-from-the-discriminant) give

```math
          h\ln D-O(D)\le h\ln(h/(2H))\le W\le(D+h)\ln D+O(D).
```

It follows that

```math
         -O_a\left(\frac{\ln\ln D}{\ln D}\right)
        \le U-h+\frac{h}{aD}
        \le\frac1a+O_a\left(\frac{\ln\ln D}{\ln D}\right).
```

In particular $`U-h=O_a(1)`$ so we may replace $h/(aD)$ by $U/(aD)$ within this error. The distance from the stated center to $h$ is at most $`1/(2a)+o(1)<1`$. Since $h$ is even, the rounding is unique. For rational $a$ the comparison with each odd midpoint reduces to comparing integer powers, by the definitions of $S,V,U$.

## The Salem interval at arbitrary lengths

Return to any sufficiently large bit length $m$. Let $C>0$ be fixed. Assume $s\le\rho$ with $\rho$ small enough in terms of $C$ and $U\le C$, without prescribing the rank. By the [single-partition theorem (2)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#what-the-partition-forces), there is a lift of degree $d\le r$ with $H\le s$ and $`r\ln r\ll_C\ln m`$. This implies $`\ln m\ge c_C d\ln d`$ for a positive constant $`c_C`$. By decreasing $\rho$ we may assume $d$ as large as needed, by finiteness at bounded degree. Then the [uniform integral rank theorem](a-uniform-width-for-the-rank-of-the-binary-relations.md) gives $r=d$ and $`V=F_m`$ exactly. The [strict bound (1)](a-strict-lower-bound-at-each-even-cutoff-of-the-binary-partition.md) gives $`2\le h<U`$. In particular $U\le4$ forces $h=2$.

There is a sharper estimate for $U$ within two of $h$. For fixed $`0<\eta<2`$, after taking $\rho$ sufficiently small in terms of $C,\eta$,

```math
       U\le h+2-\eta
         \quad\Longrightarrow\quad
          (U-h)\ln m=d\ln d-W_m+O_{C,\eta}(d),                       \tag{5}
```

where $`W_m=\sum_{i\ \mathrm{off}}\ln\min(m,1/u_i)`$. Indeed put $`Y=d\ln d-W_m`$. The [bound by averaging the cut (1)](averaging-the-position-of-the-rounding-error-in-a-binary-word.md#a-saving-of-the-logarithm-of-the-width) gives, with $`Z_m`$ the volume of the sum of the segments from zero to the first $m$ powers in the power basis,

```math
 \begin{aligned}
     (U-h)\ln m &= Y+2E+O_C(d),\qquad E=\ln Z_m-S,
          \\ -O(d)&\le E\le O_C(d)+
             \left(\tfrac12 Y-\ln m+
                           O_C(d(\ln\ln d+H\ln d))\right)_+ .
 \end{aligned}
```

Here $`W\ge W_m`$ and $`|\mathop{\mathrm{disc}}P|\ge1`$. The first line and the lower bound on $E$ imply $`Y\le(2-\eta)\ln m+O_C(d)`$. Thus the positive part vanishes since $`d\ln d\ll_C\ln m`$ and $H\le\rho$. This proves (5). At the inclusive endpoint $U\le h+2$, the same argument gives (5) with error $`O_C(d(\ln\ln d+H\ln d))`$.

For $h=2$ we have $`W_m\le2\ln(1/H)=O(\ln d)`$ by the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md). Consequently for each fixed $`0<c<2`$,

```math
       \boxed{\displaystyle
       U\le2+c,\quad s\le\rho
         \quad\Longrightarrow\quad
             h=2,\quad r=d,\quad
                  (U-2)\ln m=d\ln d+O_c(d).}                         \tag{6}
```

In particular $`d\ln d\le c\ln m+O_c(d)`$. Conversely, for some $`K_c>0`$, every Salem number of degree $d$ and log measure $H\le\rho/2$ satisfying

```math
                         d\ln d+K_c d\le c\ln m
```

gives $s\le\rho$ and $U\le2+c$ at its $m$-bit reductions of order at least $m$. Indeed $\ln m\ge d\ln d/c$ with $1/c>1/2$. The rank estimate and the same cut estimate now apply directly to the algebraic word, giving $`(U-2)\ln m=d\ln d+O_c(d)`$ by the vanishing positive part. The norm bound and the uniform prime count used for (2) apply here as well, so there are $2^{m-o(m)}$ such primes.

At $m=D^D$ and $d=D$ this direct estimate gives $U=3+O(1/\ln D)$ for every sufficiently small Salem log measure. Thus a uniform positive gap for Salem numbers is equivalent to eventual emptiness of (1) for one sufficiently small $\rho$ with the additional restriction

```math
                             |U-3|\le1/\sqrt{\ln D}.
```

In one direction every such input eventually has $U\le4$ and gives a Salem measure. In the other direction arbitrarily small Salem log measures of unbounded degree produce inputs throughout the indicated window along their degrees. The prime bound following (2) suffices here as well. For the full problem (3) retains **every** possible even value of $h$. No estimate above excludes small $s$ uniformly over the degrees.

## A shorter test using counts and ranks

One can dispense with the volume for the growth question alone. Fix a sufficiently large absolute integer $A$ and take

```math
           v=D^{A\lceil\sqrt D\rceil},\qquad m=v^2 .
```

At an $m$-bit prime and a multiplier of order at least $m$, form the same binary partition. Let $`r_v`$ be the codimension in $\mathbb Q^v$ of the span of differences between words with the same reading on the first $v$ positions, using zero bits thereafter. Write $`s_v`$ for the logarithm of the number of classes of this restricted partition divided by $v$. Consider the two tests

```math
 \begin{aligned}
          &s_v\le\rho,\qquad r_v=D,
          \\ &s\le\rho,\qquad r_v=r=D .
 \end{aligned}                                                        \tag{7}
```

For either test, eventual emptiness at a sufficiently small fixed $\rho>0$ is equivalent to uniform exponential growth. The first test uses one count and one rational rank on the same prefix. The second keeps the full count and checks the rank at two lengths. The rounding formula (3) is only claimed at the longer length $D^D$.

Every passing input at large $D$ gives a nontorsion unit of degree exactly $D$ reducing to $y$, with the identical partition at length $m$, and

```math
          H\le s_j\le H+\frac{D\ln(8j)}j
                     \qquad (j=v,m),\qquad s_m=s.                    \tag{8}
```

In particular $H\le\rho$. Conversely every degree $D$ nontorsion unit with $H\le\rho/2$ gives inputs passing both tests at $2^{m-o(m)}$ distinct $m$-bit primes, still with order greater than $p^{1/3}$. This gives the equivalence and the same sufficient prime bound as for (1).

To prove this, use all shifts by $0,\ldots,v-1$ of all signed relations in the first $v$ sites. Take a maximal independent set of these rows in width $2v$. The log covolume of their integer span is at most $`v\ln v<\ln p`$. Thus the entire integral saturation vanishes at $y$. The [polynomial Bézout argument](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime) puts the monic rational gcd of these relations in the saturation. There is a nonzero relation since $`r_v=D<v`$. Choose an irreducible factor vanishing at $y$. Its root is a unit of degree $d\le D$ and cannot be torsion by the same order estimate as for (1). The partition agrees on the first $v$ positions.

In the first test, the [small-count converse and contracting volume bound](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) imply $`H\le s_v\le\rho`$. Thus $`mH+D\ln(2m)<\ln p`$ and the partition agrees even at $m$ by the norm bound.

In the second test, let $`T_j`$ be the rational span of the signed relations of length $j$, represented as polynomials of degree below $j$. For $`v\le j<m`$ it is nonzero and $`T_{j+1}`$ contains $`T_j+XT_j`$, of dimension at least $`\dim T_j+1`$ by shifting an element of largest degree. Thus codimensions cannot increase. Since they coincide at both ends, $`T_{j+1}=T_j+XT_j`$ throughout. Every polynomial of $`T_v`$ vanishes at the lifted unit. Inductively all those of $`T_m`$ do as well. Hence the partition agrees at length $m$ and we can now use the small-count converse at that length to obtain $H\le s\le\rho$.

In either case both partitions agree. The [shorter rational rank bound (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) applies since $\ln v\ge C\sqrt d\ln(2d)$ for $A$ sufficiently large. It yields $`d=r_v=D`$. The contracting volume and packing bounds give (8).

Conversely a unit of degree $D$ with $H\le\rho/2$ has the same uniform count of large-order reductions since $D\le\lfloor\ln m\rfloor^2$. The norm bound and (8) apply. The same rational rank bound at both widths gives $`r_v=r=D`$, proving both tests in (7).
