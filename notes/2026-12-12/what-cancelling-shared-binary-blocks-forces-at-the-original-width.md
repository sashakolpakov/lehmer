# What cancelling shared binary blocks forces at the original width

Let $`S_j(x)`$ be the binary subset sums of $`1,x,\ldots,x^{j-1}`$ for a nonzero element of a field, and let $`Y_j(x)=|S_j(x)|`$. Put $`Y_0=1`$. At a nontorsion algebraic number $`\alpha`$, write $`h=\lim_{j\to\infty}j^{-1}\ln Y_j(\alpha)`$ for the ordinary support growth rate. For every $`0\le 2k\le n`$,

```math
             Y_n(\alpha)\ge Y_k(\alpha)\exp((n-2k)h).                  \tag{1}
```

The interface contributes its actual number of different endpoints. It can have collisions of its own. If $`\alpha`$ has degree $`d`$, then for $`n\ge2d`$ and $`0<h\le1/2`$,

```math
 \ln Y_n(\alpha)\ge n h +d\ln\min\{n/d,1/h\}-O(d) .                    \tag{2}
```

The implied constant is absolute in every signature. The main term uses the actual limiting binary support rate and the error is independent of the width. Previous bounds give $`(3/2)^d\exp((n-d)h)`$ for the original support, and give a full degree correction to the Mahler term when the number of expanding embeddings is bounded. [Split-mask counting at a shared block](../../solved-conjectures/research/lehmer-mahler-measure/bounded-degree-at-the-critical-binary-growth-rate.md#counting-the-ways-to-split-two-binary-masks) · [Degree corrections across power rows](how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md)

There is an all-prime consequence at $`n=\lceil\log_2p\rceil`$. Suppose the degree-$`n`$ minimum $`L(n)`$ of the positive logarithmic Mahler measure of algebraic units tends to zero. At every prime, uniformly over $`x`$ of order greater than $`2n^2`$ and $`0\le k\le n/2`$,

```math
 \ln Y_n(x)\ge(1-o(1))\ln Y_k(x)+(1-o(1))(n-2k)L(n).                  \tag{3}
```

In particular, at **every sequence** attaining $`\ln Y_n(x)=(1+o(1))nL(n)`$, the length of the longest initial string of powers with all binary sums distinct is $`o(nL(n))`$. The largest dissociated subset anywhere among the first $`n`$ positions can have a different size. At the unconditional Dobrowolski scale the same finite implication is given below.

## Cancelling an alphabet at each boundary

Fix integers $`t\ge2`$ and $`n\ge2k`$. Take $`t`$ windows of length $`n`$ starting at $`i(n-k)`$ for $`0\le i<t`$. Assume $`n\ge1`$; an empty intersection can be used when $`k=0`$. Consecutive windows share exactly $`k`$ positions, and no position belongs to three windows. Let $`J`$ consist of all the positions belonging to exactly one window. Then

```math
 W=t(n-k)+k,\qquad |J|=tn-2(t-1)k,
        \qquad Y_n(x)^t\ge Y_k(x)^{t-1}|S_J(x)| .                        \tag{4}
```

Here $`W`$ is the total span and $`S_J(x)`$ is the support on the indicated private positions. The inequality holds in every characteristic, including when the exponents repeat group elements.

For each private endpoint fix one word representing it on $`J`$. On each interface independently select an endpoint of the $`k`$ shared positions and fix one binary representative. Put those bits in the window on its left and their complements in the window on its right. Adding all $`t`$ positioned window outputs gives the chosen private endpoint plus the fixed sum of the powers on the interfaces. Consequently, the tuple of outputs determines the private endpoint and its entire chosen word. Subtract the private contribution from the first output to determine the endpoint on the first interface. Its complementary contribution to the second output is now known. Continuing from left to right determines all interface endpoints. Each single window has exactly $`Y_n(x)`$ possible values because its initial power is invertible. This proves the injection counted in (4).

For any fixed finite mask $`J\subset[0,W)`$ and every comparison width $`N\ge1`$, the binary support satisfies

```math
       \ln|S_J(x)|\ge \frac{|J|}{N+W-1}\ln Y_N(x).                      \tag{5}
```

Indeed the lexicographically first representative of each endpoint restricts to a canonical representative for its partial sum on each subset. The projections of the representative family onto all translates of $`J`$ intersecting $`[0,N)`$ cover each coordinate $`|J|`$ times. Each projection has at most $`|S_J(x)|`$ members because translating the mask scales its sums. The fractional covering entropy inequality gives (5). At $`\alpha`$, let $`N\to\infty`$ in (5) to get $`\ln|S_J(\alpha)|\ge |J|h`$. For each $`t`$ insert this bound into (4), take $`t`$-th roots, and then let $`t\to\infty`$. This gives (1). [Arbitrary-mask support bound, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

### Reserving only part of the overlap

Let $`I`$ be any subset of the $`k`$ relative positions in the overlap. Cancel a freely chosen endpoint on the translate of $`I`$ at each boundary. At each of the other shared positions, give the ordinary bit to its left window and fix the copy in the right window to zero. Every position outside the reserved translates now carries one private bit. If $`J'`$ denotes these positions, then

```math
 |J'|=t(n-k)+k-(t-1)|I|,\qquad
        Y_n(x)^t\ge |S_I(x)|^{t-1}|S_{J'}(x)| .                          \tag{9}
```

The same reconstruction works after fixing a private representative using the indicated owners of the positions. In characteristic zero this proves $`Y_n(\alpha)\ge |S_I(\alpha)|\exp[(n-k-|I|)h]`$. Sparsity of the reserved mask can therefore save almost the full cost of the second $`k`$ in (1).

## The degree contribution at a native source

For each integer $`m\ge1`$ the first $`md`$ powers partition into $`m`$ consecutive rational bases of the field. The binary support of a list of vectors in a rational vector space has at least as many elements as the list has linearly independent subsets. To see this, remove a nonzero generator $`v`$ and project the other generators along its line. Adding $`v`$ gains at least one point on every occupied line parallel to it, since a nonempty finite set on such a line cannot be invariant under a nonzero translation. This gives the deletion and contraction lower bound by induction, with zero vectors simply removed.

From the $`m`$ bases there are at least $`(m+1)^d`$ independent subsets. If $`s`$ independent elements have already been selected from earlier bases, the next basis has at least $`d-s`$ elements independent modulo their span as a set. Selecting a specified number $`u`$ from these gives at least $`\binom{d-s}{u}`$ choices. Multiplying for each allocation of the numbers selected from the successive bases gives the corresponding multinomial coefficient. Summing over allocations, including unfilled positions, gives $`(m+1)^d`$. Thus for every $`m`$ with $`2md\le n`$, (1) implies

```math
       \ln Y_n(\alpha)\ge nh+d\{\ln(m+1)-2mh\}.                         \tag{6}
```

Set $`m=\lfloor\min(n/(2d),1/(2h))\rfloor\ge1`$. Then $`2mh\le1`$ and $`m+1\ge\tfrac12\min(n/d,1/h)`$, proving (2) with error at most $`(1+\ln 2)d`$. At $`n\ge d/h`$ this gives $`Y_n(\alpha)\ge e^{nh}(2eh)^{-d}`$. Taking $`k=d`$ in (1) already improves the $`(3/2)^d`$ shared-position bound whenever $`e^h<4/3`$ and $`n\ge2d`$. [Counting independent subsets across power bases](how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#arbitrary-strides-and-row-alphabets)

## A short free prefix at every extremal prime

For the following comparison, fix $`A>0`$ and $`f=f(n)\to\infty`$. Suppose that at widths $`N=n\lfloor\sqrt f\rfloor`$, all sufficiently large primes and all eligible $`x`$ have $`\ln Y_N(x)\ge(A-o(1))N/f`$. The long-word bound gives this with $`f=(\ln n/\ln\ln n)^3`$ and every fixed $`A<\mathcal D`$, where $`\mathcal D`$ is the lower limiting Dobrowolski constant and $`\mathcal D\ge9/4`$. If $`L(n)\to0`$ the degree-minimum bound gives it with $`f=1/L(n)`$ and $`A=1`$. The latter bound allows every degree minimum tending to zero, with no prescribed speed. [Long-word estimate, equations (1)–(2)](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md) · [Degree minimum at the widths $`jn`$ through $`j=O(\sqrt f)`$](when-one-extra-bit-determines-the-later-prime-cycle-growth.md#if-the-mahler-minimum-tends-to-zero-at-any-speed)

In (4) choose $`t=\lfloor f^{1/4}\rfloor`$, so $`W/N=o(1)`$ uniformly in $`k`$. Apply (5) at $`N`$. Without an asymptotic assumption this first gives the measured inequality

```math
 \ln Y_n(x)\ge (1-1/t)\ln Y_k(x)
        +\frac{n-2k+2k/t}{N+t(n-k)+k-1}\ln Y_N(x).                      \tag{7}
```

The lower bound assumed at $`N`$ now gives $`(1-o(1))\ln Y_k(x)+(A-o(1))(n-2k)/f`$ uniformly. This proves (3). In the finite-$`\mathcal D`$ case the same conclusion holds with $`A=\mathcal D`$ by sending fixed $`A<\mathcal D`$ to $`\mathcal D`$ in the uniform lower rate.

If $`\ln Y_n(x)=(A+o(1))n/f`$ with the matching lower coefficient, rearrange (7) to obtain, simultaneously for all $`k\le n/2`$,

```math
                 \ln Y_k(x)\le 2Ak/f+o(n/f).                            \tag{8}
```

In particular every $`k=o(n)`$ has $`\ln Y_k(x)=o(n/f)`$. Let $`u`$ be the greatest injective prefix length at the mark. Since $`2^u\le Y_n(x)`$ whenever $`u\le n`$, and the entire length-$`n`$ word has a collision at these slow marks, one has $`u=O(n/f)<n/2`$. Applying (8) to $`k=u`$ gives $`u=o(n/f)`$. A collision on the first $`u+1`$ sites supplies a nonzero signed polynomial relation of degree at most $`u`$ at the same prime. At a finite Dobrowolski extremizer this short contiguous prefix coexists with a dissociated selection of $`\gg n/f`$ individual sites elsewhere in the full window. [Dissociated selections at every prime, last section](../../solved-conjectures/research/lehmer-mahler-measure/extending-prescribed-independent-bits-in-a-prime-cycle.md#keeping-a-free-progression-and-adding-more-sites)

## Where a dissociated selection can be located

For a matching extremizer as in (8), consider any dissociated subset $`D`$ of the sites in an interval of length $`k\le n/2`$. Translate the mask to $`I\subset[0,k)`$, preserving all distinctions by dilation. In (9), $`\ln|S_I(x)|=|D|\ln2`$. Using the same $`N,t`$ and (5) gives

```math
 (1-o(1))|D|\ln2+(A-o(1))(n-k-|D|)/f\le\ln Y_n(x).
```

Hence $`|D|(\ln2-A/f)\le Ak/f+o(n/f)`$ uniformly in the interval and the selection. Any integer interval in $`[0,n)`$ splits into at most three intervals of length at most $`\lfloor n/2\rfloor`$. On every such interval $`U`$, including those longer than half the original window, this proves

```math
      |D\cap U|\le \frac{A}{\ln2}\frac{|U|}{f}+o(n/f)                    \tag{10}
```

for every dissociated selection $`D`$ in the full window, with a simultaneous error independent of $`U`$. In particular, if a selection also attains the elementary upper bound $`|D|=(A/\ln2+o(1))n/f`$, its difference from $`(A/\ln2)|U|/f`$ is $`o(n/f)`$ in absolute value on every interval. Apply (10) to the at most two intervals outside $`U`$ and subtract their counts from the total to get the lower bound. The existence of a selection attaining that elementary upper bound is an additional hypothesis.
