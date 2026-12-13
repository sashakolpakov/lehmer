# Ordinary subset sums with an exact number of ones in every block

Write $`S_{n,k}(x)`$ for the distinct sums of exactly $`k`$ of the first $`n`$ powers, starting with one. All logarithms below are natural. For Lehmer's degree-ten Salem number $`\tau`$, at **every sufficiently large reducing prime** and $`n=\lceil\log_2p\rceil`$, selecting exactly $`\lfloor0.06n\rfloor`$ positions already gives

```math
                  |S_{n,\lfloor0.06n\rfloor}(x)|
                         =p^{\log_2\tau+o(1)},\qquad
                     \log_2\tau=0.23423252\ldots .
```

One may require six percent separately in consecutive blocks of lengths $`b,2b,\ldots,tb`$, rounding down in each block. The log of the resulting number of residues, at total width $`N=bt(t+1)/2\le n`$, is

```math
              N\ln\tau+O_\tau\bigl(t\ln(2+bt)\bigr).                 \tag{1}
```

For an arbitrary partition of $`n`$ the same conclusion at exponential scale holds whenever the sum of the logarithms of two plus the block lengths is $`o(n)`$. The relevant interval of densities for a fixed real base has an explicit endpoint. For Salem numbers approaching one, the leading size of **every** exact Hamming layer is given below, even at weights much smaller than that endpoint.

## A comparison in the original finite group

For any list in any abelian group, let $`Y`$ be its total binary support and $`L`$ the support obtained by prescribing weight $`k_i`$ in every block of length $`b_i`$. For blocks of length at least two suppose $`0<k_i<b_i`$. Put $`s=\max_i\lceil\lfloor b_i/2\rfloor/\min(k_i,b_i-k_i)\rceil`$ over those blocks, or one if there are none. Then

```math
                 Y\le \prod_i(b_i+1)\,|L|^{2s}.                       \tag{2a}
```

Fix a reference word for each profile of ordinary weights. Within one block any other word of the same weight differs by at most $`\lfloor b_i/2\rfloor`$ exchanges of a one with a zero. Distribute the exchanges into $`s`$ groups with at most $`\min(k_i,b_i-k_i)`$ in each. For a group of $`j`$ exchanges pad its two disjoint $`j`$-sets with the same $`k_i-j`$ unused sites; there are $`b_i-2j\ge k_i-j`$ available. Combining the groups of the same index across blocks expresses the difference from the reference as an element of the sum of $`s`$ copies of $`L-L`$. Blocks of length one contribute zero to every reference difference. There are at most $`\prod_i(b_i+1)`$ reference profiles, proving (2a).

In particular every multiplier at every prime obeys $`|S_{n,\lfloor n/2\rfloor}(x)|\ge\sqrt{|S_n(x)|/(n+1)}`$, with $`S_n`$ the unrestricted set. Requiring the exact middle in each block preserves the existence of a uniform positive exponential rate whenever $`\sum_i\ln(b_i+1)=o(n)`$. This uses no lift, order assumption or choice of signs.

## What can cross a cut

Let $`\alpha`$ be any algebraic unit, $`d`$ its degree and $`u`$ its number of unit-circle conjugates, counted with multiplicity. If a prefix of length $`j`$ and a following block of length $`b`$ contribute to a fixed endpoint, the possible block values differ by elements in

```math
      (S_b-S_b)\ \cap\ \alpha^{-j}(S_j-S_j),
         \qquad S_i=\bigcup_k S_{i,k}(\alpha).                        \tag{2}
```

At an embedding of modulus $`R>1`$ the second set bounds the absolute value by $`1/(R-1)`$. For $`R<1`$ the first bounds it by $`1/(1-R)`$. At $`R=1`$ the bound is $`b`$. The intersection has at most $`C_\alpha(1+b)^u`$ elements by covering the resulting box in real and imaginary coordinates by cubes of side $`1/2`$. No cube contains two distinct algebraic integers because their difference would have absolute norm less than one. Uniformly in the unit the bound $`(C(1+b))^d`$ works: if $`1<R<1+1/b`$, each power in the new block has magnitude at most $`e`$. Translating by one fixed block value bounds the size of each fiber of the addition map by the same count. Write $`B_\alpha(b)`$ for the smaller of these two bounds, with constants chosen at least one.

Consequently, for any independently specified sets of allowed words on consecutive blocks of lengths $`b_i`$, with $`Y_i`$ distinct native endpoints on block $`i`$, the concatenations have at least

```math
                   \frac{\prod_i Y_i}{\prod_{i\ge2} B_\alpha(b_i)}
```

distinct endpoints. This follows by adding one block at a time, using (2) even when the earlier choices are restricted.

A second use of (2) controls the cost of balancing a word. Start with a family of words with distinct endpoints and weights at most $`\min(k,n-k)`$. Complement the low-order prefix one bit at a time. Its weight moves by one and ends at the complementary weight, so it hits $`k`$. For a fixed cut $`j`$, the endpoint of the changed word has the form $`C_j-P+\alpha^j Q`$, where $`P`$ and $`Q`$ are the original prefix and suffix values and $`C_j=\sum_{i<j}\alpha^i`$. Holding the new endpoint fixed puts all differences of $`Q`$ in (2), with $`b=n-j`$. Each such $`Q`$ determines $`P`$ and the original endpoint. Thus the conversion costs at most $`(n+1)B_\alpha(n)`$ in endpoint count. For a central target every word crosses it, whichever side it starts on. In particular this conclusion applies to the **entire ordinary support** in the central case. [Knuth's prefix-balancing method](https://doi.org/10.1109/TIT.1986.1057136)

Let $`h_0(\alpha)=\inf_b b^{-1}\ln|S_b|`$. Requiring exactly half the positions in each block, rounded down, gives log support at least $`Nh_0(\alpha)-C d\sum_i\ln(2+b_i)`$ for **every** algebraic unit. At a reducing prime every binary coincidence lifts whenever $`d\ln(2N)+N\ln M(\alpha)<\ln p`$, since any nonzero native word difference has strictly smaller absolute norm than $`p`$. In this range the same inequality holds for residues in $`C_p`$.

## Computing a sufficient density from the base

For $`1<\beta<2`$ let $`a_1,a_2,\ldots`$ be the greedy digits of one. Start the recurrence at one, take $`a_j=\lfloor\beta r_{j-1}\rfloor`$ and $`r_j=\beta r_{j-1}-a_j`$, stopping if the remainder vanishes. Set $`s_j=\sum_{i<j}a_i`$. A probability law and a density are

```math
        \Pr(J=j)=a_j\beta^{-j},\qquad
        \rho_\beta=\frac{\mathbb E s_J}{\mathbb E J}.
                                                                    \tag{3}
```

For $`a_j=1`$ take the block $`a_1\cdots a_{j-1}0`$ in most-significant-first order. Its interval in the unit interval starts at $`\sum_{i<j}a_i\beta^{-i}`$ and has length $`\beta^{-j}`$. These intervals partition the unit interval up to endpoints by summing the digits of one. Each affine branch maps its interval onto the unit interval. Compositions give disjoint half-open intervals and thus distinct left endpoints for all concatenations of total length $`n`$. Multiplying their left endpoints by $`\beta^n`$ gives ordinary binary sums. This construction also works if the expansion of one terminates. [Parry's construction of beta expansions](https://doi.org/10.1007/BF02020954)

Independently sample consecutive block lengths from $`J`$. The probability of stopping exactly at $`n`$ tends to $`1/\mathbb E J`$, with stopping here meaning that a partial sum hits $`n`$. Indeed its generating function is $`1/(1-\mathbb E z^J)`$. The summable exponential tail makes this meromorphic beyond the unit disk. The only pole on or inside the unit circle is simple at one, since $`\Pr(J=1)>0`$ and $`\mathbb E J<\infty`$. Each particular concatenation hitting $`n`$ has probability $`\beta^{-n}`$. The strong law for the two sums of $`s_J`$ and $`J`$ puts their ratio within any fixed positive distance of $`\rho_\beta`$ with probability tending to one at the hitting times: the renewal index tends to infinity on every infinite sequence of hits. Thus at least $`c_\beta\beta^n`$ different endpoints admit a word of weight at most $`(\rho_\beta+\epsilon)n`$ for each fixed $`\epsilon>0`$ and all sufficiently large $`n`$.

For a fixed Salem or Pisot number, the ordinary support has size at most $`C_\beta\beta^n(n+1)^u`$ by its conjugate box. If $`\rho_\beta<\theta<1-\rho_\beta`$, prefix balancing therefore gives

```math
              \ln|S_{n,\lfloor\theta n\rfloor}(\beta)|
                    =n\ln\beta+O_{\beta,\theta}(\ln(2+n)).          \tag{4}
```

The interval in fact includes its endpoints. Write $`F(w,z)=\sum_{j:a_j=1}e^{w s_j} z^j`$. The generating function for the exponential reward of all length-$`n`$ concatenations is $`(1-F(w,z))^{-1}`$. Near $`w=0`$ its unique dominant simple pole $`z(w)`$ varies analytically from $`\beta^{-1}`$, by the preceding aperiodicity and exponential tail. Extracting the pole leaves an exponentially smaller coefficient uniformly for small complex $`w`$ by integration on a fixed slightly larger circle. Implicit differentiation of $`F(w,z(w))=1`$ gives mean per site $`\rho_\beta`$ and variance per site $`\mathbb E[(s_J-\rho_\beta J)^2]/\mathbb E J>0`$. Here $`s_1=0`$, and a second positive digit exists because $`\beta<2`$. Substituting $`w=it/\sqrt n`$ and expanding $`\ln(z(0)/z(w))`$ to second order yields the normal limit for the reward, centered by $`n\rho_\beta`$, under the uniform length-$`n`$ full words. At least a quarter of those words thus have weight at most $`\lfloor n\rho_\beta\rfloor`$ for large $`n`$. This proves (4) uniformly on the closed interval, when nonempty, and (2) at block boundaries proves (1). At $`n=\lceil\log_2p\rceil`$ the prime transfer holds eventually for each fixed source under discussion because $`\ln\beta<\ln2`$.

For Lehmer's number use $`P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. The greedy ones occur at position one and at $`b_i+74j`$, where $`(b_1,b_2,b_3,b_4)=(12,31,44,63)`$ and $`j\ge0`$. To check, enclose the indicated root between $`1.176280818259917506`$ and $`1.176280818259917507`$. Iterating the recurrence on these rational endpoints through step 75 gives precisely the digits at $`1,12,31,44,63`$ in that prefix; at each step the two floors coincide. Polynomial division gives zero remainder for

```math
 T^{75}-T^{74}-T^{63}-T^{44}-T^{31}-T^{12}-T+1 \pmod P,
```

so the remainders at steps one and 75 agree exactly. With $`v=\beta^{-74}`$ formula (3) becomes

```math
 \rho_\beta=
 \frac{\sum_{i=1}^4\beta^{-b_i}[i/(1-v)+4v/(1-v)^2]}
 {\beta^{-1}+\sum_{i=1}^4\beta^{-b_i}[b_i/(1-v)+74v/(1-v)^2]}.
```

The two rational bounds on the root give $`0.05646418318<\rho_\tau<0.05646418320`$ by bounding numerator and denominator separately. This proves the six-percent statement. Formula (3) supplies a sufficient density and leaves the least density attaining the full exponential rate undetermined. Conversely, with $`h_2(z)=-z\ln z-(1-z)\ln(1-z)`$, counting all weight-$`\lfloor\theta n\rfloor`$ words forces $`h_2(\theta)\ge\ln\tau`$ at full rate. The smaller solution is $`0.0382548083\ldots`$. Thus the least density at which the full exponential rate can occur lies between $`3.8254`$ and $`5.6465`$ percent for this source.

## A sparse witness for one prescribed direction in the prime field

Choose the nonsquare positive integer $`D_p`$ by multiplying two distinct primes with equal Legendre symbol from three successive doubled intervals starting at $`\lceil\ln p\rceil`$. Take either root $`s_p^2=D_p`$ modulo $`p`$. For a multiplier $`x`$, let $`T_\theta(p,x)`$ be the first width at which $`a=s_p b\ne0`$, with $`a`$ the difference of two sums on the even positions and $`b`$ a difference on the odd positions. Require the two words of each parity to use exactly the fraction $`\theta`$ of its sites, rounded down. Cancel their common positions to obtain four disjoint subsets of the original list. [Choice of direction and norm obstruction](when-balanced-differences-on-disjoint-sites-first-realize-a-prescribed-quadratic-slope.md#the-norm-obstruction)

For a fixed Salem number $`1<\beta<\sqrt2`$, every fixed $`\rho_{\beta^2}\le\theta\le1-\rho_{\beta^2}`$ satisfies at every sufficiently large reducing prime

```math
          T_\theta(p,x)=\frac{\ln p}{2\ln\beta}+O_{\beta,\theta}(\ln\ln p).
                                                                    \tag{6}
```

Indeed the degree of $`\beta^2`$ equals that of $`\beta`$, since only one conjugate of the Salem number has its expanding modulus. Each lane at an even width $`N`$ has log support $`N\ln\beta-O_{\beta,\theta}(\ln N)`$ by (4) applied at $`\beta^2`$. The norm test preserves these separate supports through the proposed width since $`N\ln\beta\sim\frac12\ln p`$. At $`N=\ln p/(2\ln\beta)+C_{\beta,\theta}\ln\ln p+O(1)`$, the product of the sizes exceeds $`p`$. Therefore the map from their Cartesian product to $`\mathbb F_p`$ given by $`(v,w)\mapsto v-s_pw`$ has a collision and both differences are nonzero. Conversely, eventually $`\sqrt{D_p}\notin\mathbb Q(\beta)`$ since the field is fixed and the squarefree $`D_p`$ tend to infinity. For any such collision, $`A(\beta)^2-D_p B(\beta)^2`$ has nonzero norm divisible by $`p`$, for its two signed difference words $`A,B`$. This gives $`\ln p\le2N\ln\beta+O_\beta(\ln(N+1)+\ln\ln p)`$ and proves (6).

For Lehmer's number, the ones of the greedy expansion at $`z=\tau^2`$ are at one and at $`4+20j,17+20j`$ for $`j\ge0`$. The same rational interval check at the squared base through step 21 gives ones at $`1,4,17`$, and $`z^{21}-z^{20}-z^{17}-z^4-z+1=0`$ by polynomial division at $`z=T^2`$ modulo $`P`$. Summing (3) over this period gives $`0.14908377648<\rho_{\tau^2}<0.14908377650`$. Thus **fifteen percent per word per parity** gives the sharp first-width estimate at every sufficiently large reducing prime. Along a hypothetical sequence of small Salem numbers, one may take $`\theta=\rho_{\beta^2}\sim 2\ln\beta/\ln(1/\ln\beta)`$, with each source fixed before taking the prime limit.

For any fixed $`0<\theta\le1/2`$, a bound $`T_\theta(p,x)\le C_\theta\ln p`$ at all multipliers of order at least $`2(\log_2p)^2`$ on density-one primes is equivalent to Lehmer's conjecture. The norm obstruction applies to every fixed nontorsion unit, using its log Mahler measure in place of $`\ln\beta`$. Under a gap, the logarithmic-width binary support theorem at $`x^2`$ gives at least $`p^{3/4}`$ values in $`w=O(\ln p)`$ positions. Pick a weight layer with more than $`\sqrt p`$ values there. Pad identically to $`L=\lceil 2w/\theta\rceil`$ sites per parity to reach weight $`\lfloor\theta L\rfloor`$: enough unused sites remain for any original weight. The product argument supplies the required witness at $`2L`$. This reduction still requires a bound uniform in the multiplier. [Conditional binary support theorem and reverse implication](when-balanced-differences-on-disjoint-sites-first-realize-a-prescribed-quadratic-slope.md#the-norm-obstruction)

## Every exact Hamming layer near measure one

Suppose now that $`H=\ln\beta\to0`$ through Salem or Pisot numbers, $`n=\lceil\log_2p\rceil`$, and $`d\ln(2n)=o(nH)`$ at reducing primes. Uniformly for all integers $`1\le k<n`$, put $`k'=\min(k,n-k)`$. Then

```math
       \ln|S_{n,k}(x)|=(1+o(1))
                      \min\left(\ln\binom n{k'},\,nH\right).         \tag{5}
```

The same statement holds for any nontorsion unit for which the largest absolute conjugate log modulus is $`(1+o(1))H`$, now writing $`H=\ln M(\beta)`$. Further, it holds for every full radical $`\alpha^r=\beta`$ of these units with $`[\mathbb Q(\alpha):\mathbb Q(\beta)]=r`$, under $`[\,\mathbb Q(\alpha):\mathbb Q\,]\ln(2n)=o(nH)`$. The degree and the radical order may vary. Here $`M(\alpha)=M(\beta)`$ because the rational minimal polynomial is the polynomial of $`\beta`$ composed with $`T^r`$.

Here are the counting details. Let $`h`$ be the largest absolute conjugate log modulus of $`\beta`$, let $`\ell=\ln(1/h)`$, and put $`g=\lceil\ln(2/(1-e^{-h}))/h\rceil`$. At an embedding of modulus $`e^h`$, two different words whose ones are spaced by at least $`g`$ give distinct values. At the highest differing position $`i`$ the opposing tail starts at most at $`i-1`$, and the tail on the side with the uncancelled leading term starts at most at $`i-g`$. Their combined modulus, divided by $`e^{hi}`$, is strictly less than $`(e^{-h}+e^{-hg})/(1-e^{-hg})\le1`$. An embedding of modulus $`e^{-h}`$ gives the same test by reversing the word. For a full radical, order the sites by their residue modulo $`r`$, and within each class by exponent. Impose separation in this reordered list. Each individual class is separated at $`\beta`$, and the $`r`$ independent basis coordinates at $`\alpha`$ distinguish the whole word. The same reordered-list count works including incomplete final classes. [Spacing estimate in the original power words](../2026-12-09/how-much-ordinary-subset-growth-survives-a-minimum-space-between-ones.md)

By symmetry take $`k=k'\le n/2`$. Put $`j=\min(k,\lfloor(1-1/\ell)n/g\rfloor)`$. There are $`\binom{n-(g-1)(j-1)}j`$ separated $`j`$-sets in the chosen order, by subtracting $`g-1`$ times the position rank minus one. On average over a fixed baseline of $`k-j`$ forced ones, the fraction of these masks missing the baseline is $`\binom{n-j}{k-j}/\binom n{k-j}\ge3^{-j}`$ for all sufficiently small $`h`$. Use a baseline at least as good as the average. Its translates of the surviving separated sums are distinct and have weight exactly $`k`$. Finite reduction preserves distinctness by the preceding norm test.

For $`j\le(1-1/\ell)n/g`$ the count just obtained has log at least $`\ln\binom nj-O(j\ln(2\ell))`$, because the reduced ground set has size at least $`n/\ell`$ and $`j=o(n/\ell)`$. Here $`g=(\ell+O(1))/h`$ and $`n h/\ell\to\infty`$ under the degree hypothesis. If $`j=k`$, the loss is $`o(\ln\binom nk)`$ uniformly, since $`\ln(n/k)\ge\ell`$ eventually. Otherwise $`j=(1-o(1))nh/\ell`$ and the lower bound is $`(1-o(1))nh`$. Above, there are at most $`\binom nk`$ words. The native conjugate box gives another upper bound $`(C n)^d e^{nH}`$ (use the actual degree of the root), yielding (5). At $`k\sim c nH/\ln(1/H)`$, (5) gives $`\ln|S_{n,k}(x)|/(nH)\to\min(c,1)`$.

For comparison, formula (3) gives $`\rho_\beta=H/(\ln(1/H)+1+O(H\ln(1/H)))`$ as a real base $`\beta=e^H`$ tends to one. After its first digit, the next one occurs at $`j_2=1+\lceil\ln(1/(\beta-1))/H\rceil`$ and has probability $`\beta^{-j_2}=(1+O(H))(1-\beta^{-1})`$. Subsequent ones are separated by at least $`\lfloor1+\ln(1/(\beta-1))/H\rfloor`$ positions since the remainder immediately after a one is less than $`\beta-1`$ (allow equality after the first). Thus the numerator in (3) is $`H+O(H^2)`$. Its denominator is $`1+\ln(1/H)+O(H\ln(1/H))`$, by summing $`j\beta^{-j}`$ over the remaining spaced positions; past $`j_2`$ this function is decreasing. This agrees to leading order with the transition in (5). The absolute positive lower bound on $`H`$ in Lehmer's conjecture remains open.
