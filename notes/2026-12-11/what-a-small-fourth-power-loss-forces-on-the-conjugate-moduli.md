# What a small fourth-power loss forces on the conjugate moduli

Let $`S_n(\alpha)`$ be the ordinary binary sums on $`1,\alpha,\ldots,\alpha^{n-1}`$ for an algebraic unit of degree $`d`$. Write $`K_n=|S_n(\alpha)|`$, $`D_n=|2S_n(\alpha)|/K_n`$ and $`U_n(r)=1+r+\cdots+r^{n-1}`$. Fix an upper bound $`T`$ on $`M(\alpha)`$. At every width $`n\ge d`$ one has
```math
 \left|\ln K_n-\sum_{\sigma}\ln U_n(|\sigma\alpha|)\right|
       \le C_T\,(d+\ln D_n)\ln(2d).                                      \tag{1}
```
Complex embeddings are counted with both members of each conjugate pair. The bound uses the observed doubling of the binary set at the same width. It holds uniformly over degrees and includes conjugate moduli arbitrarily close to one.

## Annihilating the digit error outside a short initial segment

Use Lebesgue measure with covolume one for $`\Lambda=\mathbb Z[\alpha]`$ in its full real embedding space. Let $`Z_j`$ be the image of the symmetric real box $`[-1,1]^j`$ on the first $`j`$ powers. For $`j\ge d`$ and $`A\ge1`$,
```math
 |\Lambda\cap A Z_j|\le [C(A+1)]^d\prod_{\sigma} U_j(|\sigma\alpha|).       \tag{2}
```
In unnormalized Minkowski coordinates with the ordinary real and imaginary parts at complex places the lattice covolume is $`2^{-r_2}\sqrt{|\mathrm{disc}(\alpha)|}\ge2^{-d/2}`$. The fundamental cell on the first $`d`$ powers is contained in $`Z_j`$. Enlarging $`A Z_j`$ by this cell fits inside a product of intervals and discs of radii at most $`(A+1)U_j(|\sigma\alpha|)`$. Its volume gives (2).

There is a nonzero integral polynomial $`F`$ vanishing at $`\alpha`$ of degree $`m\ll_T d\ln(2d)`$ and coefficient one-norm $`O_T(m+1)`$. Choose an integer $`a`$ with $`a+1>2T`$. The words on $`k`$ sites with digits from zero through $`a`$ have at most $`[C(a+1)k]^d T^{k-1}`$ values by (2). For $`k=\lceil C_T d\ln(2d)\rceil`$ there are more than this many words, so take their difference. Its coefficients have magnitudes at most $`a`$. No simplicity or leading-coefficient assumption on $`F`$ is needed.

The number of lattice points in $`2Z_n`$ is at least $`\mathrm{vol}(Z_n)`$. Every power-basis cell meeting $`Z_n`$ has its lattice center in $`2Z_n`$. For such a center write $`f`$ for a real polynomial representative of width $`n`$ with coefficient magnitudes at most two, and $`z`$ for its integral power-basis representative. Divide $`f-z=FQ+R`$ over $`\mathbb R`$, with $`\deg R<m`$. In the full embedding space both $`f-z`$ and $`FQ`$ evaluate to zero, so $`R`$ evaluates to zero there. The integer polynomial $`g=z+F\,\mathrm{round}(Q)`$ has width at most $`n`$ and represents the center. Every coefficient of $`g`$ at sites $`m`$ or higher has magnitude at most $`B=\lceil 2+\|F\|_1/2\rceil`$. The portion below $`m`$ evaluates to a lattice point in $`B Z_m`$. Indeed it equals the low-degree portion of $`f-F(Q-\mathrm{round}(Q))`$ minus $`R`$, and subtracting $`R`$ does not change its value. This also applies if $`n\le m`$, with the high part empty.

The initial lattice remainder has at most $`\exp(O_T(d\ln(2d)))`$ choices by (2), since $`m\ll_T d\ln(2d)`$, $`m\ge d`$ and $`B\ll_T d\ln(2d)`$. The high digits give at most $`|2B S_n(\alpha)|`$ choices by translation. The polynomial growth inequality for binary boxes gives $`|2B S_n|\le D_n^{1+6\lfloor\log_2(2B)\rfloor} K_n`$. Therefore
```math
 \ln K_n\ge\ln\mathrm{vol}(Z_n)-O_T\big((d+\ln D_n)\ln(2d)\big).
```
[Polynomial growth of dilated binary boxes](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md)

To compare volumes, set $`l=\lfloor n/d\rfloor`$. The $`l`$ consecutive power-basis blocks in $`Z_n`$ give $`\mathrm{vol}(Z_n)\ge 2^d\prod_\sigma U_l(|\sigma\alpha|^d)`$ by the volume inequality for sums of powers of a diagonalizable linear map applied to $`Z_d`$. Splitting a length-$`n`$ geometric sum into $`d`$-site blocks gives
```math
  U_n(r)\le U_d(r) U_{l+1}(r^d)\le 2d\max(1,r)^{2d} U_l(r^d).
```
Hence $`\ln\mathrm{vol}(Z_n)\ge\sum_\sigma\ln U_n(|\sigma\alpha|)-O_T(d\ln(2d))`$. Together with the upper bound in (2) this proves (1). [Volume of sums of power-basis blocks](../../solved-conjectures/research/lehmer-mahler-measure/adaptive-doubling-of-power-zonotopes.md#lower-bound-from-the-conjugate-moduli) · [Conlon and Lim, Theorem 3.1](https://arxiv.org/abs/2508.18586)

## Neutral and near-neutral conjugates at the fourth power

For a prime $`p`$, let $`n=\lfloor\log_2p\rfloor`$ and let $`y`$ have order exceeding $`p^{1/3}`$. With $`K_n(y)=|S_n(y)|`$, write
```math
               \Delta=\ln\frac{K_n(y)^4}{K_n(y^4)} .
```
If $`\Delta\le c n/\ln n`$ for a sufficiently small absolute $`c>0`$, the finite inequalities and the all-prime inverse theorem supply, at every sufficiently large prime, a marked nontorsion unit $`\alpha`$ of bounded measure and degree $`d\ll 1+\Delta`$. Its full binary and ternary partitions agree with the respective prime partitions. Indeed $`K_n(y)\le(2^n e^\Delta)^{1/4}\le p^{1/2}`$, and (6) of the powered-word argument gives doubling at most $`e^\Delta`$. [Powered-word doubling bound](how-much-a-powered-binary-word-forces-at-the-original-multiplier.md#an-original-growth-estimate-at-every-sufficiently-large-prime) · [All-prime inverse](../../solved-conjectures/research/lehmer-mahler-measure/an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

Let $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^4)]`$, $`H=\ln M(\alpha)`$, and let $`u`$ count conjugates of modulus one. Write $`r_\sigma=|\sigma\alpha|`$ and $`t_\sigma=\min(r_\sigma,r_\sigma^{-1})`$. Then
```math
  4(1-1/e)(n-1)H+
    (1-1/e)u\ln n+
    3\sum_\sigma\ln U_n(t_\sigma)
         \le C(1+\Delta)\ln(2d).                                      \tag{3}
```
Indeed (1) applies to $`K_n(y)`$ with $`\ln D_n\le\Delta`$. The finite powered support has size at most its native analogue, which (2) bounds from above by $`C^d\prod_\sigma U_n(r_\sigma^4)^{1/e}`$. Subtraction from four times (1) bounds
```math
  \sum_\sigma\left(4\ln U_n(r_\sigma)-\frac1e\ln U_n(r_\sigma^4)\right)
    \le \Delta+ O((d+\Delta)\ln(2d)).
```
The ratio $`U_n(r)^4/U_n(r^4)`$ is invariant under $`r\mapsto1/r`$, and is at least $`U_n(t)^3`$ at $`t=\min(r,1/r)`$. Also $`\sum_\sigma\ln U_n(r_\sigma^4)\ge4(n-1)H+u\ln n`$. This proves (3).

In particular any source with at least one neutral conjugate requires $`\Delta\gg\ln n/\ln\ln n`$ for sufficiently large $`n`$. If at least a fixed fraction $`\eta`$ of its conjugates are neutral, then $`1+\Delta\gg\eta d\ln n/\ln(2d)`$. This gives $`\Delta\gg_\eta\ln n`$ even as the degree varies. It applies in particular to Salem numbers. If $`\Delta=o(\ln n/\ln\ln n)`$ the source has no neutral conjugates. It also satisfies $`e=1`$, since for $`e>1`$ the term proportional to $`nH`$ in (3) exceeds its right hand side by the effective degree bound for nontorsion units. More generally each conjugate with $`|\ln r_\sigma|\le1/s`$, $`1\le s\le n`$, contributes $`\ln s-O(1)`$ to the sum in (3). [Voutier's effective estimate](https://arxiv.org/abs/1211.3110)

## A growing loss already forces an exact equality of growth rates

For a unit $`z`$ put $`b(z)=\lim_{j\to\infty}j^{-1}\ln K_j(z)`$, with the limit given by submultiplicativity. There is an absolute $`c_0>0`$ such that for all sufficiently large eligible primes every mark satisfying
```math
                \Delta\le c_0\,
                  \frac{\ln\ln\ln n}{\ln\ln\ln\ln n}                     \tag{4}
```
has an algebraic source $`\alpha`$ as above with no neutral conjugates, $`\mathbb Q(\alpha^4)=\mathbb Q(\alpha)`$ and $`b(\alpha^4)=4\ln M(\alpha)`$. In particular the existence of arbitrarily large eligible primes satisfying this slowly growing allowance is equivalent to the existence of a **bounded** fourth-power ratio on a positive-density set of primes. The threshold and the degree here concern the natural width $`n=\lfloor\log_2p\rfloor`$.

To prove this let $`\beta=\alpha^4`$ and $`W=(1+\Delta)\ln(2d)`$. By (3), in the regime (4) one has $`u=0`$, $`e=1`$ and $`\sum_\sigma\ln U_n(t_\sigma)\le C W`$. Hence each $`U_n(t_\sigma)\le e^{CW}=o(n)`$. For $`0\le t<1`$, $`U_n(t)\ge(1-e^{-1})\min(n,(1-t)^{-1})`$ by $`t^n\le e^{-n(1-t)}`$. It follows for all sufficiently large $`n`$ that
```math
 \prod_\sigma (1-t_\sigma^4)^{-1}
    \le\prod_\sigma(1-t_\sigma)^{-1}\le \exp(C'W).                      \tag{5}
```
This is a joint bound on all the nonneutral denominators at exactly the primes under consideration.

In the order $`\mathbb Z[\beta]`$, consider the finite set $`\mathcal C`$ of elements with coordinate modulus at most $`1/\big||\sigma\beta|-1\big|`$ at each embedding. These bounds cover all intermediate states of the integer recurrence $`z_{k+1}=\beta z_k+\delta_k`$ for $`\delta_k\in\{-1,0,1\}`$ that starts and ends at zero. At contracting places use the past, and at expanding places use the future divided by the corresponding powers of $`\sigma\beta`$. They also cover the carries at a cut of a binary word. Indeed two decompositions with the same sum have $`v-v'=\beta^{-j}(w'-w)`$ where $`v,v'`$ are higher-block endpoints and $`w,w'`$ use the first $`j`$ sites. At contracting places use $`v-v'`$, and at expanding places use the rescaled difference $`w'-w`$.

Write $`N=|\mathcal C|`$. To count it, thicken by the power-basis fundamental cell for $`\beta`$. If $`r=|\sigma\beta|`$, the radius after thickening is at most
```math
            (1+d)\max(1,r)^d(1-\min(r,r^{-1}))^{-1}.
```
The last denominator is one of those in (5). The volume and covolume bounds from (2), using $`M(\beta)=M(\alpha)^4=O(1)`$, give $`1\le N\le e^{C W}`$. Every fiber of binary concatenation at a fixed cut has size at most $`N`$, by comparing its pairs with a fixed pair. Therefore
```math
  j b(\beta)\le\ln K_j(\beta)\le j b(\beta)+\ln N                       \tag{6}
```
at all positive widths. This follows by iterating both bounds for $`K_{j+k}`$ and taking limits.

The number $`\lambda=\exp b(\beta)`$ is an algebraic integer of degree at most $`J=2^{3N}`$ and all its conjugates have modulus at most two. Read each word from its highest digit first. A nondeterministic finite automaton guesses a second word, updates the carry $`z\mapsto\beta z+(a-b)`$ and tracks the three possible lexicographic comparisons of the prefixes. Retain only states in $`\mathcal C`$. Starting at zero, accept when the guessed word is lexicographically smaller and the final carry is zero. Every genuine equality path remains within the indicated carry bounds, and an accepting path witnesses an equality. Determinize by tracking the subset of the at most $`3N`$ states and complement the accepting sets. The resulting language contains precisely one least word per binary endpoint at every fixed width. Its deterministic adjacency matrix has nonnegative integer entries and row sums at most two, even after discarding states that are unreachable or cannot reach acceptance. The limsup of the accepted word counts to the power $`1/j`$ is the largest spectral radius of a strongly connected component of this trimmed graph. It equals $`\lambda`$ by the existence of $`b`$. Such a component has an integer characteristic polynomial of degree at most $`J`$ and all its eigenvalues have modulus at most two. [Arithmetic automata at hyperbolic bases](https://dmtcs.episciences.org/articles/389/download#page=8)

Put $`\mu=M(\alpha)^4=M(\beta)`$. It is an algebraic integer of degree at most $`2^{d+1}`$, since it is a signed product of expanding conjugates and its conjugates are signed products of subsets of the same roots. These have moduli at most $`M(\beta)=O(1)`$. The embedding box gives $`\lambda\le\mu`$. If $`\lambda<\mu`$, take the norm of $`\mu-\lambda`$ in their compositum. All its conjugate factors are bounded above by an absolute constant, and the absolute norm is a positive integer. It follows, after increasing absolute constants, that
```math
    4H-b(\beta)\ge\exp(-C 2^{d+1}J)
                 \ge\exp\big(-\exp(\exp(C'W))\big).                      \tag{7}
```
On the other hand $`K_n(\beta)\ge K_n(y^4)=K_n(y)^4e^{-\Delta}`$, and (1) gives $`\ln K_n(y)\ge (n-1)H-O(W)`$. Thus (6) gives $`0\le 4H-b(\beta)\le C W/n`$. Choosing $`c_0`$ in (4) sufficiently small gives $`C'W\le\tfrac12\ln\ln\ln n`$ in (7). Its lower bound then exceeds $`CW/n`$ for sufficiently large $`n`$. Therefore $`b(\beta)=4H`$.

Any single recovered source with this equality gives a bounded fourth-power ratio along positive-density high-order split primes. The binary alphabet implies $`4H\le\ln2`$, with strict inequality since $`M(\alpha)^4`$ is a unit. Its hyperbolic embedding box gives $`K_j(\alpha)\ll_\alpha e^{jH}`$, while submultiplicativity gives $`K_j(\beta)\ge e^{4jH}`$. Both binary partitions transfer exactly for all sufficiently large reducing primes. Conversely a bounded ratio meets (4) eventually. In particular, if there is no such critical hyperbolic unit, then every sufficiently large prime and every high-order mark must have $`\Delta> c_0\ln\ln\ln n/\ln\ln\ln\ln n`$. This alternative leaves open the existence of the critical units and the uniform bound on the original binary rate. [Bounded-ratio classification and prime transfer](how-much-a-powered-binary-word-forces-at-the-original-multiplier.md#exact-characterization-of-bounded-loss-at-a-fixed-power)

## Reading the neutral dimension from three widths

For a fixed unit, let $`A_{k,L}=|L(S_k-S_k)|`$ with an integer $`L\to\infty`$. There is $`c_\alpha>0`$ such that along every sequence with $`k,L\to\infty`$,
```math
                A_{k,L}=(c_\alpha+o(1))L^d e^{kH}k^u .
```
Rounding after division by the monic minimal polynomial in the full embedding space gives $`(L-O_\alpha(1))Z_k\cap\Lambda\subseteq L(S_k-S_k)\subseteq LZ_k\cap\Lambda`$. The fundamental tile contained in $`Z_k`$ gives $`A_{k,L}=L^d\mathrm{vol}(Z_k)(1+O_\alpha(1/L))`$, uniformly in $`k\ge d`$.

To analyze the zonotope, normalize the contracting coordinates by the identity, the expanding coordinates by multiplication by their conjugates to power $`-k`$, and the neutral coordinates by $`1/k`$. The normalized bodies converge in Hausdorff distance to a Cartesian product of three bodies. The contracting factor is the convergent series of symmetric segments on the forward contracting powers. The expanding factor uses the inverse powers beginning at exponent $`-1`$. The neutral factor is the average of the projected symmetric segment over the compact closure of the cyclic group of neutral rotations. Cesàro averages along this rotation converge to Haar measure. On the unit sphere of the dual neutral space the segment support functions are uniformly Lipschitz, giving convergence uniform in direction. To separate the factors, keep the first and last $`J`$ sites for the contracting and expanding factors. Their combined neutral contribution is $`O(J/k)`$. All the discarded contracting and expanding contributions are exponentially small in $`J`$, by geometric summation. Let $`k\to\infty`$ and then $`J\to\infty`$. Each factor has nonempty interior in its own span. The projected powers span it by the full power basis, and a neutral direction with zero averaged support function annihilates the entire rotation orbit by continuity. The limiting volume is therefore positive. The determinant of the rescaling has modulus $`e^{-kH}k^{-u}`$, proving the asymptotic.

For $`3H<\ln2`$ and any integer $`L=L(n)\to\infty`$ with $`\ln L=o(n)`$, all three wide-digit partitions at widths $`n,2n,3n`$ agree with their modular reductions at sufficiently large reducing primes and natural width $`n=\lfloor\log_2 p\rfloor`$. Every nonzero native difference there has norm at most $`(6Ln)^d e^{3nH}<p`$. Thus the three finite counts measured with the same $`L`$ satisfy
```math
       \frac{A_{3n,L} A_{n,L}}{A_{2n,L}^2}\longrightarrow(3/4)^u .
```
Rounding its logarithm divided by $`\ln(3/4)`$ recovers $`u`$ eventually. For the limiting Salem volume in its customary conjugate coordinates see the separate derivation. [Salem volume constant](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-volume-constant-and-missing-binary-words-at-a-salem-number.md)
