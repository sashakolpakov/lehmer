# How many values a random XOR-label determinant takes in a prime cycle

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. For a binary word of length $`k`$ define $`T_k(u)=\sum_{i=0}^{k-1}u_ix^i`$. Write $`Y_k`$ for its number of distinct values, $`Y=Y_n`$ and $`g=(\ln Y)/n`$. Choose any largest fiber $`F=T_n^{-1}(y)`$. Independently and uniformly sample $`h`$ row words $`U_a`$ and $`h`$ column words $`V_b`$ from $`F`$, with replacement. Form the matrix over the prime field

~~~math
                       C_{ab}=T_n(U_a\oplus V_b),
                 \qquad 1\le a,b\le h,
~~~

where $`\oplus`$ adds individual bits modulo two. The following theorem counts determinant values and gives the probabilities of all positive rank thresholds. [Earlier singularity test](low-rank-agreement-with-xor-labels-in-an-ordinary-prime-fiber.md#a-test-on-determinants-of-the-actual-labels)

**Theorem.** Consider any sequence of such primes tending to infinity with $`g\to0`$. Assume that some fixed $`0<\eta<1`$ works throughout the sequence, in the sense that at each prime there is an integer $`1\le m\le n/(\ln n)^4`$ with $`Y_m\le 2^{(1-\eta)m}`$. Uniformly for integers $`2\le h\le\min(\ln\ln n,g^{-1/4})`$ and $`1\le j<h`$,

~~~math
 \begin{aligned}
 \Pr(\mathop{\mathrm{rank}}_{\mathbb F_p} C\le j)
       &=Y^{-(1+o(1))h(h-j)},
 \\ \max_{z\in\mathbb F_p}\Pr(\det C=z)
       &=Y^{-(1+o(1))h},
 \\ |\{z\in\mathbb F_p:\Pr(\det C=z)>0\}|
       &=Y^{(1+o(1))h}.
 \end{aligned}                                                     \tag{1}
~~~

In particular the probability of a zero determinant is $`Y^{-(1+o(1))h}`$. The $`h`$th power in the support estimate counts distinct elements of the original prime field. The short-width assumption is an additional condition on the multiplier.

## Lifting every label and determinant at this prime

The width-$`m`$ hypothesis gives a nonzero signed difference polynomial vanishing at $`x`$. Trim its zero end coefficients and choose the sign so that it is monic with constant coefficient $`\pm1`$. It has an irreducible integer factor $`P`$ vanishing at $`x`$ modulo $`p`$. Let $`\alpha`$ be a root, $`K=\mathbb Q(\alpha)`$, $`d=\deg P`$ and $`H=\ln M(P)`$, where $`M`$ is Mahler measure. Then $`d\le m`$ and $`H\le(\ln m)/2`$, by Jensen and the squared coefficient norm bound for the signed polynomial. A cyclotomic factor $`\Phi_t`$ vanishing at $`x`$ has $`\mathop{\mathrm{ord}}_p(x)\mid t`$, so $`t\ge n`$. But $`\varphi(t)\ge t/(1+\log_2t)\gg n/\ln n`$ in this range, larger than $`m`$. Indeed the $`i`$th distinct prime divisor of $`t`$ is at least $`i+1`$, so the product for $`t/\varphi(t)`$ is at most one plus the number of distinct prime divisors. Thus $`\alpha`$ is a nontorsion unit.

The absolute norm of any nonzero signed difference of width $`k`$ at $`\alpha`$ is at most $`k^d e^{(k-1)H}`$. Vanishing at $`x`$ implies divisibility of that norm by $`p`$, by the resultant with $`P`$. At $`k=m`$ the logarithmic bound is $`O(m\ln m)=o(n)`$, so both endpoint partitions agree exactly. The native support bound gives $`\ln Y_m\ge m I(H)`$, where

~~~math
 I(H)=\tfrac12\big((1+v)\ln(1+v)+(1-v)\ln(1-v)\big),
                         \qquad v=\sqrt{1-e^{-2H}}.
~~~

Since $`I`$ increases to $`\ln2`$, we obtain $`H\le C_\eta`$. At width $`k=\lfloor c_\eta n\rfloor`$ choose $`0<c_\eta\le1`$ so small that $`d\ln n+kC_\eta<\ln p`$ eventually. This gives exact lifting there and $`k I(H)\le\ln Y`$, so $`H\to0`$. Now the partitions agree at the full width $`n`$, and $`I(H)\le g`$. Since $`I(H)=H+O(H^2)`$ at zero, $`H=O(g)`$. All these statements hold for the same reducing factor. [Native support bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Use one embedding $`\sigma`$ for each real place or complex pair and put $`w_\sigma=1`$ or $`2`$ respectively. All native endpoints belong to $`\mathcal O_K`$ and lie in the box $`B`$ defined by $`|\sigma a|\le R_\sigma`$, where

~~~math
       R_\sigma=n\max(1,|\sigma\alpha|)^{n-1},\qquad
       T=\prod_\sigma R_\sigma^{w_\sigma}=n^d e^{(n-1)H}.
~~~

In $`\rho B`$ the number of algebraic integers is at most $`3^d T\rho^d`$ whenever $`T\rho^d\ge1`$. Indeed, in the norm $`\max_\sigma |\sigma a|/(\rho R_\sigma)`$ their spacing is at least $`(T\rho^d)^{-1/d}`$ by the norm of a nonzero difference. Compare volumes of disjoint balls of half that radius. In particular $`Y\le3^dT`$. The all-prime bound for the largest dissociated subset of sites gives $`g\gg(\ln\ln n/\ln n)^3`$, since the $`b`$ sites of such a subset provide $`2^b`$ endpoints. Consequently

~~~math
 E=\frac{d\ln n}{ng}\ll(\ln\ln n)^{-3},\qquad
 \left|\frac Hg-1\right|\ll g+E,\qquad
 \ln T\le nH+d\ln n.                                                \tag{2}
~~~

[All-prime dissociated-rank bound](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

Each $`k`$-rowed minor of an array of native endpoints has conjugate magnitudes at most $`k! R_\sigma^k`$. For $`1\le k\le h`$ any nonzero difference of two such minors has norm at most $`2^d(k!)^dT^k<p`$ eventually, uniformly in the theorem. Indeed $`hH=o(1)`$, $`hd\ln n/n=o(1)`$ and $`d\ln(h!)/n=o(1)`$. Thus reduction preserves ranks and is injective on attained determinant values. The image under reduction is well defined on all these minors since they are in $`\mathbb Z[\alpha]`$.

## Counting matrices of bounded rank over the number field

For all $`h\ge2`$ and $`0\le l<h`$, the number of $`h`$-by-$`h`$ integral matrices with entries in $`B`$ of rank exactly $`l`$ over $`K`$ is at most

~~~math
             T^{hl}\exp\big(O(dh^2+h\ln(2+\ln T))\big).              \tag{3}
~~~

The constants here are absolute. The rank-zero matrix is unique. For positive rank, write $`W\subset K^h`$ for the column span and $`\Lambda=W\cap\mathcal O_K^h`$. Let $`\rho_i`$ be the smallest radius for which $`W\cap(\rho_i B)^h`$ contains $`i`$ independent integral vectors over $`K`$. They lie in $`[T^{-1/d},1]`$ by the scalar norm bound and the spanning columns.

Group the spaces by dyadic bins $`q_i<\rho_i\le2q_i`$. There are at most $`\exp(O(h\ln(2+\ln T)))`$ choices of bins. Choose successively $`l`$ independent vectors, the $`i`$th in $`(2q_i B)^h`$. Counting their coordinates bounds the number of spaces in the bins by $`\prod_{i=1}^l(3^d T(2q_i)^d)^h`$.

The number of points of $`\Lambda`$ in $`(2B)^h`$ is at most $`\prod_{i=1}^l(8/\rho_i)^d`$. To see this, refine their residue classes modulo $`2^a\Lambda`$ for $`a=0,1,\ldots`$. In one class, subtract a representative and divide by $`2^a`$. The differences lie in $`\Lambda\cap(2^{2-a}B)^h`$. Their integer span has rank at most $`d\,|\{i:\rho_i\le2^{2-a}\}|`$, since its $`K`$-span has dimension at most the cardinality displayed. Its image modulo $`2\Lambda`$ has cardinality at most $`2^k`$ when that rank is $`k`$. Multiplying the bounds for the numbers of child classes gives the claim. All points separate after finitely many refinements. Counting $`h`$ columns and multiplying by the number of spaces cancels all the $`q_i`$ up to a factor $`\exp(O(dh^2))`$, proving (3).

For every prescribed nonzero determinant $`w\in K`$, its number of matrices obeys the same bound (3) with $`l=h-1`$. The first $`h-1`$ columns are independent and span a space $`W`$ of that dimension. Once they are fixed, the last column ranges over a translate of $`W`$. Subtracting any one integral representative in $`B^h`$ places the remaining differences in $`\Lambda\cap(2B)^h`$. The same column count and the same cancellation therefore apply. For determinant zero sum (3) over $`0\le l\le h-1`$.

## The probability of prescribing every entry

Put $`e^{-r}=|F|/2^n`$. Exact transfer identifies $`F`$ with one native fiber. In the full cube draw the $`2h`$ vertex words of the complete bipartite graph independently. The probability of prescribing all their ordinary endpoints and all $`h^2`$ XOR endpoints is at most $`J(s_h)^{h^2+2h}`$, where $`\widehat{\mathbb Z[\alpha]}`$ carries Haar probability and

~~~math
 s_h=\frac{\pi^2}{8(h^2+2h)},\qquad
 J(s)=\int_{\widehat{\mathbb Z[\alpha]}}
    \exp\left(-s\sum_{i=0}^{n-1}\|\chi(\alpha^i)\|^2\right)\,d\chi.
~~~

Here $`\|\cdot\|`$ is distance to the nearest integer. Inverting all endpoint constraints gives one independent character per vertex and edge. At a bit position the Fourier phase is a product of linear sign phases at the vertices and quadratic sign phases on the edges. To bound its mean for a selected edge, condition off both endpoints and apply the two-by-two phase matrix bound. For a selected vertex integrate its sign first, then average the squared cosine over its independent neighbor signs. Both estimates bound the single-site mean in modulus by $`\cos(\pi\|2z\|/2)\le\exp(-\pi^2\|2z\|^2/8)`$ for that selected character value $`z`$. Take the geometric mean over all $`h^2+2h`$ individual selections. Independence of sites and invariance of Haar measure under doubling give the claimed power of $`J`$. Conditioning all vertex words to belong to $`F`$ costs $`e^{2hr}`$. [Fourier argument for prescribed vertex and edge endpoints](low-rank-agreement-with-xor-labels-in-an-ordinary-prime-fiber.md#sampling-an-entire-hypercube) · [Two-by-two phase bound](the-spectral-norm-of-xor-labels-in-a-largest-prime-fiber.md#a-cycle-with-both-the-vertex-and-edge-labels-prescribed)

The native Gaussian estimate gives $`J(s_h)\le\exp[-nH(1-Ce^{-c/(h^2H)})]`$ when $`h^2H`$ is sufficiently small, with absolute constants. Here $`h^2H=O(\sqrt g)\to0`$. Each prescribed array of actual prime labels thus has probability at most

~~~math
   \exp\big(2hr-(h^2+2h)nH(1-Ce^{-c/(h^2H)})\big).                 \tag{4}
~~~

[Gaussian estimate for power progressions](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md#pinning-the-vertices)

Multiply (4) by the count (3), summed through $`l=j`$, and use $`r\le\ln Y`$ since $`F`$ is largest. In the exponent after division by $`h(h-j)\ln Y`$, the upper bound is $`-1+o(1)`$. More explicitly, (2) bounds the additive error there by an absolute constant times

~~~math
                 g+hE+h e^{-c'/(h^2g)}+\frac{\ln(2n)}{ng}.
~~~

The same error bound applies after division by $`h\ln Y`$ for any prescribed nonzero determinant, using (3) at $`l=h-1`$. All errors tend to zero uniformly on the stated range. For the rank lower bound, condition on the row words. Each independent column of labels has a distribution on at most $`Y^h`$ possible vectors. The probability that the first $`h-j+1`$ columns are identical is at least $`Y^{-h(h-j)}`$ by convexity, and that event implies rank at most $`j`$. This proves the first line of (1). In particular the atom at zero matches the upper exponent for the largest determinant atom.

The inverse largest-atom bound gives the lower bound on determinant support. Its upper bound follows by scalar packing in the box with radii $`h!R_\sigma^h`$, giving at most $`3^d(h!)^d T^h=Y^{(1+o(1))h}`$ as an upper estimate by (2). This proves (1). The theorem quantifies the arithmetic spread of the determinant under its hypotheses. A uniform positive lower bound for $`g`$ remains open.

## Fixed units and the absolute norm of the determinant

Fix a nontorsion algebraic unit $`\alpha`$, its field $`K`$ and an integer $`h\ge2`$. Assume $`hH<\ln2`$ and $`h^2H`$ is sufficiently small for the Gaussian estimate. At every sufficiently large scalar reduction of this unit with natural binary width, the norm bound on differences gives the same partition and the same determinants and ranks as at $`\alpha`$. In this fixed-unit regime the short-width hypothesis is unnecessary. Here $`\ln T=nH+O_K(\ln(2n))`$ and $`nI(H)\le\ln Y\le nH+O_K(\ln(2n))`$. Substitution in (3) and (4) gives

~~~math
 \begin{aligned}
 \Pr(\mathop{\mathrm{rank}} C\le j)
    &\le Y^{-h(h-j)+O(h^2 e^{-c/(h^2H)})+o_{\alpha,h}(1)},
 \\ \max_z\Pr(\det C=z)
    &\le Y^{-h+O(h^2 e^{-c/(h^2H)})+o_{\alpha,h}(1)} .
 \end{aligned}
~~~

The first inequality holds for $`0\le j<h`$. The repeat-column lower bound in (1) applies for $`1\le j<h`$. The constants in the Gaussian error are absolute.

The nonzero native determinants also give an integer-valued statistic. Let $`Z=|N_{K/\mathbb Q}(\det C_{\rm native})|`$, taking zero for a singular matrix. For fixed $`\alpha,h`$, each integer value of $`Z`$ has probability at most

~~~math
              \exp\big(-hnH+O(h^2 nH e^{-c/(h^2H)})+o_{\alpha,h}(n)\big).
~~~

Indeed (3) at $`l=h-1`$ and (4), with $`r\le nH+O_K(\ln(2n))`$, give this upper bound for each native determinant separately. For $`Z=M>0`$ the number of possible determinant values of that norm is $`\exp(o_{\alpha,h}(n))`$, uniformly in $`M`$. There are at most $`\tau(M)^d`$ ideals of norm $`M`$, by factoring each rational prime dividing $`M`$ into at most $`d`$ prime ideals. Here $`\tau`$ counts positive divisors and $`M\le(h!)^d T^h`$, so the elementary divisor bound gives $`\tau(M)^d=\exp(o_{\alpha,h}(n))`$. For each principal ideal the generators in the determinant box differ by units. All their nonzero conjugate moduli lie between $`\exp(-O_{\alpha,h}(n))`$ and $`\exp(O_{\alpha,h}(n))`$, by integrality and the upper radii bounds. Relative to one generator, their logarithmic unit vectors lie in a box of radius $`O_{\alpha,h}(n)`$. Dirichlet's unit theorem bounds their number by a polynomial in $`n`$ for fixed $`K`$. The zero value already obeys the same probability estimate. Consequently for $`C h e^{-c/(h^2H)}<\xi<1`$ with a sufficiently large absolute $`C`$, the probability $`Z\le\exp((1-\xi)hnH)`$ tends to zero exponentially in $`n`$.
