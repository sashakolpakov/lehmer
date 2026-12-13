# Which sparse sums of a slow power list have fast binary powers?

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with logarithmic Mahler measure $H$ and absolute logarithmic Weil height $h=H/d$. Take an integral Laurent polynomial
```math
 F(Z)=\sum_{i=1}^s c_i Z^{k_i},\qquad
 c_i\ne0,\qquad |k_i|\le T,
```
with distinct exponents and $T\ge1$. Exclude signed monomials $\pm Z^k$. There is an absolute $c>0$ such that
```math
              T h\,s^2\ln^4(2s)\le c
 \quad\Longrightarrow\quad
 \text{all binary sums of the powers of }F(\alpha)
 \text{ are distinct at every width}.                                      \tag{1}
```
There is no bound on the sizes of the integer coefficients. In particular, taking $c_i=1$ gives multipliers that are themselves ordinary subset sums of the original list when the exponents are nonnegative. The conclusion concerns their ordinary binary powers with each site used at most once. Earlier results estimated the Mahler measure or the large binary Fourier coefficients at polynomial images. [Polynomial images and their Fourier frequencies](../2026-12-12/which-polynomial-images-can-inherit-many-large-fourier-frequencies.md)

## Angular orthogonality on a growing set of exponents

For any nontorsion algebraic unit $\gamma$ of degree $D$ and small absolute height $v$, the average over embeddings satisfies
```math
 \left|\mathbb E_\sigma\frac{\sigma\gamma}{|\sigma\gamma|}\right|
 \ll \sqrt{v+\ln(2D)/D}+v\ll\sqrt v\,\ln^2(2/v).                    \tag{2}
```
For the first estimate, use the reflected logarithmic kernel bound on the minimal polynomial of $\gamma$, keeping its first Fourier coefficient and taking the radial parameter $1-1/D$ for $D\ge2$. The squared reflected coefficient divided by $D^2$ is $O(v+\ln(2D)/D)$, and replacing the reflected conjugates by their phases costs at most $2v$ in the mean. The second estimate follows from Dobrowolski's lower bound $Dv\gg1/\ln^3(2D)$. If $D\le1/v$, this gives $1/D\ll v\ln^3(2/v)$. If $D>1/v$, use the eventual decrease of $\ln(2D)/D$. Finite small degrees are absorbed into the constants. [Reflected logarithmic kernel and phase estimate](../2026-12-12/which-polynomial-images-can-inherit-many-large-fourier-frequencies.md) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

Put $u=Th$ and $z_\sigma=\sigma\alpha/|\sigma\alpha|$. In the normalized Gram matrix of the columns $z_\sigma^{k_i}$, an off-diagonal entry is the *first* angular coefficient of $\alpha^{k_i-k_j}$, a nontorsion unit of height at most $2u$. Each of its embeddings occurs equally often in the ambient field. Thus (2) bounds each such entry by $C\sqrt u\ln^2(2/u)$ for sufficiently small $u$. The diagonal entries equal one. Consequently the normalized mean square of $\sum_i c_i z_\sigma^{k_i}$ is at least
```math
 (1-Cs\sqrt u\ln^2(2/u))\sum_i c_i^2 .
```
Let the good embeddings satisfy $T|\ln|\sigma\alpha||\le1$. The omitted fraction is at most $2u$ since $\mathbb E|\ln|\sigma\alpha||=2h$. Omitting them loses at most $2us\sum_i c_i^2$ in mean square. On the good embeddings, $|r^{k_i}-1|\le eT|\ln r|$ for $r=|\sigma\alpha|$. Cauchy–Schwarz and $T^2|\ln r|^2\le T|\ln r|$ give
```math
 \mathbb E_\sigma {\bf1}_{\rm good}
   \left|F(\sigma\alpha)-\sum_i c_i z_\sigma^{k_i}\right|^2
 \le 2e^2su\sum_i c_i^2.
```
If $u s^2\ln^4(2s)\le c$ with $c$ sufficiently small, both $s\sqrt u\ln^2(2/u)$ and $su$ are uniformly small. For the first expression use its monotonicity in $u$ near zero and substitute $c/(s^2\ln^4(2s))$; the resulting supremum tends to zero with $c$. The triangle inequality for the square root of the mean square therefore gives
```math
 \mathbb E_\sigma {\bf1}_{\rm good}|F(\sigma\alpha)|^2
                  \ge 0.9\sum_i c_i^2 .
```
When $\sum_i c_i^2\ge5$, some conjugate has absolute value greater than two. At such a conjugate the largest differing binary digit dominates all preceding digits, which proves (1) in this range. Applying (2) to the minimal polynomial of the *difference power* is what permits $T$ to exceed $d$ here.

## The coefficient vectors of squared length at most four

A monomial $c_1Z^{k_1}$ with $|c_1|\ge2$ has a conjugate of modulus at least two by the unit norm. For the remaining cases there are between two and four coefficients, all in $`\{-1,1\}`$. We show that an absolute upper cutoff on $u$ suffices. Suppose there were failures with $u\to0$. Pass to a subsequence with a fixed coefficient vector. For each integer vector $m\in\mathbb Z^s$, pass diagonally to a further subsequence on which $m\cdot k$ is identically zero or always nonzero eventually. The eventual relations form a saturated subgroup $L$ of $\mathbb Z^s$. In the second case $\alpha^{m\cdot k}$ is nontorsion and has height at most $`\|m\|_1u`$, so its mean phase tends to zero by (2). The phase tuples therefore converge in distribution to Haar measure on the compact torus with character group $\mathbb Z^s/L$. This follows by testing all the characters and then approximating continuous functions by trigonometric polynomials. The full conjugate tuples have the same limit since the mean total absolute log modulus of all their coordinates is at most $2su$.

The coordinate characters on this torus are distinct by the distinctness of the exponents. Its character group is free. Choose an integer homomorphism to $\mathbb Z$ separating the finitely many coordinate characters, equivalently a circle subgroup where they give distinct integer powers. Write $f$ for the resulting signed Laurent polynomial on the circle. With two terms it vanishes somewhere and is nonzero nearby. With four terms its mean square is four and its modulus is nonconstant, since the Fourier coefficient of $|f|^2$ at the difference of its extreme exponents is nonzero. Hence its maximum exceeds two. With three terms whose exponents do not form an arithmetic progression, the three positive differences are distinct, giving $\int |f|^4=15$ and $\int |f|^2=3$. Its squared maximum is at least five. On an arithmetic progression with equally signed endpoints a choice of the common phase makes the modulus three. For opposite endpoint signs take the common phase to be $i$, giving modulus $\sqrt5$.

In each case a relatively open set of positive Haar measure on the whole torus has $0<|\sum_i c_i z_i|<1/2$ or $|\sum_i c_i z_i|>2$. Convergence gives a conjugate satisfying the same strict inequalities, for all large indices of the alleged failures. A nonzero base of modulus below $1/2$ also has distinct binary sums by the lowest differing digit. This contradiction proves the uniform cutoff and completes (1).

## Consequence on the original prime cycle

Let $n=\lceil\log_2p\rceil$ and $\mathop{\rm ord}_p(x)>2n^2$. Write $b$ for the maximum size of a dissociated subset of the $n$ sites, meaning that its binary sums are distinct. Prescribe any integer bounds $s_n,T_n,B_n\ge1$ with
```math
 s_n\ln\big((2T_n+1)(2B_n+1)\big)=o(n).
```
On a relative-density-one set of primes, simultaneously for all sufficiently low-rank marks $b\le c_0 n$, choose the nontorsion unit $\alpha$ supplied by the rank lift. It has $H\ll b/n$, degree $d\le n$, and $\alpha\mapsto x$ at a degree-one prime. For every eligible Laurent polynomial with at most $s_n$ terms, exponents bounded by $T_n$, coefficients bounded by $B_n$, and satisfying (1) at this unit, write $C_m(F(x))$ for the collision probability of fair binary words of width $m\le n$. Then, simultaneously for those images,
```math
 0\le C_m(F(x))-2^{-m}\le
 p^{-1}\exp\!\left[O\!\left(1+b^2/n+
   s_n\ln((2T_n+1)(2B_n+1))+\ln n\right)\right].                       \tag{3}
```
This includes all marks of rank $b=o(n)$, with no order assumption at the image. An exponent outside the original window gives a Laurent evaluation at the same prime. For ordinary subsets use only exponents in $[0,n)$. [Lift at the observed rank and its polynomial catalogue](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

To see (3) use dyads $2^{n-1}<p<2^n$. For each rank ceiling $r\le c_0 n$ the list of potential sources has size $\exp(O(1+r^2/n))$ and depends only on $n,r$, by the degree and measure bounds and their polynomial count. The number of possible images per source is at most $(1+(2T_n+1)(2B_n+1))^{s_n}$. Retain source-image pairs satisfying (1), excluding signed monomials. For any nonzero difference polynomial $W$ of two binary words, $W(F(\alpha))$ is a nonzero algebraic integer. Its absolute norm has logarithm at most
```math
 d\ln(2m)+(m-1)\big[d\ln(s_n B_n)+2T H\big],
```
where $T=\max(1,\max_i|k_i|)$ is the actual exponent bound. This follows by bounding each embedding and using $\sum_\sigma |\ln|\sigma\alpha||=2H$. Condition (1) ensures $T H=O(d)$. The number of prime divisors in the dyad is at most this log bound divided by $(n-1)\ln2$. There are at most $d$ reducing marks per prime. Averaging this count over the two words, assigning weight zero to the diagonal, bounds the dyadic sum of excess collision probabilities by a polynomial in $n$ per source and image. Here $\ln(s_nB_n)=O(n)$ by the menu hypothesis. Summing over the menus and rank ceilings, then applying Markov's inequality with a sufficiently large fixed polynomial safety factor, leaves $O(2^n/n^3)$ exceptional primes in the dyad and proves (3). This is the same weighted norm sieve as for integral neighbors, with the diagonal term established here for sparse Laurent images. [The neighboring-multiplier comparison](../../solved-conjectures/research/lehmer-mahler-measure/why-a-fast-neighbor-cannot-supply-a-geometric-lane-at-a-slow-multiplier.md)

In particular, on the retained primes, for any sequence with $b=o(n)$ all the tested images have at least $p^{1-o(1)}$ ordinary binary sums of width $n$, by Cauchy–Schwarz. At width $m\le(1-\epsilon)n$ for fixed $\epsilon>0$, the fraction of input words sharing their output with any different word is at most $2^m(C_m-2^{-m})=p^{-\epsilon+o(1)}$. For fixed sparsity, all choices with $T=O(n/b)$ meet (1) eventually along such a sequence. Indeed $T h\ll1/d$ and $d\to\infty$ by bounded-degree finiteness. Any original word with subexponential support has $b=o(n)$ since it has at least $2^b$ outputs. The nearly full count concerns binary sums at the new multipliers $F(x)$. Obtaining exponential growth at $x$ itself remains open.

## Choosing the next multiplier by a fair subset sum at every prime

There is a different estimate that holds at every sufficiently large prime and uses the actual fair sum on the entire current word. Starting from any eligible $x_0$, draw $x_{i+1}$ as a fair binary sum of the first $n$ powers of $x_i$, independently at each new word. Write $b_i=b_n(x_i)$. There are absolute constants $a,c_1,c_2>0$ such that, conditional on any eligible current multiplier,
```math
 \Pr\left(\mathop{\rm ord}_p(x_{i+1})\le2n^2
       \ \text{or}\ x_{i+1}=0
       \ \text{or}\ b_{i+1}< a\sqrt{nb_i}\right)\le e^{-c_1 b_i}.           \tag{4}
```
The order condition is read only at nonzero residues. To see this, condition on the bits outside a dissociated set of $b_i$ sites. Every atom of $x_{i+1}$ has mass at most $2^{-b_i}$. The rank census cited above bounds the number of eligible residues with $b_n(y)\le r$ by $\exp(K(1+r^2/n))$ for $r\le c_0 n$. Take $r=\lfloor a\sqrt{n b_i}\rfloor$ with $a\le c_0$ and $Ka^2<(\ln2)/2$. There are $O(n^4)$ residues of order at most $2n^2$, by counting the roots of $T^j-1$ for all $j$ up to the cutoff. Since eligible marks have $b_i\gg n/F(n)\gg\ln n$, multiplication by the atom bound gives (4).

On the successive successful draws,
```math
 \frac{b_j}{n}\ge a^{2(1-2^{-j})}\left(\frac{b_0}{n}\right)^{2^{-j}} .
```
Take $j=\lceil\log_2(1+\ln(n/b_0))\rceil$. The right-hand side is at least $a^2/e$ for $0<a<1$. A union bound in (4), using the all-prime bound $b_i\gg n/F(n)$ at every eligible mark, gives failure probability at most $j\exp(-c_2n/F(n))$. Thus after at most $O(1+\ln\ln F(n))$ successive subset sums the resulting multiplier has exponentially many distinct binary sums, with probability tending to one uniformly in the original multiplier. The initial multiplier is the one whose growth is required for Lehmer's conjecture.
