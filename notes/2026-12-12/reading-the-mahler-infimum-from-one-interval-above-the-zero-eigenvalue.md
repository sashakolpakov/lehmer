# Reading the Mahler infimum from one interval above the zero eigenvalue

Write $`H_*=\inf_y\ln M(y)`$ over all nontorsion algebraic units. At each prime $p$ put $n=\lfloor\log_2p\rfloor$, and for $x\ne0$ let
```math
 E_x(h)=\sum_{i\lt n}\sin^2(\pi h x^i/p),\qquad
 B_p(x)=\#\{h\in C_p:1/2\le E_x(h)\le3/2\}.
```
Only the indicated interval contributes. In particular the principal character contributes zero to the count. At the natural width of the ordinary binary list one has
```math
 H_*=
 \liminf_{p\to\infty}\;\min_{\mathop{\rm ord}_p(x)>p^{1/3}}
      \frac1n\ln\frac{p}{1+B_p(x)} .                                    \tag{1}
```
The added one makes every logarithm finite and leaves the limiting answer unchanged. Equivalently, $`1-H_*/\ln2`$ is the sharp upper exponent in base $p$ for the largest annular count. The same equality holds after deleting any set of primes of relative density zero. For every $\epsilon>0$ the minimum in (1) is at least $`H_*-\epsilon`$ at every sufficiently large prime. One can also replace the order condition with $\mathop{\rm ord}_p(x)\ge(\log_2p)^2$.

More generally take an interval $[a_n,b_n]$ of total energy with $0<a_n<b_n=o(n)$, $w_n=\min(1,b_n-a_n)$ and $\ln(1/w_n)=o(n)$. Formula (1) holds for this interval as well. Thus even $[e^{-\sqrt n},2e^{-\sqrt n}]$ gives the same extremal count exponent. The infimum and the assertion that it is positive are distinct questions. Proving any absolute power saving in (1) would give the Lehmer gap.

## An upper bound from integer multiples of the same subset-sum set

For arbitrary steps $v_i$ in $C_p$ let $S$ be their binary subset sums and $L S$ the sum of $L$ copies of $S$. For an even positive integer $L$, any positive $b$, and the associated energy $E$, one has the finite-group bound
```math
       p^{-1}\#\{h:E(h)\le b\}
           \le |L S|^{-1}\exp\!\left(\frac{\pi L}{2}\sqrt{nb}\right).   \tag{2}
```
To verify it give each independent integer digit probability proportional to $\exp(-\pi k^2/g^2)$ with $g>0$, and let $P_0$ be the probability of zero in $C_p$. After a single translation, each point of $L S$ has a representative coefficient vector $u$ with $|u_i|\le L/2$. In its coset add $u$ to each zero-fiber vector. Pairing a zero-fiber vector with its negative gives a hyperbolic cosine factor at least one. Thus each of these distinct cosets has probability at least $P_0\exp[-\pi nL^2/(4g^2)]$. Summing gives an upper bound on $P_0$.

In Fourier variables the one-digit characteristic function at phase $t\in[-1/2,1/2]$ is at least $\exp(-\pi g^2 t^2)$ by Poisson summation and pairing the opposite translated Gaussians. For the list of phases belonging to $h$ their squared sum is at most $E(h)/4$, since $|\sin(\pi t)|\ge2|t|$. Character orthogonality now gives $`P_0\ge p^{-1}\#\{E\le b\}\exp(-\pi g^2 b/4)`$. Taking $g^2=L\sqrt{n/b}$ proves (2).

For the geometric steps one has, for all sufficiently large primes, eligible marks and sufficiently large $L$,
```math
             n^{-1}\ln |L S|\ge H_*-C e^{-c L}-o(1).                   \tag{3}
```
Here the error from rounding the width tends to zero for fixed $L$. The growing-alphabet theorem gives the same bound for $\lceil\log_2p\rceil$ sites; removing the last site costs a factor at most $L+1$. Its constants depend only on this fixed width aspect. The possible saturation at $\ln p/n$ is immaterial since a nontorsion unit of Mahler measure below two exists. Apply (2) at fixed even $L$, take $p\to\infty$ using $b_n=o(n)$, then let $L\to\infty$. This proves the uniform liminf inequality. Since $`H_*<\ln2`$, adding $1/p$ to the counted proportion changes nothing in this upper estimate on its exponential scale. [All-prime growth theorem for integer multiples of the original list](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md) · [Gaussian lattice estimate used there, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

## Sharpness inside the interval

Fix a unit $y$ with $H=\ln M(y)<\ln2$ and degree $d$, and a sufficiently large reducing prime. There are at least $c_y p w_n^d n^{-d}e^{-nH}$ step frequencies $b$ for which $|E(h+b)-E(h)|\le w_n$ at every $h$. For completeness, on the character torus use a symmetric box with embedding radii $c_y w_n/\sum_{i<n}|\sigma y|^i$. The difference of any two characters in one translate of this box changes the list by a total circular distance at most $w_n/\pi$, with the circle measured in turns. Its Haar volume is at least $c'_y w_n^d n^{-d}e^{-nH}$ by the geometric sums and the Mahler product. Averaging translates over the torus places at least $p$ times that volume of the finite characters in one translate. Fix one of them and take the differences. The derivative bound $|d\sin^2(\pi t)/dt|\le\pi$ gives the stated translations in the original finite group.

The sublevel set $`A=\{E<a_n\}`$ contains zero. Adding any of the step frequencies keeps its energy below $a_n+w_n\le b_n$. The resulting sumset is proper since the mean of $E$ over all characters is $n/2>b_n$. Cauchy–Davenport therefore forces at least the number of step frequencies minus one new points beyond $A$, all in the tested interval. This yields $1+B_p(x)\ge p\exp[-nH-o_y(n)]$. On a positive-density family of split primes the reduction has order greater than $p^{1/3}$ by the norm-product sieve. Taking $H$ down to the infimum proves sharpness, including after any density-zero deletion. [Small-step construction and annular count in the finite group](how-additive-frequency-shifts-fill-thin-intervals-in-the-power-spectrum.md) · [The fixed middle interval and prime selection](counting-one-unit-interval-in-the-power-cayley-spectrum.md)

At the fixed interval $[1/2,3/2]$, (2) and (3) also give $`B_p(x)\le p\exp[-nH_*+O(\sqrt n\ln n)]`$ using an even $L$ of order $\ln n$. Here the width adjustment costs $\ln(L+1)$ in the unnormalized estimate. This error is uniform in eligible marks and primes. The fixed-unit lower bound above gives $1+B_p(x)\ge c_y p n^{-d}e^{-nH}$ in the opposite direction. Thus the count probes the logarithmic Mahler measure itself as the source approaches the infimum.

## A polynomial prefactor and a finite inverse

Using the Gaussian atom itself before passing to the digit support improves the uniform upper bound at $b=3/2$ to
```math
    \#\{h:E_x(h)\le 3/2\}\ \le\ p n^{C}e^{-nH_*}                         \tag{4}
```
with an absolute constant $C$. At $b_n=2/(\ln n)^2$ the factor $n^C$ in (4) can even be replaced by $1+O(1/\ln n)$. Counting only $1/(\ln n)^2\le E_x\le2/(\ln n)^2$ still recovers equality of exponents in (1), by the independent fixed-unit annulus lower bound. In these statements (4) counts even the trivial character.

Here are the details underlying the prefactor. For $t\le n$, let $\Lambda_t\subset\mathbb Z^t$ be the index-$`p`$ lattice of coefficient vectors evaluating to zero. Write $`G_g(B)=\sum_{b\in B}e^{-\pi\|b\|^2/g^2}`$. In the stable filtration at a fixed level $v=8$, write $D_0$ for the determinant of its low lattice $\Lambda_0$, $k$ for its codimension, and $\Gamma$ for the orthogonal projection of the full lattice onto the complementary space. In their spans $`e^v\Lambda_0^*`$ and $e^{-v}\Gamma$ have all nonzero sublattice determinants at least one. For $g\ge e^v$ sufficiently large, the proof of the cited Gaussian estimate gives
```math
 \frac{G_g(\Lambda_t)}{G_g(\mathbb Z)^t}
   \le D_0^{-1}\exp[-(v-\ln K_0)k+C n e^{-c g^2}],
 \qquad K_0=(1-e^{-1/(2\mathrm e)})^{-1}.                               \tag{5}
```
Indeed shifted theta sums are bounded by the centered sum, giving numerator at most $G_g(\Lambda_0)G_g(\Gamma)$. Poisson summation on the first factor and the weakly stable estimate bound it by $g^{t-k}D_0^{-1}\exp(Cn e^{-c g^2})$. For the second factor use that $G_g(\Gamma)/g^k$ decreases with $g$ by Poisson summation, and bound it at $g=e^v$ by $(K_0 e^{-v})^k$. The denominator is at least $g^t$. The left side of (5) is the peak modular probability for the Gaussian digits, by Fourier positivity. Appending independent digits cannot increase the peak. [Prefix filtration and theta bounds](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

If a prefix has $k=0$, use it in (5) with $D_0=p$. Otherwise the last equal pair in the prefix filtration provides a prefix with $n-t\le k<n/2$ and a primitive integer polynomial $P$ of degree at most $k$, vanishing at $x$, with $D_0\ge M(P)^{t-k}$. The full determinant $p$ exceeds $D_0e^{vk}$, hence $\ln M(P)<(\ln p)/n$ since $v>2(\ln p)/n$ and $t-k\ge n-2k>0$. An irreducible marked factor $Q$ of $P$ is noncyclotomic by the order condition. Its nonzero extreme coefficients give $`\ln M(Q)\ge H_*`$, whether it is a unit polynomial or has measure at least two. Thus (5) bounds the full Gaussian peak by $`\exp[-nH_*+Cn e^{-cg^2}]`$ in either case, since $v-\ln K_0>2(\ln p)/n$ for large $p$. [Choice of the prefix and determinant bound](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

The Fourier argument above (2) bounds the cumulative count by this peak times $p\exp(\pi g^2 b/4)$. Choose $g^2=A\ln n$ for a sufficiently large absolute $A$. This proves (4) and its smaller-cutoff version. More generally the error in the logarithm is at most $O(n e^{-cg^2}+g^2b)$ for any admissible $g$.

Conversely take $b=2/(\ln n)^2$ and any count $B$ inside this cutoff with $B\ge 2$. The prefix with $k=0$ is impossible for large $n$, as it would force $B\le 1+O(1/\ln n)$. At the equal pair retain the rank term in (5). Since $v-\ln K_0-2\ln M(P)>1$ for large $p$, one obtains
```math
       n\ln M(Q)+\deg Q\le\ln(p/B)+O(1/\ln n).                          \tag{6}
```
When the right side is strictly below $n\ln2$, $Q$ is a nontorsion unit polynomial. Thus a heavily populated low-energy interval yields a quantitative algebraic witness at the same multiplier.

## A direct comparison to the inner ball at the same multiplier

In fact Cauchy–Davenport gives an exact comparison at every prime for any list of nonzero generators. Write $`D(t)=\#\{h:E(h)\le t\}`$. For $0\le a<b<n/2$,
```math
   \#\{h:a\lt E(h)\le b\}\ge D((\sqrt b-\sqrt a)^2)-1.                   \tag{7}
```
Indeed $\sqrt{E(h)}$ is half the Euclidean distance of $(e^{2\pi i h v_j/p})_j$ from the all-ones vector. Multiplication by any such phase vector is an isometry, giving the triangle inequality for frequency addition. Adding the ball at $(\sqrt b-\sqrt a)^2$ to the ball at $a$ stays inside the ball at $b$. The latter is proper because the mean energy is $n/2$. Subtract $D(a)$ after applying Cauchy–Davenport. In particular every interval $[b/2,b]$ contains at least as many characters, up to one, as the ball at $(1-1/\sqrt2)^2 b$. This argument compares the two statistics without changing the multiplier. The Gaussian comparison (2) is the cumulative estimate already available in a matching alphabet convention. [Earlier cumulative spectrum comparison](../2026-12-11/counting-the-lowest-eigenvalues-at-a-cutoff-chosen-before-the-prime.md)

## A degree bound at radii that approach zero faster

At very small upper energy $b$ the filtration level in (5) can itself grow. Write $D(b)$ for the cumulative count just used. Suppose $0<b<1$ and put
```math
       v=\tfrac12\ln\big(1/(A b\ln n)\big)
```
with a sufficiently large absolute $A$. Whenever $v\ge8$ and $D(b)\ge3$, an irreducible nontorsion unit polynomial $Q$ marked at $x$ satisfies, at all sufficiently large primes of the stipulated orders,
```math
       n\ln M(Q)+(v-C)\deg Q\le\ln(p/D(b))+C .                         \tag{8}
```
To check uniformity set $g^2=1/b$ in (5). Before fixing $v$, the low-lattice correction there is bounded by $`2n\exp[-g^2/(2\mathrm e\,e^{2v})]=o(1)`$, since the weakly stable Gaussian inequality applies at scale $e^v/g$. The high-lattice factor stays $(K_0 e^{-v})^k$ and the Fourier cost at the cutoff is $e^{\pi/4}<3$. Thus $k=0$ at any prefix would give $D(b)<3$ eventually. The same last-equal-pair proof works for this $v>2\ln p/n$, giving $\ln M(P)<\ln p/n$ and rank loss at least $(v-\ln K_0-2\ln M(P))k$. Although $\ln p/n$ can slightly exceed $\ln 2$ at floor width, the bound before dropping this rank loss rules out $M(Q)\ge2$: the right side before the additive errors is at most $\ln p-\ln3+\pi/4+o(1)$ and $n\ln2\ge\ln p-\ln2$, while the retained loss at $v\ge8$, $k\ge1$ exceeds one. This proves (8). The constants are absolute and the argument is pointwise in $p,x,b$.

For example choose any $\omega(n)\to\infty$ with $\omega(n)\le\sqrt n$ and use the single interval from $b/2$ to $b$ with $b=\exp[-n/\omega(n)]$. Formula (1) still holds. In (8), $v\ge n/(3\omega(n))$ eventually. Hence a count of at least three within the cutoff gives $\deg Q\le C'\omega(n)$. Applying Dobrowolski's lower bound, with bounded degrees absorbed via Northcott, gives the unconditional all-prime estimate
```math
   1+\#\{h:b/2\le E_x(h)\le b\}
     \le p\exp\!\left[-c n
      \left(\frac{\ln\ln(6\omega(n))}{\ln(6\omega(n))}\right)^3\right]. \tag{9}
```
The constants can accommodate counts below three as well. Taking $\omega(n)$ to diverge more slowly makes the displayed saving decay more slowly, at the cost of moving the tested interval closer to zero. For each such predetermined interval, the missing step for Lehmer is a saving with a fixed positive rate. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)
