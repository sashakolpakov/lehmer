# How many bit flips connect two words at one ordinary endpoint

Fix weights $a_i=x^i$ in an odd prime field, for $0\le i<m$. The following bounds also work for arbitrary weights in an abelian group with injective doubling. Let $U,V$ be independent fair binary words, $S$ their subset-sum map, $K$ its image size and $\rho=\Pr(S(U)=S(V))\ge1/K$. An allowed move changes at most $t$ bits while preserving the exact sum. In connecting $U$ to $V$, freeze every position where they originally agree.

For $1\le t\le m$, the probability that $U,V$ have the same sum and cannot be joined by allowed moves under this restriction is at most

```math
 B_m(t)=2\Pr\{\mathop{\mathrm{Bin}}(2m,1/2)\ge m+t\}
           \le 2\exp(-t^2/m).                                           \tag{1}
```

Thus with $t=\lceil\sqrt{m\log(2K/\eta)}\rceil$, at least a fraction $1-\eta$ of colliding ordered pairs can be joined. If this choice exceeds $m$, one direct move always suffices. In a hypothetical sequence with $\log K=o(m)$ the fraction tends to one with $t=o(m)$, for example on taking $\eta=1/m$. This controls the connectivity of the original binary-word fibers at their observed prime.

## Antipodal components on the disagreement positions

Fix the disagreement set $J$ and its size $j$. On $J$ the signs of $U-V$ are uniform and independent. Consider the fiber of signings whose sum is zero, with edges between distinct signings at Hamming distance at most $t$. Each such signing corresponds to an intermediate binary word taking the common outside bits and the digits $(1+\epsilon_i)/2$ on $J$. Every one of these words has the original endpoint on a collision, because its doubled subtotal on $J$ is $\sum_{i\in J}a_i$ and doubling is injective. Conversely every intermediate word with that endpoint and those outside bits is obtained in this way.

Sign reversal permutes the components. A signing that cannot reach its negative lies in a component paired with a different component. Choose one component from each such pair and call their union $A$. The fraction of defective signings, measured among all signs on $J$, is $2|A|/2^j$. No $u,v\in A$ satisfy $d(u,-v)\le t$, so $A$ has diameter at most $j-t-1$. It is empty for $j\le t$.

For $j>t$, Kleitman's diameter theorem bounds the size of a family of diameter $D<j$ in the binary cube by $\sum_{i=0}^h\binom ji$ if $D=2h$, and by $2\sum_{i=0}^h\binom{j-1}i$ if $D=2h+1$. In the odd case the latter quantity is at most $\sum_{i=0}^{h+1}\binom ji$. With $D=j-t-1$ this gives $|A|/2^j\le\Pr(R_j\ge t)$, where $R_j$ is the sum of $j$ independent fair signs. [Huang, Klurman and Pohoata, Theorem 1.1](https://www.math.emory.edu/~hhuan30/papers/kleitman_HKP.pdf)

Each position lies in $J$ independently with probability $1/2$. Thus mixing $R_j$ over $|J|$ gives the sum of $m$ independent differences of fair bits, with distribution $`\mathop{\mathrm{Bin}}(2m,1/2)-m`$. This proves (1) by Hoeffding's inequality. There is also a self-contained proof of the exponential estimate without the diameter theorem. On a nonempty $A$ use the odd, 1-Lipschitz function $f=(d(\cdot,-A)-d(\cdot,A))/2$. It is at least $(t+1)/2$ on $A$. As the fair bits of an input are exposed, its centered martingale differences are equally likely opposite numbers of magnitude at most $1/2$. Hence $\mathbb E e^{2u f}\le\cosh(u)^j$. By the exponential Markov bound, averaging over $J$ gives an unconditional failure probability at most $2e^{-u(t+1)}\cosh(u/2)^{2m}$. Using $\cosh v\le e^{v^2/2}$ and optimizing at $u=2(t+1)/m$ gives $2e^{-(t+1)^2/m}$.

## One component per endpoint and transfer to a second reading

For an endpoint $y$, let $p_y$ be its ordinary probability and $p_{yj}$ the masses of its components under the $t$-bit moves on the full word cube. Pairs in different full components necessarily fail the restricted path test. Therefore

```math
 \sum_y (p_y-\max_j p_{yj})^2
 \le \sum_y\big(p_y^2-\sum_j p_{yj}^2\big)\le B_m(t).
```

The first inequality follows from $\sum_j p_{yj}^2\le p_y\max_j p_{yj}$. Selecting one largest component per endpoint captures all but a fraction $\sqrt{K B_m(t)}$ of **ordinary fair words** by Cauchy–Schwarz.

In particular, one can form a graph on all binary words using only the list of signed returns on at most $t$ sites. If $C_t$ is the probability that two fair words land in the same component of this graph, then $0\le\rho-C_t\le B_m(t)$. For every fixed $0<\epsilon<1$ and $t=\lfloor\epsilon m\rfloor$, an exponential upper bound $C_t\le e^{-cm}$ therefore gives
```math
                |S_m|\ge\big(e^{-cm}+2e^{-t^2/m}\big)^{-1}.
```
Conversely, if $\rho=e^{-o(m)}$ then $C_t/\rho\to1$. The same estimate holds for the probability of equality of the two readings in $\mathbb Z^m/L_t$, where $L_t$ is the integral span of the same sparse returns. Indeed connection implies equality in this quotient, which implies equality of the original endpoints. This gives a finite graph or integer matrix test at the original mark and requires no catalog of longer signed relations.

There is an exact Laplacian reading of this test. Let $P_t$ be the orthogonal projection onto the kernel of the unweighted graph Laplacian, using counting measure on the binary words. The normalized component indicators form an orthonormal basis of that kernel. Thus $P_t(u,u)=1/|C(u)|$ at the component $C(u)$ containing $u$, and
```math
                     C_t=4^{-m}\sum_u\frac1{P_t(u,u)} .
```
The observable weights each component by the square of its size. Counting the multiplicity of the zero eigenvalue gives each component weight one.

Suppose another additive reading respects every width-$`m`$ signed source return on at most $t$ sites. Its endpoint is constant along every allowed move. The probability that the two words agree at the source but disagree in this other reading is at most $B_m(t)$, simultaneously for all such readings in the sense that the same connected pairs work for all of them. In particular the difference vector of every connected pair lies in the integral lattice generated by the signed returns of size at most $t$ inside its own disagreement set. The signed differences along the path telescope. This conclusion retains any integral index. The path can revisit a site, whereas a decomposition into parts with the original signs permits each site only once. [Bounds for disjoint parts with their original signs](how-an-ordinary-collision-splits-across-its-disagreement-positions.md)

For a concrete numerical test let $x$ be the reduction of an algebraic unit $\alpha$ of degree $d$ at a prime above $p$, with $H=\log M(\alpha)$. If $t^d e^{(m-1)H}<p$, every signed return on at most $t$ sites at $x$ lifts to $\alpha$. Indeed each nonzero native value has nonzero integral norm of absolute value at most the left side, whereas a modular zero makes that norm divisible by $p$. It follows at **this prime** that the ordinary collision probabilities satisfy

```math
                0\le \rho_x-\rho_\alpha\le B_m(t).
```

The largest-component estimate also gives a prediction of the native endpoint from the scalar endpoint with ordinary word error at most $\sqrt{K B_m(t)}$. The degree and measure enter the arithmetic norm test. The combinatorial connectivity bound is independent of both.

## A gain at high-order marks and from independent powers

If the order of $x$ exceeds $2m$, no signed relation has just one or two sites. In any fixed disagreement set of size $j$, the zero signings therefore have minimum Hamming distance at least three. The radius-one balls centered at the points of $A$ in the preceding proof are disjoint, and their union has diameter at most $j-t+1$. For $t\ge3$ the same diameter theorem gives a conditional defective mass at most $2\Pr(R_j\ge t-2)/(j+1)$ when $j>t$. Since $\binom mj/(j+1)=\binom{m+1}{j+1}/(m+1)$ and adding a fair sign diminishes a sum by at most one, averaging proves

```math
 \Pr(\text{collision without a path})\le
 \frac4{m+1}\Pr\{\mathop{\mathrm{Bin}}(2m+2,1/2)\ge m+1+t-3\}.
 \tag{2}
```

Thus high order already saves a factor proportional to the width, up to the displayed shift in the tail. More generally, if no signed return uses at most $2h$ sites, disjoint Hamming balls of radius $h$ give the conditional bound $2\Pr(R_j\ge t-2h)/\sum_{i=0}^h\binom ji$ when $j>t\ge2h+1$. This applies with $h=2$ at a reciprocal nontorsion algebraic unit. Indeed for three or four distinct signed powers $u_i$ with sum zero, reciprocal conjugacy also gives $\sum_i u_i^{-1}=0$. For three terms the $u_i$ are all roots of one polynomial $T^3-c$ and have torsion ratios. For four terms their monic quartic is even and two terms must be opposites. Both are impossible at distinct exponents of a nontorsion unit.

There is a different gain if $b<m$ prescribed sites are dissociated, meaning that their binary sums are all distinct. Project the family $A$ off the $k$ occupied sites of this set. The projection is injective because two signings with the same projection differ only there, and equating their totals gives a signed return on those sites after dividing by two. Its diameter remains at most $j-t-1$, so the diameter theorem in the remaining $j-k$ positions applies with threshold $t-k$. Averaging over their independent occupation gives, for $b<t\le m$,

```math
 \Pr(\text{collision without a path})
 \le 2\mathbb E_{k\sim\mathop{\mathrm{Bin}}(b,1/2)}
    \left[2^{-k}\Pr\{\mathop{\mathrm{Bin}}(2m-2b,1/2)\ge m-b+t-k\}\right]
 \le 2(3/4)^b\exp\big(-(t-b)^2/(m-b)\big).
 \tag{3}
```

In particular one can use an entire power basis for a native reading, or any packet known to be dissociated at the actual prime.

## Sharpness of the exponent for general inputs

Use geometric powers at the order-one mark $x=1$ modulo an odd prime $p$, and compare with the integer sum of the same bits. Every signed return on at most $t=p-1$ sites lifts. An ordinary pair whose integer sums differ by exactly $p$ or $-p$ agrees at the mark and cannot be connected even with arbitrary intermediate positions. Its probability is $2\cdot4^{-m}\binom{2m}{m+p}$. For $\sqrt{m\log m}\ll p\ll m$, Stirling's formula makes its logarithm $-(1+o(1))t^2/m$. Thus the coefficient of $t^2/m$ cannot be increased uniformly. This example uses an order-one mark at widths larger than its prime.

At logarithmic prime width one can see the same limitation for general lists of weights. Choose a prime with $m=\lfloor\log_2p\rfloor$. Take $m-1$ unit weights and a final weight $t$ in the prime field. Compare with the list replacing the final weight by $m$. For $1\ll t\ll m$ every source return supported on at most $t$ sites has zero final coefficient and respects the second reading. Pairs with a nonzero final difference and first subtotal canceling it contribute $\tfrac12 4^{-(m-1)}\binom{2m-2}{m-1+t}$. The same exponent results when $\sqrt{m\log m}\ll t\ll m$. Neither example determines the optimal exponential rate for a high-order geometric list at logarithmic prime width. Equation (2) supplies a polynomial improvement there.

The largest-component estimate has its own sharp example. At $x=1$ modulo $p$, $t=p-1\ge2$, every move preserves the exact Hamming weight and two-site exchanges connect an entire weight layer. For even $m$ and odd $p\le m$, the $p$ consecutive layers centered at $m/2$ supply the unique largest layer in each residue class. The mass missed by keeping these components is the probability that $`|\mathop{\mathrm{Bin}}(m,1/2)-m/2|>(p-1)/2`$. In the preceding moderate-deviation range its logarithm is $-(1+o(1))t^2/(2m)$.

Even a high-order geometric mark at logarithmic width can require a long move for an individual pair under the frozen-position rule. For the golden ratio $\beta$ one has, for every $k\ge1$,

```math
                      1+\sum_{j=1}^{k}\beta^{2j-1}=\beta^{2k}.
```

This follows by telescoping $\beta^{2j}-\beta^{2j-2}=\beta^{2j-1}$. On these $k+2$ sites there are exactly two binary ways to obtain that endpoint. Positivity forces all the lower sites to be occupied when the highest site is empty, and forces all to be empty when it is occupied. A frozen-position path between these two words must flip $k+2$ sites at once. With the other sites available one can instead successively add the two lower powers and replace them by the next power, three sites per move. On the positive-density high-order prime reductions in the linked golden-ratio calculation the full labeled partition is native, so this example works with $k=\lfloor(m-1)/2\rfloor$ at the logarithmic prime width. This explains why (1) must count exceptions even in a geometric progression. [Golden-ratio prime and order bounds](how-an-ordinary-collision-splits-across-its-disagreement-positions.md#many-disjoint-parts-also-occur-at-high-order-marks-with-exponential-growth)
