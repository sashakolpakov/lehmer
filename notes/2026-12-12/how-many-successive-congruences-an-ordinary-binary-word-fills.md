# How many successive congruences an ordinary binary word fills

Let $O=\mathbb Z[\alpha]$ for a nontorsion algebraic unit of degree $d$, let $P$ be its minimal polynomial, and put $u=\alpha-b$ for $b=2$ or $-2$. Assume the chosen sign gives $M=|P(b)|\ge2$. For the word $Z_n=\sum_{j<n}\epsilon_j\alpha^j$ with **independent fair bits at all original positions**, consider the nested readings $Z_n\bmod u^lO$. The first quotient is the cyclic ring of order $M$ with $\alpha\mapsto b$; the whole ring $G_l=O/u^lO$ has size $M^l$. Its successive additive layers each have size $M$. These readings apply to the native labels of the selected finite word, since the selected reduction preserves its entire binary partition. [Exact transfer to the prime cycle](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

## Every residue has nearly equal probability at explicit depths

For every $l\ge1$, put $W=l+\lceil100 l\log_2(2M)\rceil$. Uniformly in the unit and degree,
```math
 \max_{z\in G_l}|M^l\Pr(Z_n\equiv z)-1|
      \le (M^l-1)\exp[-c\lfloor n/W\rfloor/9^l]                       \tag{1}
```
for an absolute $c>0$. For example, with $d\le\ln n$ and $H=\ln M(\alpha)$ bounded, the full fair-word law is pointwise asymptotic to uniform through every depth $l\le (1-\delta)\ln n/\ln9$ for fixed $0<\delta<1$. This concerns the original bits under their ordinary law. There are also explicit encoders using disjoint, internally constrained bit patterns. [Disjoint binary switches for individual layers](independent-original-binary-switches-at-every-power-of-two-plus-or-minus-a-unit.md)

To prove (1), consider the successive phases $t_i\in[-1/2,1/2)$ in turns of a nontrivial additive character at the powers of $\alpha$. They have denominator dividing $M^l$ and satisfy $(T-b)^l t_i=0\bmod1$ for the forward shift $T$. A consecutive block of $W$ entries cannot all have $|t_i|<1/(2\cdot3^l)$. Otherwise the lifted recurrence holds over the reals, since its coefficient one-norm is $3^l$. Renumber this block from zero. Its entries have the form $b^i Q(i)$ for a real polynomial of degree less than $l$. Write $m=W-l$. Interpolate $Q$ from positions $m,\ldots,m+l-1$. For each $0\le i<l$ the Lagrange formula gives
```math
 |t_i|\le 2^{l-m}\frac{2^{l-1}(m+l)^{l-1}}{(l-1)!}< M^{-l}.
```
For the strict inequality when $l\ge2$, use $(l-1)!\ge ((l-1)/\mathrm e)^{l-1}$ and $m/l\ge100\log_2(2M)$; for $l=1$ it follows directly. The first $l$ readings must vanish. The first $l$ powers generate $G_l$ additively by the monic relation $(\alpha-b)^l=0$, and the initial shift is invertible since $\alpha$ is a unit. This contradicts nontriviality. Every disjoint block thus contributes a factor $|\cos(\pi t_i)|\le e^{-c/9^l}$ to the absolute Fourier product. Fourier inversion proves (1).

## Pointwise uniformity at depths exceeding every fixed smaller power of the width

On the selected inputs there is a second bound. For every fixed $0<\delta<1$, every ideal of index $2\le Q\le\exp(n^{1-\delta})$ satisfies
```math
                    \max_z |Q\Pr(Z_n\equiv z)-1|\le n^{-2}             \tag{2}
```
for all sufficiently large $n$, uniformly over those inputs and ideals. It holds in particular up to $l=\lfloor n^{1-\delta}/\ln M\rfloor$ in the $u$-tower. Thus all these levels jointly have nearly uniform probabilities. The threshold for sufficiently large $n$ may depend on $\delta$.

The coefficient bound $`\ln\|P\|_1=o(d)`$ holds uniformly along growing degrees with bounded logarithmic Mahler measure. To see this, take a point on the unit circle maximizing $|P|$, and pass to a subsequence where the point converges. The conjugate measures converge to uniform circle measure by Bilu since $H/d\to0$. All conjugates stay in a fixed compact annulus. Truncate the logarithmic kernel from below before evaluating its average at the moving maximizing point. The truncated kernels converge uniformly, and the uniform-circle average decreases to zero as the truncation is removed. Thus $d^{-1}\ln\max_{|z|=1}|P(z)|\le o(1)$. Every coefficient is bounded by this maximum by Cauchy's formula and $\ln(d+1)=o(d)$. At bounded degrees there are only finitely many sources. In particular $`A=\|P\|_1=n^{o(1)}`$ uniformly when $d\le\ln n$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Apply the finite carry estimate for every ideal of index $Q$. It uses a block of length $V\ll d+1+(\ln Q+O(d^2))/H$, and bounds the relative error after $j$ blocks by $(1+D w^j)^V-1$, where $D=(2\lfloor A/2\rfloor+1)^{d+1}$ and $w=\cos(\pi/(2A))$. Dobrowolski gives $1/H=n^{o(1)}$ in the range $d\le\ln n$. Hence $V\le n^{1-\delta+o(1)}$ and we may take $j=\lfloor n/V\rfloor\ge n^{\delta-o(1)}$. Since $-\ln w\gg A^{-2}=n^{-o(1)}$ and $\ln D=O((\ln n)^2)$, the relative error is less than $n^{-2}$. Remaining independent digits only improve this bound. [All-ideal carry calculation](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## An explicit index range, and a choice of primes reaching closer to the mixing scale

For the same prescribed sequence, the relative error in (2) is at most $n^{-2}$ whenever
```math
                  \ln Q\le n\exp[-C\sqrt{\ln n}\,\ln\ln n]
```
for some absolute $C$ and every sufficiently large $n$. An elementary determinant proof makes the dependence on degree explicit. At $|z|=1$, take $m=\lceil\sqrt d\rceil$, $N=d+m$, and use the columns $1,T,\ldots,T^{N-1}$ evaluated at the $d$ conjugates of $\alpha$ and at $z$ with derivatives of orders $0,\ldots,m-1$ divided by their factorials. The absolute determinant is the absolute Vandermonde of the conjugates times $|P(z)|^m$ by coalescing $m$ evaluation points at $z$. The first factor is at least one since its square in absolute value is the nonzero absolute discriminant of $P$. A conjugate row has norm at most $\sqrt N\max(1,|\sigma\alpha|)^{N-1}$, and the normalized derivative row of order $i$ has norm at most $\sqrt N N^i$. Hadamard's bound gives
```math
 |P(z)|^m\le N^{(N+m(m-1))/2} e^{(N-1)H}.
```
By Cauchy's coefficient formula this gives $`\ln A\ll\sqrt{d+1}\ln(d+2)`$ at the selected height cap. An earlier proof of the coefficient estimate uses a reflected resultant. [Reflected resultant bound](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#when-the-gcd-equals-its-marked-factor)

In the carry estimate above it suffices to have $\lfloor n/V\rfloor\ge C_1 A^2(\ln D+\ln n)$, since $V\le n$ and $w\le\exp[-c/A^2]$. Here $1/H\ll (1+d)^2$ by Dobrowolski and finiteness at bounded degree. With $d\le\ln n$, the stated index range supplies this inequality after increasing $C$.

There is a stronger quantifier if the prime sequence can be prescribed as part of the construction. For **every** $g(n)\to\infty$ we can choose one prime and multiplier per width by the original modular selection rule, preserving its limiting subset-sum exponent, so that (2) holds for every ideal with
```math
                        \ln Q\le\frac{n}{g(n)\ln n}.                    \tag{2a}
```
Take $g_0(n)=\min(g(n),\ln n)$ and select with block length $L(n)=\max(1,\lfloor\ln(2+g_0(n))\rfloor)$. Then $L(n)\to\infty$ and the recovered unit has $d<\sqrt{L(n)}$ at large widths. The elementary coefficient bound $A\le 2^d e^H$ and the polynomial bound for $1/H$ give $A^2/H\le g_0(n)^{o(1)}$. Also $\ln D=O(d^2)=o(\ln n)$. For $\ln Q\le n/(g_0(n)\ln n)$ the block-length bound yields $\lfloor n/V\rfloor/A^2\gg g_0(n)^{1-o(1)}\ln n$. This proves (2a). The sequence is allowed to depend on $g$. For example, choosing $g(n)=\ln\ln n$ gives a prescribed finite input at each sufficiently large width on which all ideal readings up to $\exp[n/(\ln n\ln\ln n)]$ are pointwise close to uniform. The finite endpoint at $x$ uniquely determines each such reading through the binary partition agreement. [Prime and multiplier selection](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#choosing-the-prime-and-the-short-prefix)

For general moving units a stronger Fourier estimate follows by choosing a multiple of the minimal polynomial with small supremum on the unit circle. It gives (2) whenever $\ln Q\le c nH/[d\ln(d+2)\ln n]$ at the selected height cap. [Uniform estimate in terms of degree and height](pointwise-mixing-in-every-ideal-quotient-at-a-moving-algebraic-unit.md)

## The number of effective layers up to the entropy scale

There is a separate bound reaching a positive fraction of the available entropy even when (2) gives insufficient precision. At every ideal $I$ of index $Q$, for all small positive $H$ and every $n$,
```math
  \min(\ln Q,nH)-E_n\ \le\ -\ln\max_z\Pr(Z_n\bmod I=z)
           \ \le\ \min(\ln Q,nH)+O(d\ln(2n)),\qquad
  E_n=CnH e^{-c/H}+C d\ln(2n).                                       \tag{3}
```
Indeed the native largest atom is at most $\exp[-nH(1-Ce^{-c/H})]$. In the embedding box scaled down by $\max(1,|\sigma\alpha|^{n-1})$, endpoints have coordinates of modulus at most $n$. Two different endpoints in the same residue class differ by an element $v\in I$ with $|Nv|\ge Q$ since $vO\subset I$. Thus their scaled coordinate distance in the maximum norm is at least $(Qe^{-(n-1)H})^{1/d}$. Volume packing bounds the number of endpoints per fiber by $[1+ Cn(e^{(n-1)H}/Q)^{1/d}]^d$ with an absolute $C$ also for complex places. Multiplying by the native atom bound proves the lower estimate. Packing the whole support with $Q=1$ bounds its size by $e^{(n-1)H}(Cn)^d$, which together with the quotient size proves the upper estimate. [Uniform native maximum-atom bound](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Choose any fixed system of representatives for $O/uO$ to read the successive $u$-digits by lifting and dividing. If $l\ln M\le nH$, the **sum** of the conditional Shannon entropy deficits of the first $l$ digits from $\ln M$ is at most $E_n$: this is the chain rule and the lower bound (3) at $I=u^lO$. Consequently at most $E_n/(\eta\ln M)$ of those layers have mean conditional entropy below $(1-\eta)\ln M$, for any $\eta>0$. This is an entropy statement at the deeper layers; the pointwise relative guarantee is (2).

Let $`l_*`$ be the greatest integer $l$ at which two unequal native endpoints still have identical readings modulo $u^l$. For $n\ge1$ there are at least two distinct endpoints and level zero is allowed. Pigeonholing the native endpoints gives the lower bound below. For the upper bound, a nonzero binary difference in $u^lO$ has norm at least $M^l$ but at most $n^d e^{(n-1)H}$. Thus
```math
     nH(1-Ce^{-c/H})-\ln M\le l_*\ln M\le (n-1)H+d\ln n.              \tag{4}
```
Beyond that level the next digits are determined by the readings already made. Along a hypothetical selected sequence with $H\to0$, $d\to\infty$ and $\ln M=(\ln2+o(1))d$ by Bilu at $b=\pm2$. Equations (3) and (4) locate the available information to relative error tending to zero. They still allow the last unresolved level to have depth $o(n/d)$.

## A single pair of binary words would certify the missing lower bound

At each selected input choose $`b\in\{-2,2\}`$ maximizing $M=|P(b)|$. Then $\ln M\asymp d$ with absolute constants even at bounded degrees. In fact $|P(2)P(-2)|\ge(4-e^{2H})^d$, and $4-e^{2H}$ is bounded strictly above one under the selected height cap. The opposite bound is $M\le(2+e^H)^d$.

Lehmer's conjecture is equivalent to the existence of $c>0$ such that infinitely many of these prescribed widths have a signed word $`F\in\{-1,0,1\}[T]`$ of degree below $n$ satisfying both finite tests
```math
           F(x)\ne0\bmod p,\qquad
           F\in\big(P(T),(T-b)^{\lceil c n/d\rceil}\big)\subset\mathbb Z[T].     \tag{5}
```
Each nonzero coefficient simply assigns its site to one of two ordinary words. Ideal membership in (5) is decidable by reducing $F$ modulo $P$ and testing membership of its coefficient vector in the integer lattice generated by $(C_P-bI)^{\lceil c n/d\rceil}$, with $C_P$ the multiplication-by-$`T`$ matrix in the power basis. The selected input determines $P$ from its short marked relation as in the cited selection argument. Two candidate lifts of the stated small degree and measure cannot reduce to the same marked root with different minimal polynomials at these large primes: their nonzero resultant would be divisible by $p$ but has logarithm $O(d_1d_2+d_1+d_2)=o(\ln p)$.

A witness forces $H\ge(\lceil cn/d\rceil\ln M-d\ln n)/(n-1)$ by the nonzero norm in (4), which is bounded below by a positive constant at large $n$. If Lehmer fails, the measures on the selected sequence tend to one, so infinitely many such witnesses are impossible. Conversely, under Lehmer the selected supports have size $\ge e^{c_0 n}$ for some $c_0>0$. Choose $c$ so that $M^{\lceil cn/d\rceil}<e^{c_0 n}$ eventually. Pigeonholing distinct endpoints gives a pair with the same ideal reading. Exact transfer of native word labels to the selected prime gives $F(x)\ne0$. The results above produce depth close to $nH/\ln M$; proving (5) with an absolute $c$ still requires an argument when $H$ could tend to zero.

For scale, the following are exact first coverage widths for the degree-ten Lehmer unit. The last column counts distinct residues one position earlier.

| Base | Level | Quotient size | First full width | Previous count |
| --- | ---: | ---: | ---: | ---: |
| $-2$ | 1 | 599 | 10 | 512 |
| $-2$ | 2 | 358801 | 24 | 358761 |
| $-2$ | 3 | 214921799 | 39 | 214921705 |
| $2$ | 1 | 1291 | 11 | 1024 |
| $2$ | 2 | 1666681 | 27 | 1666337 |

Here $P'(b)$ is invertible modulo $M$ and $\alpha$ is read at the Hensel lift of $b$ modulo $M^l$. Its kernel contains $u^lO$ and has the same index, giving exactly the desired quotient. Starting with the single residue zero, take the union of the current support and its translate by the next modular power. This counts ordinary words with every position available.
