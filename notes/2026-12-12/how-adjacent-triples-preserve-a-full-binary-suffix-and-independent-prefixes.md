# How adjacent triples preserve a full binary suffix and independent prefixes

Let $y$ be a nontorsion algebraic unit of degree $d$, $H=\ln M(y)$, and $S_n(y)$ the ordinary binary subset sums of $1,y,\ldots,y^{n-1}$. Write $\phi=(1+\sqrt5)/2$ and $F(T)=T^2-T-1$. Every construction below uses the positions of this same original binary word. For each $i$ let $z_i=y^{3^i}$. Assume $\mathbb Q(z_i)=\mathbb Q(y)$ for $0\le i\le s$. In particular this holds at a power-primitive reciprocal unit.

Along any sequence $H\to0$, choose $s$ with $3^sH\to0$. There is a common integer $L=(1-o(1))d$ such that the ordinary word of length $n$ contains an independent product of $s$ alphabets, each of size at least $\phi^L$, and the **entire** ordinary suffix alphabet $S_{m_s}(y^{3^s})$. The widths are $m_0=n$, $m_{i+1}=\lfloor(m_i-L)/3\rfloor$, so it suffices that $n\ge (L+2)(3^s-1)/2$. In particular
```math
 \ln |S_n(y)|\ge s L\ln\phi+\ln |S_{m_s}(y^{3^s})|.                     \tag{1}
```
The choices in the displayed product can be decoded from the endpoint. This can reserve a binary bit at every other position of each of the $s$ prefixes instead of using the larger Fibonacci alphabets. All of these specified bits are then independent of every value of the final unrestricted word.

## The test for a single triple grouping

Let $z$ be an algebraic unit with monic minimal polynomial $P$. Reduction in its power order modulo $F(z)$ gives
```math
       \mathbb Z[z]/(F(z))\simeq
              \mathbb Z[\phi]/(P(\phi)).
```
The two presentations are both $\mathbb Z[T]/(P,F)$. Put $Q=|N_{\mathbb Q(\phi)/\mathbb Q}P(\phi)|$ and suppose $Q>0$. A signed word difference $D$ of length $L$ at $\phi$ has absolute norm at most $C\phi^L$ for an absolute constant $C$, by the two geometric series at $\phi$ and $-1/\phi$. Consequently $C\phi^L<Q$ guarantees that distinct native values of such words at $\phi$ are still distinct in the displayed quotient. This is a finite resultant test.

Use as prefix every binary word of length $L$ having no adjacent ones. Two of these are distinct at $\phi$: at the largest differing index $h$ any earlier nonadjacent lower digits sum to less than $\phi^{h-1}+\phi^{h-3}+\cdots=\phi^h$. The number of patterns is the Fibonacci number with index $L+2$, at least $\phi^L$. Fixing all odd indices to zero also works and leaves $\lceil L/2\rceil$ free bits.

In the remaining sites use consecutive triples. On a triple starting at $j$, choose between the patterns with low-to-high bits $110$ and $001$. Flipping adds exactly $z^jF(z)$. Up to a fixed translation these triples realize $z^LF(z) S_{\lfloor(m-L)/3\rfloor}(z^3)$. The residue modulo $F(z)$ recovers the prefix value uniquely. Removing it and dividing by the nonzero multiplier recovers the entire suffix value. Iterating proves (1) whenever $C\phi^L$ is smaller than each of the $s$ tested norms.

## Uniform prefix lengths at small measure

The logarithmic Mahler measure of $z_i$ is $3^iH$ by the field-degree assumption. All its conjugates have modulus between $e^{-3^sH}$ and $e^{3^sH}$, by the unit norm. The two roots of $F$ stay separated from this annulus for large $d$. The absolute height of $z_i$ tends to zero uniformly and its degree equals $d\to\infty$ by Northcott. Bilu's theorem gives, uniformly in the choices of $i\le s$,
```math
 \frac1d\ln |N_{\mathbb Q(z_i)/\mathbb Q}F(z_i)|
     \longrightarrow \frac1{2\pi}\int_0^{2\pi}\ln|F(e^{i\theta})|\,d\theta
     =\ln\phi .
```
Indeed any failing subsequence selects just one power at each source. On the common compact annulus the integrand is continuous and bounded. The integral is Jensen's formula for the monic quadratic. The displayed norm has the same absolute value as $N_{\mathbb Q(\phi)/\mathbb Q} P_{z_i}(\phi)$ by the resultant identity. Taking $L$ just below the least of the $s$ norm thresholds, and at most $d$, proves the claim. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For example take $s=\lfloor\log_3(1/(H\ln^2(1/H)))\rfloor$ for $H$ small. Then $s\sim\ln(1/H)/\ln3$. The native binary growth bound at small measure gives, for absolute $C_1,c_1>0$ and $u=3^sH$,
```math
 \ln |S_n(y)|\ge nH(1-C_1e^{-c_1/u})-O(du)
     +\left(\frac{\ln\phi}{\ln3}-o(1)\right)d\ln(1/H).                 \tag{2}
```
Indeed $3^s m_s\ge n-(L+2)(3^s-1)/2$ and the finite suffix contributes at least $m_su(1-C_1e^{-c_1/u})$. This latter bound follows from the native pressure bound at a fixed tilt by bounding the ordinary Fourier collision factor by $\exp[-(1-\cos\theta)/2]$, then using submultiplicativity of support. The relative exponential error in (2) multiplies $nH$ and need not be small compared with the additional term at very large widths. [Native small-measure pressure bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

The decoding and count persist at every prime that preserves the binary partition up to the target length, for example whenever $n^d e^{nH}<p$. This includes the abundant single-annulus marks at $n=\lfloor\log_2p\rfloor$ where $d\ll\sqrt n$, $H\le(7/16)\ln2+o(1)$. There Dobrowolski also ensures $d3^s=o(n)$ for the example above. Formula (2) provides an independent product on the original positions. The positive lower rate independent of $H$ remains open.
