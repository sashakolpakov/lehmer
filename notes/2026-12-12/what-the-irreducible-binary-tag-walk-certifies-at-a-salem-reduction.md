# What the irreducible binary tag walk certifies at a Salem reduction

Fix a Salem number $1<\lambda<\sqrt 2$, put $H=\log\lambda$ and $K=\mathbb Q(\lambda)$, and take the nonzero sums $A_n$ of subsets of the first $n$ powers. At any degree-one prime reduction use $n=\lfloor\log_2p\rfloor$ and the reduced $A_n$. Let $b\to\infty$, let $P_i$ run over the $k\sim2^b/b$ monic degree-$`b`$ irreducible polynomials over $\mathbb F_2$ with coefficients lifted to zero or one, and take the symmetric walk on the multiplicative directions $P_i(\lambda^h)$ and their inverses. Write $\rho$ for its top eigenvalue on $A_n$ with zero exterior values. Use the actual unrestricted return $R_{2s}$ in the group in question.

Suppose the positive integer strides $h$ satisfy
```math
 L=\frac{n}{bh}\longrightarrow\infty,\qquad L=o(k),\qquad
 \frac{h^2bH}{n\log(2b)}\longrightarrow\infty .
```
Then natively and at all sufficiently large reducing primes,
```math
       \rho=(1+o(1))\sqrt{L/k},\qquad
       \max_{s\ge1}\log\frac{\rho^{2s}}{R_{2s}}=(1+o(1))L .
```
A maximizer has $s\sim L$. If the last parameter instead stays above a sufficiently large constant depending on $K$ and $H$, the estimates hold up to fixed multiplicative constants. In that case one can still take $s\asymp L$ for the lower bound, provided the height comparison for that time given below is used.

For example, with $b=\lceil\log_2 n\rceil$ and $h$ the integer above $C_K\sqrt{n\log(2b)/(bH)}$ for a sufficiently large fixed $C_K$, one gets
```math
  \rho\asymp_\lambda n^{-1/4}(\log n/\log\log n)^{1/4},
  \qquad
  \max_{s\ge1}\log\frac{\rho^{2s}}{R_{2s}}
                \asymp_\lambda\sqrt{\frac{n}{\log n\log\log n}} .
```
At this stride all products of at most $c_\lambda\sqrt{n/(\log n\log\log n)}$ tags are distinct up to permutation. Thus a stride with the uniform theorem's order of product freeness can have an eigenvalue below $n^{-1/4+\epsilon}$ for every fixed $\epsilon>0$. The larger multiplicity of the ordinary product table at the same source is detected by other walks. [Uniform prime-field tag theorem](short-multiplicative-returns-at-every-high-order-prime-mark.md) · [Linear-time walk on short endpoint ratios](linear-time-returns-of-the-uniform-short-ratio-walk.md)

## Tag norms and the number of predecessors

The distinct $P_i$ are coprime in $\mathbb Q[T]$, since reduction modulo two preserves their degrees and distinguishes their irreducible factors. For any two distinct tags their integer resultant is nonzero and has log absolute value $O(b\log(2b))$ by the Sylvester determinant and Hadamard's bound. The identity $`B_iP_i+B_jP_j=\mathop{\mathrm{Res}}(P_i,P_j)`$ can be realized with integer polynomials $B_i,B_j$ of degree less than $b$ and coefficient moduli at most $\exp(O(b\log(2b)))$. Indeed the coefficient vector is given by minors of the same Sylvester matrix. It follows both that
```math
   \log N\gcd((P_i(\lambda^h)),(P_j(\lambda^h)))\ll_K b\log(2b)
```
and that for any fixed complex $|z|=1$ at most one $P_i$ has $|P_i(z)|<\exp(-C b\log(2b))$ for a suitable absolute $C$. Discard one exceptional tag, if present, per neutral conjugate of $\lambda^h$. The deleted directions contribute $O_K(1/k)$ to operator norm. For the others the two real conjugates give $P_i(\lambda^h)\ge\lambda^{hb}$ and $P_i(\lambda^{-h})\ge1$. Thus
```math
        \log |N_{K/\mathbb Q} P_i(\lambda^h)|
                \ge bhH-O_K(b\log(2b)).
```

Every native endpoint has log absolute norm at most $nH+O_K(\log n)$. If $t$ distinct good tag ideals divide its ideal, their least common multiple divides it too. Prime by prime, the maximum exponent is at least the sum minus the sum of the pairwise minima. The displayed bounds consequently give
```math
       nH+O_K(\log n)\ge t b h H-O_K(t^2b\log(2b)).
```
This inequality holds for *every subset* of the good tag divisors. Put $F=h^2 bH/(n\log(2b))$. Given any fixed $\delta>0$, if there are at least $\lceil(1+\delta)L\rceil$ divisors, apply the inequality to that many. The ratio of the error to $nH$ is $O_K((1+\delta)^2/F)$. For $F\to\infty$ this contradicts the bound. If $F$ stays above a sufficiently large fixed constant, use $\delta=1$. A target therefore has at most $(1+o(1))L$ incoming good edges in the diverging case and $O_K(L)$ in the fixed-constant case. Each vertex has at most $k$ outgoing edges. Cauchy–Schwarz bounds the norm of the forward incidence matrix by the square root of the product of these two degree bounds. Symmetrizing and dividing by $k$ proves the upper eigenvalue estimates.

At every sufficiently large reducing prime the compressed walk has exactly the native edges. Indeed a nonzero difference between a long endpoint and one tag times another endpoint has norm at most $\exp((n+bh)H+O_K(\log(n(b+1))))<p$, since $bh=o(n)$ and $H<\log 2$. The endpoints themselves are distinct and nonzero after reduction by the same comparison.

## Binary endpoints in many consecutive layers

Each tag has real relative error $1+O_\lambda(\lambda^{-h})$ from $\lambda^{hb}$ at the expanding place and from $1$ at the contracting place. At each neutral place its modulus is at most $b+1$. Under the assumptions $hH/\log(2b)\gg L$, and therefore $L\lambda^{-h}=o(1)$. Choose $J=(1-o(1))L$, rounded down, leaving $n-Jbh\to\infty$ with $(n-Jbh)H\gg (J+1)\log(2b)+1$ and with the ratio of these quantities tending to infinity. This is possible since $\log(2b)/(bhH)\to0$. Take $m_j=n-(J-j)bh$ for $0\le j\le J$.

There is a common scalar $`g\in\mathbb Z[\lambda]\setminus\{0\}`$ such that $g\prod_{i\in S}P_i(\lambda^h)$ is a width-$`m_j`$ ordinary binary sum for every $|S|=j\le J$. To see this, take scalar targets with expanding real log $(m_0-1)H-C$, contracting real log $-C$, and neutral log $-J\log(b+1)-C$, with positive real signs and fixed large $C$. Their weighted sum tends to infinity by the width margin. Balance by units and approximate in a conductor sublattice of the order to obtain a single scalar within fixed relative tolerance. After multiplication by any layer-$`j`$ product the normalized expanding log at width $m_j$ and contracting log are both in a fixed compact subinterval of $(-\infty,0)$, and all neutral moduli are bounded. The two-real-place native binary interior theorem now applies uniformly for these widths. [Native window and simultaneous scalar](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md)

All the products in this ball are distinct. More generally two different formal products of at most $t$ tags have a nonzero difference polynomial of coefficient one-norm at most $2(b+1)^t$. The field generated by $\lambda^h$ is $K$: over the identity embedding of $\mathbb Q(\lambda^h)$ a conjugate of $\lambda$ must have $h$-th power $\lambda^h>1$, and only $\lambda$ can do so. Thus the minimal polynomial of $\lambda^h$ has Mahler measure $\exp(hH)$. It cannot divide the difference if $hH>\log 2+t\log(b+1)$. For modular transfer a nonzero difference of evaluations has log absolute norm at most $t b hH+O_K(t\log(b+1)+1)$ by the real and neutral word bounds. For $t\le 2L+O(1)$ this is $(2H+o(1))n<\log p$, since $H<(\log2)/2$. The native height inequality holds throughout that range eventually when $F\to\infty$, or when $F$ exceeds a sufficiently large fixed constant. In particular all the layer vertices and the stated lengths of products are distinguished.

For the lower bound on $\rho$, average over the normalized indicators of the complete layers $J-\lfloor\sqrt J\rfloor,\ldots,J$. On adjacent layers $j,j+1$ the entry is at least $\sqrt{(j+1)(k-j)}/(2k)$, since inclusion of one extra index always gives an edge. On these layers this is $(1+o(1))\sqrt{L/k}/2$. The normalized first sine vector on the chain of layers gives $\rho\ge(1-o(1))\sqrt{L/k}$.

## Optimizing over all times

The free-basis return after $2s$ steps is bounded above by $(2s-1)!!/(2k)^s$ and below by this number times $(k)_s/k^s$ for $s\le k$. Both bounds hold for the actual return when all products of up to $2s$ tags are distinct as above. The lower bound holds in any group for this abelian walk for $s\le k$, independent of relations, by counting the words that pair $s$ distinct indices with opposite signs. Consequently for $s\sim L$ in the diverging-$`F`$ case,
```math
           \log(\rho^{2s}/R_{2s})=(1+o(1))L .
```
For $s$ of order $L$ the general return lower bound gives $\log(\rho^{2s}/R_{2s})\le s\log(e k\rho^2/s)+o(L)$ uniformly on compact multiples of $L$, by Stirling and $L=o(k)$. For $s=o(L)$ the upper bound is $o(L)$, by the same estimates (the factor $s\log(L/s)$ is $o(L)$). At a sufficiently large fixed multiple of $L$ the log ratio is negative, using the upper estimate for $\rho$. Its piecewise linear interpolation at integer times is concave by the log convexity of the return moments on the character group. As its value at zero is zero, larger times stay negative. Maximizing $u\log(e/u)$ gives one only at $u=1$. These facts yield the maximum and the maximizing time asserted above. When $F$ merely exceeds the fixed threshold, use the same upper bound and take $s=\lfloor L\rfloor$ for the lower bound using the layer estimate and full return transfer.

## What formal binary edges can contribute at any prime

At any finite-field mark with distinct nonzero tags, choose one binary polynomial representative for each distinct long endpoint. Orient the tag edges by multiplication and keep those satisfying $W'(T)=W(T)P_i(T^h)$ as an exact polynomial identity. At a target the distinct incoming tags are pairwise coprime over $\mathbb Q[T]$, because the univariate tags are coprime and substitution preserves their Bézout identities. They are monic, so their product divides $W'$ over $\mathbb Z[T]$. Evaluating at one gives a product of their Hamming weights at most $n$, since the complementary integer factor has positive integer value there. The number of tags of weight below $\sqrt b$ is at most $\exp(O(\sqrt b\log b))=k^{o(1)}$. Removing them costs at most $k^{-1+o(1)}$ in the normalized operator norm. For the remaining tags the incoming degree at each endpoint is at most $2\log n/\log b$. The norm of the symmetrized formal part of the walk is therefore at most
```math
             \sqrt{2\log n/(k\log b)}+k^{-1+o(1)}.
```
This bound holds for every assignment of representatives. In particular, in the logarithmic-valency-parameter example above, the fraction of the top Rayleigh quotient carried by formally identical edges tends to zero for every assignment.

There is a uniform localization statement even if each edge can use a fresh choice of representatives. Let $E$ consist of endpoints that have a width-$`n`$ word with at most $4n/b$ nonzero coefficients. Only an $\exp(-c b)$ fraction of the irreducible tags have Hamming weight below $b/4$, by the binary binomial tail and $k\asymp 2^b/b$. For any of the other tags, an edge from $u$ to $P_i(x^h)u$ can be realized by a formal binary multiplication only if $u\in E$. Indeed if $W'(T)=W(T)P_i(T^h)$ then $W(1)\le n/P_i(1)\le4n/b$. For a nonnegative unit vector $f$, the contribution to its Rayleigh quotient of the edges admitting such a formal realization in either orientation is at most $`2\|f\mathbf 1_E\|_2+\exp(-c b)`$, by restricting one end of the averaging operator and Cauchy–Schwarz. Also $|E|\le\exp(O(n\log b/b))$ when $b\to\infty$ and $b\le n$. If $b\ge(\log n)^4$, the uniform high-order free-stride bound gives $\log|E|=o(\log|A_n(x)|)$ at every eligible prime mark. Thus in that regime a single set of at most $|A_n(x)|^{o(1)}$ endpoints meets every possibly formal edge for all but an exponentially small fraction of the tags. [Uniform binary support from a free stride](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md)
