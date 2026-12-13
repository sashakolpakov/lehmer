# What all prime strides in a short logarithmic interval can miss

Fix $0<A<B$ with $B-A<1$ and $0<t<1$. In a dyad $[X,2X)$ put $N=\lceil\log_2 X\rceil$ and take every prime stride $A\log N\le q\le B\log N$. For each stride select an arbitrary residue class $a_q\bmod q$, and let $I$ be the **union** of all those classes within the original word $0\le i<n=\lceil\log_2 p\rceil$. Offsets may depend on the prime and the multiplier. For a set of sites $J$ write $S_J(x)$ for the ordinary subset sums and $N_t(J,x)$ for the number of nonzero frequencies at which $\prod_{j\in J}|\cos(\pi h x^j/p)|\ge t$.

At a positive proportion of the primes in every sufficiently large dyad there are two multipliers $x,y$ with the same full-word exponential rates,
```math
   \log |S_{[0,n)}(x)|,\ \log |S_{[0,n)}(y)|,
   \ -\log(N_t([0,n),x)/p),\ -\log(N_t([0,n),y)/p)
                  = n\log\beta+o(n)
```
where each listed quantity has the displayed asymptotic and $\beta=1.401268\ldots$ is the fixed degree-six Salem number. Both marks pass the simultaneous three-position box tests through diameter $p^{1/10}$ to error $p^{-1/12}$. Yet for **every** choice of the offsets, at the first mark
```math
 \log |S_I(x)|,\quad -\log(N_t(I,x)/p)
        =(\log(B/A)+o(1))\frac{n\log\beta}{\log\log n}.                \tag{1}
```
In particular $p^{1-o(1)}$ nonzero frequencies pass every selected row simultaneously, even when the test uses a single product over their union. At $y$, each single prime stride $q$ gives exponential decay of this fraction with exponent $\min(\log\beta,\log n/(2q))+o(1)$ per original site. For $A=1/2,B=1$ this is the full rate $\log\beta$ throughout the interval. Multiplying $h$ by $y^{a_q}$ handles the shift of the first position, and a possible difference of one in the sampled width leaves the proof of the rate unchanged. [Fixed-source stride formula](when-a-logarithmic-stride-determines-the-original-fourier-count.md#the-minimum-coefficient-of-a-collision)

## Producing the marked primes

Let $D$ be the product of the tested primes. The prime number theorem gives $D=n^{B-A+o(1)}$ and
```math
 f_D=1-\varphi(D)/D\sim \sum_{q\mid D}1/q
                      \sim\frac{\log(B/A)}{\log\log n}.
```
The second asymptotic follows by partial summation over a fixed-ratio interval around $\log N$. Let $K=\mathbb Q(\beta)$, with $P(T)=T^6-T^4-T^3-T^2+1$, and choose the positive real $D$-th root $\gamma$ of $\beta$. For each sufficiently large prime $q$, $\beta$ is not a $q$-th power in the fixed field $K$: any roots in $K$ would have bounded degree and height tending to zero. Northcott gives a finite set of candidates, and $\beta$ has infinite order. If $j=[K(\gamma):K]<D$, since $D$ is squarefree some $q\mid D$ does not divide $j$. The identity $N_{K(\gamma)/K}(\gamma)^D=\beta^j$ then makes $\beta$ a $q$-th power in $K$ by Bézout. Therefore $j=D$, $P(T^D)$ is irreducible, and $M(\gamma)=\beta$. [Conjugates of the degree-six unit](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#two-growth-exponents-with-the-same-three-position-bounds)

Completely split primes of the fixed splitting field of $P$ have positive density. Remove primes $p\equiv1\bmod q$ for a tested $q$. Brun–Titchmarsh bounds their number by $O((X/\log X)\sum_{q\mid D}1/(q-1))=o(X/\log X)$. At a surviving split prime choose a root $y$ of $P$ and its unique $D$-th root $x$ in $\mathbb F_p^\times$. This realizes both reductions simultaneously. [Split-prime argument](https://arxiv.org/pdf/1810.13363#page=4) · [Brun–Titchmarsh, Lemma 2.6](https://api.repository.cam.ac.uk/server/api/core/bitstreams/6d8f793e-1ea0-4b81-bb1c-ee3037f19c29/content#page=6)

Neither $\gamma$ nor $\beta$ satisfies a nonzero rational relation on two or three distinct powers. Their minimal polynomials are reciprocal and each has an expanding real embedding and a unit-circle embedding. Evaluating a trinomial at the number and its inverse, then eliminating the highest term, would make a positive power plus its inverse rational. Its real value exceeds two, while its value at the unit-circle embedding belongs to $[-2,2]$. A two-term relation is excluded by the same embeddings. Set $T=Z=\lceil(2X)^{1/10}\rceil$. There are $O(T^2 Z\log^2(2Z))$ normalized two- and three-term integer polynomials of exponent span at most $T$ and nonzero coefficient product at most $Z$. Their evaluations at the two sources have nonzero integral norms with log absolute value at most $6D\log(3Z)+T\log\beta$. Removing their dyadic prime divisors costs $O(X^{2/5+o(1)})$ primes. The box discrepancy bound on the remaining marks is $O(\log^3p/Z)<p^{-1/12}$, and both orders exceed $p^{1/10}$. [Short relations and box discrepancy](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#from-relations-to-the-interval-discrepancy)

## Counting every periodic mask at the same prime

The following estimate is simultaneous for all $2^D$ choices of a set of residue classes modulo $D$. Let $J$ be the sites in their union through $n-1$. At the radical mark one has
```math
 \begin{split}
  \log |S_J(x)|&=|J|\log\beta+O(D\log(2n)),\qquad
 \\ -\log(N_t(J,x)/p)&=|J|\log\beta+O_t(D\log(2n)+\sqrt n).
 \end{split}                                                           \tag{2}
```
In the native field, each residue class $a\bmod D$ contributes $\gamma^a$ times an ordinary consecutive word at $\beta$ of length $s_a$, with $\sum_a s_a=|J|$. The powers $1,\gamma,\ldots,\gamma^{D-1}$ are independent over $K$, so their endpoint counts multiply. The fixed-degree integral norm and the real interval covering give $\beta^s\le |S_s(\beta)|\ll (s+1)^4\beta^s$. Any nonzero signed word difference in the full length-$`n`$ word at $\gamma$ has absolute norm at most $n^{6D}\beta^{n-1}<p$ for sufficiently large $X$, since $D\log n=o(n)$ and $\beta<2$. Thus all native distinctions survive at $x$, for every mask at the same prime. This proves the support formula.

For $k$ copies of the binary word the support at a lane of length $s$ is $O((1+k)^6(1+s)^4\beta^s)$ by the same norm spacing. Hence $\log|k S_J(x)|\le |J|\log\beta+O(D\log(2kn))$. Parseval bounds the $2k$-th moment of the Fourier amplitude of the original masked word below by $1/|k S_J(x)|$. Take $k$ a sufficiently large fixed multiple of $n$ depending on $t$, subtract $t^{2k}$ and $1/p$, and use $D\log n=o(n)$. This proves the lower estimate for the frequency count. In the other direction the finite-group Gaussian translation inequality for any ordinary binary list gives $|S_J|(N_t(J,x)+1)/p\le\exp(\sqrt{2|J|\log(1/t)})$, proving (2). [Support–frequency inequality, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#individual-frequencies-and-every-prescribed-nonzero-product)

For the union of one class modulo each $q$, the Chinese remainder theorem gives exactly $D f_D$ classes modulo $D$, for every choice of offsets. Thus $|I|=n f_D+O(D)$. The error in (2) is $o(n/\log\log n)$, proving (1). For the full word take all the classes in (2); the fixed $y$ case also follows directly from the degree-six estimate.

This example bounds what can follow from this whole interval of probes, even on actual prime cycles and even after imposing the three-position tests. The group formulation allowing a wider interval, with its length constant chosen as part of the assertion, remains open. [Wider-interval formulation](when-a-logarithmic-stride-determines-the-original-fourier-count.md#a-prime-field-injectivity-test-equivalent-to-the-ordinary-counting-problem)
