# How many disjoint windows of the original powers cover the prime field?

Let $n=\lceil\log_2p\rceil$, and let $A_x=S_n(x)$ be the ordinary binary subset sums of the first $n$ powers of $x$ in $\mathbb F_p$. Write $Y_x=|A_x|$ and $s_x=\ln p/\ln Y_x$. Fix $0<\gamma<1/2$ and $0<\xi<1$. At every sufficiently large prime there is a **single increasing list of starting times**, beginning at zero, such that all its windows of $n$ consecutive positions are disjoint and lie before $p^\xi$. For each $x$ of order at least $p^\gamma$, these windows have represented every residue by the time the list reaches
```math
       k_x\le \lceil s_x\rceil+\lceil\log_2(2+s_x)\rceil+O_{\gamma,\xi}(1).           \tag{1}
```
Each position can be used just once. The positions are distinct even modulo the order of $x$. More precisely, the prefix of length $k_x$ satisfies
```math
                      \sum_{j=1}^{k_x} x^{t_j} S_n(x)=\mathbb F_p .                    \tag{2}
```
Any $k$ windows, even chosen separately for each $x$, have at most $Y_x^k$ sums. Thus $k_x\ge\lceil s_x\rceil$, and (1) is asymptotically optimal at each multiplier along every sequence with $\ln Y_x=o(\ln p)$. The windows are independent of which mark is slow. This strengthens the covering argument using arbitrary scalars by requiring actual short translates of the original power positions, in the same chronological order at every mark. [Covering with arbitrary weights](the-coefficient-cost-of-transferring-a-fast-binomial-walk-to-the-original-word.md)

## Sampling the times in chronological order

Let $T'$ be the sum of $s$ independent uniform exponents between zero and $m-1$, with $m=\lfloor p^\rho\rfloor$, $\rho=\min(\gamma,\xi)/2$ and $s\rho>2$. The short-time estimate gives $|\mathbb E e_p(z x^{T'})|\le p^{-\eta}$ at every $z\ne0$ and eligible $x$, for some $0<\eta<1$ depending only on $\gamma,\xi$. Use independent copies $T'_j$ and initially take $t_j=(j-1)(sm+n)+T'_j$, for $1\le j\le n$. Every new window starts beyond the preceding one. The last position is $O(n(sm+n))<\min(p^\gamma,p^\xi)$ for large primes. Multiplication by a power of $x$ absorbs each deterministic offset into $z$, so the same Fourier bound holds at time $t_j$, conditionally on all earlier times. At the end subtract $t_1$ from every starting time. This rescales every prefix sumset by $x^{-t_1}$, preserving chronological order and full coverage. [Short-time estimate and its order hypothesis](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#a-short-random-time-with-small-additive-fourier-coefficients) · [Bourgain's multilinear exponential-sum theorem](https://www.math.ias.edu/files/avi/Bourgain_expon2.pdf#page=1)

Give the *distinct* elements of $A_x$ equal probability, and denote this law by $\nu_x$. For its characteristic function $\widehat\nu_x$, the square modulus has nonnegative Fourier coefficients summing to one and constant coefficient $1/Y_x$. For each $h\ne0$ and each $j$ this yields
```math
          \mathbb E\,|\widehat\nu_x(h x^{t_j})|^2\le Y_x^{-1}+p^{-\eta}.               \tag{3}
```
Let $d_j(x)$ be the fraction of field elements missing from the sumset at the first $j$ times. Convolve the $j$ dilated endpoint laws. Parseval bounds the missing fraction by the sum over $h\ne0$ of the squared Fourier magnitudes of this convolution: every missing residue contributes $1/p$ to its normalized squared distance from uniform. Independence in (3) therefore gives
```math
                \mathbb E\,d_j(x)\le p(Y_x^{-1}+p^{-\eta})^j .                         \tag{4}
```
For $E$ the set of missing residues, adding the next block leaves holes only in $E\cap(E+x^{t_{j+1}})$ because $0,1\in A_x$. The normalized autocorrelation of $1_E$ has nonnegative Fourier coefficients, constant term $d_j^2$, and sum $d_j$ by Parseval. Taking its mean at the new time gives the stronger conditional estimate
```math
              \mathbb E[d_{j+1}(x)\mid t_1,\ldots,t_j]
                        \le d_j(x)^2+p^{-\eta}d_j(x).                                 \tag{5}
```

## Making the prefix guarantees simultaneous

Let $b_x$ be the largest number of dissociated sites in the original word, so $b_x\le\ln Y_x/\ln 2$. The measured-rank count gives at most $\exp(C(1+L^2/n))$ marks with $\ln Y_x\le L$ whenever $L\le c n$ for a sufficiently small absolute $c>0$. At all eligible marks $\ln Y_x\gg n/F(n)\gg\ln n$, where $F(n)=(\ln n/\ln\ln n)^3$. These inputs permit the same random times to serve the small-support marks simultaneously. [Measured-rank count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Uniform lower bound for the original support](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

Fix a small constant $c_0>0$ depending on the preceding constants and $\eta$, with $c_0<\eta/4$. Call a mark small here if $Y_x\le p^{c_0}$, and set $\lambda=\ln Y_x$. Then for $j_0=\lceil s_x\rceil+1$, (4) gives $\mathbb E d_{j_0}(x)\le2/Y_x$ for large $p$: the inflation factor is $(1+Y_x p^{-\eta})^{j_0}=1+o(1)$ uniformly. By (4), (5) and Markov's inequality, the failure probabilities of the following inequalities are at most $2e^{-\lambda/2}$ for the first one and $e^{-\lambda/4}$ for each subsequent step:
```math
 d_{j_0}(x)\le Y_x^{-1/2},\qquad
 d_{j+1}(x)\le Y_x^{1/4}\big(d_j(x)^2+p^{-\eta}d_j(x)\big)
                                  \quad(j_0\le j\lt n).                                  \tag{6}
```
When $d_j=0$ the next bound holds identically. Group marks by $L-1<\lambda\le L$ for integer $L$. Take $c_0$ small enough that each nonempty such group of small marks contains at most $\exp((L-1)/16)$ elements for large $p$. This follows from the measured-rank bound since $L\gg\ln n$ and $L\le c_0\ln p+1$. Summing over $O(n)$ groups and at most $n$ tests per mark makes the total failure probability tend to zero.

While $d_j\ge p^{-\eta}$, inequality (6) gives $d_{j+1}\le 2Y_x^{1/4} d_j^2$. Hence $2Y_x^{1/4}d_j$ is at most the square of its preceding value after each such step, starting at most $2Y_x^{-1/4}$. After at most $\lceil\log_2(2+s_x)\rceil+O(1)$ steps this puts $d_j\le p^{-\eta}$, since $\ln(Y_x^{1/4}/2)\ge\lambda/5$ for large $p$. Next (6) gives $d_{j+1}\le2Y_x^{1/4}p^{-\eta} d_j\le p^{-\eta/2}d_j$. In at most $\lceil2/\eta\rceil+1$ further steps the missing fraction is below $1/p$, hence zero. All these steps fit within the sampled $n$ times since $s_x\ll F(n)=o(n)$.

For $Y_x>p^{c_0}$, Cauchy–Schwarz applied to (3) bounds the expected absolute magnitude of the convolved Fourier coefficient at a nonzero $h$ by $(p^{-c_0}+p^{-\eta})^{j/2}$. For a fixed sufficiently large $j=j(c_0,\eta)$, the expected sum of these bounds over every such mark and frequency is $o(1)$, since there are at most $p^2$ pairs. With probability tending to one every mark in this range has total nonconstant absolute Fourier mass below one. Fourier inversion then makes its convolved law positive at every residue. Enlarge the additive constant in (1) to include this common $j$. This finishes the simultaneous construction.

## The uniform count and Lehmer's conjecture

Let $K_p^{\rm cov}$ be the fewest disjoint width-$`n`$ windows ending before $p^\xi$ whose binary subset sums fill the field at every mark of order at least $p^\gamma$. The same starts must be used at each mark. From (1) and the counting lower bound, with $s_{\max}=\max_x \ln(p)/\ln Y_x$ in this range, one has
```math
      \lceil s_{\max}\rceil\le K_p^{\rm cov}
                \le \lceil s_{\max}\rceil+\lceil\log_2(2+s_{\max})\rceil+O_{\gamma,\xi}(1).
```
In particular with $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$,
```math
        \limsup_{p\to\infty} K_p^{\rm cov}/F(n)=\ln(2)/\mathcal D\le 4\ln(2)/9 .
```
The scalar lower bound for $\ln Y_x$ and its matching small-unit reductions give this identity. The degree-scale reductions retain order at least $p^\gamma$ by deleting the prime divisors of the norms of $\alpha^j-1$ for $j\le(2X)^\gamma$. [Scalar support and degree-scale lower witnesses](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#reductions-with-high-order-and-a-lower-bound-for-all-times)

Lehmer's conjecture is equivalent to $K_p^{\rm cov}$ being bounded. Under the gap the measured-rank lift gives $\ln Y_x\gg n$, so (1) supplies a fixed number of windows. If a fixed number $k$ covers, then $Y_x\ge p^{1/k}$ for *each original multiplier*, directly by counting the tuples of endpoints. A sequence of nontorsion units with $\ln M(\alpha)\to0$ would contradict this at sufficiently large high-order reductions of each fixed source, using $\ln Y_x\le n\ln M(\alpha)+O_\alpha(\ln n)$. The conjecture asks whether the number of windows can be bounded independently of the prime.

At every sufficiently large reduction of Lehmer's degree-ten Salem unit specifically, five consecutive width-$`n`$ windows already cover the field and no four windows anywhere on the orbit can do so. Five suffice by the existing formula for the first complete binary window because $5\ln\tau>\ln2$. Four fail by $Y_x^4\le\exp(4n\ln\tau+O_\tau(\ln n))<p$. This individual conclusion and the spectral statement for adjacent blocks use different estimates. [First complete binary window at a small Salem number](../../solved-conjectures/research/lehmer-mahler-measure/the-first-complete-binary-window-at-the-reductions-of-a-small-salem-number.md) · [First testing window for the unsigned spectrum](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#exact-number-of-adjacent-blocks-at-a-fixed-algebraic-source)
