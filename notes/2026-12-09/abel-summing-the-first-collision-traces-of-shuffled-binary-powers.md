# Abel summation of the first collision traces of shuffled binary powers

Let \(g_1,\ldots,g_n\) be the first \(n\) powers of a multiplier in a uniform random cyclic ordering. At a finite prime, the fair collision probability on a window \(I\) is the Fourier integral
\[
 q_I=\frac1p\sum_{\xi\in\mathbb F_p}
          \prod_{i\in I}\left|\frac{1+e^{2\pi i\xi g_i/p}}{2}\right|^2.
\]
Equivalently it is the probability that two independent fair binary words give the same sum on those sites. This definition also works at a native algebraic source. Count every cyclic window once by its initial slot and set
\[
             D_n(L)=\sum_{|I|=L}(2^L q_I-1).
\]
The subtraction removes the pairs of identical words. A signed return \(w\ne0\) contributes exactly \(2^{-|\operatorname{supp} w|}\) to every summand whose window contains its support. Both choices of the global sign are counted.

Fix a nontorsion algebraic unit with at least one signed return. Let \(r\) be the smallest number of sites in a return and \(T\) the number of such shortest returns up to translation and reversal of all signs. Write \(a_n=n^{(r-2)/(r-1)}\) for the length scale. For fixed \(s>0\) and \(B>0\), define the Abel sum
\[
     A_{n,B}(s)=\frac1{a_n^2}
       \sum_{1\le L\le\min(n,Ba_n)} e^{-sL/a_n}D_n(L).
\]
Taking the logarithm inside each window gives a regularization over the full range in (4) below. For the raw trace on the scale of the first collisions,
\[
      \lim_{B\to\infty}\lim_{n\to\infty}\mathbb E A_{n,B}(s)
                          =\frac{2^{1-r}r!T}{s^{r+1}}.                 \tag{1}
\]
At a golden root \(r=3,T=1\), so the value is \(3/(2s^4)\). All expectations refer to ordering the original powers. Summing through all \(n\) positions at once measures the full collision entropy, including at an individual prime and in any ordering. Write \(A_{n,\mathrm{full}}\) for that sum. For any scale \(1\le a_n\le n\),
\[
 \left|\frac1n\ln(1+A_{n,\mathrm{full}}(s))
               -\left(\ln 2+\frac{\ln q_{[n]}}n\right)\right|
       \le \frac{s}{a_n}+\frac{2\ln(2n)}n.                            \tag{2}
\]
Thus even when the first-collision limit (1) is finite, replacing the two limits by the full sum can give exponential divergence. At any fixed source with \(M(\alpha)<2\), the exponential rate of the full sum is at least \(\ln(2/M(\alpha))>0\). These conclusions transfer to every sufficiently large reducing prime for that source at \(n=\lceil\log_2p\rceil\). [Faithful reduction and the first-collision law](the-first-noninjective-interval-in-a-random-order-of-binary-powers.md) · [Support growth at a fixed source, Theorem 1](https://arxiv.org/html/1810.13363v2)

## The mean and its fluctuations

Use the falling factorial \((L)_k=L(L-1)\cdots(L-k+1)\), taking it to be zero for \(k>L\). For each signed support of size \(k\), its probability of lying in a fixed length-\(L\) window is \((L)_k/(n)_k\). Consequently
\[
 \mathbb E D_n(L)=n\sum_{w\ne0}\frac{(L)_{|w|}}{2^{|w|}(n)_{|w|}},
 \qquad |w|=|\operatorname{supp}w|.                                   \tag{3}
\]
There are \(2nT+O_\alpha(1)\) signed returns of minimum size. At \(L=\lfloor ua_n\rfloor\), their contribution to (3) divided by \(a_n\) converges to \(2^{1-r}Tu^r\). Here \(n^2(a_n/n)^r=a_n\).

A primitive return has no proper nonempty zero subsum with its given signs. At a fixed source, the number of signed primitive returns on \(k\) sites is at most \(2nC_\alpha^{k-1}\), uniformly in \(k\). For \(0\le L\le Ba_n\) let \(z=L/(2n)\) and \(P=\sum_{w\text{ primitive}} z^{|w|}\). Then \(P=O_{\alpha,B}(n(a_n/n)^r)=O_{\alpha,B}(a_n/n)\), and the sum on arities above \(r\) is \(O_{\alpha,B}(n(a_n/n)^{r+1})\). Each nonprimitive return decomposes into two or more disjoint signed primitive subsums. Summing over unordered collections of primitives bounds its contribution per window by \(e^P-1-P=O(P^2)\), since \((L)_k/(n)_k\le(L/n)^k\). These estimates, multiplied by \(n/a_n\), both tend to zero. The errors are uniform on bounded \(u\)-intervals. Thus (3), followed by a Riemann sum, gives \(2^{1-r}T\int_0^B e^{-su}u^r\,du\) as the inner limit in (1). The gamma integral gives (1). [Primitive template bound](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

The fluctuations have an explicit law as well. Let \(\Pi\) be the Poisson process on positive span lengths with mean count \(rT u^{r-1}\) up to \(u\). On a bounded range the normalized shortest-support spans converge to \(\Pi\). To verify joint counts, apply the factorial-moment proof of the first-collision law to a finite partition into span intervals. A single support in \((v,w]\) contributes the difference of the single-support probabilities at the endpoints. For disjoint supports the errors after deleting a bounded number of used slots are lower order, and the overlapping-support contribution is bounded by the count at the largest endpoint. These are the mixed factorial moments of independent Poisson counts. [Single-support probabilities and overlap estimates](the-first-noninjective-interval-in-a-random-order-of-binary-powers.md)

If a shortest support has least cyclic window width \(h\le Ba_n\), it belongs to exactly \((L-h+1)_+\) windows of every \(L\le Ba_n\) for large \(n\). Indeed its short enclosing arc is unique when it fits, since the complementary large gap exceeds half the circle. Global sign reversal doubles its weight. The expected total error contributed by longer primitives and composites is \(o(a_n)\) at \(L=\lfloor Ba_n\rfloor\), and their contributions are nonnegative and increasing in \(L\). Hence
\[
  \frac{D_n(\lfloor ua_n\rfloor)}{a_n}
      \ \Longrightarrow\ 2^{1-r}\sum_{v\in\Pi}(u-v)_+ .
\]
For the truncated Abel sum, the limiting weight of a point \(v\le B\) is \(2^{1-r}\int_v^B e^{-su}(u-v)\,du\), by the same window count. Sending \(B\to\infty\) gives the finite random variable \(2^{1-r}s^{-2}\sum_{v\in\Pi}e^{-sv}\), whose mean is (1).

## A logarithmic regularization that converges over the full range

The logarithm of each individual window trace gives an Abel sum with a single limit and all widths included. Put
\[
 J_n(L)=\sum_{|I|=L}\ln(2^Lq_I),\qquad
 \mathcal J_n(s)=a_n^{-2}\sum_{L=1}^{n} e^{-sL/a_n}J_n(L).
\]
Each summand in \(J_n(L)\) is the deficiency of the window's fair collision entropy relative to its injective value \(L\ln2\). Write \(c_r=\ln(1+2^{1-r})\). For every fixed \(s>0\), at every fixed source under the hypotheses above,
\[
 \mathcal J_n(s)\ \Longrightarrow\ \frac{c_r}{s^2}\sum_{v\in\Pi}e^{-sv},
 \qquad
 \lim_{n\to\infty}\mathbb E\mathcal J_n(s)
                  =\frac{c_r r!T}{s^{r+1}}.                            \tag{4}
\]
In particular the full regularized mean at the golden source is \(6\ln(5/4)/s^4\).

For a fixed \(B\), with probability tending to one no cyclic window of length at most \(Ba_n\) contains either a longer primitive or two shortest supports. The bound for a longer localized primitive is \(O_{\alpha,B}(n(a_n/n)^r)\). For two disjoint shortest supports there are \(O_\alpha(n^2)\) pairs, and fitting their union costs \(O_B((a_n/n)^{2r-1})\) per pair by choosing its leftmost occupied site. There are \(O_\alpha(n)\) overlapping pairs with at least \(r+1\) occupied sites, since their relative translation has boundedly many possibilities. Their total probability is \(O_{\alpha,B}(n(a_n/n)^r)\). All three bounds tend to zero. On this event each contributing window contains just one primitive up to sign, so that \(\ln(2^Lq_I)=c_r\) there. The compact-range Poisson calculation now applies with weight \(c_r\). Its mean also converges: the raw nonnegative compact Abel sum already converges in distribution and in mean to an integrable limit as shown above, hence is uniformly integrable, and it bounds the logarithmic sum.

For the tail write \(z=L/(2n)\). When \(L/n\) is at most a sufficiently small source-dependent constant, the primitive bound gives \(P\le C_\alpha n(L/n)^r\), and the decomposition into disjoint primitives gives \(\mathbb E(2^Lq_I)\le e^P\). Jensen's inequality yields \(\mathbb E J_n(L)\le C_\alpha n^2(L/n)^r\). For larger \(L/n\), the deterministic bound \(J_n(L)\le nL\ln 2\) implies the same inequality after increasing \(C_\alpha\). At all widths,
\[
                 \mathbb E J_n(L)\le C_\alpha a_n(L/a_n)^r.
\]
The expected exponentially damped tail beyond \(Ba_n\), after normalization, is bounded by a constant times a Riemann sum for \(\int_B^\infty e^{-su}u^r\,du\). It tends to zero as \(B\to\infty\), uniformly in the limit over \(n\). This proves (4) both for the law and the mean. The constant in the tail estimate depends on the algebraic source.

## Why the full span range has a different answer

Put \(X=2^nq_{[n]}\ge1\). For every cyclic window, \(2^Lq_I-1\) is a sum over a subset of the signed terms of \(X-1\), each with exactly the same positive weight. At \(L=n\) all \(n\) starts give \(X-1\). Therefore
\[
       \frac{n}{a_n^2}e^{-sn/a_n}(X-1)\le A_{n,\mathrm{full}}(s)
                        \le\frac{n^2}{a_n^2}(X-1).
\]
Adding one and taking logarithms proves (2). The native fair entropy rate \(\lim_n -n^{-1}\ln q_{[n]}\) exists by subadditivity, since two independent blocks can each return separately. The support bound and Cauchy–Schwarz give the stated divergence when \(M(\alpha)<2\). At a moving source (2) is still exact up to its displayed error. To prove a uniform gap by this trace one needs an upper bound for its full normalized logarithm strictly below \(\ln 2\) at the required primes.

For prescribed \(r\), the number \(T\) in (4) itself is bounded independently of the degree and measure. Normalize the least exponent to zero and its sign to be positive. The remaining \(r-1\) signed powers sum to \(-1\) without a vanishing subsum, so the prescribed-target bound gives \(T\le\exp(C(r-1)^5\ln(2r))\). The full-width estimate would have to control contributions from unbounded arities as the source varies. [Prescribed-target bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)
