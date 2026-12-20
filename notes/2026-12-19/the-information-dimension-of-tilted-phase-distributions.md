# The information dimension of tilted phase distributions

At the critical moment there are two possibilities for the empirical distribution of the angles. If the critical Abel average vanishes, every limiting random measure is almost surely a point mass. If the average has a positive limit, that limit is a lower bound on the information dimension. In the second case even the part of the distribution left after removing **all** atoms must carry a nonzero cosine moment.

## The phase distribution in the prime

Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Write $x$ for the selected multiplier, $n=2^j$ for the bit length of the prime $p$, $M$ for the logarithm of the number of ordinary binary sums on its first $n$ powers and $h=M/n$. For $\xi$ uniform in the prime field put

~~~math
   \mu_\xi=\frac1n\sum_{i=0}^{n-1}\delta_{\xi x^i/p}
         \quad\text{on }\mathbb R/\mathbb Z,\qquad
   X=\int\cos(2\pi y)\,d\mu_\xi(y).
~~~

Take a subsequence on which $M^{-1}\ln\mathbb E e^{\lambda M X}$ converges locally uniformly to $P(\lambda)$ for $\lambda\ge0$. Use even $k$ with $k/M\to c>0$ and give the uniform frequency law density $|X|^k/\mathbb E|X|^k$. Set

~~~math
   \lambda_c=\mathop{\rm argmin}_{\lambda>0}
           \{P(\lambda)-c+c\ln(c/\lambda)\},\qquad
   s=c/\lambda_c,\qquad I(s)=c-P(\lambda_c).
~~~

The [moment formula and concentration](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#taking-an-individual-even-moment) give $0<s\le1$, $|X|\to s$ in tilted probability and

~~~math
       \frac1M\ln\frac{|X|^k}{\mathbb E|X|^k}
                      \longrightarrow I(s)
                     \quad\text{in tilted probability}.               \tag{1}
~~~

Write $H_B(\mu)$ for Shannon entropy in nats on the $B$ equal half-open intervals starting at zero. For **any limit in distribution** of the random measures $\mu_\xi$ under this tilt, the limiting random measure $\mu$ almost surely satisfies

~~~math
   \boxed{\displaystyle
      H_B(\mu)\ge(1-I(s))\ln B-4\quad(B=2,3,\ldots),\qquad
      \liminf_{B\to\infty}\frac{H_B(\mu)}{\ln B}\ge 1-I(s).}           \tag{2}
~~~

The liminf is the lower information dimension. If $\mu_{\rm d}$ denotes the nonatomic part then

~~~math
        \left|\int\cos(2\pi y)\,d\mu_{\rm d}(y)\right|
                \ge s-I(s)\ge \min(s,1-s)P(1).                       \tag{3}
~~~

Indeed the total atomic mass is at most $I(s)$. Separating any finite set of $N$ atoms of mass $a$ in total gives the entropy upper bound $\ln 2+a\ln N+(1-a)\ln B$. Now use continuity of the first cosine moment, (1) and the [concavity bound for the spectral rate](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#one-spectral-cutoff-is-enough).

At $c=1$ we have $1-I(s)=P(\lambda_1)\ge P(1)$ since $\lambda_1\ge1$. Here $P(1)$ is the subsequential limit of the [critical Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation). By the [critical moment test](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#the-test), $s=1$ exactly when $P(1)=0$. In that case the absolute cosine moment is one, so each realization of $\mu$ is either $\delta_0$ or $\delta_{1/2}$. Otherwise (3) is strictly positive.

## The cost of prescribing phase intervals

Use the [lifting unit](all-short-strides-at-one-near-minimum-in-the-original-prime.md#preserving-the-excess-and-the-prime), writing $\beta$ for the lift, $d$ for its degree and $H$ for its log measure. The [scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give $H\sim h\to0$, $h\gg(\ln j/j)^3$ and $d\ln n=o(M)$. For each integer $2\le B\le n$ take

~~~math
    r=\lceil(\ln B)/H\rceil,\qquad
    \ell=r f,\qquad f=[\mathbb Q(\beta):\mathbb Q(\beta^\ell)] .
~~~

To get $\ell$, start at $r$ and iterate the right side of the equation for $\ell$. Each term divides the next by field inclusion and the tower law. The sequence stabilizes since $\ell\le rd$. The log measure of $\beta^\ell$ is $\ell H/f=rH\ge\ln B$, counting embeddings with multiplicity. Uniformly $r$ is bounded by a fixed power of $j$ and $\ell/n\le rd/n=O(d\ln n/M)=o(1)$.

Partition the $\ell$ residue classes into $r$ groups of $f$ consecutive classes. Each group contains $m=n/r+O(f)\sim n/r$ sites. Under the **uniform** frequency law the chance of any prescribed list of $m$ bins on these sites is at most

~~~math
                         (e^3/B)^m .                                 \tag{4}
~~~

To see this, majorize the indicator of each bin of midpoint $u$ by $\pi^2 F_B(y-u)/(4B)$, where

~~~math
      F_B(y)=B^{-1}\left|\sum_{a=0}^{B-1} e^{2\pi\mathrm i a y}\right|^2 .
~~~

This follows from the sine formula for $|y-u|\le 1/(2B)$. Every Fourier coefficient has modulus at most one before the prefactor. Expanding the product and taking absolute values after averaging leaves only relations on the selected powers of $x$ with coefficients of magnitude below $B$. Every such relation lifts exactly, since a nonzero native value has log absolute norm at most

~~~math
             d\ln(mB)+nH\le 2d\ln n+nH=o(n)<\ln p .
~~~

After dividing by the initial power, independence of $1,\ldots,\beta^{f-1}$ over $\mathbb Q(\beta^\ell)$ forces a separate relation in each of the $f$ classes. The lattice is therefore a direct sum on disjoint coordinates. Within each class a basis consists of all fitting shifts of the monic minimal polynomial of $\beta^\ell$. In increasing order of the shifts every Gram–Schmidt length is at least $e^{rH}$. Indeed after subtraction of earlier shifts the polynomial is still the minimal polynomial times a monic polynomial, so Jensen and Parseval give this bound. As in the [Gaussian progression estimate](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#large-activity), the number of relations in the box is at most

~~~math
    e^{m/2}\sum_{v\text{ in the lattice}} e^{-\|v\|^2/(2B^2)}
          \le e^{m/2}\left(\sum_{z\in\mathbb Z}e^{-z^2/2}\right)^m .
~~~

For each basis coordinate in turn the shifted Gaussian sum is bounded by the centered one by Poisson summation. This also covers the zero lattice. Since the one-dimensional sum is below four, multiplying by the prefactors proves (4).

## Entropy before and after tilting

Fix any family of $e^{o(M)}$ nonzero multipliers before drawing $\xi$. For any $\epsilon>0$, with tilted probability tending to one, simultaneously for **all** $2\le B\le n$ and every $b$ in the family,

~~~math
             H_B(\mu_{b\xi})\ge(1-I(s)-\epsilon)\ln B-3 .             \tag{5}
~~~

If this fails, concavity of entropy gives a group whose empirical entropy is below that same threshold. A histogram of entropy $u$ allows at most $e^{mu}$ lists by the multinomial theorem. Since $b\xi$ is uniform before tilting, (4) bounds the uniform probability for this group by

~~~math
              \binom{m+B-1}{m}\exp\big(-(I(s)+\epsilon)m\ln B\big).
~~~

Uniformly $m\ln B\sim M$ since $\ln B\le rH<\ln B+H$. For $B\le\sqrt n$ the log histogram count is at most $B\ln(m+1)=o(M)$. For larger $B$ it is at most $m(1+\ln(1+B/m))=O(m\ln j)=o(M)$ since $B/m\le 2r$. Summing over groups, bin counts and multipliers costs only $e^{o(M)}$. On the event in (1) where the density is at most $e^{(I(s)+\epsilon/2)M}$ this still tends to zero after tilting. This proves (5).

For fixed $B$ weak limits can lower the bin entropy by at most $\ln 2$. Indeed pass to a joint limit of the phase and its original bin label. Given the bin of the limiting phase, the original label is either that bin or its cyclic predecessor, with the latter possible at a left endpoint. Thus the closure of each entropy lower bound in (5) retains it with loss $\ln 2$. Taking $b=1$, passing to laws on that closed set and then taking countably many $B$ and $\epsilon\downarrow0$ gives (2). The result separates the two cases of the critical average and leaves open which can occur.
