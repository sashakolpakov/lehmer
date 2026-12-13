# What a random prescribed prefix measures with an arbitrary binary tail

Make an ordinary fair binary word of length \(N\) at multiplier \(x\) and observe its endpoint \(Y_N\). Let \(V_{N,b}(Y_N)\) be the fraction of the \(2^b\) initial bit strings that can be extended to reach this same endpoint in exactly \(N\) sites. The suffix is allowed to depend on the proposed prefix and may be arbitrarily different from the actual suffix. We read in increasing exponent order. Let \(A_b\) be the value of the actual first \(b\) bits, with fair law \(\mu_b\).

## A finite-group inequality with an observable error

Write \(S_j\) for the binary support through width \(j\). At any nonzero prime-field multiplier, set
\[
 D_{N,b}=\big|(S_b-S_b)\cap
                    x^b(S_{N-b}-S_{N-b})\big| .
\]
For every real \(r>0\), simultaneously for \(N\ge b\ge1\),
\[
 \sum_z\mu_b(z)^{r+1}
 \ \le\ \mathbb E V_{N,b}(Y_N)^r
 \ \le\ D_{N,b}^{\,r}\sum_z\mu_b(z)^{r+1}.                    \tag{1}
\]
The power \(r\) counts simultaneous independent proposals when it is a positive integer. More precisely, put \(K\) equal to the intersection in the definition of \(D_{N,b}\). On every sampled path,
\[
       \mu_b(A_b)\le V_{N,b}(Y_N)
           \le \sum_{v\in K}\mu_b(A_b+v).
\]
Any prefix of the same value can use the original tail. The difference of any two compatible prefixes is compensated by the difference of their tails. The upper bound in (1) now follows by applying Hölder to \(\sum_a\mu_b(a)(\sum_{v\in K}\mu_b(a+v))^r\) and the triangle inequality in \(\ell^{1+r}\). Also
\[
 \Pr\left(\ln\frac{V_{N,b}(Y_N)}{\mu_b(A_b)}>\ln D_{N,b}+t\right)
                            \le e^{-t}\qquad(t\ge0).              \tag{2}
\]
Indeed the expected value of the ratio is at most \(D_{N,b}\), by cancelling the actual prefix probability and summing the possible translates. All quantities in the finite-group statements are measurable in the original prime cycle.

## A tail-independent bound for every nontorsion unit

Let the multiplier be an algebraic unit \(\alpha\) of degree \(d\). Write \(u\) for the number of conjugates of modulus exactly one, counted over all embeddings. After dividing a difference by \(\alpha^b\), every compatible difference belongs to a single set of at most
\[
                  D_b\le C_\alpha(b+1)^u                         \tag{3}
\]
order elements. This set works for **every suffix length**. One can also take \(D_b\le (C(b+1))^d\) with an absolute \(C\), without knowing the discriminant.

In fact the normalized difference is in \(\mathbb Z[\alpha]\). For an embedding of modulus \(\rho>1\) its prefix description gives absolute value at most \(\sum_{i=1}^{b}\rho^{-i}\le\min(b,1/(\rho-1))\). For \(\rho<1\) its suffix description gives at most \(1/(1-\rho)\), and its prefix description at most \((\rho^{-b}-1)/(1-\rho)\). Their minimum never exceeds \(1/(1-2^{-1/b})=O(b)\): the first finite geometric sum decreases with \(\rho\), and the suffix bound increases, so the maximum is at \(\rho^b=1/2\). For \(\rho=1\) the prefix cost is at most \(b\). Partition each resulting real interval or complex disk into boxes of coordinate side \(1/3\), using one coordinate per real embedding and two per nonreal conjugate pair. Each product box contains at most one order element, since the norm of the difference of any two would have absolute value strictly less than one. This proves both estimates, including uniformity in \(N\).

Consequently one has (1) with \(D_b\) throughout, and
\[
  0\le H(\mu_b)-\mathbb E[-\ln V_{N,b}(Y_N)]\le \ln D_b .
\]
On a single infinite fair tape the difference between \(-\ln\mu_b(A_b)\) and \(-\ln V_{N,b}(Y_N)\) is at most \(\ln D_b+2\ln b\) for all sufficiently large \(b\), simultaneously for every \(N\ge b\), almost surely. The envelope on the right of the path inequality can use the same set for every \(N\). Apply (2) to that envelope and sum \(b^{-2}\).

In particular one random endpoint with an arbitrarily long adjustable suffix retains the Shannon entropy rate almost surely as its prescribed prefix grows. The normalized information \(-b^{-1}\ln\mu_b(A_b)\) converges to \(\inf_j H(\mu_j)/j\) by the subadditive ergodic theorem, since concatenating the two given value classes gives a lower bound on the probability of their combined value. The same normalization of \(-\ln V_{N,b}\) thus gives this rate. For \(r>0\), the rate of \(-(rb)^{-1}\ln\mathbb E V_{N,b}^r\) is the ordinary Rényi entropy rate of order \(1+r\). The limits for the power sums follow by concatenation and \((s+t)^{1+r}\ge s^{1+r}+t^{1+r}\). At \(r=1\) this is the fair collision exponent.

For a fixed source with \(0<\ln M(\alpha)<\ln2\) the conclusions hold at \(N=\lceil\log_2p\rceil\) at every sufficiently large reducing prime, simultaneously for all \(b\le N\). A nonzero signed difference at width \(N\) has norm bounded by \(N^d M(\alpha)^N<p\). In particular any modular completion at that width lifts, giving the same pathwise bound on a common sequence of fair bits for all those primes. For a moving source the same proof works whenever the full binary partition through the tested width is known to lift. The absolute error in log probability from (3) is then at most \(O(d\ln(2b))\) before the tail term in (2). For general moving degrees this error can exceed the prefix entropy. [Moving-source binary transfer](how-long-all-subset-sums-at-a-slow-first-reunion-agree-with-one-algebraic-source.md)

## What changes if every prefix must keep its ordinary fair mass

Let \(\Gamma_{N,b}=\sum_y\min_u\Pr(Y_N=y\mid u)\), where \(u\) ranges over the \(2^b\) initial strings. This is the common mass of all the conditional endpoint laws. Suppose \(k\) embeddings of the unit are contracting, counting both members of nonreal conjugate pairs. Write \(H=\ln M(\alpha)\), \(r=\min(k,b)\). One has
\[
 \Gamma_{N,b}\le\min\left(1,\ 2\exp\left[-\tfrac12
       \max\{r(e^{2bH/r}-1),\ c b^2(e^{2H}-1)/k\}\right]\right) .    \tag{4}
\]
The constant \(c>0\) is absolute. In particular, if genuinely common fair mass stays above a fixed positive threshold, the number of contracting embeddings is at least a constant times \(b^2H\). This includes complex contracting spaces with arbitrary angular distribution and holds with any available suffix length.

In real coordinates on the contracting embedding space, let \(A\) be multiplication by \(\alpha\) and \(v\) the embedded unit element. Then
\[
    C=\sum_{j\ge0}A^jvv^T A^{jT}
        =ACA^T+vv^T
\]
is positive definite by the Vandermonde rank of the distinct conjugates. Its series converges since the spectral radius is less than one. The common centered fair suffix is sub-Gaussian in every direction with covariance proxy \(C_b/4\), where \(C_b=A^b C A^{bT}\). Put \(V=(v,Av,\ldots,A^{b-1}v)\), \(G=V^TC_b^{-1}V\). Choose the two complementary prefixes whose translation difference is \(V\epsilon\), where \(\epsilon\) is any vector of signs. Project along \(C_b^{-1}V\epsilon\) and separate their conditional laws by the hyperplane midway between the two means. The common mass is bounded by the sum of the two Hoeffding tails across that hyperplane, at most \(2\exp(-\epsilon^TG\epsilon/2)\).

Since \(C=C_b+VV^T\) and \(|\det A|=e^{-H}\), one has \(\det(I+G)=e^{2bH}\). The average sign quadratic form is \(\operatorname{tr}G\), which is at least \(r(e^{2bH/r}-1)\) by arithmetic-geometric mean on the at most \(r\) nonzero eigenvalues, padding with zeros if necessary. For the second bound let \(w_i=C_b^{-1/2}A^iv\), \(0\le i<b\). The length of \(w_i\) equals \(\|C^{-1/2}A^{i-b}v\|\). Since \(C^{-1/2}AC^{1/2}\) is a contraction, all these lengths are at least \(\|C^{-1/2}A^{-1}v\|=\sqrt{e^{2H}-1}\), the last identity being the determinant formula at \(b=1\). For a uniform unit vector \(s\) in \(\mathbb R^k\), \(\mathbb E|s\cdot w_i|\ge c_0\|w_i\|/\sqrt{k}\), for example by the second and fourth spherical moments. In a direction attaining the mean lower bound for the sum, choose \(\epsilon_i=\operatorname{sign}(s\cdot w_i)\). This gives \(\|\sum_i\epsilon_i w_i\|^2\ge c_0^2 b^2(e^{2H}-1)/k\), proving (4). Exact binary partition transfer preserves the conditional laws up to relabeling their finite supports, so (4) applies to the same prime reductions as (3). [Single-site covariance bound](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md) · [Single-place obstruction and all-prime fair switches](how-many-initial-bits-can-be-switched-independently-at-a-fair-prime-endpoint.md)

There is also a bound when the mass loss \(\varepsilon=1-\Gamma_{N,b}\) is small. In the same projection let \(S=\epsilon^TG\epsilon>0\). The two laws are translates by a distance \(S\), and the standard deviation of either is at most \(\sqrt S/2\). At least three quarters of either law lies in an interval of length \(2\sqrt S\) about its mean, by Chebyshev's inequality. Partition this interval using half-open intervals of length \(S\). Some such interval has mass at least \(c\min(1,\sqrt S)\). The difference between the two laws' probabilities of the appropriate half-line equals this interval mass. Thus for all sufficiently small \(\varepsilon\),
\[
                bH\le C\varepsilon^2,\qquad
                b^2 H\le C k\varepsilon^2 .
\]
These conclusions use the actual conditional probabilities. The unweighted existence of all bit assignments, even at a typical endpoint, has a different scale.
