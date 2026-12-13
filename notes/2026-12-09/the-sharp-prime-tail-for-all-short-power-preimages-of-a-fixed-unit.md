# The sharp prime tail for all short power preimages of a fixed unit

Fix a nontorsion algebraic unit \(\alpha\) and \(0<\eta\le1\). At a prime \(p\) take \(n=\lceil\log_2p\rceil\). Let \(A_\alpha(p)\) contain every \(y\in\mathbb F_p^\times\) with \(y^b=z\) for some integer \(1\le b\le\eta n\) and some prime-field reduction \(z\) of \(\alpha\). One may also require \(\operatorname{ord}_p(y)>\sqrt p\). Put \(Y_p=|A_\alpha(p)|/n\). Write \(\Pr_X,\mathbb E_X\) for the uniform law over primes \(X<p\le2X\). Then
\[
 \lim_{T\to\infty}\frac{-\ln(\liminf_X\Pr_X(Y_p>T))}
                         {\ln T\,\ln\ln T}
 =\lim_{T\to\infty}\frac{-\ln(\limsup_X\Pr_X(Y_p>T))}
                         {\ln T\,\ln\ln T}
 =\frac{2}{\ln2}.                                                       \tag{1}
\]
Equivalently at the level of raw prime moments the following sharp exponent holds, using either the inner limsup or the inner liminf:
\[
 \lim_{k\to\infty}\frac1k\ln\ln\!\left(\mathrm e+
                \limsup_{X\to\infty}\mathbb E_X(1+Y_p)^k\right)
                         =\frac{\ln2}{2}.                               \tag{2}
\]
This permits \(Y_p\) to grow exceptionally large at exceptional primes. It also holds for the union from any nonempty fixed finite list of such seeds. The upper bound concerns the full family of roots regardless of their subset-sum behavior. At a fixed seed with \(\ln M(\alpha)<\delta\ln2\), taking \(\eta\) small enough makes **every** one of these roots have at most \(p^\delta\) subset sums at all sufficiently large primes. [Lower tail, order and binary estimates](how-one-low-rank-source-forces-arbitrarily-large-logarithmic-packets.md)

## Small divisors of the index

Write \(K=\mathbb Q(\alpha)\), \(P=p-1\) and \(I(z)=P/\operatorname{ord}_p z\). For \(B=\lfloor\eta n\rfloor\), the count contributed by one reduction is at most
\[
   \sum_{b\le B}\gcd(b,P)\,{\bf1}_{\gcd(b,P)\mid I(z)}
        \le B\sum_{\substack{d\mid I(z)\\d\le B}}\frac{\varphi(d)}d
        \le B\,\tau_{\le n}(I(z)),
\]
where \(\tau_{\le n}\) counts divisors through \(n\). This is an upper bound even if the sets of roots for different \(b\) overlap. There are at most \([K:\mathbb Q]\) reductions to consider.

Put \(N=\lceil\log_2(2X)\rceil\). Uniformly for \(m\le N^{1/8}\), the mean number of reductions for which \(m\mid I(z)\) is at most \(C_\alpha/(m\varphi(m))\). Indeed a corresponding degree-one prime ideal of \(K\) splits in \(E_m=K(\zeta_m,\alpha^{1/m})/K\), outside the fixed index and discriminant primes and primes dividing \(m\). The bounded-failure theorem for Kummer degrees gives \([E_m:K]\gg_\alpha m\varphi(m)\). The effective Chebotarev upper bound applies to the identity class: \([E_m:\mathbb Q]\ll_\alpha m^2\) and the root discriminant of \(E_m\) is \(O_\alpha(m^2)\). To check the latter, the compositum with the cyclotomic field costs at most a factor \(m\) in root discriminant. Over \(K(\zeta_m)\) the relative Galois group acts by a subgroup of the \(m\)-th roots of unity, of order \(a\mid m\), and the minimal polynomial of the chosen radical is \(T^a-(\alpha^{1/m})^a\) with constant coefficient a unit. Its discriminant gives another factor at most \(m\) in root discriminant. Thus \(\ln(|\mathrm{disc}(E_m)|[E_m:\mathbb Q]^{[E_m:\mathbb Q]})=o(\ln X)\) uniformly, and the possible exceptional-zero term still gives the required upper bound. [Kummer degree lower bound, Proposition 9](https://www.sciencedirect.com/science/article/pii/S0022314X20303371) · [Thorner and Zaman, Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/1803.02823)

Set \(y_0=N^{1/16}\), and let \(I_s(z)\) be the part of \(I(z)\) supported on primes at most \(y_0\), with their full exponents. If \(I_s(z)>y_0\) then it has a divisor in \((y_0,y_0^2]\), by multiplying its prime factors one at a time. The preceding incidence estimate and \(\varphi(m)\gg\sqrt m\) show that the probability of this event for even one reduction is \(O_\alpha(y_0^{-1/2})\). Call the complement good.

For every fixed positive integer \(k\), the discarded primes contribute \(o_{\alpha,k}(1)\) to the dyadic mean of \((1+Y_p)^k\). To see this, the variable \(Y_p\) is always at most \([K:\mathbb Q]\tau_{\le N}(P)\). Expand the \(2k\)-th power of the divisor count by tuples of divisors of \(P\) through \(N\). Their least common multiple \(m\) is at most \(N^{2k}\). Even without the individual cutoffs the number of tuples having least common multiple \(m\) is
\[
       g_{2k}(m),\qquad g_j(\ell^a)=(a+1)^j-a^j,\quad g_j(1)=1,
\]
extended multiplicatively. The Brun–Titchmarsh upper bound for \(p\equiv1\bmod m\) gives an expectation at most \(C\sum_{m\le N^{2k}}g_{2k}(m)/\varphi(m)\). For fixed \(k\) the local sum over powers of \(\ell\) is \(O_k(1/\ell)\); the Euler product is \(O_k((\ln(2N))^{C_k})\). Cauchy–Schwarz now disposes of the exceptional \(O_\alpha(N^{-1/32})\) fraction. Here and below the prime limit precedes the limit in the moment index.

## Large prime divisors and moment growth

On good primes there is an upper bound for the smooth contribution using
\[
  \mathbb E_X\!\left[{\bf1}_{\rm good}\sum_z\tau(I_s(z))^j\right]
     \le C_\alpha H_j,\qquad
  H_j=\prod_\ell\left(1+\sum_{a\ge1}
            \frac{(a+1)^j-a^j}{\ell^a\varphi(\ell^a)}\right).            \tag{3}
\]
In fact \(\tau(I_s)^j=\sum_{m\mid I_s}g_j(m)\), and every \(m\) being tested on good primes is at most \(y_0\). Sum the small-divisor incidence estimate. The product obeys
\[
                 \ln H_j\ll 2^{j/2}(1+j)\ln(2+j).
\]
For primes at most \(2\cdot2^{j/2}\) each local log is \(O((j+1)\ln(2+j))\), by comparison with \(\sum_{a\ge1}(a+1)^j 2^{-2a}\). For larger primes the local sum is \(O(2^j/\ell^2)\) by the geometric ratio bound on successive terms \((a+1)^j/\ell^{2a}\). Summing this tail even over all integers costs \(O(2^{j/2})\).

Let \(W=\#\{\ell\mid P:\ell\text{ prime},\ y_0<\ell\le N\}\). Any divisor through \(N\) uses at most 16 of these primes counting repetitions. Hence \(\tau_{\le N}(I(z))\le \tau(I_s(z))(1+W)^{16}\). For each fixed \(j\) the mean of \(\binom Wj\) is at most \(C C_0^j/j!\) in the prime limsup: the product of \(j\) chosen primes is at most \(N^j\), so Brun–Titchmarsh applies, and \(\sum_{y_0<\ell\le N}1/(\ell-1)\) is bounded absolutely. Counting ordered tuples on their set of distinct entries gives
\[
                 \limsup_X\mathbb E_X(1+W)^m\le C'(m+1)^m
\]
for each integer \(m\ge1\), with \(C'\) absolute. Use Hölder with exponents \((k+1)/k,\ k+1\) on the product of the smooth \(k\)-th power and \((1+W)^{16k}\). At most a fixed number of terms arise from the choices of \(z\); bounding sums or maxima among these contributes at most \(O_\alpha(1)^k\). Equations (3) and the last moment estimate consequently give
\[
       \ln\!\left(\mathrm e+\limsup_X\mathbb E_X(1+Y_p)^k\right)
                      \ll_\alpha 2^{k/2}(k+1)\ln(2+k)+O_\alpha(k\ln(2+k)).
\]
This proves the upper half of (2). For (1) use Markov with \(k=\lfloor(2/\ln2)(\ln\ln T-4\ln\ln\ln T)\rfloor\) as \(T\to\infty\). The lower probability and moment bounds are the fixed-primorial splitting construction, which supplies order \(>\sqrt p\) and applies at any fixed \(\eta>0\). This proves both assertions for either choice about the order. Replacing one seed by finitely many costs at most a fixed factor in \(Y_p\) in the upper moment calculation, and any one of the seeds gives the lower bound.

## All slow fractional powers of a primitive seed

The same sharp tail applies to a larger family if the small binary support is part of the test. Suppose the class of \(\alpha\) in the units of \(K=\mathbb Q(\alpha)\) modulo torsion is primitive, and let \(\ln M(\alpha)<\delta\ln2\) with \(0<\delta<1\). Take \(n\le V(p)\le p^\kappa\), where \(\delta+3\kappa<1\). Count all distinct \(y\) of order \(>\sqrt p\) with \(|S_n(y)|\le p^\delta\) and
\[
    y^b=z^u,\quad z\text{ a reduction of }\alpha,\quad
               1\le b\le V(p),\quad 1\le |u|\le V(p),\quad (|u|,b)=1,
\]
Dividing this count by \(n\), the two prime-tail limits (1) again equal \(2/\ln2\). Formula (2) holds for the truncated limiting moments from the packet theorem. If \(V(p)=p^{o(1)}\), it holds for the raw moments as well.

In fact outside \(O_{\alpha,\delta}(X^{\delta+3\kappa}(\ln X)^C)\) primes in each dyad, every such presentation of a slow \(y\) has \(b<n\) and \(|u|<u_\alpha\), with \(u_\alpha\) fixed independently of \(p\). As in the [independent-lane calculation](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md#the-exact-count-from-one-primitive-seed), at every native root of \(\beta^b=\alpha^u\) the degree over \(\mathbb Q(\alpha^u)\) is \(b\). If \(b\ge n\) the whole \(n\)-site word is independent. If \(|u|\ge u_\alpha\), choose \(u_\alpha\) so that a conjugate of \(\alpha^u\) has modulus at least two for either sign of \(u\). Then every binary word within each lane is injective by the finite geometric series, and independence of lanes gives the full \(2^n\) endpoints. The argument uses the range \(b\ge n\) or \(|u|\ge u_\alpha\) only.

For a fixed pair \(u,b\), all roots above all conjugates belong to the monic integral polynomial \(\prod_{\sigma:K\hookrightarrow\mathbb C}(T^b-\sigma(\alpha)^u)\) of degree \(b[K:\mathbb Q]\), logarithmic measure \(|u|\ln M(\alpha)\) (unit norm handles the negative sign). Fix either dyadic width. At each distinct irreducible factor \(P\) in the preceding full-rank range, draw the difference \(W\) of two uniformly random binary words. All nonzero words have \(W(\beta)\ne0\) there. The number of dyadic primes at which a marked reduction of this factor gives a collision for this difference is bounded by
\[
         \frac{\deg(P)\ln n+n\ln M(P)}{\ln X},
\]
from the absolute norm bound, with the zero word excluded. At any prime with a small-support marked root choose one such root before drawing \(W\). Its excess collision probability over the zero-word event \(2^{-n}\) is at least \(p^{-\delta}-2^{-n}\gg X^{-\delta}\). Average the norm bound, then sum over factors, pairs and widths. The sum of the factor degrees and logarithmic measures is bounded by those of the displayed product, yielding the stated exceptional count. A modular solution is covered by one of the factors by reduction over the chosen place at \(z\). This proof uses the degree and measure summed over the factors only once.

On the other primes all slow entries belong to the short-root families of the finitely many units \(\alpha^u,\ 0<|u|<u_\alpha\). Hence the upper tail follows from (1), and roots at \(u=1,\ b\le\eta n\) for sufficiently small fixed \(\eta>0\) give the matching lower bound. Fixed truncations of moments ignore the power-saving exceptional set. In a subpolynomial window the total number of candidates including every exceptional prime is \(O_\alpha(V^3)=X^{o(1)}\); its contribution to any fixed raw moment vanishes. The statements control rational powers of a fixed primitive source even when the allowed window grows far beyond the binary width.
