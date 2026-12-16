# Approximating the score Lambert series by logarithms of modular units

Let $G_k$ be the least $2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[k]}$ are the $k$th powers of the roots of $P$, with multiplicity. Set $c_m=(G_{64m^6}/1024)\bmod 2$, taking the representative zero or one. Write $q=e^{2\pi iz}$ and

~~~math
 L(z)=\frac54+\sum_{m\ge1}m c_m\frac{q^m}{1-q^m}.
~~~

If the degree-ten benchmark wins at every dyadic width from 64 onward, then $c_m=\mathbf1_{31\nmid m}$ and $L=(31E_2(31z)-E_2(z))/24$. If there is a strict drop, let $M$ be the first missing index prime to 31. The bits agree with the benchmark below $M$ and vanish for $m\ge bM$, with $b=(17/6)^{1/6}$. The results here allow every possible choice of the intermediate bits. [Proof of the arithmetic alternatives](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

In the drop case, for each $\varepsilon>0$ there are a rational modular unit $U$ on some $X_0(N)$, normalized to one at infinity, and a positive integer $h$ such that

~~~math
 \sup_{y>0}\sqrt y\,
 \left(\int_0^1\left|L(x+iy)-\frac54-\frac1h\log U(x+iy)\right|^2\,dx\right)^{1/2}<\varepsilon .
~~~

The holomorphic logarithm has value zero at infinity. Each approximant works simultaneously at every height. Its derivative with respect to $2\pi iz$ is a genuine holomorphic modular form of weight two. At the benchmark the displayed supremum is infinite for every normalized modular unit of every finite level $X_0(N)$. Thus approximation by these logarithms and modularity of $L$ itself distinguish the two alternatives in opposite ways.

## The logarithmic expansion and its cost

Put $B(z)=-\sum_{k\ge1}\log(1-q^k)$. Its $n$th Fourier coefficient is $\sigma_{-1}(n)=\sum_{r\mid n}1/r$. There is a unique expansion

~~~math
 L-\tfrac54=\sum_{d\ge1}v_d B(dz),\qquad
 u_d=d v_d=\sum_{m\mid d}\mu(d/m)m^2 c_m,
~~~

where $\mu$ denotes the Möbius function. Indeed $B(z)=\sum_{r\ge1}r^{-1}q^r/(1-q^r)$. Matching the coefficient of the $m$th Lambert summand gives $\sum_{d\mid m}d v_d=m^2c_m$, hence the inversion. The identities converge on compact subsets of the disk, since $|u_d|\le\zeta(2)d^2$.

For the norm in the display above, denoted by $\|\cdot\|_*$, one has $\|B(dz)\|_*\ll d^{-1/2}$. In fact

~~~math
 \sum_{n\le X}\sigma_{-1}(n)^2
 \le X\sum_{a,b\ge1}\frac{1}{ab\,\operatorname{lcm}(a,b)}
 \le X\zeta(3)\zeta(2)^2 .
~~~

The second inequality follows by writing $a=gr$, $b=gs$ with $g=\gcd(a,b)$. Partial summation against $e^{-4\pi dny}$ and Parseval give the norm estimate uniformly in $y$.

The weighted absolute sum of the unique coefficients has the following scale:

~~~math
 \sum_{d\le X}\frac{|v_d|}{\sqrt d}\asymp
 \begin{cases}
 X^{3/2} & \text{at the benchmark},\\
 \min(X,M)^{3/2} & \text{after a drop},
 \end{cases}\qquad X\ge2 .
~~~

All implied constants are absolute. The upper bound follows on writing $d=mk$ and estimating by $\zeta(3/2)\sum_{m\le X}\sqrt m\,c_m$. For $d<M$ prime to 31, every divisor is active and $u_d=d^2\prod_{\ell\mid d,\ \ell\ {\rm prime}}(1-\ell^{-2})\ge d^2/\zeta(2)$. At the benchmark this holds at every $d$ prime to 31. Summation gives the lower bounds. After a drop, for $R\ge bM$ the tail beyond $R$ costs at most $O(M^2/\sqrt R)$, by $\sum_{k>R/m}k^{-3/2}\ll\sqrt{m/R}$.

## Constructing the modular units

For integers $d\ge1$, $Q\ge2$, use

~~~math
 B_{d,Q}(z)=B(dz)-(2-Q^{-1})B(Qdz)+(1-Q^{-1})B(2Qdz).
~~~

Then $\|B_{d,Q}-B(dz)\|_*\ll(Qd)^{-1/2}$. The discriminant product gives the exact identity

~~~math
 \exp(-24Q B_{d,Q})=
 \Delta(dz)^Q\,\Delta(Qdz)^{-(2Q-1)}\,\Delta(2Qdz)^{Q-1}.
~~~

The exponents sum to zero, and their sum weighted by the respective dilations is zero as well. Hence the product is a modular unit on $X_0(2Qd)$ whose value at infinity is one. The logarithmic derivative of such a unit transforms with weight two. It is holomorphic at each cusp since a unit there is a power of the local parameter times a nonvanishing analytic factor. [Discriminant modular form](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/1/12/a/a/) · [Discriminant product and modular transformation](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

After a drop, approximate using $\sum_{d\le R}v_d B_{d,Q}$. Its error in $\|\cdot\|_*$ is $O(M^2/\sqrt R+M^{3/2}/\sqrt Q)$ for $R\ge bM$. Since the $v_d$ are rational, clearing denominators and taking the product of the corresponding units gives a single $U$ and $h$ as asserted.

At the benchmark, the coefficient $a_n$ of $L$ is at least $n$ for $31\nmid n$. Parseval on the interval $y^{-1}\le n\le2y^{-1}$ therefore gives $\sqrt y\,\|L(\cdot+iy)-5/4\|_2\gg y^{-1}$ as $y\downarrow0$.

For any normalized modular unit $U$ on $X_0(N)$, the positive Fourier coefficients of its logarithmic derivative $f$ satisfy $|[q^n]f|\ll_f\sigma_1(n)$. For the Eisenstein component this follows from the weight-two basis of dilates of divisor sums with Dirichlet characters, including the usual differences of dilated $E_2$. For the cuspidal component $g$, the boundedness of $y|g(x+iy)|$ on the upper half-plane gives $|[q^n]g|\ll_g n$ by integrating at height $1/n$. Consequently $|[q^n]\log U|\ll_f\sigma_1(n)/n=\sigma_{-1}(n)$. The square-mean estimate above gives $\|\log U\|_*<\infty$, proving divergence of the benchmark distance for every such unit. [Eisenstein decomposition, coefficient formula (4) and Theorems 5.8–5.9](https://wstein.org/books/modform/modform/eisenstein.html)

## A sign test for the minimizing scores

At the benchmark $u_d>0$ at every $d$ prime to 31. After any drop, for every nonzero integer $j$ the two sets $\{d:31\nmid d,\ u_d=j\}$ and $\{d:31\nmid d,\ u_d=-j\}$ have equal natural densities. The total density of $d$ prime to 31 with $u_d\ne0$ is positive. Thus a strict limiting majority of positive signs among these nonzero coefficients would exclude a drop, regardless of how late it occurred.

To see the symmetry, fix an integer $B_0>\max(31,bM)$ and let $P_*$ be the product of all primes up to $B_0$. Write $d=sr$, where all prime factors of $s$ divide $P_*$ and $\gcd(r,P_*)=1$. Every active divisor of $d$ divides $s$, so $u_d=u_s\mu(r)$. The density of such $r$ with $\mu(r)=+1$ equals the density with $\mu(r)=-1$. Indeed $\sum_{r\le X,\ (r,P_*)=1}\mu(r)=o(X)$ follows from the prime number theorem for the Möbius function by convolving with the indicator of integers supported on primes dividing $P_*$. This indicator has summable reciprocals. The squarefree $r$ coprime to $P_*$ have positive density by the squarefree sieve. For each fixed $s$ prime to 31 the two densities in question therefore agree. The sum over such $s$ converges, since $\sum_{s}1/s=\prod_{\ell\mid P_*}(1-\ell^{-1})^{-1}$. Taking $s=1$ proves positivity, as $u_1=1$. The values of $u_d$ are bounded by $\sum_{m:c_m=1}m^2$ in this case, so summation over the nonzero $j$ gives equal positive and negative fractions.

The sign criterion asks for information about the minimum over polynomials. The modular approximation proved above by itself supplies no such sign bias.
