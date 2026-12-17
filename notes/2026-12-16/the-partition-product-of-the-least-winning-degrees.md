# The partition product of the least winning degrees

Let $P$ range over the monic minimal polynomials of nontorsion algebraic units. At every positive integer width $n$, raise each root to its $n$th power, retaining multiplicities, to obtain $P^{[n]}$. Give $P$ score $2^{\deg P}\|P^{[n]}\|_1$, where the norm sums the absolute coefficients. Let $G_n$ be the least score and $d_n$ the least degree among its minimizers. With $q=e^{2\pi iz}$ and $\operatorname{Im}z>0$, form the partition product and its logarithmic derivative

~~~math
 \Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n},
 \qquad Q_d(q)=q\frac{d}{dq}\log\Pi(q)
          =\sum_{n\ge1}\frac{n d_n q^n}{1-q^n}.
~~~

The coefficient of $q^m$ in $\Pi$ counts partitions of $m$ in which a part of size $n$ can have any of $d_n$ colors. Every exponent comes from the unrestricted minimum at its own width. Write $h=\inf_P\log M(P)$ for the infimum of the log Mahler measures. Let $\tau$ be the measure of the degree-ten benchmark $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. A *first drop* occurs if that benchmark first loses on the grid $64,128,256,\ldots$. It occurs exactly when $h<\log\tau$. [First-drop theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

## The leading term at the positive real cusp

Both limits below exist in $[2,+\infty]$ and have the same value

~~~math
 \lim_{t\downarrow0}\frac{t\log\Pi(e^{-t})}{\zeta(2)}
   =\lim_{t\downarrow0}\frac{t^2Q_d(e^{-t})}{\zeta(2)}
   =\bar d,\qquad \zeta(2)=\frac{\pi^2}{6}.
~~~

* If the benchmark persists, $\bar d=10$. In fact $\Pi(q)$ is $q^{10/24}\eta(z)^{-10}$ times a finite rational product.
* If a first drop occurs, $\bar d\ge56$.
* If $h$ is attained and $D$ is the least attaining degree, then $D\le\bar d<2D$. If $h$ is unattained, then $\bar d=+\infty$.

Thus an arithmetic upper bound strictly below $56$ for either normalized radial limit would prove benchmark optimality. A finite upper bound would already prove attainment of a positive gap.

To prove the claims, use $2^a M(P)^n\le 2^a\|P^{[n]}\|_1\le4^aM(P)^n$ for $a=\deg P$. The upper bound is strict for a nontorsion unit since some root has modulus different from one. Comparing with the benchmark gives $d_n=O(n)$, so the three power series defining $\Pi$, $\log\Pi$ and $Q_d$ converge in the open disk. Comparison with each fixed $P$ gives $n^{-1}\log G_n\to h$. Winners of bounded degree and bounded measure lie in a finite coefficient box. Hence if $h$ is unattained then $d_n\to\infty$. If degree $D$ attains $h$, its score bounds every winning degree strictly below $2D$. All winners then belong to a finite family and those of height greater than $h$ eventually leave it. [Unrestricted score comparisons](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

In the attained case $d_n$ has a Cesàro mean $\bar d$. Indeed each powered coefficient is a finite sum of powers of products of conjugates, hence a real linear recurrence sequence. A candidate's score is the maximum of finitely many signed sums of such sequences. For the finite family above, the event $d_n=j$ is a Boolean combination of signs of real recurrences, with ties counted according to the least-degree rule. The indicator of $u>0$ is $(\operatorname{sgn}(u)^2+\operatorname{sgn}(u))/2$, and that of $u=0$ is $1-\operatorname{sgn}(u)^2$. Each product of signs is the sign of a product, which is again a recurrence sequence. The theorem of Bell and Gerhold gives a natural density to its positive and negative sets. Each winning-degree event therefore has a natural density, proving existence of the mean. Every sufficiently late winning degree is between $D$ and $2D-1$. [Bell and Gerhold, The Positivity Set of a Recurrence Sequence](https://arxiv.org/abs/math/0506398)

For bounded $d_n$ with mean $\bar d$, partial summation gives $u\sum_n d_ne^{-un}\to\bar d$ and $u^2\sum_n n d_ne^{-un}\to\bar d$ as $u\downarrow0$. Both expressions are bounded for all $u>0$, by the geometric series and its derivative. Expand each Euler factor in harmonics $k\ge1$ and apply these limits at $u=kt$. For both radial limits the resulting summands are bounded by a constant times $1/k^2$ and converge to $\bar d/k^2$. If $d_n\to\infty$, lower comparison with every constant on a sufficiently late tail gives infinite limits. Finitely many omitted factors contribute $O(t\log(1/t))$ and $O(t)$ respectively to the normalized limits.

At the benchmark $d_n=10$ for every $n\ge4096$ by the ordinary-width comparison. The exact finite factor multiplying $q^{10/24}\eta(z)^{-10}$ is $\prod_{n<4096}(1-q^n)^{10-d_n}$. If a smaller measure exists, a fixed source of that measure eventually beats the benchmark at every ordinary width. Every late winner then has measure below $\tau$ and degree at least $56$ by the low-degree comparison and census. [Ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Degree floor after a drop](../2026-12-15/the-cusp-limit-of-the-dyadic-defect-of-the-score.md#separation-at-the-degree-ten-benchmark)

## A quasimodular form with the same leading term at every rational cusp

Suppose that $h$ is attained. There are an integer $B\ge1$ and bounded real weights $w_n$ that are periodic modulo $B$ and satisfy $w_{-n}=w_n$. For

~~~math
 Q_w(q)=\sum_{n\ge1}\frac{nw_n q^n}{1-q^n}
~~~

one can add a constant to obtain a holomorphic weight-two quasimodular form on a congruence subgroup. For **every** root of unity $\xi$,

~~~math
     \lim_{t\downarrow0} t^2
           \big(Q_d(\xi e^{-t})-Q_w(\xi e^{-t})\big)=0 .
~~~

Here is how to obtain the weights from the candidates. Write every signed-score comparison in the finite family as $u(n)=\sum_\lambda c_\lambda\lambda^n$, with real integer $c_\lambda$, combining repeated bases. The bases are nonzero and conjugate pairs have equal coefficients. Take the tuple $v$ of all phases $\lambda/|\lambda|$ used anywhere in these comparisons. The closure $K$ of its integer powers is a compact subgroup of a finite-dimensional torus. Its identity component $K^0$ is a torus, and the component group is cyclic of some finite order $B$, generated by $vK^0$.

On the component $v^rK^0$ express a comparison as $u(n)=\sum_\rho\rho^n f_\rho(v^n)$ for $n\equiv r\pmod B$, ordered by decreasing distinct moduli $\rho=|\lambda|$. Each $f_\rho$ is a real trigonometric polynomial there. Take the first one that is not identically zero on the component. Its zero set has Haar measure zero. Off an arbitrarily small neighborhood of that zero set its absolute value is bounded below, and the later terms divided by $\rho^n$ tend uniformly to zero. If all the polynomials vanish identically, the comparison gives equality throughout the progression. Thus the Boolean comparisons give an almost everywhere defined least winning degree on the component. Conjugate pairing with real coefficients gives $f_\rho(x^{-1})=f_\rho(x)$ on $K$. Inversion therefore carries the resulting degree function on component $r$ to that on component $-r$.

Let $w_r$ be the normalized Haar mean of this degree function. For every multiple $L$ of $B$, the sequence $v^{r+Lj}$ equidistributes on $v^rK^0$. Indeed $v^B$ generates a dense subgroup of $K^0$, and every positive power map on the connected torus is surjective. Equidistribution follows by testing characters. Removing the zero sets in the comparison argument now shows that the mean of $d_n$ on each residue class modulo $L$ equals its $w_r$. This proves $w_{-r}=w_r$ and

~~~math
    \lim_{X\to\infty}\frac1X\sum_{n\le X}(d_n-w_n)\,\xi^{kn}=0
~~~

for every root of unity $\xi$ and every positive $k$, by using a common multiple of $B$ and the order of $\xi$.

Apply the second partial-summation limit in the preceding section to $(d_n-w_n)\xi^{kn}$ at $u=kt$. Upon expanding $Q_d-Q_w$ in harmonics, each scaled summand tends to zero and is bounded by $C/k^2$. This proves matching of the leading radial terms, including at cusps where the common term vanishes.

For the quasimodular claim, the residue class $0\pmod B$ contributes $Bw_0(1-E_2(Bz))/24$, with $E_2$ the weight-two Eisenstein series. For $0<r<B$, the product over the pair of residues $r,-r$ is, up to an explicit power of $q$, the generalized Dedekind eta function

~~~math
 E_r^{(B)}(z)
 =q^{B B_2(r/B)/2}
   \prod_{m\ge0}(1-q^{Bm+r})(1-q^{B(m+1)-r}),
 \qquad B_2(x)=x^2-x+1/6.
~~~

Some positive integer power of $E_r^{(B)}$ is a modular unit on a congruence subgroup. Its logarithmic derivative is a holomorphic modular form of weight two there, since a cusp zero or pole gives only a constant term in the logarithmic derivative in a local Fourier parameter. Consequently the paired contribution to $Q_w$ is a constant minus $w_r q(d/dq)\log E_r^{(B)}$. For $2r=B$ multiply this expression by $1/2$ to account for the doubled Euler factors. Adding all pairs and the term at residue zero proves the claim. The weights may be real because only a linear combination of logarithmic derivatives is used. [Yang, Transformation Formulas for Generalized Dedekind Eta Functions](https://ir.lib.nycu.edu.tw/bitstream/11536/26403/1/000224115200011.pdf) · [Zagier, Elliptic Modular Forms and Their Applications](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

This all-cusp comparison also holds when the degrees under consideration are restricted to any fixed cutoff $D\ge2$, since bounded degree ensures attainment of the restricted height minimum. An upper bound for the unrestricted positive-cusp limit below $56\zeta(2)$ before normalization remains open.

## A fixed discrepancy at finite height after the first drop

Remove the finitely many small widths and divide the remaining product by the ten-color benchmark. The resulting product is

~~~math
 R(q)=\prod_{n\ge4096}(1-q^n)^{-(d_n-10)}.
~~~

All exponents $d_n-10$ in the denominator are nonnegative. Indeed at these widths the comparison through degree $19$ has the benchmark as its least-degree winner. If it loses, every winning degree is at least $56$. Thus $R=1$ under persistence. If the benchmark first loses at dyadic width $M$, then for every real $N\ge\max(4096,M)$,

~~~math
          \frac{1}{N}\log R(e^{-1/N})\ \ge\ 46e^{-3}.                 \tag{1}
~~~

To see the onset, take a winning polynomial of degree $d\ge56$ at $M$, and write $H=\log M(P)$. Its score bounds give $M(\log\tau-H)>(d-20)\log2$. At any width $n\ge17M/6$, one has $n(\log\tau-H)>(2d-10)\log2$ since $(2d-10)/(d-20)\le17/6$ for $d\ge56$. This same polynomial now has score at most $4^d e^{nH}<2^{10}\tau^n$, below the benchmark at every such ordinary width. [Score and degree comparisons](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

Take $L=\max(4096,\lceil17M/6\rceil)\le3N$. Each factor from $L$ onward contributes at least $46e^{-n/N}$ to $\log R(e^{-1/N})$, by $-\log(1-v)\ge v$. Summing the geometric series gives at least $46 e^{-L/N}/(1-e^{-1/N})\ge46Ne^{-3}$. This proves (1). An upper bound strictly below $46e^{-3}$ at an unbounded sequence of such real-cusp scales would therefore exclude every first drop.
