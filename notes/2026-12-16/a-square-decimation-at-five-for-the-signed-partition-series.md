# A square decimation at five for the signed partition series

One coefficient symmetry of Dedekind's eta function suffices to test the benchmark. Fix a log-measure threshold $0<\lambda\le (\log 4)/5$. This includes $\lambda=\log\tau$ for the degree-ten benchmark $\tau\simeq1.17628$. Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $m$th powers of the roots of $P$, with multiplicity. Put
~~~math
 S=\{m\ge1:\ m\text{ odd},\ G_m\ge e^{\lambda m}\},\qquad
 \sum_{j\ge0}u_j q^j=\prod_{m\in S}\prod_{i\ge0}(1-q^{2^im}).
~~~
Write $h=\inf_P\log M(P)$, where $M(P)$ is the Mahler measure. The following alternatives concern the same integer coefficients.

* If $h\ge\lambda$, then $u_{25j+1}=-u_j$ at **every** $j\ge0$.
* If $h<\lambda$, let $M$ be the first missing odd index. In **every** block of $M^2$ consecutive indices $j\ge0$ there is a $j$ for which $u_{25j+1}$ and $u_j$ have different parity. The first mismatch lies between $\lceil(M-1)/25\rceil$ and $M^2-1$.

Consequently, arbitrarily long blocks of parity agreement at one fixed threshold would prove that threshold. At $\log\tau$ they would exclude a first drop of the benchmark. This permits the blocks to start anywhere. An independent way to prove their existence for the unrestricted minima is still needed. [Score comparison and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Threshold selector and its parity](signed-partition-cancellation-at-odd-primes-for-the-first-drop.md#a-single-parity-on-the-gaps-of-the-eta-series)

## The square symmetry

When $h\ge\lambda$, all odd indices are selected, since $G_m\ge e^{hm}$. The parts $2^im$ run through all positive integers exactly once. Euler's pentagonal identity, with $q=e^{2\pi iz}$, takes the form
~~~math
 q\sum_{j\ge0}u_jq^{24j}=\eta(24z)
   =\sum_{\substack{b\ge1\\(b,6)=1}}\chi_{12}(b)q^{b^2}.
~~~
Here $\chi_{12}$ is $+1$ on $\pm1$ and $-1$ on $\pm5$ modulo $12$. Since $24(25j+1)+1=25(24j+1)$, both coefficients vanish together off squares. On squares the signs are opposite because $\chi_{12}(5)=-1$. This proves the first alternative. [Euler's identity](https://dlmf.nist.gov/27.14.E4)

There is also an explicit estimate for closeness inside the disk. Write $F$ for the selected product and $F_{\rm all}$ for Euler's full product. If the first odd omission is $M$, then at every real $0<q<1$,
~~~math
 q^M\le \log\frac{F(q)}{F_{\rm all}(q)}
 \le \frac{q^M}{(1-q)(1-q^M)}.
~~~
The omitted factors include $1-q^M$, and each has a distinct integer exponent at least $M$. Sum $-\log(1-q^k)\le q^k/(1-q^M)$ over $k\ge M$ for the upper bound. Thus a late first omission gives exponentially good accuracy at any fixed positive $q$. Integrating the multiplicative Hecke defect over all heights instead gives an absolute separation independent of $M$. [Integral at the prime three](signed-partition-cancellation-at-odd-primes-for-the-first-drop.md#a-fixed-odd-hecke-norm-with-a-uniform-integral-gap)

## The pole at a fixed fifth root

Suppose $h<\lambda$. A fixed polynomial of log measure below $\lambda$ misses every sufficiently large width by the bound $G_m\le4^{\deg P}M(P)^m$. At the first missing odd index $M$, its actual winner of degree $d$ and log measure $H$ satisfies $d\log2<M(\lambda-H)$. Testing the same polynomial gives $G_m<e^{\lambda m}$ at every $m\ge2M$. Thus $S\subset[1,2M)$ and it contains all odd indices below $M$. In particular $5\in S$ throughout our threshold range, because every nontorsion unit has degree at least two and $G_5\ge4$.

Let $a_j=u_j\bmod2$. The binary expansion of the multiplicity of each part gives, in $\mathbb F_2[[q]]$,
~~~math
 A(q)=\sum_{j\ge0}a_jq^j=\frac1{P(q)},\qquad
 P(q)=\prod_{m\in S}(1-q^m),\qquad D=\deg P=\sum_{m\in S}m\le M^2 .
~~~
Write $s_v=\#\{m\in S:v\mid m\}$. For each primitive fifth root $\xi$ over $\mathbb F_2$, the rational series
~~~math
 C(q)=\sum_{j\ge0}(a_j+a_{25j+1})q^j
~~~
has a pole of order **exactly $s_5$** at $\xi$. In particular $C\ne0$.

Indeed, the pole order of $A$ at $\xi$ is $s_5$, because every $m$ is odd and $1-q^m$ has simple roots. Put $B(q)=\sum_{j\ge0}a_{25j+1}q^j$. Over the algebraic closure of $\mathbb F_2$ the root-of-unity filter gives
~~~math
 t B(t^{25})=\frac1{25}\sum_{\omega^{25}=1}\omega^{-1}A(\omega t).
~~~
For $t^{25}=\xi$, every $\omega t$ in this sum has exact order $125$. The poles on the right therefore have order at most $s_{125}$. The substitution $t\mapsto t^{25}$ has nonzero derivative there, giving the same upper bound for the pole of $B$ at $\xi$. Since $5\in S$, $s_{125}<s_5$. This proves the asserted pole order of $A+B$. The pole is a statement about a rational function over a finite field.

For the block length, write $E$ for forward shift on one-sided sequences. The denominator above is reciprocal in characteristic two and its numerator has degree zero, so $P(E)a=0$ from index zero. Each $1-E^{25m}$ is divisible by $1-E^m$. Hence $P(E^{25})a=0$ as well, and the sequence $a_{25j+1}$ satisfies $P(E)$ in its own index $j$. Their sum satisfies this same order-$D$ recurrence, whose leading and constant coefficients are both one. A block of $D$ zeros would propagate in both directions and contradict the nonzero pole. Finally all coefficients before $M$ agree with the eta product, so a mismatch requires $25j+1\ge M$. These arguments give both bounds in the statement.

## What the pole order measures

In the finite case the measured order $s_5$ satisfies
~~~math
 \left\lfloor\frac{M+4}{10}\right\rfloor\le s_5
 \le\left\lfloor\frac{2M+4}{10}\right\rfloor .
~~~
This counts the odd multiples of five below $M$ and $2M$. Take the pole order to be zero for the identically zero defect in the full case. If $h=0$ and $\lambda\downarrow0$, then $\lambda s_5\to\infty$. In fact at the first missing width the winning measure satisfies $H<\lambda$ and $M\lambda>d\log2$. Its degree $d$ must tend to infinity, by coefficient bounds at bounded degree and Kronecker's theorem. It would therefore suffice to bound the pole order by $O(1/\lambda)$ along any sequence of thresholds tending to zero. The modular identity supplies the fixed observable. The required upper bound on its order is open.
