# Rare annuli of the binary modular unit on every long orbit interval

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`Y`$ the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in the prime field. Write $`e(v)=\exp(2\pi i v)`$ and fix $`q=1/8`$. The per-site logarithmic deficit of the binary Siegel product at this interior height is

~~~math
 h(v)=\sum_{j\ge1}\ln\frac{(1+q^j)^2}{|1+q^j e(v)|^2},\qquad
 D(t)=\frac1n\sum_{i=0}^{n-1}h(tx^i/p),\qquad t\in\mathbb F_p.
~~~

This divides out the leading cusp value and measures the remaining product relative to its value at zero frequency. Put $`B=h(1/2)`$ and $`m=\int_0^1 h(v)\,dv=2\sum_{j\ge1}\ln(1+q^j)`$. Then $`0\le h\le B`$ and $`0<m<B`$. [Interior product from the transformed characteristics](the-variance-of-the-logarithmic-fourier-magnitudes-of-the-ordinary-word.md#a-positive-exponential-test-at-one-interior-height-of-the-modular-unit)

**Theorem.** Fix $`0<\kappa<1`$, a closed interval $`[u_0,u_1]\subset(0,m)`$, and an integer $`Q\ge2`$. There are $`c,b>0`$ such that at every sufficiently large prime with $`Y\le p^c`$, for every $`a\ne0`$, every interval $`I`$ of consecutive integers of length between $`2p^\kappa`$ and $`\mathrm{ord}_p(x)`$, and every $`u\in[u_0,u_1]`$,

~~~math
 \frac{\#\{s\in I:u\le D(ax^s)\le u+B/n\}}{|I|}
             \ge bY^{-(1+1/Q)}.                                      \tag{1}
~~~

Thus a single such annulus with relative count at most $`p^{-\beta}`$, $`\beta>0`$, implies $`Y\ge\min(p^c,b^{Q/(Q+1)}p^{\beta Q/(Q+1)})`$. Under $`\ln Y=o(\ln p)`$ the upper limit of the negative logarithm of the fraction in (1), divided by $`\ln Y`$, is at most one, uniformly in the displayed ranges. Indeed $`Y\ge n`$ since the singleton sums are distinct, and one can send the fixed integer $`Q`$ to infinity. The band is at distance of order $`n`$ from the mean on the unnormalized logarithmic scale. Establishing an exponentially sparse band uniformly in the multiplier remains open.

## Enough starting points with small deficit

For $`t\in\mathbb F_p`$ put $`F(t)=\prod_{i<n}\cos^2(\pi tx^i/p)`$. It is the characteristic function of the difference of two independent fair binary sums. Its Fourier coefficients are nonnegative, sum to one and have constant term at least $`1/Y`$ by Cauchy–Schwarz. For $`z=\sin^2(\pi v)`$ let $`\lambda_j=4q^j/(1+q^j)^2`$. Concavity of the logarithm gives

~~~math
 e^{-h(v)}=\prod_{j\ge1}(1-\lambda_j z)
    \ge(1-z)^{\sum_j\lambda_j}\ge 1-z,
 \qquad \sum_j\lambda_j\le 4q/(1-q)<1.
~~~

Consequently $`F(t)\le e^{-nD(t)}`$. By Bourgain's incomplete geometric-sum theorem there is $`\delta=\delta(\kappa)>0`$ such that on any exponent interval of length between $`p^\kappa`$ and $`\mathrm{ord}_p(x)`$ each nonconstant additive character of $`ax^s`$ averages to at most $`p^{-\delta}`$ in absolute value. Use his theorem at $`\kappa/2`$ and decrease the saving to absorb its constant. The interval mean of $`F`$ is thus at least $`1/Y-p^{-\delta}`$. Outside $`D<u_0/2`$ its value is at most $`e^{-nu_0/2}`$. Taking $`c<\min(\delta,u_0/(2\ln2))`$ gives a fraction at least $`3/(4Y)`$ with $`D<u_0/2`$ on each such interval for large $`p`$. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

## Return to the mean within a short interval

Let $`K\le\mathrm{ord}_p(x)`$ be a positive integer, $`A=\{x^l:0\le l<K\}`$ and $`D_K(t)=K^{-1}\sum_{l\lt K}D(tx^l)`$. For each fixed $`Q`$ there is a positive integer $`k`$ such that for sufficiently large $`K`$ and any $`w\ne0`$,

~~~math
 \mathbb E_{t\in\mathbb F_p}\left|K^{-1}\sum_{l\lt K}e(twx^l/p)\right|^{2k}
      \ll_Q p^{-1+1/Q}+K^{-Q}.                                         \tag{2}
~~~

Indeed the left side is the normalized count of equal ordered $`k`$-sums of $`A`$, and $`|AA|\le2K<K^{1+\tau(Q)}`$ for large $`K`$. Apply Bourgain's higher additive energy estimate in precisely this range. [Theorem 3 in Shkredov, *Some remarks on the asymmetric sum-product phenomenon*](https://arxiv.org/pdf/1705.09703#page=2)

The function $`h-m`$ has absolutely summable nonconstant Fourier coefficients, with absolute values $`q^{|v|}/(|v|(1-q^{|v|}))`$ at $`v\ne0`$. The sum of those with $`p\mid v`$ is $`O(q^p)`$. For every remaining $`v`$ and site $`i`$, apply (2) with $`w=vx^i`$. The triangle inequality in $`L^{2k}`$ over the harmonics and the $`n`$ sites proves the same bound, up to a fixed factor, for $`\mathbb E_t|D_K(t)-m|^{2k}`$. The sum of the absolute discrete Fourier coefficients of $`D_K-m`$ is bounded uniformly, since dilating a function preserves this bound and averaging preserves it as an upper bound. The $`2k`$th power has the same property with a constant depending on $`k`$. On each orbit interval of length at least $`p^\kappa`$ and at most the order, the geometric-sum estimate therefore gives

~~~math
  \Pr_s\{D_K(ax^s)\le u_1\}
     \ll_{Q,u_1} K^{-Q}+p^{-1+1/Q}+p^{-\delta}.                       \tag{3}
~~~

Here Markov's inequality uses the fixed gap $`m-u_1>0`$. Choose $`K=\lceil C Y^{1/Q}\rceil`$ with $`C`$ sufficiently large. Take $`c`$ also strictly below $`1-1/Q`$ and $`\kappa`$. Then $`K=o(p^\kappa)`$ and (3) is at most $`1/(4Y)`$ for large primes. Remove the final $`K`$ indices of $`I`$, leaving an interval $`I'`$ of size at least $`p^\kappa`$ and $`|I|/2`$. At least $`|I'|/(2Y)`$ starts have both $`D(ax^s)<u_0/2`$ and $`D_K(ax^s)>u_1`$. Every such start reaches a value above $`u_1`$ inside the next $`K`$ observations. The difference of consecutive observations has absolute value at most $`B/n`$, since precisely one site enters the word and one leaves. The first crossing of $`u`$ therefore lands in the stated band. Each crossing index accounts for at most $`K`$ starts. Dividing by $`|I|`$ proves (1).

## An unconditional count near the maximum

For $`3\le L\le\min(n,\mathrm{ord}_p(x))`$, write $`U_L(t)=L^{-1}\sum_{i<L}e(tx^i/p)`$. Over all frequencies, and also on each orbit interval of length between $`p^\kappa`$ and the order, one has

~~~math
 \Pr\{|U_L|\ge 1-L^{-1/18}\}
 \le \exp\left[-\frac{(\ln L)^2}{72\ln 2}
                  +O\big(\ln L\,\ln\ln(3L)\big)\right].                \tag{4}
~~~

The interval version is for sufficiently large $`p`$ depending on $`\kappa`$. In particular (4) bounds the fraction of near-maximal frequencies at the original short width $`L=\lfloor\log_2 n\rfloor`$ and threshold $`|LU_L|\ge L-1`$. At $`L=n`$ it bounds the modular tail $`D\le\lambda_1 n^{-1/18}/2`$ since $`h(v)\ge\lambda_1\sin^2(\pi v)`$. In the remaining range the ordinary collision kernel satisfies $`F\le\exp(-\lambda_1 n^{17/18}/2)`$. Thus (4) also proves $`\ln Y\ge(\ln n)^2/(72\ln 2)-O(\ln n\ln\ln(3n))`$ at every eligible prime. A separate argument through Cartesian incidences gives the stronger constant $`1/(4\ln 2)`$ for the support itself. [Incidence bound for the ordinary support](../../research/lehmer-mahler-measure/triangular-growth-factors-for-geometric-subset-sums-in-a-prime-field.md#counting-lines-between-two-sets-of-binary-sums)

To prove (4) let $`A`$ contain the first $`L`$ powers and let $`B'`$ contain the first $`b=\lfloor L^{17/18}\rfloor`$ powers. Set $`k=\lfloor(\log_2 L)/18\rfloor`$, $`J=2^{k+1}`$, $`M=1+b/L`$. Then $`|AB'|\le M L`$, and $`M^J\le e^2`$. The numerical size condition $`2^{16k}M^J C_*^2(\log_2 L)^8\le b`$ in Shkredov's higher energy theorem holds for large $`L`$ since $`16/18<17/18`$. With $`E^+(A)\le L^3`$, his equation (5), divided by $`L^J`$, gives

~~~math
 \mathbb E_t|U_L|^J
 \le p^{-1}\exp(O(\ln L))
 +\exp\left[(\ln16)k^2-\tfrac{k-1}{2}\ln b
                          +O(k\ln\ln(3L))\right].
~~~

The exponent of the second term is $`-(\ln L)^2/(72\ln2)+O(\ln L\ln\ln(3L))`$. The Fourier coefficients of $`|U_L|^J`$ are nonnegative and sum to one, so transfer to an interval costs at most $`p^{-\delta}`$ even for this varying $`J`$. Since $`L\le n`$, both terms involving negative powers of $`p`$ are absorbed. Markov's inequality costs at most an absolute factor because $`J L^{-1/18}\le2`$. This proves (4). [Shkredov, Theorem 5 and equation (5)](https://arxiv.org/html/1705.09703#Thmsatz5)
