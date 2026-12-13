# A fixed-radius frequency certificate for the original binary sums

At a prime $p$ let $n=\lceil\log_2p\rceil$, let $x\in\mathbb F_p^\times$ and write $Y=|S_n(x)|$ for the number of distinct binary subset sums of its first $n$ powers. Write $b$ for the largest number of sites whose binary sums are all distinct, and $\Phi_x(g)=n^{-1}\sum_{i<n}e_p(gx^i)$. Put $\delta=1/1000$. Let $k$ nonzero directions have the following property at the individual mark:
```math
      \text{for each }h\ne0\text{, some }u\text{ among the directions satisfies }
                      |\Phi_x(hu)|<1-\delta.                               \tag{1}
```
Then at that prime and that multiplier,
```math
  Y\ \ge\ \left[\frac{2}{1+(2/p)^{1/(2ank)}}\right]^n
       \ \ge\ \exp(c n/k)\qquad(p\ge5),                                    \tag{2}
```
where $a=\lceil\ln(2)/[-2\ln(1-\delta)]\rceil$ and $c>0$ is absolute for this choice of radius. This estimates the original binary support directly and needs no algebraic source. The choice of any other fixed $0<\delta<1$ gives the first inequality with the same formula for $a$. A lower bound of the same order holds with a constant depending on that radius.

Conversely, at any $x\ne1$ with $b\to\infty$, at most $C n/b$ directions suffice. If the order of $x$ is at least $p^\gamma$ for fixed $0<\gamma<1/2$, all directions can be of the form $x^t$ with $0\le t\le p^\xi$, for any fixed $0<\xi<1$. The constant then depends on $\gamma,\xi$. In fact the same times work at *every* mark with that order and rank at least a prescribed $r\to\infty$, using at most $C_{\gamma,\xi} n/r$ times. They can be chosen to give disjoint windows. Consequently for one multiplier, along any sequence in this order range, the least number of such times tends to infinity exactly when $\ln Y=o(n)$. The arbitrary-direction version also holds along sequences with $x\ne1$, defining an impossible test count as infinity.

## Positive Fourier coefficients give the support certificate

Set $Q_s=p^{-1}\sum_h|\Phi_x(h)|^{2s}$. The Fourier coefficients of $|\Phi_x|^{2s}$ are the probabilities for the differences of two independent $s$-step walks with replacement, and are nonnegative. The constant coefficient is $Q_s$. Thus the mean of the product over the $k$ dilations of $h$ is at least $Q_s^k$. By (1), its upper bound at $s=an$ is $1/p+(1-\delta)^{2an}\le2/p$. Jensen's inequality gives $Q_{an}\ge Q_n^a$.

For the original fair-bit collision probability $C$, Fourier inversion gives
```math
 C=\mathbb E_h\prod_{i=0}^{n-1}\frac{1+\Re e_p(hx^i)}2
     \ \le\ \mathbb E_h\left(\frac{1+|\Phi_x(h)|}{2}\right)^n .
```
This is arithmetic-geometric mean applied at each frequency. The triangle inequality in $L^n$, followed by monotonicity of probability-space norms, gives $C^{1/n}\le(1+Q_n^{1/(2n)})/2$. Combine with $Y\ge1/C$ to prove (2). In its second inequality use $v=\ln(p/2)/(2ank)$. The function $-\ln((1+e^{-v})/2)$ is bounded below by $v/(1+e)$ for $0\le v\le1$, and $\ln(p/2)\gg n$ for $p\ge5$. [Moment comparison for the unsigned power walk](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md)

## Counting the fixed annulus by moving a dissociated subset

Put $m=\lceil n/2\rceil$. The first $m$ sites contain a dissociated set of size at least $b/2$. Split a maximum set at the middle. Either the first piece suffices or the second piece can be shifted to the beginning, rescaling its sums by an invertible power of $x$. Take a dissociated set $I$ of any size $s$ up to the rank of that prefix.

Suppose a frequency $g$ satisfies $|\Phi_x(g)|\ge1-\delta$. Put $w=(x-1)g$. The sum of the centered squared phases on the first $n-1$ sites at $w$ satisfies
```math
          \sum_{j=0}^{n-2}\|wx^j/p\|^2
             \le \frac n4(1-|\Phi_x(g)|^2)\le n\delta/2 .                  \tag{3}
```
Indeed adjacent squared chord differences sum to at most $4n(1-|\Phi_x(g)|^2)$, and a squared centered phase is at most the squared chord divided by sixteen. Average the squared phases on $t+I$ over $0\le t<n-m$. Each index is counted at most $s$ times, and $n-m\ge n/3$ for $n\ge3$. At least half the shifts have squared sum at most $3\delta s$.

For each shift use the Riesz product
```math
 P_t(g)=\prod_{i\in I}\big(1+\tfrac12\cos(2\pi(x-1)gx^{t+i}/p)\big).
```
Since $`\ln(1+\tfrac12\cos(2\pi z))\ge\ln(3/2)-2\pi^2\|z\|^2`$, each of the good shifts has $P_t(g)\ge e^{s/4}$ at the chosen $\delta$. The average of the products over $t$ is consequently at least $e^{s/4}/2$ throughout the fixed annulus. Each product has nonnegative Fourier coefficients with sum $(3/2)^s$. Its constant coefficient equals one. Indeed dissociation and $x\ne1$ rule out every nonempty signed selection of the factors having frequency zero.

For a uniform full-field frequency, averaging the products therefore bounds the annulus probability by $2e^{-s/4}$. A uniform nonzero direction at a prescribed $h\ne0$ costs at most a factor $p/(p-1)$ in this estimate. Taking $s\ge b/2$ gives the required exponentially small probability at each $h$. For $b\to\infty$, $C n/b$ independent directions make the union bound over $h$ tend to zero for a large absolute $C$. The same union bound can include all $p$ multipliers with rank at least $r$.

For observations on the orbit itself, the short random time $T$ in the shared-time theorem satisfies $|\mathbb E e_p(z x^T)|\le p^{-\eta}$ for all $z\ne0$, uniformly for the prescribed order range. At $g=h x^T$ the mean of each $P_t$ is consequently at most $1+p^{-\eta}(3/2)^s$. Truncate $s$ to the smaller of the prefix rank and $\lfloor\eta\ln(p)/(2\ln(3/2))\rfloor$. This retains $s\gg_{\gamma,\xi} b$ for large $p$. The probability that (1) fails with one time at a given pair $(x,h)$ is thus at most $4e^{-s/4}$. Sum the independent-test probabilities over at most $p^2$ pairs. The time sampler has largest point mass at most $1/\lfloor p^\rho\rfloor$ for fixed $\rho>0$, so even $O(n)$ selected times have pairwise gaps of at least $n$ with probability tending to one. [Short random time and Bourgain's multilinear estimate](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#a-short-random-time-with-small-additive-fourier-coefficients)

Finally $2^b\le Y\le\sum_{i\le b}\binom ni$. For the second inequality take the lexicographically first word at each endpoint. On any nondissociated set of sites, one of the two colliding bit patterns can never occur in a representative, since replacing it by its earlier counterpart preserves the endpoint. Thus these representatives shatter no set larger than $b$, and Sauer's lemma gives the bound. It follows that a positive fraction of $n$ in $\ln Y$ forces a positive fraction in $b$. This proves the stated sequential equivalence together with (2). [Rank bound for binary sums](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

## The unresolved uniform bound

The measured-rank theorem and Dobrowolski's bound give $b\gg n/F(n)$ at every sufficiently large prime and every mark of order greater than $2n^2$, for $F(n)=(\ln n/\ln\ln n)^3$. Indeed below a small fixed rank fraction the lift has degree at most $n$ and $\ln M(\alpha)\ll b/n$, whereas $\ln M(\alpha)\gg1/F(n)$ by the degree bound and finiteness in bounded degree. Hence $O(F(n))$ directions suffice for the fixed radius in (1), including the shared orbit times at the larger order cutoff.

A fixed number of tests uniformly at all high-order marks would give $Y\ge e^{c'n}$ at those same marks by (2). A positive Mahler gap conversely makes $b\gg n$ by the lift, so a bounded number of shared tests would work. If measures approach one, fix a unit with $H=\ln M$ arbitrarily small. At its arbitrarily large reductions of order at least $p^\gamma$ the fixed-source estimate $Y\le\exp(nH+O_\alpha(\ln n))$ contradicts any prescribed uniform lower exponent. Thus the constant-radius statement is equivalent to Lehmer's conjecture and also supplies a finite certificate at individual marks. Its uniform constant remains unknown.

## A graph on the original power positions

Use the same random construction with a sufficiently large constant in the number of tests. For any fixed pair $(x,h)$ the probability of at least half of its $k$ tests lying in the outer annulus is at most $2^k(4e^{-s/4})^{k/2}$ in the orbit construction. The union bound over $p^2$ pairs still tends to zero. Thus at least half the windows at each frequency have modulus below $1-\delta$. Form the symmetric Cayley multigraph of $\mathbb F_p$ by adding the generators $\pm x^{t+i}$ for the selected times and $0\le i<n$, with equal weight per occurrence. Its normalized adjacency eigenvalue at $h$ is the average of $\Re\Phi_x(hx^t)$ over the windows. At every $h\ne0$ the absolute value is at most $1-\delta/2$ by the triangle inequality. This is an absolute spectral gap for a graph using $kn$ original power positions.

Conversely suppose the normalized adjacency has upper spectral gap $g>0$ for some list of $k$ windows. Take the fair binary subset sum on the $kn$ sites, with independent bits. At each nonzero frequency the squared Fourier magnitude is a product of $kn$ factors $(1+\cos(2\pi h x^{t+i}/p))/2$. Their arithmetic mean is at most $1-g/2$, giving squared magnitude at most $(1-g/2)^{kn}$. Parseval and the support bound $Y^k$ give
```math
              Y\ge [p^{-1}+(1-g/2)^{kn}]^{-1/k}.                            \tag{7}
```
If $p(1-g/2)^{kn/2}<1$, Fourier inversion makes the fair law positive at every residue, proving full coverage. The separate covering argument using the uniform law on distinct endpoints gives a sharper count of disjoint windows up to an additive logarithm. [Near-optimal coverage by shared disjoint windows](how-many-disjoint-windows-of-the-original-powers-cover-the-prime-field.md)
