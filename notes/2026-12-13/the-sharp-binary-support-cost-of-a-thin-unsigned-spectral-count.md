# The sharp binary support cost of a thin unsigned spectral count

At a prime $p$ put $n=\lceil\log_2p\rceil$. Let $A=(a_1,\ldots,a_n)$ be a list in $\mathbb F_p$. Write $Y(A)$ for the number of binary subset sums and $\Phi_A(h)=n^{-1}\sum_i e^{2\pi i h a_i/p}$. For nonzero multipliers $U=(u_1,\ldots,u_k)$ let
```math
           E(A,U)=\{h:\ |\Phi_A(u_jh)|\ge1-1/n\text{ for all }1\le j\le k\}.
```
Fix $k\ge1$ and $0\le\sigma<1$. Even if all $a_i$ are required to be distinct and nonzero, the optimal support exponent satisfies
```math
   \lim_{p\to\infty}\frac{k\ln n}{\ln p}
       \min_{A,U:\ |E(A,U)|\le p^\sigma}\ln Y(A)=2(1-\sigma)\ln2.             \tag{1}
```
For $\sigma=0$, zero is the only surviving frequency. Thus even complete extinction of nonzero frequencies in these thin annuli permits subexponential binary support. For consecutive geometric lists, the separate disjoint-window count uses their common arithmetic recurrence. [Consecutive powers and their disjoint-window spectral entropy](counting-surviving-frequencies-in-consecutive-disjoint-power-windows.md)

## The lower bound from a typical multiplicity vector

Take $s=n^2$ independent uniform draws from the sites with replacement. Each multiplicity has mean $n$ and variance at most $n$. The binomial Bernstein bound and a union bound show that with probability at least $1/2$ all $n$ multiplicities lie in the interval $[n-C\sqrt{n\ln n},n+C\sqrt{n\ln n}]$, for any sufficiently large fixed $C$ at all sufficiently large $n$. Subtracting the same integer lower endpoint from each multiplicity translates the sum by a deterministic field element. The remaining multiplicities are nonnegative integers with binary length at most
```math
                    L=\frac{\ln n}{2\ln2}+O(\ln\ln n).
```
Their sums therefore belong to a translate of $S(A)+2S(A)+\cdots+2^{L-1}S(A)$, where $S(A)$ is the set of original binary sums. The $s$-draw endpoint has at least half its mass on at most $Y(A)^L$ points. Its collision probability $Q_s=p^{-1}\sum_h|\Phi_A(h)|^{2s}$ is at least $1/(4Y(A)^L)$ by Cauchy–Schwarz.

The Fourier coefficients of $|\Phi_A|^{2s}$ are the probabilities for the differences of two independent endpoints, so they are nonnegative. The mean product of its $k$ dilations is at least $Q_s^k$ by the constant-coefficient contribution. Off $E(A,U)$ one factor is at most $(1-1/n)^{2n^2}\le e^{-2n}$. Hence at each individual list
```math
     kL\ln Y(A)\ge\ln p-\ln\big(|E(A,U)|+pe^{-2n}\big)-k\ln4.                \tag{2}
```
This proves the lower bound in (1). At a fixed radius independent of $n$, the analogous binary support certificate is exponential already for fixed $k$. [Fixed-radius moment comparison](a-fixed-radius-frequency-certificate-for-the-original-binary-sums.md)

## A distinct list attaining the bound

Given fixed $\epsilon>0$, choose
```math
        d=\left\lceil\frac{[2(1-\sigma)+\epsilon]\ln p}{k\ln n}\right\rceil .
```
Use the $n-d$ consecutive sites $1,\ldots,n-d$ and append $d$ independent uniform field elements. The probability of any zero or repetition is $O(n^2/p)$. Always $Y(A)\le (1+n(n+1)/2)2^d$ by counting integer sums on the consecutive sites first. Use the prescribed dilations $u_j=n^{j-1}$, reduced modulo $p$. They are nonzero for large $p$.

For a fixed $h\ne0$, survival forces each set of $d$ random phases to lie within a squared-distance sum of $1/16$ of some common angle, measured in turns. Indeed the whole window has real-part deficit at most one about its mean direction: each individual deviation $t$ then has $|t|\le1/4$ and $1-\cos(2\pi t)\ge16t^2$. This applies to the random subset of the sites. It remains to quantify the dependence between dilations of **the same** random site.

For a uniform residue $t$ represented in $[0,p)$, the first $k$ base-$`n`$ digits of $t/p$ form a word whose individual probabilities are at most $n^{-k}+p^{-1}$. Its $`j`$th digit specifies which length-$`1/n`$ interval contains $`\{n^{j-1}t/p\}`$. At each random site $t=ha_i$ is uniform, independently across sites. Thus the law of all $d$ digit words is dominated by $(1+n^k/p)^d=1+o(1)$ times the uniform product-digit law. Under that product law, put an independent uniform point in each resulting interval in each of the $kd$ coordinates. These points are independent uniform circle variables. For **every** choice of such points on any word that permits survival, each coordinate moves by at most $1/n$. Approximate the common angle of each window by a grid of at most $2+\sqrt d$ points of spacing at most $1/\sqrt d$. In each of the $k$ copies of the $d$-torus the points then lie in an Euclidean ball of radius at most $1/4+\sqrt d/n+1<2$ about the corresponding diagonal grid point.

The normalized torus volume of each such ball is at most the volume of a radius-two ball in $\mathbb R^d$, bounded by $(C_1/\sqrt d)^d$ with absolute $C_1$. Hence
```math
        \Pr\{h\in E(A,U)\}\le(1+o(1))(2+\sqrt d)^k(C_1/\sqrt d)^{kd}.
```
Since $\ln d/\ln n\to1$, the expected number of nonzero survivors is $o(p^\sigma)$, including $o(1)$ for $\sigma=0$. Markov's inequality and the bound on repetitions give a distinct nonzero list with $|E(A,U)|\le p^\sigma$ at all sufficiently large primes. Its support bound gives the upper side of (1) on letting $\epsilon$ decrease to zero. The example compares general lists in the same cyclic group; it does not construct a geometric power list.
