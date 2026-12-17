# The smallest pattern missing from reciprocal frequencies

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $e_p(z)=\exp(2\pi i z/p)$ and let $S_n(x)$ be the set of subset sums of the first $n$ powers of $x$, starting with $1$. Form the set

~~~math
 C=\left\{h^{-1}:h\in\mathbb F_p^\times,\quad
        \Re\sum_{j=0}^{n-1}e_p(hx^j)\ge n/3\right\}.
~~~

Let $k(C)$ be the smallest size of a subset $H\subseteq\mathbb F_p$ for which no additive translate of $H$ lies in $C$. It exists because $0\notin C$. **If even one $k$-element pattern has no translate in $C$, then**

~~~math
                  |S_n(x)|\ \ge\left(\frac{\sqrt p}{2k}\right)^{1/k}.       \tag{1}
~~~

In the other direction, writing $k=k(C)$, one has uniformly

~~~math
                 \frac{\log |S_n(x)|}{n}\ll\frac{\log(k+1)}k.               \tag{2}
~~~

Consequently a uniform positive growth exponent for the ordinary subsets is equivalent to a uniform finite bound on $k(C)$. The missing pattern may depend on the prime and the multiplier. Both implications hold at the original multiplier. The existence of such an absolute bound remains open. A related estimate gave two-frequency product representations in a band of low Fourier loss. Here a single omitted pattern controls the entire ordinary support, and its size can also be bounded from that support. [Earlier two-frequency bound](../../research/lehmer-mahler-measure/counting-frequencies-of-small-total-loss-from-one-binary-collision.md#every-nonzero-residue-is-a-product-of-two-frequencies-in-the-band)

## Testing all translates at once

Suppose $f:\mathbb F_p\to[0,1]$ has a Fourier expansion $f(z)=\sum_v c_v e_p(vz)$ with $c_v\ge0$, $\sum_v c_v=1$, and $c_0=\mu$. For pairwise distinct $u_1,\ldots,u_k$ let $T=\mathbb F_p\setminus\{u_1,\ldots,u_k\}$. Then

~~~math
 \left|\frac1p\sum_{t\in T}\prod_{i=1}^k f\big((t-u_i)^{-1}\big)
                       -\mu^k\right|\le\frac{2k-1}{\sqrt p}.       \tag{3}
~~~

In the expansion the all-zero tuple contributes $(1-k/p)\mu^k$. For any other tuple the rational phase $\sum_i v_i/(t-u_i)$ has $s\ge1$ distinct simple poles. It cannot equal $g^p-g+c$ over the algebraic closure, since every pole of such a function has order divisible by $p$. The complete additive sum away from its poles has absolute value at most $(2s-2)\sqrt p+1$. Removing the remaining $k-s$ sites costs at most $k-s$. After division by $p$ this costs at most $(2s-2+k-s+1)/\sqrt p\le(2k-1)/\sqrt p$. The zero tuple costs at most $k/p$ and the Fourier weights have total mass one. [Cochrane and Pinner, Theorem 1.1](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf#page=3)

Apply this to the squared Fourier transform of a fair ordinary subset sum,

~~~math
           f(h)=\prod_{j=0}^{n-1}\cos^2(\pi h x^j/p).
~~~

Its Fourier coefficients are the probabilities of the difference of two independent fair sums, and $\mu$ is their collision probability. Cauchy–Schwarz gives $\mu\ge1/|S_n(x)|$. Outside the cosine band defining $C$, the arithmetic mean of the $n$ squared cosines is less than $2/3$. Their product is at most $(2/3)^n\le p^{-1/2}$. Use the poles $u_i=-h_i$ for the elements of an omitted pattern $H$. For every $t\in T$ some $t+h_i$ lies outside $C$, so the product in (3) is at most $p^{-1/2}$. Inequality (3) gives $\mu^k\le(2k)/\sqrt p$, proving (1).

If every pattern of at most $s$ points has a translate in $C$, take $s$ independent uniform residues, allowing repeats. The expected number of their successful translates is $p(|C|/p)^s$ and is at least one. Let $b$ be the largest number of positions among the $n$ powers for which all subset sums are distinct. The cosine estimate on translates of a dissociated set gives $|C|/p\le e^{-b/36}$. Thus $b\le36\log p/(k-1)$ when $k\ge2$. The binary Sauer bound gives $|S_n(x)|\le\sum_{j\le b}\binom nj$. For $k$ above an absolute constant this bounds $\log |S_n(x)|$ by $O(n\log(k+1)/k)$. For smaller $k$ the bound follows from $|S_n(x)|\le 2^n$ after increasing the absolute constant. [Cosine estimate (6) and the binary Sauer bound](../2026-12-13/two-multipliers-with-matching-short-fourier-spectra-and-different-global-growth.md#fixing-the-threshold-and-reducing-to-one-character-sum)

## The actual near-maximal frequency set

Now put $a=\lfloor\log_2 n\rfloor$ and define

~~~math
 B=\left\{h\in\mathbb F_p:\left|\sum_{j=0}^{a-1}e_p(hx^j)\right|\ge a-1\right\},
 \qquad E=\log(p/|B|),\qquad C_B=\{h^{-1}:h\in B\setminus\{0\}\}.
~~~

At every eligible multiplier as $p\to\infty$, the smallest missing pattern for $C_B$ satisfies

~~~math
  \left(\frac1{2(1+\log(1+\pi/\sqrt2)/\log 4)}-o(1)\right)\frac{\log p}{E}
             \ \le k(C_B)\le \left\lfloor\frac{\log p}{E}\right\rfloor+1.    \tag{4}
~~~

The error is uniform. In particular a positive exponent $E\ge c a$ on any family of marks is equivalent to the existence at each mark of one omitted pattern of size $O(\log p/a)$. For the upper bound in (4), a random pattern with more than $\log p/E$ independent sites has fewer than one successful translate in expectation.

For the lower bound associate to each $h\in B$ its real vector $w_h$ of phases, lifted about the direction of the phase sum and projected orthogonally off the constant vector. Their norms are at most $R=1/4$. Indeed, each centered phase $v$ satisfies $|v|\le1/4$ because the total cosine deficit is at most one. The bound $1-\cos(2\pi v)\ge16v^2$ gives the radius. The projected lattice estimate in the linked proof bounds their real span dimension $r$ by

~~~math
                  r\log 4\le E+2+\tfrac32\log(r+1).                    \tag{5}
~~~

Take $t_0=1/(2\sqrt2\pi)$. Average balls of radius $t_0$ over centers in the concentric ball of radius $R+t_0$ in that span. Some ball contains the rows for a set $A\subseteq B$ of size at least $|B|(1+R/t_0)^{-r}$. For $h,h'\in A$ their difference vector has length at most $2t_0$. It lifts the phases of $h-h'$ up to one overall angle. The real-part deficit after that rotation is at most $2\pi^2(2t_0)^2=1$, so $A-A\subseteq B$. [Projected-row estimate (2)](../2026-12-15/the-degree-cutoff-from-projecting-near-maximal-prime-frequencies.md#counting-short-projected-rows-in-a-prime-lattice)

The function $f(z)=|A\cap(A+z)|/|A|$ is bounded by $1_B$. Its Fourier coefficients are nonnegative, sum to one and have constant term $\mu=|A|/p$. By (5) we have $-\log\mu\le C_0 E+O(\log(E+2))$, where $C_0=1+\log(1+\pi/\sqrt2)/\log 4$. The powers are distinct, so the mean squared modulus of the phase sum is $a$. Markov gives $E\ge\log((a-1)^2/a)\to\infty$. Also $E\ll a\log(a+1)=o(\log p)$: partition the $a$-torus into half-open boxes of side $1/\lceil10\sqrt a\rceil$. Differences from a single point within the most populated box have total cosine deficit at most $2\pi^2/100<1$ and still give distinct residues.

Fix any $\delta>0$. If $k\le (1/(2C_0)-\delta)\log p/E$, then $\mu^k\ge p^{-1/2+c_\delta}$ for large $p$, while the error in (3) is $O(k/\sqrt p)$. Thus every such pattern has a translate in $C_B$, giving (4). More precisely the number of successful translates of any prescribed $k$ points is at least $p\mu^k-(2k-1)\sqrt p$. All counts in this argument use the original prime field.
