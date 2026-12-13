# Counting the whole outer-annulus profile of one binary list

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $A=(a_1,\ldots,a_n)$ a list in the additive group of the prime field. Write $Y$ for the number of its ordinary binary subset sums and $\Phi(h)=n^{-1}\sum_i\exp(2\pi iha_i/p)$. These are the eigenvalues of the transition operator that adds a uniformly chosen site. Fix an integer $k\ge1$, nonzero dilations $u_1,\ldots,u_k$, and radii $1/n\le r_j\le1/2$. Put

```math
    E(\mathbf r)=\{h:\ |\Phi(u_j h)|\ge1-r_j\text{ for every }j\},
            \qquad D(\mathbf r)=\sum_{j=1}^k\ln(1/r_j).
```

Fix **any** $D_0=D_0(p)\to\infty$ with $D_0\le k\ln n$. There exist lists of distinct nonzero sites with the fixed dilations $u_j=n^{j-1}$, for which

```math
   \ln Y=(2\ln2+o(1))\frac{\ln p}{D_0},\qquad
   \sup_{\mathbf r\in[1/n,1/2]^k}
    \left|\frac{\ln |E(\mathbf r)|}{\ln p}
          -\max\left(1-\frac{D(\mathbf r)}{D_0},0\right)\right|=o(1).          \tag{1}
```

In fact $`E(\mathbf r)=\{0\}`$ simultaneously whenever $D(\mathbf r)\ge(1+\epsilon)D_0$, for each fixed $\epsilon>0$ and sufficiently large primes. These are counts at all the radii on **one** list at each prime. In particular the whole spectrum can have this linear decay of its logarithmic tail while binary support is subexponential in the number of sites.

For a prescribed radius profile with $D(\mathbf r)\to\infty$ and fixed $0\le\sigma<1$ the sharp bound from its one count is

```math
       \min_{A,\,\boldsymbol u:\, |E(\mathbf r)|\le p^\sigma}
                         \ln Y
       =(2(1-\sigma)\ln2+o(1))\frac{\ln p}{D(\mathbf r)} .                  \tag{2}
```

The minimum may require the sites to be distinct and nonzero. At the single common radius $1/n$ this agrees with the earlier thin-annulus estimate. The complete profile (1) also covers radii shrinking arbitrarily slowly. [Single-radius count and construction](the-sharp-binary-support-cost-of-a-thin-unsigned-spectral-count.md)

## A lower bound for every list at unequal radii

Write $L=\ln p$ and take $s_j=\lceil n/r_j\rceil$. The collision probability after $s_j$ independent uniform site additions is $Q_j=p^{-1}\sum_h|\Phi(h)|^{2s_j}$. The Fourier expansions of these powers have nonnegative coefficients because they describe differences of independent endpoints. The constant term of their product after dilation is at least the product of their constant terms. Off $E(\mathbf r)$ some factor is at most $e^{-2n}$. Therefore

```math
                            |E(\mathbf r)|+p e^{-2n}\ge p\prod_j Q_j.          \tag{3}
```

Take any $w\ge2$. At a fixed $j$, the number $M_i$ of visits to site $i$ has mean $\mu=s_j/n$ and variance at most $\mu$. Subtract $\lfloor\mu\rfloor$ and divide into an integer quotient $J_i$ and a centered integer remainder modulo an odd integer $B$ between $2w\sqrt\mu$ and $2w\sqrt\mu+2$. With nearest-integer quotient, $|J_i|\le 2|M_i-\lfloor\mu\rfloor|/B$, including zero quotients. Thus $\mathbb E|J_i|=O(1/w)$. The entropy of an integer variable with this mean absolute value is at most $e(w)$ with $e(w)\to0$ uniformly as $w\to\infty$. For example compare its law with probabilities proportional to $\exp(-|z|\ln w/2)$ to obtain $e(w)=O(w^{-1/2}+\ln(w)/w)$.

The remainders, shifted by one common integer into $[0,B-1]$, use at most $b_j=\lceil\log_2 B\rceil$ binary layers. Their endpoint has support at most $Y^{b_j}$, since every layer is a scalar multiple of the original binary list. The quotients have joint entropy at most $n e(w)$ by subadditivity. Both parts determine the endpoint. Collision entropy is bounded above by Shannon entropy, so $-\ln Q_j\le b_j\ln Y+n e(w)$. Here

```math
      \sum_j b_j=\frac{D(\mathbf r)}{2\ln 2}+O_k(1+\ln w).
```

Apply (3) and use $|E|\ge1$. This proves the uniform inequality

```math
  \ln |E(\mathbf r)|\ge L-
    \left(\frac{D(\mathbf r)}{2\ln2}+O_k(1+\ln w)\right)\ln Y
                           -kn e(w)-o(1).                                  \tag{4}
```

Choosing $w$ tending slowly to infinity with $\ln w=o(D(\mathbf r))$ gives the lower bound in (2).

## A single list with the matching profile

Choose $d=\lceil 2L/D_0\rceil$. Eventually $d=o(n)$ and $d\gg_k n/\ln n$. Take sites $1,\ldots,n-d$ followed by $d$ independent uniform residues. Put $N=(n-d)(n-d+1)/2$. With probability tending to one all binary sums on the random sites give disjoint translates of the integer interval $[0,N]$ modulo $p$. Indeed each nonzero signed difference of the random sites is uniform, so the probability of a difference in $[-N,N]$ is at most $3^d(2N+1)/p=o(1)$. The sites are then distinct and nonzero, and $Y=(N+1)2^d$, giving the first assertion of (1).

Fix $h\ne0$. In window $j$, survival puts the $d$ random phases within squared circular distance sum $nr_j/8$ of their mean direction for the whole list. This follows from $`1-\cos(2\pi t)\ge8\|t\|^2`$ and the total deficit bound $nr_j$. The first $k$ base-$`n`$ digits of one random phase $ha_i/p$ have joint law bounded above by $1+n^k/p$ times the uniform digit law. Digit $j$ gives the interval of length $1/n$ occupied by the phase after multiplication by $u_j=n^{j-1}$. Independence between sites gives an overall factor $(1+n^k/p)^d=1+o(1)$.

Under the uniform digit law complete each digit by an independent uniform point of its interval. The resulting $kd$ coordinates are independent uniform circle points. Every completion of a digit tuple permitting survival stays within distance $\sqrt d/n$ per window of a permitted configuration in the $d$-torus. Round each mean angle to a grid of spacing at most $1/\sqrt d$. At a cost of $(2+\sqrt d)^k$ grid choices, each window then fits in a ball of radius at most $C\sqrt{nr_j}$, since $nr_j\ge1$. Its normalized torus volume is bounded by $(C'\sqrt{nr_j/d})^d$ using Euclidean ball volume. This upper bound is valid also when it exceeds one. Multiplying and summing over $h\ne0$ gives, uniformly in the radii,

```math
   \mathbb E(|E(\mathbf r)|-1)
       \le\exp\left(L-\tfrac d2 D(\mathbf r)
                   +O_k\big(d\ln(2+n/d)+\ln n\big)\right).                  \tag{5}
```

The error is $o(L)$ because $n/d$ is of order $D_0$. Take a grid of $O_k((1+\ln n)^k)$ radius tuples using powers of two and the endpoints of each radius interval. By Markov's inequality, with probability tending to one, for every grid point the actual nonzero count is at most $\exp(o(L))$ times the right side of (5). For example one may multiply each bound by $\exp(\sqrt L)$ before the union bound. An upper bound below one guarantees zero nonzero survivors. Round an arbitrary radius upwards to the nearest grid value. This enlarges $E$ and changes $D$ by at most $k\ln2$, costing only $O_k(d)=o(L)$. We have the upper part of (1), including extinction for $D\ge(1+\epsilon)D_0$. For the lower part apply (4) on the same list with $w=2+D_0$. When $D\le D_0$, the errors divided by $L$ tend to zero uniformly. For larger $D$ the zero frequency gives the required lower bound.

For (2), fix $\epsilon>0$ and instead take $d=\lceil[2(1-\sigma)+\epsilon]L/D(\mathbf r)\rceil$. The identical estimates give $\mathbb E(|E|-1)=o(p^\sigma)$, including $o(1)$ at $\sigma=0$. Hence a list of the asserted size exists. Send $\epsilon$ down to zero. The construction uses general lists in $C_p$. For lists of the form $a_i=x^{i-1}$, the consecutive powers satisfy an additional recurrence. Establishing a uniform positive binary growth exponent for them remains open.

## How many sites have all their binary sums distinct?

The same count forces a subset of $(2(1-\sigma)-o(1))L/D(\mathbf r)$ sites on which **all** binary sums are distinct. This is sharp even for distinct nonzero lists. Write $b$ for the maximum size of such a subset. The wider-digit inequality bounds the number of endpoints with digits in $[0,B-1]$ by $Y(B-1)^b$. Use this bound for the remainder vector in the proof of (4), with $w=2+D$. It gives

```math
     (1-\sigma)L\le k\ln Y+\tfrac b2 D+O_k(b\ln(2+D))+o(n).
```

It suffices to consider $b=O(n/D)$, since larger ranks already give the assertion when exceeding a sufficiently large fixed multiple of $n/D$. Sauer's bound gives $\ln Y\le b\ln(en/b)=o(n)$ in this range: the lexicographically least binary representatives of the distinct endpoints can shatter only subsets with all binary sums distinct. This proves the lower bound on $b$. In the construction for (2), any such subset has at most $d$ random sites. Its remaining $b'$ sites are from the interval of ordinary integers, so $2^{b'}\le N+1$ and $b'=O(\ln n)$. This matches the lower bound to leading order. [Wider-digit inequality at the measured binary rank](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)
