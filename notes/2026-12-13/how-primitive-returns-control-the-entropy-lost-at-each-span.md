# How primitive returns control the entropy lost at each span

Fix nonzero weights in the additive group of an odd prime field. Give each site an independent fair bit. Write $H(I)$ for the Shannon entropy in nats of the sum on a sublist $I$, with $H(\varnothing)=0$. The entropy loss has an exact decomposition by the two outermost positions of each interval. Only primitive returns that contain both outer positions can contribute, and their two possible relative signs enter with opposite weights.

## The loss at a pair of positions

For an interval $I=[i,j]$ with $i<j$, let $S$ be its sum and $X_i,X_j$ its endpoint bits. Define

```math
 k(I)=H(I\setminus\{i\})+H(I\setminus\{j\})
        -H(I\setminus\{i,j\})-H(I).
```

This equals the conditional mutual information $I(X_i;X_j\mid S)$. Indeed the two bits are initially independent, and conditioning on either bit translates the remaining independent sum. In particular $k(I)\ge0$. Telescoping the two interval differences gives

```math
 n\ln2-H([0,n-1])=\sum_{0\le i\lt j\lt n}k([i,j]).
```

For geometric weights $1,x,\ldots,x^{n-1}$ with $x\ne0$, the entropy $H_j$ and the loss $k_j$ depend only on the interval length. Thus $k_j=2H_{j-1}-H_{j-2}-H_j$ and the increments $H_j-H_{j-1}$ decrease.

Here is a signed count that bounds each loss. Conditional on $S=s$, draw two independent words in its fiber. A primitive return is a set with signs that sums to zero and has no proper nonempty subsum of zero in those signs. Partition the disagreement sites into primitive returns using the independent-flip construction. Given the partition, the orientations of its blocks are independent fair signs. Write $\pi_+(s),\pi_-(s)$ for the probabilities that $i,j$ occur in one block, with equal or opposite difference signs respectively. Put $D(s)=\pi_+(s)-\pi_-(s)$. [Primitive partition construction](primitive-switches-preserve-the-binary-fiber-marginals.md#a-uniform-signing-is-a-mixture-of-independent-flips)

The total variation distance between the joint law of $X_i,X_j$ in this fiber and the product of its two marginals is exactly $|D(s)|$. To see this, subtract the second replica's bits from the first's at both positions. The expected product of the differences is twice the in-fiber covariance and also equals $D(s)$, by the independent orientations. In a binary table with fixed marginals the four differences from the product table are the covariance and its negative, each occurring twice. In particular $D(s)$ is independent of the choice of primitive partition.

Let $h(u)=-u\ln u-(1-u)\ln(1-u)$ with the continuous endpoint values. If $d(I)=\mathbb E_S|D(S)|$, then

```math
 2\mathbb E_S D(S)^2\ \le\ k(I)\ \le\ \mathbb E_S h(|D(S)|)\ \le\ h(d(I)).
```

The lower bound is Pinsker's inequality. For the upper bound, keep $X_i$ fixed and maximally couple $X_j$ to a bit $Y$ drawn from its fiber marginal independently of $X_i$. In the fiber the probability $Y\ne X_j$ equals the joint-to-product total variation. Since $Y$ is determined by $X_j$ and this error bit, $H(Y\mid X_i)\le H(X_j\mid X_i)+h(\Pr(Y\ne X_j))$ within the fiber. Average over fibers and use concavity. All variation distances here are at most $1/2$, by the covariance formula and the variance bound for a bit. The quantities can be counted without sampling a partition. With $u_t$ the number of interior words of sum $t$ and endpoint weights $a,b$, the unnormalized determinant of the four corner counts at $s$ is $u_su_{s-a-b}-u_{s-a}u_{s-b}$.

Consequently a small geometric sumset forces signed dependence already at short spans. Let $Y_n$ be its size, and let $d_j$ be the preceding $d(I)$ for length $j$. For $2\le m\le n$,

```math
 \sum_{j=2}^m h(d_j)\ \ge\ \ln2-(H_m-H_{m-1})
              \ \ge\ \ln2-\frac{\ln Y_n}{m}.
```

The last step uses decreasing increments and $H_m\le H_n\le\ln Y_n$. If $m=\lceil2\log_2Y_n\rceil\le n$, then

```math
 \sum_{j=2}^m d_j
 \ \ge\ (m-1)h^{-1}\!\left(\frac{\ln2}{2(m-1)}\right)
 \ \gg\ \frac{1}{\ln(2m)},
```

where the inverse takes values in $[0,1/2]$. This follows by concavity and $h(u)\sim u\ln(1/u)$ at zero. The estimate counts the signed imbalance within each fiber before taking its absolute value. Conversely the exact interval sum and the upper bound on $k$ give a lower bound for the logarithm of the support at the original width,

```math
 \ln Y_n\ \ge\ n\ln2-\sum_{j=2}^n(n-j+1)h(d_j).
```

## Counting the shortest primitive returns by random deletions

Retain each site independently with probability $t$, reveal the retained set, and write $F_j(t)$ for the mean entropy of its sum in a geometric interval of length $j$. Write $g(A)$ for the endpoint conditional mutual information when precisely the interior sites $A$ and both endpoints are present. The two interval differences above give the polynomial identity

```math
 2F_{j-1}(t)-F_{j-2}(t)-F_j(t)=t^2\mathbb E_A g(A).
```

Indeed on masks omitting either endpoint the difference cancels. If the smallest size of a primitive return through both endpoints is $r$, and $b_r$ is the number of its supports of size $r$, the first nonzero coefficient is

```math
 2F_{j-1}(t)-F_{j-2}(t)-F_j(t)
     = 2^{1-r}(\ln2)b_r t^r+O_j(t^{r+1}).
```

If there is no spanning primitive return, the entire polynomial vanishes. To prove the coefficient formula, a mask without such a return has $D(s)=0$ at every sum. A mask of minimum size with a spanning primitive is exactly its support $B$. On $B$ the two binary words corresponding to opposite orientations give a common sum. No third word shares it, since its difference from one of the two would exhibit a proper vanishing subsum. The signing on $B$ is unique up to reversal by injectivity of doubling. Every other fiber has zero conditional information, since a primitive block through both ends would have to equal $B$ and would give the same pair. The two-word fiber has probability $2^{1-r}$ and conditional mutual information $\ln 2$. The probability of each exact mask of size $r$ in the full interval is $t^r(1-t)^{j-r}$. More generally, each spanning primitive support $B$ contributes at least $2^{1-|B|}\ln2$ to the information conditional on the exact mask $B$, even if it contains a smaller spanning primitive with different signs.

## A probability law on spans with a fixed mean

At a fixed prime $p$, extend the same geometric list to all positive lengths. For $0<t\le1$ there is a positive integer-valued random variable $L_t$ such that

```math
 \Pr(L_t=\ell)=
 \frac{2F_\ell(t)-F_{\ell-1}(t)-F_{\ell+1}(t)}{t\ln2},
 \qquad \mathbb E\min(n,L_t)=\frac{F_n(t)}{t\ln2},
 \qquad \mathbb E L_t=\frac{\log_2p}{t}.
```

The law charges only spans admitting a primitive return through both endpoints. For $0<t<1$ it charges **every** such span, because the mask can isolate its support. The span is the difference between endpoint positions, one less than the interval length.

For the proof, the thinning identity gives concavity, and independent addition gives monotonicity. The first increment is $t\ln2$. Also $F_n(t)\to\ln p$. Indeed for each nontrivial additive character, the modulus of a fair bit's Fourier factor at a nonzero weight is at most $\cos(\pi/p)<1$. In a coupled infinite sequence of masks the number of retained sites tends to infinity almost surely. Every nonconstant Fourier coefficient therefore tends to zero, proving convergence to uniform and hence convergence of the mean entropy by boundedness. The decreasing increments tend to zero. Their normalized successive drops sum to one, and the normalized $n$-th increment is $\Pr(L_t\ge n)$. Summing these tails proves both means.

The full second moment has an exact expression in terms of the entropy deficit at every width,

```math
 \mathbb E L_t^2=\frac{\log_2p}{t}
       +\frac{2}{t\ln2}\sum_{m\ge1}(\ln p-F_m(t)).
```

Indeed $L_t(L_t-1)=2\sum_{m\ge1}(L_t-m)_+$. For each fixed $p,t$ the series is finite. Relative entropy to uniform is bounded by the chi-squared divergence, and the latter is the sum of the squared nonconstant Fourier coefficients. Its mask mean is at most $(p-1)(1-t+t\cos^2(\pi/p))^m$.

In particular write $L=L_1$, $\mu=\log_2 p$ and $n=\lceil\mu\rceil$. Cauchy–Schwarz gives

```math
 \frac{H_n}{\ln2}=\mathbb E\min(n,L)
       \ \ge\ \frac{\mu^2}{\mu+(\mathbb E L^2)/n}.
```

To see this, apply the inequality to $\sqrt{\min(n,L)}$ and $L/\sqrt{\min(n,L)}$, using $L^2/\min(n,L)\le L+L^2/n$. Thus a uniform bound on $\mathbb E L^2/\mu^2$ for eligible multipliers would prove a positive support exponent. Conversely, set $v=H_n/\ln2$. Then $\Pr(L>n)\le v/n$ while $\mathbb E(L-n)_+=\mu-v$. When $v<\mu$, the conditional mean overshoot satisfies

```math
 \mathbb E[L-n\mid L>n]\ \ge\ n(\mu-v)/v.
```

A sequence with $v=o(n)$ would require a vanishing fraction of spans above the binary width to carry almost the entire first moment. The fixed mean alone allows precisely this possibility.

For the multiplier $x=2$, the variance of $L$ is bounded by an absolute constant at every odd prime. Put $N=\lfloor\log_2 p\rfloor$. The first $2^N$ ordinary integers are distinct residues, so $L\ge N$ almost surely. At length $j>N$ the endpoint counts are either $\lfloor2^j/p\rfloor$ or $\lceil2^j/p\rceil$. With $r$ the remainder of $2^j$ modulo $p$, their chi-squared divergence from uniform is $r(p-r)/4^j\le p^2/(4\cdot4^j)$. Hence

```math
 \mathbb E(L-N)^2
   =\mu-N+2\sum_{j>N}(\mu-H_j/\ln2)
   \le 1+\frac{p^2}{6\cdot4^N\ln2}
   <1+\frac{2}{3\ln2}.
```

The same calculation applies to $x=-2$ by complementing the odd-position bits and translating the sum, and to the inverse multipliers by reversing each finite list and rescaling.

## Detecting every spanning return by arbitrarily small bit biases

For a fixed list and fixed pair of sites, give each bit a positive odds $z_k$. Conditional dependence between the two bits given the sum occurs for generic choices of odds **if and only if** the list contains a primitive return through both sites. The same generic choice works for every pair and every sublist at a fixed finite width. It can be chosen in any prescribed open neighborhood of fair odds.

If there is no such return, apply the same two-replica argument. Given their disagreement set and all common bits, each differing coordinate contributes the same product of prior probabilities in either orientation, so the independent-flip law still applies. For the converse choose one primitive support $B$ through the prescribed pair. In its exceptional two-word fiber the two-by-two table has nonzero determinant. At the same sum in the full list, each unnormalized table entry is a polynomial in the odds, summing the monomials of its constituent words. Set the odds on $B$ to one and those outside $B$ to zero. The determinant specializes to the nonzero two-word determinant. Its zero set has empty interior. Taking a finite product of these nonzero determinant polynomials proves the simultaneous assertion.

This determination of the dependency graph is qualitative. The finite quantitative obstacle is to bound the sum of the signed fiber imbalances over spans strongly enough to give an absolute positive support exponent for every eligible prime multiplier.
