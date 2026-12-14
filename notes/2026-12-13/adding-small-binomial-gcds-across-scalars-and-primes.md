# Adding small binomial gcds across scalars and primes

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, let $d=\deg P$, and put $H=\ln M(P)$. For an integer $s\ge1$ write $e=[\mathbb Q(\alpha^s):\mathbb Q]$. At each rational prime $p$ and each scalar $c\in\overline{\mathbb F}_p$ set

```math
 m_{p,c}=\frac1d\deg\gcd(\bar P(X),X^s-c),\qquad x_+=\max(x,0).
```

The gcd counts multiplicities. The following bound includes every prime, including those dividing $s$ or the discriminant of $P$.

```math
 \mathcal E_s(P)=
 \sum_p\ln p\sum_{c\in\overline{\mathbb F}_p}
 m_{p,c}(m_{p,c}-1/e)_+
 \le \frac{\ln e}{e}+\frac{2s}{d}(1-1/e)H.                       \tag{1}
```

In particular, fix $C,\delta>0$. Every $P$ admitting $1\le s\le Cd$ with $\mathcal E_s(P)\ge\delta$ has a positive lower bound for $H$ depending only on $C,\delta$. This criterion allows the largest individual gcd fraction to tend to zero.

## Counting distinct conjugates in the same residue class

Fix $p$ and a place above it, with valuation $v(p)=1$. Only finitely many $c$ have a nonzero gcd, since each such $c$ is the $s$-th power of a root of $\bar P$. For each of these $c$ take a lift $u_c$ in the ring of integers of a finite unramified extension of $\mathbb Q_p$. Let $\alpha_1,\ldots,\alpha_d$ be the roots of $P$. Then

```math
 \sum_{i=1}^d\min(1,v(\alpha_i^s-u_c))\ge d m_{p,c}.              \tag{2}
```

Indeed, multiplication by $X^s-u_c$ on the integral power basis modulo $P$ has a matrix $W$ of nullity $d m_{p,c}$ after reduction. An invertible row operation over the unramified integer ring makes that many rows of $pZI-W$ divisible by $p$, with $Z$ indeterminate. Every coefficient of the determinant therefore has valuation at least $d m_{p,c}$. Its factors are $pZ-(\alpha_i^s-u_c)$. Minimum coefficient valuations add under multiplication, as one sees by dividing each factor by a coefficient of minimum valuation and reducing the product. This proves (2).

The $e$ distinct conjugates $\beta_1,\ldots,\beta_e$ of $\alpha^s$ occur equally often among the $\alpha_i^s$. For $0<t\le1$ put

```math
 f_c(t)=e^{-1}\#\{j:v(\beta_j-u_c)\ge t\}.
```

Equation (2) gives $`\int_0^1 f_c(t)\,dt\ge m_{p,c}`$. At any $t>0$ the sets indexed by different $c$ are disjoint. In the set indexed by $c$ there are exactly $`e^2 f_c(t)(f_c(t)-1/e)_+`$ ordered pairs of distinct conjugates. Each counted pair satisfies $v(\beta_i-\beta_j)\ge t$. Write $F$ for the minimal polynomial of $\alpha^s$. Summing the pair counts and integrating from zero to one bounds their total by $`v(\mathop{\mathrm{disc}}F)`$. Convexity and monotonicity of $`x(x-1/e)_+`$ on $[0,1]$ now give

```math
 \sum_c m_{p,c}(m_{p,c}-1/e)_+\le e^{-2}v(\mathop{\mathrm{disc}}F).
```

The discriminant is a nonzero integer, so only finitely many primes contribute to (1). Hadamard's inequality on the Vandermonde rows of the $\beta_j$ gives $`|\mathop{\mathrm{disc}}F|\le e^e M(F)^{2(e-1)}`$. Counting embeddings gives $\ln M(F)=(se/d)H$. Taking logarithms and dividing by $e^2$ proves (1).

## A uniform positive fraction from pooled gcds

Choose $E\ge2$ so that $(\ln e)/e\le\delta/2$ for every $e\ge E$. For these degrees (1) gives $H\ge\delta/(4C)$. For $e<E$ and $H\le1$, the absolute logarithmic height $h(\alpha^s)=sH/d$ is at most $C$. There are finitely many monic minimal polynomials in these bounds, since $M(F)\le\exp(EC)$ and each coefficient is bounded by $2^E M(F)$. Their nontorsion unit roots have strictly positive height by Kronecker's theorem. Write $`h_*`$ for the minimum of $1$ and the heights of all these nontorsion unit roots. Then $`H\ge h_*/C`$. Thus one may use $`H_0=\min(1,\delta/(4C),h_*/C)`$ in every degree.

At every width $a$, the binary extraction bound with amplification parameter $\lceil\ln(3)/H_0\rceil$ gives at least $2a/(5\lceil\ln(3)/H_0\rceil)$ positions with distinct subset sums. The same estimate applies on the original positions of a prime list when $P$ is its marked collision factor. A universal application would require a positive lower bound on the pooled sum for some $s\le Cd$ on each remaining source. [Extraction and transfer to the original positions](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)
