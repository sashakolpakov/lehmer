# Four short orbit windows with independent intensity moments

Fix a reciprocal nontorsion algebraic unit $\alpha$. Write $S_n(z)$ for the subset sums on $1,z,\ldots,z^{n-1}$ and $h(\alpha)=\lim_n n^{-1}\ln|S_n(\alpha)|$. Let $n=\lfloor\log_2 p\rfloor$, prescribe any integer window cap $1\le k=k(n)=o(n)$, and fix $0<\tau<1/4$. A positive proportion of the primes in each sufficiently large dyad $[2^n,2^{n+1})$ admit a mark $x$ of order greater than $\sqrt p$ such that

```math
           \frac{\ln |S_n(x)|}{n}=h(\alpha)+o(1).
```

At each of these marks all mixed moments of up to four short Fourier intensities have an exact formula. For an integer interval $I$ of length at most $k$, define

```math
     F_I(h)=\prod_{j\in I}\cos^2(\pi h x^j/p),\qquad h\in\mathbb F_p .
```

Choose $1\le r\le4$ intervals $I_1,\ldots,I_r$ with starting positions of diameter at most $p^\tau$, and put $`m_j=\#\{a:j\in I_a\}`$. Intervals may overlap or repeat. Uniform averaging over the whole field gives

```math
   \mathbb E_h\prod_{a=1}^r F_{I_a}(h)
       =\prod_{j:\,m_j>0}4^{-m_j}\binom{2m_j}{m_j}.                 \tag{1}
```

The right side is the answer obtained by assigning an independent uniform circle phase to each distinct position. In particular disjoint intervals have joint moment $2^{-\sum_a|I_a|}$. Weighting the uniform law of $h$ by $2^{|I_1|}F_{I_1}(h)$ gives a probability law. Under that law every mixed moment of up to three further window intensities agrees with the corresponding weighted independent-phase model, including for overlapping windows. Formula (1) concerns these specified moments. A single uniform $h$ supplies all the prime-field phases.

## The four summands in one exponent class

Suppose $z_i=\epsilon_i\alpha^{e_i}$ with $`\epsilon_i\in\{-1,1\}`$ and $\sum_{i=1}^s z_i=0$ for $s\le4$. Repetition is allowed. Reciprocity gives a field embedding taking $\alpha$ to $\alpha^{-1}$, hence $\sum_i z_i^{-1}=0$. For two summands, $z_1=-z_2$. This forces equal exponents and opposite signs since $\alpha$ is nontorsion. One summand cannot vanish. For three summands, their first two elementary symmetric functions vanish, so their monic root polynomial is $Z^3-c$ with $c\ne0$. Its roots have distinct ratios of order three. No ratio $\pm\alpha^e$ can have order three. For four summands the first and third elementary symmetric functions vanish. The root polynomial is even, and its multiset of roots therefore splits into opposite pairs, each with equal exponents and opposite signs. Thus cancellation at each exponent accounts for every such relation.

Let $K=\mathbb Q(\alpha)$ and $d=[K:\mathbb Q]$. For all sufficiently large primes $b$, a root $\beta$ of $\beta^b=\alpha$ has degree $b$ over $K$. Indeed, if its degree is $s<b$, its relative norm $v$ satisfies $v^b=\alpha^s$. Bézout then gives a $`b`$th root of $\alpha$ in $K$. Such roots would be units of bounded degree and height $h_{\rm abs}(\alpha)/b$. Finiteness at bounded degree and height rules out arbitrarily large $b$, since $h_{\rm abs}(\alpha)>0$. In particular $1,\beta,\ldots,\beta^{b-1}$ are independent over $K$. If $P$ is the minimal polynomial of $\alpha$, the minimal polynomial of $\beta$ is $P(T^b)$ and its Mahler measure is $M(\alpha)$.

Take $r\le4$ intervals of length at most $b$. Give each occurrence of a position a digit in $`\{-1,0,1\}`$, and sum the resulting monomials to form $G(T)$. A common translation makes the exponents nonnegative. On writing $G(\beta)$ in the power basis over $K$, each coordinate has at most four signed powers of $\alpha$, counting repetitions. Each interval contributes at most once in a given residue class modulo $b$. The preceding argument shows that $G(\beta)=0$ exactly when every coefficient of $G$ is zero after collecting repeated positions.

## Preserving the moments over a polynomial range of lags

For $X=2^n$ choose a prime $b$ between $B$ and $2B$, where $B=\max(k(n),\lceil\sqrt n\rceil)$. This gives $b\to\infty$, $b=o(n)$ and $b\ge k$ uniformly. Use the same $b$ for the whole dyad and put $T=\lceil(2X)^\tau\rceil$. Subtract the smallest starting position from all positions. The normalized starts are in $[0,T]$, with at least one zero. This leaves $O((T+1)^{r-1})$ choices up to labeling. All possible length choices are covered by allowing zero digits in windows of length $k$ at those starts. There are at most $3^{rk}$ signed choices for each such list.

For each resulting nonzero polynomial $G$ the previous section gives $G(\beta)\ne0$. The integer norm satisfies

```math
  \ln |N_{\mathbb Q(\beta)/\mathbb Q}G(\beta)|
     \le bd\ln(4k)+(T+k)\ln M(\alpha).
```

This follows by bounding the coefficient length by $4k$ at each embedding. Exclude the dyadic prime divisors of these nonzero norms. Counting primes by dividing the log norm by $\ln X$ shows that the total number excluded for all $r\le4$ is at most $X^{4\tau+o(1)}=o(X/\ln X)$. In fact for up to $r$ windows the bound is $X^{r\tau+o(1)}$ for each fixed $\tau>0$ and $r\le4$. For two or three windows separately one can therefore take $\tau<1/2$ or $\tau<1/3$.

At every remaining prime, any root $x$ of $P(T^b)$ preserves every tested zero and nonzero evaluation. Multiplication by a common power of $x$ allows every translate, including negative starting positions. Expand each squared cosine as $(2+e_p(hx^j)+e_p(-hx^j))/4$, where $e_p(v)=\exp(2\pi i v/p)$. Character orthogonality retains precisely the zero evaluations. These are exactly the coefficientwise cancellations. At a site of multiplicity $m$ their weight is the constant coefficient of $4^{-m}(2+Z+Z^{-1})^m$, which is $4^{-m}\binom{2m}{m}$. Multiplication over positions proves (1).

The fifth moment can already differ on five disjoint singletons in this construction. Choose $t=(1+\sqrt{13})/2>2$ and the root $\alpha>1$ of $Z^2-tZ+1$. The other real conjugate of $t$ lies in $(-2,2)$, so $t^2-4$ is negative there and cannot be a square in $\mathbb Q(t)$. Thus $\alpha$ has reciprocal minimal polynomial $P(Z)=Z^4-Z^3-Z^2-Z+1$, obtained from $t^2-t-3=0$. At a reduction of $\beta^b=\alpha$, take the singleton positions $0,b,2b,3b,4b$. Their span $4b$ is below $p^\tau$ eventually. Besides the all-zero Fourier choice, both signs of $P(T^b)$ contribute at every such reduction. All weights are nonnegative, giving a moment of at least $2^{-5}+2\cdot4^{-5}>2^{-5}$ at the very marks satisfying (1).

## High order and the full-width support

Completely split primes for the fixed source $\alpha$ have positive density in every sufficiently large dyad. Outside $o(X/\ln X)$ primes all their reductions have order greater than $\sqrt p$. To see this, orders up to $Y=\sqrt X/(\ln X)^2$ cost $o(X/\ln X)$ primes by the product of the nonzero norms of $\alpha^j-1$ for $j\le Y$. Ford's shifted-prime divisor estimate removes a further $o(X/\ln X)$ primes having a divisor of $p-1$ in $(Y,\sqrt{2X}]$. [Order bound at completely split primes](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks) · [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

Remove $p\equiv1\pmod b$. The Brun–Titchmarsh inequality bounds their dyadic count by $O(X/((b-1)\ln(X/b)))=o(X/\ln X)$. At each remaining completely split prime, take any reduction $x_0$ of $\alpha$ and the unique $x\in\mathbb F_p^\times$ with $x^b=x_0$. The $`b`$th power map is a group automorphism, so the order of $x$ is the order of $x_0$. This construction only needs splitting for the fixed source field. [Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708)

Put $A=|S_n(\beta)|$. The power basis makes this a product of $b$ support sizes $|S_{m_i}(\alpha)|$, with $`m_i\in\{\lfloor n/b\rfloor,\lceil n/b\rceil\}`$ and $\sum_i m_i=n$. Both lengths tend to infinity. Subadditivity gives the limit defining $h(\alpha)$ and therefore $\ln A=nh(\alpha)+o(n)$. Every reduction has $|S_n(x)|\le A$.

To preserve the exponent from below, choose one binary representative for each of these $A$ native values. Draw two representatives independently and uniformly. Conditional on distinct values, their difference $D(\beta)$ has nonzero norm of log magnitude at most $bd\ln n+n\ln M(\alpha)$. Thus each pair of distinct representatives can collide at some root of $P(T^b)$ at $O_\alpha(1+\ln n)$ dyadic primes. For every prime admitting roots, take a root maximizing the probability of a collision of distinct representatives. Summing these probabilities over the dyad and averaging the bound for each pair gives $O_\alpha(1+\ln n)$. Excluding $O_\alpha(Xe^{-\sqrt n}(1+\ln n))$ primes makes this excess at most $e^{\sqrt n}/X$ at every root. Cauchy–Schwarz now gives

```math
  \frac1{|S_n(x)|}\le \frac1A+\frac{e^{\sqrt n}}{X}.
```

Since $A\le2^n=X$, this costs at most $\ln(1+e^{\sqrt n})=o(n)$ in log support. Together the exclusions retain a positive proportion depending on $\alpha$. The error $o(n)$ is uniform over the retained marks in each dyad.

## Abel averages and small Mahler measure

For $0<a<1$ consider the bounded Abel average $L_t=(1-a)\sum_{s\ge0}a^s F_{[t,t+s)}$, with the empty product equal to one. Define its independent-phase counterpart using a common family of independent phases indexed by the integers. All mixed moments of at most four truncated averages with $s\le k$ agree exactly by (1) and multilinearity. For the full averages the absolute difference is at most $1-(1-a^{k+1})^r\le r a^{k+1}$, since each tuple of lengths contributes a number in $[0,1]$ in both models. Thus even when the attenuation varies with $p$, one obtains agreement to $o(1)$ whenever $a^{k+1}\to0$. This bound applies to deterministic starts of diameter at most $p^\tau$.

Finally $h(\alpha)\le\ln M(\alpha)$. In the Minkowski embedding of $\mathbb Z[\alpha]$, the binary endpoints are in a box of radii at most $n\max(1,|\sigma\alpha|)^{n-1}$. Thickening by a fixed fundamental cell bounds their number by $O_\alpha(n^d e^{n\ln M(\alpha)})$. If Lehmer fails, units of arbitrarily small positive log measure can serve as $\alpha$, since Smyth's lower bound for nonreciprocal units exceeds one. For any prescribed support exponent one may first fix such a reciprocal source and then take its positive proportion of primes with (1). A diagonal sequence gives $|S_n(x)|=p^{o(1)}$ with all the stated four-window moment identities, even after restricting to any prescribed density-one set of primes. Hence these shallow moment identities alone leave open a uniform positive lower bound for the full-width growth. [Smyth's nonreciprocal measure theorem](https://doi.org/10.1112/blms/3.2.169)
