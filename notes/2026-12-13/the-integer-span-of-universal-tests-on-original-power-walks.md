# The integer span of universal tests on original power walks

Let $n=\lceil\log_2 p\rceil$ and write $\Phi_x(h)=n^{-1}\sum_{j<n}\exp(2\pi i h x^j/p)$. Throughout, $x$ has multiplicative order greater than $2n^2$. A set of directions $U\subseteq\mathbb F_p^\times$ tests all the walks if, for each $x$ and each $h\ne0$, some $u\in U$ has $|\Phi_x(hu)|<1-1/n$. For a positive integer $k\le p-1$, let $L_p(k)$ be the least $M$ for which the union of $k$ progressions $`v_i\{1,\ldots,M\}`$ tests all the walks. The steps $v_i$ can be chosen for each prime. For one progression the step can always be taken to be one, because the starting frequency $h$ ranges over all nonzero residues. Then

```math
 \limsup_{p\to\infty}\frac{\ln L_p(1)}{\ln p}
  =\frac{\ln 2-\ln\theta}{3\ln2}=0.1981049228\ldots,
 \qquad \theta^3=\theta+1,\quad\theta>1.                            \tag{1}
```

Thus for every larger fixed exponent $\sigma$, the deterministic interval $`\{1,\ldots,\lceil p^\sigma\rceil\}`$ tests all the walks at sufficiently large primes, taking $\sigma<1$. For every smaller positive exponent there are arbitrarily large primes admitting a single multiplier and a single starting frequency which pass every direction in that interval. This also applies to every subset of the interval and, on absorbing the common step into the frequency, to every multiplicative translate of such a subset. The statement bounds the magnitude of the integer representatives even when their number is unrestricted.

More generally for fixed $k$, over all nontorsion algebraic units $\alpha$ define

```math
 T_k=\sup_\alpha\frac{(\ln(2)/k-\ln M(\alpha))_+}{[\mathbb Q(\alpha):\mathbb Q]}.
```

Then $\limsup_p \ln L_p(k)/\ln p=T_k/\ln 2$. In particular Lehmer's conjecture is equivalent to the existence of a fixed $k$ with $L_p(k)=p^{o(1)}$. The input from the preceding scalar analysis is the sharp radius $r_p(k)$ for $k$ individual directions. The passage to progression tests holds for any collection of words on the circle, through a finite inequality with absolute constants. [Sharp scalar and multiple-direction radii](the-sharp-radius-for-a-fixed-number-of-unsigned-power-walk-tests.md)

## All integer multiples at the same starting phase

For any $n\ge12$ angles $a_j\in\mathbb R/\mathbb Z$, put

```math
 F(u)=\frac1n\sum_{j=1}^n e^{2\pi i u a_j},\qquad
 D(u)=1-|F(u)|^2,\qquad b_n=1-(1-1/n)^2.
```

For every integer $M\ge1$ the following implications hold, with an absolute constant $C$.

```math
 D(1)\le\frac{b_n}{M^2}
 \quad\Longrightarrow\quad D(u)\le b_n\quad(1\le u\le M)
 \quad\Longrightarrow\quad D(1)\le\frac{C b_n}{M^2}.                  \tag{2}
```

The identity

```math
 \frac{n^2}{2}D(u)=\sum_{i\lt j}\big(1-\cos(2\pi u(a_i-a_j))\big)       \tag{3}
```

and $|\sin(ut)|\le u|\sin t|$ give the first implication. For the converse use the assumption at all $u\le M$. Each sum on the right of (3) is then at most $n-1/2$. Write $`\|t\|`$ for circular distance to zero. If $`\|t\|\ge2/M`$, the geometric sum over $1\le u\le M$ has normalized magnitude at most $`1/(2M\|t\|)\le1/4`$. Thus each pair with $`\|a_i-a_j\|\ge2/M`$ costs at least $3/4$ in the average of (3). There are fewer than $4n/3$ such unordered pairs. Some index is incident to at most two of them. Its angle $a$ has a set of at least $n-2$ angles within distance $2/M$.

In fact every angle lies within $100/M$ of $a$. If $M\le200$ this holds immediately. Otherwise suppose $`s=\|a_j-a\|>100/M`$. When $s\ge1/3$ take $u=1$. When $s<1/3$ take $u=\lceil1/(3s)\rceil$, so $1/3\le us<2/3$. In both cases $u\le M/100$ and $`\|u(a_j-a)\|\ge1/3`$. Each of the $n-2$ nearby angles stays within $1/50$ of $ua$ after multiplication. Its pair with $a_j$ now has circular separation at least $1/3-1/50>3/10$ and contributes more than $5/4$ in (3). At $n\ge12$ these pairs alone exceed the full bound $n-1/2$. This proves the claim.

For $M\ge1600$ put $q=\lfloor M/800\rfloor\ge M/1600$. Now $`\|a_i-a_j\|\le200/M`$, hence $`q\|a_i-a_j\|\le1/4`$ for every pair. The bounds $`8\|t\|^2\le1-\cos(2\pi t)\le2\pi^2\|t\|^2`$ give $D(q)\ge4q^2D(1)/\pi^2$. The assumed bound $D(q)\le b_n$ proves (2). For $M<1600$ use $D(1)\le b_n$ directly. In particular $C=10^7$ suffices at every $M$.

## Optimizing the progressions

Put

```math
 r_p(k)=\min_{|V|=k}\ \max_{x,\ h\ne0}\ \min_{v\in V}|\Phi_x(hv)|,
 \qquad \lambda_p(k)=1-r_p(k)^2.
```

All coordinates in the maxima are strictly below one, because $x\ne1$ and $h\ne0$. For any $V$ there is a pair $(x,h)$ at which every $1-|\Phi_x(hv)|^2$ for $v\in V$ is at most $\lambda_p(k)$. For an optimizing $V$, every pair $(x,h)$ has at least one $v$ for which $1-|\Phi_x(hv)|^2\ge\lambda_p(k)$. Apply (2) to the angles $hv x^j/p$ at each $v$. The first observation makes every choice of steps insufficient if $M^2\lambda_p(k)\le b_n$. The second guarantees an optimizing choice succeeds if $M^2\lambda_p(k)>C b_n$. Consequently

```math
 L_p(k)\asymp \max\!\left(1,\sqrt{\frac{b_n}{\lambda_p(k)}}\right),    \tag{4}
```

with absolute constants independent of $p$ and $k$. One can cap $M$ at $p-1$ since all nonzero frequencies together test every walk. Indeed character orthogonality gives the mean of $|\Phi_x|^2$ over the full field as $1/n$, with the powers distinct. At a fixed multiplier one obtains the identical two-sided comparison by taking the maximum in the definition of $r_p(k)$ only over its starting frequencies. Equation (2) also compares the actual sets of successful starting frequencies, by inclusion at the two scalar tolerances for each of the same $v$.

Finally, $b_n\asymp1/n$ and $1-r_p(k)\le\lambda_p(k)\le2(1-r_p(k))$. Taking logarithms in (4) gives

```math
 \ln L_p(k)=-\tfrac12\ln(1-r_p(k))+O(\ln n)
```

uniformly in $k$. The sharp-radius theorem gives $\limsup_p[-\ln(1-r_p(k))]/(2n)=T_k$ for each fixed $k$ and evaluates $T_1=(\ln2-\ln\theta)/3$. This proves (1) and the fixed-$`k`$ assertions. For any finite collection of words the elementary comparison (2) accounts for the cost of using small integer representatives. The remaining arithmetic issue is whether $T_k$ vanishes for some finite $k$. [Formula for the first three thresholds](the-sharp-radius-for-a-fixed-number-of-unsigned-power-walk-tests.md#the-first-three-thresholds-and-the-behavior-for-large-k)
