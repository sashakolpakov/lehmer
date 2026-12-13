# Effective degree and the number of small supports for growing digit alphabets

Let $`S_n(z)`$ be the subset sums of $`1,z,\ldots,z^{n-1}`$ in $`\mathbb F_p`$. Its $`L`$-fold sumset is the set of evaluations with digits $`0,\ldots,L`$. Fix $`D>0`$, set $`n=\lceil D\log p\rceil`$, and require $`\mathop{\mathrm{ord}}_p(z)\ge(\log_2p)^2`$. Write $`A=|L S_n(z)|`$. All logarithms without a subscript are natural.

Suppose $`L=L(p)\to\infty`$ and $`\log L=o(\log p)`$. Set $`B=\log p/\log L`$, so $`B\to\infty`$. At every sufficiently large prime, uniformly over the eligible multipliers,

```math
 \frac{\log A}{\log p}\ge
 \left(\frac{9D}{4}-o(1)\right)
 \left(\frac{\log\log B}{\log B}\right)^3.                         \tag{1}
```

There is also an upper bound for the **number** of multipliers with small support. Let $`\vartheta`$ be the real root of $`X^3-X-1`$. For each fixed $`0<\delta<\min(1,D\log\vartheta)`$, at every sufficiently large prime,

```math
 \#\{z\text{ eligible}: |L S_n(z)|\le p^\delta\}
 \ \le\ \exp\!\left[\left(\frac{\delta^2}{8D}+o(1)\right)
                           \frac{\log p}{\log L}\right].             \tag{2}
```

At $`L=\lceil\log\log p\rceil`$, the ratio in (1) is asymptotic to $`\log\log\log p/\log\log p`$, and (2) has $`\log\log\log p`$ in its denominator. At $`L=\lfloor\exp((\log p)^\theta)\rfloor`$, $`0<\theta<1`$, the leading lower bound increases by the factor $`(1-\theta)^{-3}`$. At $`L=\lfloor p^{1/\log\log p}\rfloor`$, the ratio becomes asymptotic to $`\log\log\log\log p/\log\log\log p`$. These bounds hold without assuming a uniform Mahler gap. The final section extends the count to every fixed positive exponent below one.

## A finite bound involving the degree and the measure

Put $`K=(1-e^{-1/(2e)})^{-1}`$. For a real $`T\ge2`$ choose the Gaussian width $`g`$ and the stable-filtration cutoff $`w`$ by

```math
 g^2=\frac{\pi L^2}{8T},\qquad
 e^w=\frac{\sqrt\pi L}{4\sqrt e\,T},\qquad
 q=w-\log K-2/D.
```

Assume $`q>0`$. At every sufficiently large eligible prime, either $`\log A\ge\log p-8ne^{-T}`$, or there is a primitive irreducible noncyclotomic polynomial $`Q`$ with $`Q(z)=0\bmod p`$. Its degree $`d`$ and log Mahler measure $`H=\log M(Q)`$ satisfy

```math
 1\le d\le\left\lfloor\frac{\log p}{w}\right\rfloor,\qquad
 H<\frac{\log p}{n},\qquad
 nH+q d\le\log A+8ne^{-T}.                                        \tag{3}
```

To prove this, use the prefix lattice of integral words of length $`t`$ evaluating to zero at $`z`$. Write $`d_0`$ for the determinant of its sublattice through the last slope at most $`w`$, and $`k`$ for the rank of its orthogonal quotient. In the Gaussian fiber bound the two errors are controlled by $`\exp(-g^2/(2e^{1+2w}))`$ from the low lattice and $`\exp(-\pi L^2/(8g^2))`$ from the digit cutoff. The displayed choice makes both exponents $`-T`$, with $`g/e^w=\sqrt{2eT}>1`$. The low mass contributes at most $`2te^{-T}`$ to the log error. A single digit lies outside the centered interval with probability at most $`3e^{-T}<1/2`$, so restricting all digits costs at most $`6te^{-T}`$. The high quotient contributes the factor $`(Ke^{-w})^k`$ to the maximum fiber probability, after dividing by $`g^k`$. Thus

```math
 \log |L S_t(z)|\ge \log d_0+(w-\log K)k-8te^{-T}.                 \tag{4}
```

The centered interval translates into the prescribed integer alphabet for either parity of $`L`$. [Gaussian fiber estimate and digit tail](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

If $`k=0`$ at some prefix through $`n`$, then $`d_0=p`$. Otherwise $`w>2\log p/n`$, and the last pair of consecutive prefixes with equal positive high rank gives a width $`t`$ with $`n-t\le k\le(\log p)/w<n/2`$. The low lattice consists of the $`t-k`$ consecutive shifts of a primitive polynomial $`P`$ vanishing at $`z`$, and has determinant at least $`M(P)^{t-k}`$. The high quotient has determinant strictly greater than $`e^{wk}`$. Their product is $`p`$, so $`(n-2k)\log M(P)+wk<\log p`$, forcing $`\log M(P)<(\log p)/n`$. A marked irreducible factor $`Q`$ has $`d\le k`$ and is noncyclotomic, since the order has totient greater than $`n`$ for large $`p`$. Its constant term is nonzero as $`z\ne0`$. In (4) use $`\log d_0\ge(n-2k)H`$ and $`2H\le2/D`$. This proves (3). [Prefix argument and shift determinant](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

For an explicit finite bound take $`v(1)=\log2`$, $`v(2)=\log((1+\sqrt5)/2)`$ and $`v(d)=\tfrac14(\log\log d/\log d)^3`$ for $`d\ge3`$. Then

```math
 \log A\ge
 \min\left(\log p,\ \min_{1\le d\le\lfloor(\log p)/w\rfloor}
             \{n v(d)+qd\}\right)-8ne^{-T}.                        \tag{5}
```

An empty inner minimum means $`+\infty`$. Nonunits have measure at least two. For a quadratic unit the stated minimum follows by inspecting the integer trace and norm $`\pm1`$. In higher degree $`v(d)`$ is Voutier’s lower bound for $`d`$ times the absolute logarithmic height, which equals $`\log M(Q)`$. The order requirement can be replaced in (3)–(5) by the explicit condition $`\varphi(\mathop{\mathrm{ord}}_p z)>n/2`$. [Voutier, theorem on p. 82](https://arxiv.org/pdf/1211.3110#page=2)

## The effective degree in the lower bound

First suppose $`L\ge(\log\log n)^2`$. Take $`T=6\log\log n`$. Then $`w\gg\log L`$, $`q>0`$ for large $`p`$, and $`e^{-T}=(\log n)^{-6}`$. Formula (3) supplies a degree $`d=O(B)`$ in its polynomial case. Louboutin’s asymptotic lower bound is $`M(Q)>1+(9/4-\epsilon)(\log\log d/\log d)^3`$ for all sufficiently large $`d`$ depending on $`\epsilon`$. Taking a logarithm preserves its leading coefficient. The function $`\log\log u/\log u`$ eventually decreases, and bounded degrees have a positive minimum by (5)'s height bounds. Hence $`H\ge(9/4-o(1))(\log\log B/\log B)^3`$. The Gaussian error is little-oh of this lower bound since $`B=O(n)`$. This proves (1) in this range. [Louboutin’s theorem as stated by Langevin, p. 53](https://www.imo.universite-paris-saclay.fr/~biblio/numerisation/docs/39_SEMINAIRE/pdf/39_SEMINAIRE.pdf#page=58) · [Dubickas and Konyagin, log-measure normalization on p. 325](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1)

For smaller $`L`$, $`\log B\sim\log n`$. We can obtain the same leading bound from the binary support $`s=|S_n(z)|`$ alone. Use cutoff $`w=\log n`$ and inspect widths from $`n`$ through $`n+\lfloor(\log p)/w\rfloor+1\le2n`$. If some width has high rank zero, apply the Gaussian estimate there with auxiliary alphabet $`L'=n^2`$ and $`g=n^{3/2}`$. Both tail exponents are at least an absolute constant times $`n`$, so $`|L'S_t(z)|\ge p(1-o(1))`$. Splitting at $`n`$ gives $`|S_t(z)|\le s^2`$. Binary expansion of each digit gives $`|L'S_t(z)|\le s^{2\lceil\log_2(L'+1)\rceil}`$. Thus $`\log s\gg_D n/\log n`$, already larger than the asserted bound.

If the ranks stay positive, there is an equal consecutive pair in this interval, since the ranks are nonincreasing and at most $`\lfloor(\log p)/w\rfloor<n`$. Its low space again consists of polynomial multiples. Every binary difference of width $`n`$ vanishing modulo $`p`$ belongs to that low space, because its norm is at most $`\sqrt n`$ and every nonzero high projection has norm greater than $`e^w=n`$. With no binary collisions $`s=2^n`$. Otherwise a nonzero signed difference with endpoint coefficients $`\pm1`$ after trimming supplies a monic unit factor $`Q`$ of the low polynomial vanishing at $`z`$. The full binary partitions agree at $`z`$ and a complex root of $`Q`$ by divisibility in both directions. The native rate gives $`\log s\ge n I(H)`$, where $`I`$ increases from zero and $`I(H)=H+O(H^2)`$ at zero. Apply Louboutin with $`d\le(\log p)/\log n`$ to obtain (1). [Exact binary lifting and the native atom estimate](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum)

## Counting the polynomials and their marked roots

For (2) take $`T=\max(2,\sqrt{\log L})`$, so $`T\to\infty`$ and $`q=(1+o(1))\log L`$. At $`A\le p^\delta`$, the full-low alternative of (3) is impossible for large $`p`$. Put $`u=\delta/D`$. Then $`H+qd/n\le u+o(1)`$, so

```math
             d H\le\frac{n(u+o(1))^2}{4q},\qquad d=O_{D,\delta}(B).
```

For large $`p`$ all these polynomials have measure below $`\vartheta`$ and are monic after normalization. For a fixed $`1<M_0<\vartheta`$, Dubickas and Konyagin bound the number of normalized polynomials of degree $`d`$ and measure at most $`M_0`$ by $`M_0^{(1/2+o_d(1))d}`$. Divide the range of $`H`$ into intervals of fixed small width $`\epsilon`$ with upper endpoints below $`\log\vartheta`$. Using each upper endpoint as the log cap increases $`dH`$ by $`O_{D,\delta}(\epsilon B)`$. Bounded degrees contribute finitely many polynomials. Summing over the degrees and counting each polynomial's at most $`d`$ modular roots adds $`O(\log(2B))=o(B)`$ to the log bound. Let $`p\to\infty`$ and then $`\epsilon\downarrow0`$ to get (2). [Dubickas and Konyagin, Theorem (ii), p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

In fact, let $`a=\log\vartheta`$. For every fixed $`0<\delta<1`$ the same count is at most $`\exp((D\Psi(\delta/D)+o(1))B)`$, where

```math
 \Psi(u)=
 \begin{cases}
 u^2/8, & 0\le u\le(4-2\sqrt2)a,
 \\ a(u-a), & (4-2\sqrt2)a\le u\le2a,
 \\ u^2/4, & u\ge2a .
 \end{cases}
```

Indeed, at any fixed cap at least $`\vartheta`$, part (iii) of the same theorem gives the exponent $`1+o_d(1)`$ and includes nonmonic polynomials. Apply the preceding division into intervals, using this second estimate also for the interval ending at $`a`$. In the limit of zero mesh the contribution from $`v=H<a`$ has exponent at most $`\tfrac12 v(u-v)`$, and that from $`a\le v\le u`$ has exponent at most $`v(u-v)`$, in units of $`DB`$. The larger supremum is the displayed function. In particular (2) holds up to and including $`\delta/D=(4-2\sqrt2)a`$ whenever $`\delta<1`$.
