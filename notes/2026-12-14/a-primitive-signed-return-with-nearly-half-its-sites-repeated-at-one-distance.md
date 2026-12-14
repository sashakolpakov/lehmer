# A primitive signed return with nearly half its sites repeated at one distance

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, and let $H=\ln M(\alpha)$. Assume that $\mathbb Q(\alpha^j)=\mathbb Q(\alpha)$ for every $j\ge1$. Call a signed return **primitive** if it has distinct exponents, nonzero signs in $`\{-1,1\}`$, and no nonempty proper subsum with its assigned signs vanishes. For its support $W$ define

```math
      c(W)=\max_{h\ge1}\frac{|W\cap(W+h)|}{|W|},
      \qquad C(\alpha)=\sup_W c(W),
```

with supremum zero if there are no returns. This counts pairs of exponents at one and the same positive distance, inside one support. A primitive signing may have a proper subset that returns with different signs.

**For every $\delta>0$, the condition $C(\alpha)\le 1/2-\delta$ gives $H\ge h_\delta>0$ with $h_\delta$ independent of the degree.** Thus it gives a positive fraction of original positions with distinct binary sums even if all the supports have large additive doubling. One can test the condition using only supports of bounded span. Define

```math
 n_d=\lceil 100d\ln(2d)\rceil,\qquad
 L_d=\left\lceil\frac{8d^2 n_d\ln n_d}{\ln2}\right\rceil .
```

The same conclusion holds if the assumed bound on $c(W)$ is imposed only on primitive returns in $`\{0,\ldots,L_d\}`$. More quantitatively, for $H\to0$ there is a primitive return in this interval satisfying

```math
 c(W)\ge\frac12-
     O\!\left(\left(\frac{\ln\ln(1/H)}{\ln(1/H)}\right)^{1/5}\right).    \tag{1}
```

## Removing all short relations on one progression

For an integer $k\ge3$, put $A_k=3^{k+1}(8k)^{8k^5}$ and $\vartheta(z)=\sum_{p\le z}\ln p$, summed over primes. The following finite inequality suffices to produce a prime $\ell$ for which $\beta=\alpha^\ell$ has $\ln M(\beta)\le(\ln2)/2$ and has no signed return of $k$ or fewer terms:

```math
 \vartheta\!\left(\frac{\ln2}{2H}\right)>
          A_k\ln\max\!\left(1,\frac{\ln\sqrt k}{H}\right).             \tag{2}
```

Indeed there are at most $A_k$ translation-normalized primitive signed patterns of weight at most $k$ at $\alpha$. This follows by applying the nondegenerate unit-equation bound to tuples of signed powers after dividing a relation by its first term. If $g$ is the gcd of the exponent differences of one pattern of weight $s$, then $\alpha^g$ is a root of a signed polynomial of coefficient Euclidean norm $\sqrt s$. Jensen's inequality and Parseval give $gH=\ln M(\alpha^g)\le\ln\sqrt s$. Hence the right side of (2) bounds the logarithm of the product of all these gcds. Some prime $\ell\le(\ln2)/(2H)$ divides none. Any $\beta$-return of at most $k$ terms would have a primitive subsum giving an $\alpha$-pattern with $\ell\mid g$. [Bounded-pattern stride sieve and its unit-equation estimate](../../research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-prime-exponent-that-eliminates-all-sparse-relations)

For each fixed $k$, (2) holds for all sufficiently small $H>0$, since $\vartheta(z)\sim z$. It also holds with $k=\lfloor b(\ln(1/H)/\ln\ln(1/H))^{1/5}\rfloor$ for a sufficiently small absolute $b>0$. Indeed $\ln A_k=O(k^5\ln(2k))$, so $b$ can be chosen to give $A_k\le H^{-1/2}$ eventually, while the remaining logarithmic factor is $O(\ln(1/H))$. [Prime number theorem](https://dlmf.nist.gov/27.2#i)

## Cancelling one term while preserving primitivity

Write $H_\beta=\ell H$. At width $n$ the number of binary sums at $\beta$ is at most $(5n)^d\exp(nH_\beta)$ for $n\ge1$. At a real embedding all endpoints have absolute value at most $R=n\max(1,|\sigma\beta|^{n-1})$. At a representative of a complex pair their real and imaginary coordinates have the same bound. Divide each real coordinate into intervals of length $1/2$, using at most $4R+1\le5R$ intervals. If two different endpoints occupied the same box, their difference would be a nonzero algebraic integer of absolute value less than one at every embedding, contradicting its nonzero integral norm. Multiplying the box counts over real embeddings and conjugate pairs proves the estimate.

For $n=n_d$ one has $(5n)^d<2^{n/2}$. Indeed $n\le101d\ln(2d)$ for $d\ge2$, giving $\ln(5n)\le\ln(505)+2\ln(2d)<7\ln(2d)$, whereas $(n/d)(\ln2)/2\ge50\ln(2)\ln(2d)$. Thus $H_\beta\le(\ln2)/2$ gives a binary collision within these $n$ positions. Let $t$ be the least weight of a signed return at $\beta$ over its **entire** integer orbit. The sieve and the collision give $k<t\le n$.

Choose such a shortest return $F$, with support $S$ translated to have extreme exponents $0$ and $m$. Its translate by $m$ meets it only at $m$. Multiply the translate by a sign so that the two terms there cancel, and add. The result is a signed return with exactly $2t-2$ sites. A proper vanishing subsum with these signs would split it into two nonempty returns, each with at least $t$ terms by global minimality. It is therefore primitive. Each one of the $t-2$ interior sites occurs in both copies a distance $m$ apart, and these are all such pairs. Passing back to $\alpha$ multiplies every exponent by $\ell$ and preserves all subsum equalities with these signs. This gives

```math
     c(W)\ge\frac{t-2}{2t-2}
             =\frac12-\frac1{2(t-1)}
             \ge\frac12-\frac1{2k}.                                  \tag{3}
```

The same construction works at every distance $h$ for which $S$ and $S+h$ meet exactly once. After the shared term is cancelled, the two copies of each of the $t-2$ sites outside the overlapping pair survive. In particular a shortest support having all positive differences distinct would produce primitive witnesses with this many repeated pairs in each of $\binom t2$ distinct directions. [Endpoint cancellation for inclusion-minimal supports](cancelling-a-common-endpoint-of-two-minimal-signed-returns.md)

## Bounding the span of the witness

Order the exponents of $S$ as $e_1<\cdots<e_t$. At a gap $b=e_{j+1}-e_j$, let $Z=\sum_{i>j}\epsilon_i\beta^{e_i-e_{j+1}}$. This algebraic integer is nonzero by minimality. For a conjugate $z$ of modulus at most one, its corresponding value has modulus at most $t-j$. For an expanding conjugate $z$, the signed return lets us evaluate it from the first $j$ terms, giving modulus at most $j|z|^{-b}$. Taking the product over all embeddings gives

```math
             1\le |N(Z)|\le t^d\exp(-bH_\beta).
```

Hence $m\le(t-1)d\ln(t)/H_\beta$. Returning to the original exponents puts the last site at

```math
                  2\ell m\le \frac{2d(t-1)\ln t}{H}.
```

The unit house bound $H\ge(\ln2)/(4d)$ follows from Dimitrov's theorem applied to the reciprocal of the minimal polynomial. Together with $t\le n_d$ it puts the entire witness in $[0,L_d]$. Equations (2) and (3) give (1). For the gap assertion take $k>1/(2\delta)$ with $k\ge3$, and take $h_\delta>0$ so that (2) holds for every $0<H<h_\delta$. Then (3) contradicts the assumed overlap bound at these measures. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

## What the test gives on an original list

For a colliding short prime list with a degree-stable marked lift $\alpha$, every signed equality on that list agrees with its native equality. Thus a finite overlap test on the original list suffices when its width $a\ge L_d+1$. At a shorter width the native computation through $L_d$ still certifies $H\ge h_\delta$ if the overlap bound holds there. A positive bound $H\ge h_\delta$ gives at least $2a/(5\lceil\ln(3)/h_\delta\rceil)$ original positions with distinct binary sums at every width covered by the marked-factor transfer. A high-overlap witness in the auxiliary interval can extend beyond the original list. [All-width extraction](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers) · [Exact short-list lift](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

If the original marked unit has unstable power degrees, the test may instead be run on the polynomial formed from its root-of-unity class products. Its degree and primitive returns define the auxiliary test. It has the original unit's Mahler measure, so the resulting measure lower bound still transfers to the original positions. The returned exponents of the replacement polynomial belong to its own orbit. [Measure-preserving replacement](../../research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-prime-exponent-that-eliminates-all-sparse-relations)

This criterion leaves open the inputs that have a primitive return with nearly half its sites repeated at one distance. Establishing exhaustive coverage would require a positive bound for those inputs as well.
