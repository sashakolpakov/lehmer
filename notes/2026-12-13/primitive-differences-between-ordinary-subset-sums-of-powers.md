# Primitive differences between ordinary subset sums of powers

Let $\alpha$ be a noncyclotomic algebraic unit that is a root of a nonzero ternary polynomial with leading and constant coefficients $\pm1$. Write $d=[\mathbb Q(\alpha):\mathbb Q]\ge2$, $R=\mathbb Z[\alpha]$, $h=\log M(\alpha)$ and $S=\sum_{i<a}\epsilon_i\alpha^i$ with independent fair bits. Assume $a\ge d$. Call a difference $S-z$ **primitive** if its coordinates in the integral power basis have greatest common divisor one. The zero vector has content zero. Every claim below allows an arbitrary attained target $z$, including the reading of a second, independent fair word chosen first.

These hypotheses apply to every colliding mark on the original schedule $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, with $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$. The lifting lemma identifies exactly which words agree at $x$. Primitivity refers to their differences in the lattice $R$. [All-width lifting on the original schedule](recovering-the-largest-power-sum-atom-from-random-scalar-fibers.md#lifting-a-word-difference)

On any hypothetical sequence with $-\ln\max_z\Pr(S=z)=o(a)$ and unbounded widths, necessarily
```math
        h\longrightarrow0,\qquad d\longrightarrow\infty,\qquad
        \ell=\lfloor a/d\rfloor\longrightarrow\infty .
```
Indeed the binary atom bound gives $-\ln\max_z\Pr(S=z)\ge aI_0(h)$, where $I_0$ is strictly increasing from zero. The conjugates are bounded by two, so bounded degree would give only finitely many unit polynomials with positive log measure. The first $d$ bits are uniform modulo $2R$, which gives $-\ln\max_z\Pr(S=z)\ge d\ln2$. [Binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For every such sequence, and more generally whenever $d\to\infty$ and $\ell\to\infty$,
```math
    0\ \le\ 1-2^{-d}-\Pr(S-z\text{ primitive})
             \ \le\ (1/3+o(1))^d .                                    \tag{1}
```
For **two independent words**, the positive difference on the left side of (1) has $d$-th root tending to $1/3$. If $\ell/\ln d\to\infty$, then for **every attained target** uniformly,
```math
          \Pr(S-z\text{ primitive})
                 =1-2^{-d}-(1+o(1))3^{-d}.                              \tag{2}
```
Thus even on a sequence with a sublinear negative log peak, almost every ordinary difference is primitive. The first two terms measuring failure arise from the moduli two and three. These estimates count words with their actual multiplicities.

## Controlling all common divisors in the same word

For $q\ge2$ put $B_q(z)=\Pr(S\ne z,\ S-z\in qR)$. The Fourier and norm estimates for reductions modulo powers of two work for every integer $q\ge2$. The first $d$ bits have distinct values modulo $qR$, so $B_q(z)\le2^{-d}$. For every $q$, using $\ell$ disjoint integral power bases and Hölder gives
```math
       \Pr(S-z\in qR)\le
          \left(q^{-1}+C/\sqrt{\ell}\right)^d.                         \tag{3}
```
Indeed a group of $d$ consecutive powers is an integral basis, because multiplication by the unit $\alpha$ is unimodular. In Fourier inversion each basis changes variables by a permutation of the characters. The resulting normalized one-dimensional sum is $q^{-1}\sum_{t<q}|\cos(\pi t/q)|^\ell\le q^{-1}+C/\sqrt\ell$. [Basis averaging and the injective prefix](recovering-the-largest-power-sum-atom-from-random-scalar-fibers.md#congruences-in-the-power-basis)

There is a universal $C_1$ such that
```math
          B_q(z)\le C_1 q^{-9/8}\quad(q\ge2),\qquad
          \sum_{q\ge2} B_q(z)=O(2^{-d/16}).                             \tag{4}
```
For $q\le2^{d/2}$ use $2^{-d}$. For $q\ge2^{d/2}$ use the linked proof with $j=\log_2q$. The integer $j$ there was used only to specify the modulus. The arguments with the norm, the dual of $(\mathbb Z/q)^d$ and the basis change use integer $q$ directly. The constants for bounded $\log_2q$ are absolute. Summing $q^{-9/8}$ above $2^{d/2}$ gives (4). In particular the expected number of nontrivial common divisors of the coordinates, counted on nonzero differences, is exponentially small in $d$ uniformly over all widths $a\ge d$.

For fixed $s\ge2$, as $d\to\infty$ and $\ell\to\infty$ we have the stronger tail estimate
```math
       \limsup\left(\sup_z\sum_{q\ge s} B_q(z)\right)^{1/d}
                   \le \frac1s .                                      \tag{5}
```
Choose fixed $\delta>8\ln(2s)$ and a fixed integer $Q>2s e^\delta$. For $s\le q<Q$ the sum is bounded by $Q(1/s+C/\sqrt\ell)^d$ from (3). Between $Q$ and $e^{\delta d}$ the same bound is at most $e^{\delta d}(1/Q+C/\sqrt\ell)^d$. Beyond $e^{\delta d}$ the summable bound (4) gives $O(e^{-\delta d/8})$. The latter two contributions have limiting upper $d$-th roots below $1/(2s)$. This proves (5) simultaneously for all attained targets, with the whole range of integer divisors included. The assumption $h\to0$ is unnecessary for (5).

## The first two primes

The event $S-z\in2R$ has probability exactly $2^{-d}$ for every $z$, by conditioning on all bits except the first basis. It includes the case $S=z$. Any further failure of primitivity is a nonzero difference divisible by an odd prime. The preceding sum with $s=3$ proves (1).

Let $S'$ be an independent word. By Cauchy–Schwarz the chance of equality modulo $3R$ is at least $3^{-d}$. The intersection with equality modulo $2R$ is equality modulo $6R$, of probability at most $(1/6+C/\sqrt\ell)^d$ by (3). Thus the further failure probability in (1), averaged over $z=S'$, is at least $3^{-d}-(1/6+o(1))^d$, as required.

For a fixed $z$, Fourier inversion at modulus three gives
```math
 \left|3^d\Pr(S-z\in3R)-1\right|\le (1+2^{1-\ell})^d-1 .
```
Indeed the sum of the absolute Fourier coefficients over nontrivial characters is at most the complete Hölder bound with its trivial-character term subtracted. The two nonzero one-dimensional characters each contribute $2^{-\ell}$. For $\ell/\ln d\to\infty$ this error tends to zero. Subtract the overlap modulo six and bound all further primes by the preceding sum with $s=5$. This proves (2).

## Fixed degree and increasing width

For a fixed $\alpha$ and $a\to\infty$, the content of $S-z$ converges in total variation to the distribution
```math
             \Pr(\text{content}=t)=\frac{1}{\zeta(d)t^d},
                    \qquad t=1,2,\ldots ,                               \tag{6}
```
uniformly over the attained targets. For each fixed modulus $q$, the complete Fourier sum from (3) with its trivial term removed tends to zero, since all nonzero one-dimensional cosine factors have absolute value less than one. Thus every coset has probability $q^{-d}+o(1)$. The actual equality probability tends to zero by first taking a fixed $q$ and then letting $q$ grow. Finite inclusion-exclusion over primes now gives (6) pointwise. Imposing divisibility by $t$ and excluding an extra prime factor $\le L$ gives limiting mass $t^{-d}\prod_{r\le L,\ r\ {\rm prime}}(1-r^{-d})$. Any further nonzero difference discarded is covered by $\sum_{q>L} B_q(z)\ll L^{-1/8}$, by (4). The same tail bound controls all nonzero contents larger than $L$. This proves the stated uniform total variation convergence.

The uniform exponential upper bound on the largest ordinary atom remains open.
