# The fraction of a prime cycle filled below the covering digit cap

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x$ have multiplicative order at least $n$ in $\mathbb F_p$. Write $A$ for the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. The set $tA$ consists of sums at the same sites with digits from zero to the integer $t$. Put

~~~math
 b=\min\{u\ge1:uA=\mathbb F_p\},\qquad
 q=b/t,\qquad
 E(p,x,t)=\frac{\log(p/|tA|)}{\log q}\qquad(1\le t\lt b).
~~~

Along any sequence of increasing primes on which $\log|A|=o(n)$, the covering cap $b$ tends to infinity. For **every** choice of $t$ with $q\to\infty$, the exponent $E(p,x,t)$ tends to infinity. Equivalently, dividing the covering cap by an arbitrarily slowly increasing factor $q$ leaves a fraction of residues smaller than $q^{-L}$ for every fixed $L$, eventually along the sequence.

At every eligible prime there is also an absolute upper bound $|tA|/p\le C(t/b)^2$ for every $1\le t\le b$. The power two is optimal. More generally each prescribed power is optimal after removing a finite list of sources, as proved below.

There is an inverse at bounded exponents. For each fixed $L>0$ there are constants $Q_L,p_L$ such that

~~~math
 p\ge p_L,\quad q\ge Q_L,\quad E(p,x,t)\le L
 \quad\Longrightarrow\quad
  P(x)=0\bmod p,\quad d=\deg P\le\lfloor L\rfloor,\quad 1\lt M(P)<2
                                                                    \tag{1}
~~~

for a monic irreducible polynomial $P$ of a nontorsion algebraic unit. This is a finite list depending only on $L$. Its coefficients at index $i$ have magnitude at most $2\binom di$. Moreover, with $t\ge2^{\lfloor L\rfloor+1}+4$ and $Q_L,p_L$ enlarged if necessary,

~~~math
                 \left|E(p,x,t)-d\right|\le\frac{C_L}{\log q}.          \tag{2}
~~~

Thus every finite limiting exponent when $t,q\to\infty$ is an integer. Each fixed source with $1<M(P)<2$ attains its degree as this exponent at a positive-density set of primes. A uniform lower bound for ordinary binary growth on the remaining multipliers is open.

## A bounded deficit finds a sparse cap with bounded doubling

Choose $\eta>0$ small enough and $K>1$ so that $L/(1-\eta)<\log_2 K<\lfloor L\rfloor+1$. Put $m=\lfloor(1-\eta)\log_2 q\rfloor$. The product of the doubling ratios over $u=t,2t,\ldots,2^{m-1}t$ is at most $p/|tA|\le q^L$. For all sufficiently large $q$ the average logarithm to base two of these ratios is below $\log_2 K$. At some $u$ in the list we have $|2uA|\le K|uA|$ and $u/b\le q^{-\eta}$.

The density of this $uA$ is small. Put $k=\lfloor(b-1)/u\rfloor$, so $kuA$ is a proper subset of the field. Cauchy–Davenport gives $k(|uA|-1)+1\le|kuA|<p$. Hence $|uA|/p\le1/k+1/p\le 3q^{-\eta}+1/p$ for large $q$. Choose $Q_L,p_L$ so that this is below the positive-density alternative of the theorem on bounded doubling at arbitrary digit scales. It gives a source of degree at most $\lfloor\log_2K\rfloor=\lfloor L\rfloor$ and measure strictly between one and two. For the last floor equality choose $K$ also with $\log_2K\ge\lfloor L\rfloor$. This proves (1). No numerical values of $Q_L,p_L$ are asserted here. [Bounded doubling at arbitrary digit scales, equation (11)](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md#a-degree-cutoff-at-any-sparse-digit-scale) · [Cauchy–Davenport](https://arxiv.org/abs/math/0308286)

On a sequence with $\log|A|=o(n)$ every fixed $k$ gives $|kA|\le|A|^k=o(p)$, so $b\to\infty$. If $E$ stayed bounded at some $q\to\infty$, (1) would give one fixed $P$ on a subsequence. Every binary equality then lifts for large $p$ by the norm bound below. Some conjugate $\alpha$ of this nontorsion unit has $|\alpha|>1$. Choose $j$ with $|\alpha|^j\ge2$. The binary sums on every $j$-th site are distinct since in any difference its highest power dominates all lower ones. This gives $\log |A|\ge\lfloor n/j\rfloor\log2$, a contradiction.

## Counts from a fixed polynomial up to the covering cap

Fix a monic irreducible nontorsion unit polynomial $P$ with $1<M(P)<2$, let $d=\deg P$, and take any of its residue roots at a large prime. Let $\nu$ count its conjugates of modulus one with multiplicity, and let $H=\log M(P)$. Uniformly in these roots,

~~~math
 b\asymp_P\left(\frac{p}{n^\nu e^{nH}}\right)^{1/d},\qquad
 \frac{|tA|}{p}\asymp_P \min\{1,(t/b)^d\}
       \quad\big(t\ge \|P\|_1+4\big).                                \tag{3}
~~~

To prove this, use the embeddings of $\mathbb Z[\alpha]$ for a root $\alpha$ of $P$, with one real line per real embedding and one complex plane per conjugate pair. Write $a_i=\sum_{j=0}^{n-1}|\alpha_i|^j$ at each embedding. Let $V$ be their product over all $d$ embeddings, counting each complex pair twice. Geometric summation gives $V\asymp_P n^\nu e^{nH}$. Write $\mathcal B_n$ for the product of real intervals and complex disks with these radii. Its volume is a fixed multiple of $V$.

The symmetric zonotope $Z_n=\sum_{j<n}[-1,1]\alpha^j$ lies in $\mathcal B_n$ and contains $c_P\mathcal B_n$. Indeed the first $d$ power vectors form a real basis and their zonotope contains a fixed product of intervals and disks of positive radius. The disjoint $d$-site blocks give its images under multiplication by $\alpha^{kd}$, $0\le k<\lfloor n/d\rfloor$. Complex multiplication scales disks by the modulus. In each embedding the sum of these radii is at least a fixed multiple of $a_i$ by the geometric sum formula. In particular $\mathrm{vol}(Z_n)\asymp_P V$. [Volume comparison in the power basis](a-uniform-error-for-reading-the-degree-from-two-prime-field-word-tests.md#volume-in-the-integral-power-basis)

In the native order the number of endpoints through cap $`t\ge\|P\|_1+4`$ is comparable, with constants depending only on $P$, to $t^dV$. At any $t\ge1$ it is at most $C_P(t+1)^dV$. For the lower comparison at even $t$, round a point of $`((t-\|P\|_1-1)/2)Z_n`$ to its nearest integer point in the power basis, coordinate by coordinate. That point has a real word of height at most $`(t-\|P\|_1)/2`$ because the first $d$ columns form the identity. Start with any integral representative and subtract the real word. The difference is a multiple of $P$ over the reals. Rounding its cofactor changes each coordinate of the coefficient list by at most $`\|P\|_1/2`$. This gives an integer word of height at most $t/2$. The half-unit cubes about its possible native values therefore cover the inner zonotope. Translating signed digits to $[0,t]$ preserves the count. For the upper comparison, the disjoint half-unit cubes about attainable lattice points fit in a translate of $((t+1)/2)Z_n$. Odd caps are between the adjacent even caps. [Rounding through a fixed digit cap](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md#a-degree-cutoff-at-any-sparse-digit-scale)

Put $b_0=(p/V)^{1/d}$. Then $b_0\to\infty$ since $M(P)<2$. A nonzero native difference at cap $t$ has absolute norm at most $t^d V$. If its reduction were zero the norm would be divisible by $p$. Thus every cap $t<b_0$ lifts exactly to the native digit partition; in particular this holds at every fixed cap and at $t=n$ for all sufficiently large primes.

The native count upper bound at the covering cap gives $b\gg_P b_0$. For the reverse inequality, the kernel ideal $I$ of reduction in the order has index $p$. Its embedded lattice has covolume $c'_P p$. Minkowski's theorem applied to a fixed sufficiently large multiple of $b_0\mathcal B_n$ supplies a nonzero $w\in I$ there. The $d$ independent vectors $w,\alpha w,\ldots,\alpha^{d-1}w$ belong to $I$ and lie in a fixed multiple of $b_0\mathcal B_n$. Rounding coordinates in this real basis modulo their integer span gives every residue a representative from the order in $O_P(b_0)\mathcal B_n$. The inner box in $Z_n$ and cofactor rounding just proved give a signed integer word of height $O_P(b_0)$. A common translation of the coefficient box gives $b\ll_P b_0$. For $t<b_0$, (3) now follows from exact lifting and the native count. For $t\ge b_0$ monotonicity and $t'=\lfloor b_0/2\rfloor$ give a fixed positive lower density, proving (3) there as well. [Minkowski's convex body theorem](https://math.stanford.edu/~conrad/154Page/handouts/undergraduate-number-theory.pdf#page=144)

On the finite list in (1), $`\|P\|_1\le 2^{d}M(P)<2^{d+1}`$. The constants in (3) may be taken uniformly over this list. Taking logarithms proves (2). Conversely each fixed source has a positive-density set of completely split primes, and removing the primes with a root of order less than $n$ costs density zero. In a dyadic interval $(X,2X]$, those primes divide the product of the nonzero norms of $\alpha^i-1$ for $i\le\lceil\log_2(2X)\rceil$. The logarithm of this product is $O_P((\log X)^2)$, so at most $O_P(\log X)$ primes are removed. Taking $t=\lfloor\sqrt b\rfloor$ in (3) realizes $E\to d$ on the remaining primes. [Split-prime realization](how-tripling-ordinary-subset-sums-bounds-the-degree-at-a-prime.md#a-degree-cutoff-at-any-sparse-digit-scale)

## Optimal uniform powers for the fraction of residues filled

Fix an integer $D\ge2$. Remove the multipliers which are residue roots of any monic irreducible nontorsion unit polynomial of degree strictly less than $D$ and measure below two. There is an absolute constant $C_D$ depending only on $D$ such that at all remaining eligible primes and multipliers

~~~math
                  \frac{|tA|}{p}\le C_D\left(\frac{t}{b}\right)^D
                        \qquad(1\le t\le b).                            \tag{4}
~~~

Indeed $E>D$ already gives (4) with constant one. For $E\le D$, $p\ge p_D$ and $q\ge Q_D$, (1) forces a source with degree exactly $D$. At this finite list, the native upper bound $C_P(t+1)^dV$ and $b\asymp_P(p/V)^{1/d}$ give (4) for every $t\ge1$, since $t+1\le2t$. Bounded $q$ and the finitely many primes below $p_D$ can be absorbed into the constant. There are no excluded sources at $D=2$. In particular the least cap filling the group satisfies $b\le\sqrt{C_2p/|A|}$ for every eligible multiplier. At $D=3$ the only excluded sources are the two golden polynomials $X^2\pm X-1$.

The exponent in (4) is optimal at every $D$, already at $t=1$. Take $P_D(X)=X^D-X^{D-1}-\cdots-X-1$. It has a real root $\beta$ strictly between one and two. On circles $|z|=r>1$ sufficiently close to one, $r^D(2-r)>1$ because its derivative at one is $D-1>0$. Thus $2z^D$ dominates $z^{D+1}+1$ there. Rouché's theorem applied to $(z-1)P_D(z)=z^{D+1}-2z^D+1$ puts $D$ roots inside each such circle. On $|z|=1$ equality forces $z^{D+1}=z^D=1$ and hence $z=1$, which is not a root of $P_D$. The other $D-1$ roots of $P_D$ are therefore strictly inside the disk. The polynomial is irreducible, since any further monic integral factor excluding $\beta$ would have nonzero constant term of modulus less than one. Thus $M(P_D)=\beta$ and $\nu=0$. At every width, the real binary endpoints extended to the right by one cover an interval of length $1+\sum_{j<n}\beta^j\ge\beta^n$. Induct by adjoining the previous interval translated by $\beta^n$. The native upper bound at $t=1$ is $O_D(\beta^n)$. Thus at its eligible split primes $|A|/p\asymp_D b^{-D}$ and $b\to\infty$. The finite smaller-degree list shares roots with $P_D$ at only finitely many primes, by the nonzero integer resultants. This proves optimality. It also shows that the finite limiting exponents in (2), with freely growing $t,q$, are **exactly the integers $2,3,4,\ldots$**.

Let $\tau=1.176280818\ldots$ be Lehmer's number. At all sufficiently large eligible primes, $|A|<\tau^n$ implies (4) with $D=56$. Indeed each of the finitely many forbidden sources would lift the entire binary partition and would give $|A|\ge\tau^n$ by the bound through stable degree 55. Likewise, $|A|<e^{n/2002}$ implies (4) with $D=275\cdot10^{17}+1$. For each forbidden source the degree certificate gives $H>1/2000$, and the all-width binary bound is at least $\exp(n(1-e^{-2H})/2)>e^{n/2002}$. In both statements the constants depend on the specified exponent. [Binary lower bound through stable degree 55](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [Degree certificate through 27.5 quintillion](a-uniform-binary-width-from-paired-conjugates-and-radial-volumes.md) · [All-width binary bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md)

## The least degree read from two finite counts

For $1<T<2$, let $D(T)$ be the least degree of a nontorsion algebraic unit with $M<T$, with the value $+\infty$ for an empty set. There is an exact prime-field formula

~~~math
       D(T)=\liminf_{p\to\infty}
            \min_{\substack{x\in\mathbb F_p^\times,\ \mathrm{ord}_p(x)\ge n
                            \\ |nA|\le T^n}}
                                E(p,x,\lfloor\sqrt b\rfloor).          \tag{5}
~~~

Use $+\infty$ for an empty minimum. The cap $n$ in the mark selection forces $b>n$ eventually, since $T^n<p$. On an increasing prime subsequence with a finite limiting exponent, equations (1) and (2) give a fixed source $P$ with degree equal to the limit. At this fixed source the cap $n$ lifts and $|nA|\asymp_P n^{d+\nu}M(P)^n$. Since $d\ge1$ the threshold $\le T^n$ forces **strictly** $M(P)<T$. Conversely a minimizing source with $M(P)<T$ satisfies $|nA|\le T^n$ eventually on its eligible split primes, and its exponent tends to $d$ there. This proves (5), also after restricting to any density-one set of primes. Both finite counts at a prime use the original powers. The uniform claim $D(T)=+\infty$ for some $T>1$ still requires an estimate on the prime-field side.

For a fixed integer $D\ge1$ one can instead use a single large constant divisor of $b$. For every sufficiently large fixed $Q$ depending on $D$, take $t=\lfloor b/Q\rfloor$ and $q=b/t$ on the marks $|nA|\le T^n$ at large primes. Such marks satisfy $b\to\infty$. The inequality $|tA|/p\ge q^{-D-1/2}$ holds at infinitely many eligible marks if and only if $D(T)\le D$. Indeed (1) with $L=D+1/2$ gives the forward implication by the same cap-$`n`$ count. For the reverse implication, among the finitely many possible sources of degree at most $D$ and measure below two use a common positive lower constant in (3). For any sufficiently large $Q$ that lower constant times $q^{-D}$ exceeds $q^{-D-1/2}$. This argument concerns fixed $D$; its constants may depend on $D$.

## The exponent for the ordinary binary count

At a fixed cap $k\ge1$ let $h_k(P)=\lim_m m^{-1}\log|kA_m(\alpha)|$ for the native words on $m$ sites. Submultiplicativity under concatenation gives this limit and the native count upper bound gives $h_k(P)\le H$. The complete set of finite limiting values of $E(p,x,k)$ along $b\to\infty$ is

~~~math
       \left\{
       d\,\frac{\log2-h_k(P)}{\log2-\log M(P)}:
       P \text{ a monic irreducible nontorsion unit polynomial},
       \ 1\lt M(P)<2,\ d=\deg P
       \right\}.                                                     \tag{6}
~~~

Indeed bounded exponents allow extraction of a single $P$ by (1). Its fixed-cap partition lifts. Divide $\log p-\log|kA|$ and $\log(b/k)$ by $n$, and use (3) with $\log p/n\to\log2$. Conversely every $P$ in (6) is realized at its eligible split primes. Each value is at least $d$ since $h_k(P)\le H$, so only finitely many values in (6) lie in a bounded interval. The case $k=1$ measures the fraction of the field hit by ordinary binary sums. For $`k\ge\|P\|_1+4`$ the native count lower bound gives $h_k(P)=H$ exactly.
