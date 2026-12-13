# Half-window eigenvalues under a radical extension

Let $A_j(y)$ denote the distinct ordinary binary sums of the first $j$ powers of a mark, including zero. Write $Y_j(y)=|A_j(y)|$. On $`A_j(y)\setminus\{0\}`$ give the two steps multiplying by $y$ and $y^{-1}$ weight $1/2$ each, killing exits. Write $N_j(k;y)$ for the number of eigenvalues at least $\cos(\pi/(k+1))$ including multiplicities. For a fixed seed width $m$ define the integer
```math
 C_s=\#\{a:\lambda^i a\in A_m(\lambda)\text{ for every }0\le i\le s\}.
```
This count includes zero.

Suppose $\lambda$ is a Salem number, $\alpha^q=\lambda$ is the positive real radical and the relative field degree is $q$. At $n=2hq$ take $m=2h$ and $k=hq$. For $k\ge2$ the exact formulas are
```math
 Y_n(\alpha)=Y_m(\lambda)^q,\qquad
 N_n(k;\alpha)=(C_{h-1}-C_h)C_h^{q-1}.
```
In particular, if the two consecutive $h$-digit blocks at the seed have even one coincidence between different pairs of distinct endpoint values, then at fixed $h$ and growing $q$ there is a positive exponent gain:
```math
 \lim_{q\to\infty}\frac{\log N_n(k;\alpha)}{\log Y_n(\alpha)}
       =\frac{\log C_h}{\log Y_m(\lambda)}>\frac12 .
```
Indeed $C_h\ge Y_h(\lambda)$, since all shifts of each $h$-site word through $h$ more positions fit. A coincidence means $Y_m<Y_h^2$. The gain depends on the seed and its width. The same formulas hold for a nontorsion unit when it and its chosen real radical have two distinct positive conjugates, with the latter condition ensuring the longest path bound.

## Exact counts by rotating the coordinate blocks

In fact for any nontorsion seed, any full-degree radical, and any $n=mq$, write endpoints uniquely in the form $\sum_{j<q}\alpha^j a_j$ with $a_j\in A_m(\lambda)$. Independence of the first $q$ powers over the base field gives uniqueness. Multiplication by $\alpha$ cyclically permutes the coordinates and multiplies the coordinate crossing the last position by $\lambda$. During $qs+r$ steps, where $0\le r<q$, exactly $r$ coordinates undergo $s+1$ base multiplications and all others undergo $s$. The number of nonzero starting vertices which survive every one of those steps is therefore exactly
```math
                      C_s^{q-r}C_{s+1}^{r}-1.
```
This determines all path counts, including when the maximal path length exceeds the width.

For the Salem case the conjugates $\alpha$ and $\alpha^{-1}$ both occur, by full relative degree and reciprocity at the seed. On a nonzero word the ratio of evaluations at these two positive roots lies between 1 and $\alpha^{2(n-1)}$ and grows by $\alpha^2$ in every step. All paths have at most $n$ vertices. At $k=n/2$ a contributing path provides exactly its first eigenvalue. The number of paths with $k$ or more vertices is the number of starts of $k-1$ successive steps minus the number of starts of $k$ successive steps. Substitution in the product formula gives the stated identity. The difference $C_{h-1}-C_h$ is positive, as the seed graph has at least one path containing $h$ vertices. [Ordinary path spectrum and two positive conjugates](the-square-root-eigenvalue-count-on-the-ordinary-binary-endpoints.md)

## Near collisions of the coordinate map in a prime field

There is a finite estimate without independence of the coordinates. In $\mathbb F_p$ take $\lambda=x^q$, $m=2h$, $n=mq$, $k=qh\ge2$ with $x$ of order at least $4(k+1)$. Put $S=A_m(\lambda)$ and let $F$ be the largest fiber size of
```math
              \Psi:S^q\longrightarrow A_n(x),\qquad
                   (a_0,\ldots,a_{q-1})\longmapsto\sum_{j\lt q}x^j a_j .
```
With $C_s$ formed from this finite $S$, one has
```math
       N_n(k;x)\ge\frac{(C_{h-1}-C_h)C_h^{q-1}-F/k}{2F} .
```
The artificial coordinate permutation with the last coordinate multiplied by $\lambda$ is invertible on the ambient space. Its induced graph on $S^q$ has path or cycle components. The difference between the numbers of starts of $k-1$ and $k$ steps counts precisely the paths containing at least $k$ vertices; cycles cancel. The difference is the same product as above, with inclusion of the all-zero vertex irrelevant. Any path that maps to zero maps entirely to zero by intertwining. At most $F/k$ eligible paths map to zero. Each remaining eligible path maps into one physical component, and a physical path receiving such a path must itself have at least $k$ vertices. If a physical component has $l$ vertices there can be at most $Fl/k$ eligible coordinate paths mapped to it, by counting all their vertices with the fiber bound. A physical path of length $l\ge k$ provides $\lfloor(l+1)/(k+1)\rfloor\ge l/(2k)$ eigenvalues in the interval. A physical cycle has $l\ge4(k+1)$ and provides $2\lfloor l/(2(k+1))\rfloor+1\ge l/(2k)$ eigenvalues. For the latter inequality use $2a-1\ge (1+1/k)a$ at $a=l/(2(k+1))\ge2$, $k\ge2$. Summing proves the estimate. If one assumes only $`\mathop{\mathrm{ord}}_p(x)>2`$, the denominator $2(1+1/k)F$ works by the general cycle bound $l/(2(k+1))$. The divisor $2F$ itself always works when the physical graph contains no complete cycles.

In particular a seed-width gain $C_h>\sqrt{|S|}$ and $C_{h-1}>C_h$ persists as an exponent gain whenever the coordinate map has $F=\exp(o(q))$ along fixed $h$, the seed-width counts fixed, and $q\to\infty$. This gives a condition in terms of collisions between ordinary endpoint values at the same prime; it allows extra coincidences in the image. No unconditional subexponential bound on these fibers at every slow mark is known here.

## The size of the gain at small Salem sources

For any fixed Salem $1<\lambda<\sqrt2$ put $H=\log\lambda$ and $u=[\mathbb Q(\lambda):\mathbb Q]-2$. Then for $h\to\infty$, uniformly in all allowed $q$,
```math
     \log\!\left(\frac{N_{2hq}(hq;\alpha)}
                     {\sqrt{Y_{2hq}(\alpha)}}\right)
                =\frac{u}{2}q\log h+O_\lambda(q).
```
Indeed the full-volume window gives $Y_{2h}\asymp_\lambda e^{2hH}h^u$ and $Y_h\asymp_\lambda e^{hH}h^u$. The positive expanding embedding bounds $C_h$ by $Y_{h+O_\lambda(1)}$ and the shifted $h$-digit words give the lower bound $Y_h$. The path-count proof at a positive expanding conjugate also gives $C_{h-1}-C_h\asymp_\lambda Y_h$. Inserting into the exact formula gives the result. In particular $C_h>\sqrt{Y_{2h}}$ for every sufficiently large fixed $h$. The ratio of exponents tends to $1/2$ as $h\to\infty$, even though the gain over the square root can then exceed every fixed power of the total width. [Full binary volume at small Salem sources](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md) · [Path and start counts at a positive expanding conjugate](the-square-root-eigenvalue-count-on-the-ordinary-binary-endpoints.md#all-spectral-intervals-at-a-positive-expanding-conjugate)

## Realization at natural prime widths with growing radical degree

For any fixed $1<\lambda<\sqrt2$, assumed Salem, fix an integer $h$ sufficiently large that $\log Y_{2h}/(2h)<(\log2)/2$. The archimedean word box ensures such $h$ since $H<(\log2)/2$. For all sufficiently large primes $q$, in each dyadic interval $X\le p<2X$ with $X=2^{2hq}$, a positive proportion of primes give a mark of order exceeding $p^{1/3}$ at which the exact formula above holds. Its exponent gain at every fixed $h$ with $C_h>\sqrt{Y_{2h}}$ is therefore realized with dimension growing linearly in the natural width. Also one may let $h$ grow along these dyads provided the displayed rate stays uniformly below $(\log2)/2$.

For details, for large prime $q$ the extension has relative degree $q$. Otherwise the norm of $\alpha^q=\lambda$ would make $\lambda$ a $`q`$th power in the fixed base field by Bezout, since its putative relative degree lies strictly between zero and $q$. This happens at only finitely many $q$ by the bounded-degree height finiteness theorem. Take primes splitting completely in the fixed normal closure of the seed field, of positive proportion in each such dyad. For prime $p\not\equiv1\pmod q$ the power map to exponent $q$ is a permutation, giving a degree-one reduction of the radical. Brun–Titchmarsh bounds the proportion excluded by this congruence by $O(1/q)$, since $q\le\log_2X$. Excluding all primes dividing any of the nonzero norms of $\lambda^j-1$ through $j\le(2X)^{1/3}$ costs $O_\lambda(X^{2/3}/\log X)$ further primes by summing their log norms. [Selection of high-order radical reductions](../2026-12-11/isolation-of-centered-subset-sums-without-changing-the-worst-growth-exponent.md#prime-selection-and-comparison-of-pairs) · [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun%E2%80%93Titchmarsh_theorem)

Fix a binary polynomial representative for each of the $Y_{2h}^q$ ordinary native endpoints. Every nonzero difference $a-b$ or $\alpha a-b$ between two such representatives has absolute log norm at most $d q\log(2n+2)+(n+1)H$, where $d$ is the fixed seed degree. This is polynomial in $n$. The number of comparisons is at most $2Y_{2h}^{2q}\le X^{1-\epsilon}$ for a fixed $\epsilon>0$ by the chosen rate. The primes at which some nonzero norm vanishes make up $o(X/\log X)$ of the dyad. All other eligible primes preserve every vertex and every oriented edge, hence the whole spectrum.

For an explicit finite seed, at Lehmer's degree-ten Salem number and width $2h=12$ the native values are $Y_{12}=4018$, $C_6=64$, and $C_5-C_6=64$. Thus every full-degree positive radical has exactly $64^q$ eigenvalues in the half-window interval and $4018^q$ total binary endpoints including zero. This seed calculation concerns the native radical; the dyadic realization argument uses a larger fixed seed width satisfying its rate bound. [Exact seed enumeration and 102 finite projection checks](verify_radical_half_window_spectrum.py)

## An upper bound on the same count would also imply the full gap

Fix any positive envelope $f(n)\ge1$ with $\log f(n)=o(n)$. Lehmer's conjecture is equivalent to the existence of $a>0$ such that every sufficiently large prime and every mark of order greater than $p^{1/3}$ at $n=\lfloor\log_2p\rfloor$ satisfy
```math
       Y_n\ge e^{an}\qquad\text{or}\qquad
       N_n(\lfloor n/2\rfloor)\le f(n)\sqrt{Y_n}.
```
It suffices to impose this condition on a relative-density-one set of primes. The direction of the spectral inequality here is reversed from the test that requires an improvement of the universal lower estimate. Under the conjecture the first alternative holds by the ordinary support criterion. [Ordinary support criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

For the converse take any fixed infinite-order unit $\beta$ having $H=\log M(\beta)<\min(a,(\log2)/2)$. Such units exist for any proposed $a$ if the gap fails. Its ordinary support entropy is at most $H$ by the archimedean box bound. In particular there is a nonzero signed binary difference relation $P(\beta)=0$. Remove any common initial power of $T$ so that $P(0)=\pm1$. Choose a sufficiently large, then fixed $h\ge\deg P$ with $\log Y_{2h}(\beta)/(2h)<\min(a,(\log2)/2)$. At width $2h$ the signed relation $T^{h-1}P(T)$ crosses the half exactly where its first monomial is isolated. Its positive and negative parts describe two different pairs of distinct-value half endpoints at the same sum: the two first coordinates differ by $\pm\beta^{h-1}$. Hence $Y_{2h}<Y_h^2$.

For every sufficiently large prime $q$, take a radical of full relative degree $q$. The product formula for starts holds in every signature. At width $2hq$, the number of paths with at least $hq$ vertices is exactly $(C_{h-1}-C_h)C_h^{q-1}$, even when longer paths contribute further eigenvalues. Since $C_h\ge Y_h>\sqrt{Y_{2h}}$ and $C_{h-1}>C_h$, this alone gives an exponential gain over $\sqrt{Y_{2hq}}$. The number of endpoints at the radical remains below $e^{2hqa}$. The argument uses no neutral-place or full-volume hypothesis.

One obtains these examples on a positive proportion of the primes in **every sufficiently large dyadic interval**. Given $n$ let $q$ be the greatest prime at most $n/(2h)$. The prime number theorem implies $n=2hq+r$ with $0\le r=o(q)$. For large $n$, independence of the coordinates gives $Y_n=Y_{2h}^{q-r}Y_{2h+1}^r=Y_{2h}^q e^{o(q)}$. Within the width-$`2hq`$ subgraph count paths having at least $k=\lfloor n/2\rfloor=hq+\lfloor r/2\rfloor$ vertices. If $k=hq$ the previous formula applies. Otherwise their number is
```math
       (C_h-C_{h+1})\, C_h^{q-\lfloor r/2\rfloor}
                       C_{h+1}^{\lfloor r/2\rfloor-1}.
```
Here $C_h>C_{h+1}$ because the nonzero monomial path has at least $h+1$ vertices, and $C_{h+1}\ge1$ includes zero. This count is $C_h^{q-o(q)}$. Each such path contributes an eigenvalue, and principal-submatrix interlacing preserves this lower bound on enlarging the graph to width $n$. There is a constant $c_\beta>0$ for the fixed choice of $h$ such that $N_n(k)\ge e^{c_\beta n}\sqrt{Y_n}$ at all these native radicals.

The dyadic prime selection and edge comparisons above work verbatim for this arbitrary fixed unit: the word count remains below $2^{(1/2-\delta)n}$ for a fixed $\delta>0$, the extension has degree $dq$, and $M(\alpha)=M(\beta)$ by the full relative degree. Chebotarev for the fixed seed field, the elementary order sieve, Brun–Titchmarsh at $q$, and the $o(2^n/n)$ exceptional comparisons give the claimed positive proportion of prime marks on each large dyad. The exponential gain contradicts the proposed upper envelope. In contrast, reductions of any fixed small unit have $N_n(k)\ll_\beta n^{3u/2}\sqrt{Y_n}$, with $u$ its number of neutral embeddings. [Fixed-source carry bound](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)
