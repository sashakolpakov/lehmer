# When a random short power walk first admits an algebraic shortcut

At a fixed algebraic unit $\alpha$ of Mahler measure $1<M(\alpha)<2$, take every sufficiently large prime $p$ with a reduction $y$ of $\alpha$. Give $C_p$ the generators $\pm y^i$ for $0\le i<n=\lfloor\log_2p\rfloor$. Take $t$ independent uniform signed generators, allowing repetition and no holding. Write $D_t$ for the shortest generator distance to their endpoint and $F_t=\sum_i|N_i^+-N_i^-|$ for the distance after cancelling opposite copies of each label.

* At every fixed such unit, $D_t/t\longrightarrow1$ in probability whenever $t\to\infty$ and $t=o(n)$. At each fixed accuracy the failure probability decreases exponentially in $t$.
* For a fixed reciprocal unit in this range, with probability tending to one $D_t=F_t$ for all steps along a sampled path up to any deterministic $t=o(n^{2/3})$. At $t\sim c\sqrt n$ this gives $`t-D_t\Rightarrow2\,\mathrm{Pois}(c^2/4)`$.
* For the real degree-ten Lehmer number, at $t\sim c n^{2/3}$ the first algebraic shortening satisfies
```math
                       F_t-D_t\ \Longrightarrow\ \mathrm{Pois}(15c^3).
```

These limits are uniform over reducing roots and require no order cutoff at a fixed source. The estimates specify why near-geodesic travel at short times can persist at sources of small Mahler measure. The constants in the sparse-time estimate can depend on the expanding conjugate. The uniform speed at the original linear time remains open. [Original-time criterion](distance-travelled-by-the-random-walk-on-the-original-power-generators.md)

## Near-geodesic distance throughout sublinear time

Write $d=\deg\alpha$, $H=\ln M(\alpha)$, and choose a conjugate of modulus $R>1$. For comparisons involving at most $2t$ signed terms at these sites, the native and modular equalities coincide whenever $(n-1)H+d\ln(2t)<\ln p$. Indeed a nonzero integral reading has norm at most $(2t)^d M(\alpha)^{n-1}$, and reduction to zero implies divisibility of that norm by $p$. At the stated fixed unit this holds through $t=n$ for sufficiently large reducing primes.

Choose an integer $G\ge1$ with $2 R^{-G}/(R-1)<1-R^{-1}$. In disjoint intervals of $L$ sites with $G$ unused sites between them, place exactly one signed term in each of any prescribed set of intervals. All these choices have distinct sums. At the conjugate of modulus $R$, the difference in the last differing interval has absolute value at least $(1-R^{-1})R^i$, where $i$ is the larger differing exponent there. The total possible contribution of earlier intervals is at most $2R^{i-G}/(R-1)$.

Put $a=n/t\to\infty$ and take $L=\lfloor a/\ln a\rfloor$. Expose the interval labels of the sampled steps. Keep intervals containing exactly one sampled step in their $L$ usable sites. Expose the signed positions of all other steps, including guards and the final incomplete interval. If $b$ singleton intervals remain, their choices give a conditionally uniform law on $(2L)^b$ distinct endpoints. The expected fraction of steps lost is at most
```math
             \frac{G}{G+L}+\frac{L+G}{n}+\frac{(t-1)L}{n}=o(1).
```
This follows by inspecting any one sampled step and using the union bound for another step in its interval. Changing one interval label changes $b$ by at most two. Thus $b\ge(1-\epsilon/4)t$ except with probability at most $\exp(-c_\epsilon t)$ for large $n$.

A ball of radius $s=\lfloor(1-\epsilon)t\rfloor$ has at most $\binom{2n+s}{s}$ points by the multiplicities of its signed generators. Its log size is at most $(1-\epsilon)t(\ln a+O_\epsilon(1))$, while $\ln(2L)=\ln a-o(\ln a)$. Conditional on the stated lower bound for $b$, the chance to lie in the ball is at most $\exp(-\epsilon t\ln a/4)$. This proves the first assertion. For a moving source the same proof works whenever the norm inequality holds and $G=o(n/t)$. In that case replace $\ln a$ in the choice of $L$ by $`\min\{\ln a,\sqrt{a/G}\}`$.

## Excluding larger shortcuts

Over a reciprocal nontorsion unit the signed powers, indexed by all integers, admit no nontrivial relation of at most four signed terms, even with repetitions. To see the three-term case put $u+v=w$. Reciprocal conjugation gives $u^{-1}+v^{-1}=w^{-1}$ for signed powers. It follows that $(u/v)^2+u/v+1=0$, impossible for their ratio. From $u+v=w+z\ne0$ and the reciprocal identity one obtains $uv=wz$ and hence the same unordered pair on both sides. A zero pair sum is an opposite cancellation.

Now freely cancel the sampled word and take a shortest modular representation. Partition the resulting signed equality into inclusion-minimal nonempty zero subsums with the indicated signs. If $D_t<F_t$, some component uses $r$ surviving original labels and fewer than $r$ replacement terms. Moreover any component with more replacement terms than original terms would improve the shortest representation by reversing that component, so none occurs. For a component giving a saving, both sides together have less than $2r$ terms. It cannot be a formal polynomial identity after cancellation, as the original labels have no opposite copies left and the same signed multiplicities cannot be expressed with fewer symbols.

Such a component has exponent span at most $2r(d/H)\ln(2r)$. For consecutive distinct occupied exponents $a<b$ split the relation as $U+T^b V$ after shifting the minimum to zero, with $\deg U=a$. The suffix $V(\alpha)$ is a nonzero algebraic integer by minimality. At an expanding conjugate $z$ it has modulus at most $2r|z|^{a-b}$, and at every other conjugate it has modulus at most $2r$. Its integer norm implies $b-a\le(d/H)\ln(2r)$. Summing over the gaps gives the assertion. [Related gap estimate for consecutive blocks](how-much-spacing-separates-actual-consecutive-binary-blocks.md)

For each $r$, the chance that an interval of that span contains $r$ original sampled steps, counted with multiplicity, is at most
```math
           n\left[\frac{C(1+d/H)t\ln(2r)}{n}\right]^r .
```
Indeed there are at most $n$ left endpoints, and for each the binomial estimate on choosing $r$ of the $t$ steps applies. A saving needs $r\ge3$ by reciprocity. For $t=o(n^{2/3})$ the $r=3$ estimate tends to zero. For $4\le r\le t$, sum the geometric majorant with $\ln(2t)$ replacing $\ln(2r)$. Even at $t=O(n^{2/3})$ its total is $O_\alpha(n^{-1/3}\ln^4(2n))$. These estimates hold for all shorter prefixes of the same path by using the full set of $t$ sampled indices in the test.

At $t\sim c\sqrt n$, opposite pairs have mean $\binom t2/(2n)\to c^2/4$. Their count converges to Poisson with this mean. In the factorial moments, disjoint pairs of time indices give the corresponding powers of the mean. A connected cluster of $v\ge3$ time indices with their labels equal contributes $O(t^v/n^{v-1})=o(1)$ for fixed $v$. In particular three equal labels at one site occur with probability tending to zero. Each opposite pair saves exactly two steps.

## The first algebraic correction at Lehmer's number

Write $\lambda$ for the Salem root of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At $t\sim c n^{2/3}$ only saving components with three original terms survive the interval test. Such a component must have precisely two replacement terms, since shorter ones have total arity at most four. Normalize a five-term relation by translating its least exponent to zero and choosing a positive coefficient there. Even with repeated exponents the remaining exponents lie between zero and $210$. Indeed, order its five occurrences with repetitions as $e_1=0\le\cdots\le e_5$. At the four cuts, the nonzero signed suffix divided by $\lambda^{e_{j+1}}$ has absolute value at least $(5-j)^{-9}$ by taking its norm at the nine other conjugates of modulus at most one. The prefix gives $\lambda^{e_{j+1}-e_j}\le j(5-j)^9$. Multiplication gives $\lambda^{e_5}\le24^{10}$, and $\lambda>7/6$ gives $e_5<210$. [The six normalized relations for distinct exponents and the rational bound on the root](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

The same six shapes account for repetitions as well. Here is the exact check with non-strictly increasing exponents. It also counts all possible signed three-term input patterns up to translation.

```python
from collections import defaultdict
from itertools import combinations

low = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
powers = [(1,) + (0,) * 9]
for _ in range(210):
    v = powers[-1]
    powers.append(tuple(a - v[-1] * b for a, b in zip((0,) + v[:-1], low)))

pairs = defaultdict(list)
for i in range(211):
    for j in range(i, 211):
        for a in (-1, 1):
            for b in (-1, 1):
                if i == j and a != b:
                    continue
                val = tuple(a*x + b*y for x, y in zip(powers[i], powers[j]))
                pairs[val].append(((i, a), (j, b)))

shapes = set()
for val, first in pairs.items():
    complement = tuple(-x-y for x, y in zip(powers[0], val))
    for u in first:
        for v in pairs.get(complement, ()):
            row = tuple(sorted(((0, 1),) + u + v))
            if all(i != j or a == b for (i, a), (j, b) in zip(row, row[1:])):
                shapes.add(row)

assert len(shapes) == 6
assert all(len({i for i, _ in row}) == 5 for row in shapes)
patterns = {tuple((i - triple[0][0], sign*a) for i, a in triple)
            for row in shapes for triple in combinations(row, 3)
            for sign in (-1, 1)}
assert len(patterns) == 120
```

For each pattern count its translates occurring among the original signed steps. The chance of any given occurrence is $(1+o(1))(t/(2n))^3$ because its three signed labels are distinct and $t/n\to0$. The joint counts converge to independent Poisson variables, each of mean $(c/2)^3$. For the mixed factorial moments there are $(1+o(1))n^j$ choices of $j$ pairwise well-separated translates for each fixed sequence of patterns. Their joint probability is $(1+o(1))(t/(2n))^{3j}$ by allocating the distinct labels to different draws. In a cluster of two or more distinct overlapping or nearby translates at least four distinct signed labels are prescribed, with $O(n)$ placements and bounded relative offsets. Such clusters contribute $O(n(t/n)^4)=o(1)$ times bounded factors from the other clusters. A fourth draw occupying any site of an occurring triple has this same negligible cost, including an opposite copy or a repeated sign. An occurrence within a bounded distance of a boundary has probability $O((t/n)^3)$ in total, so its two replacement sites are available with probability tending to one.

With probability tending to one all detected triples survive free cancellation, are disjoint and each saves one step. Applying the replacements gives at least that saving, while the component decomposition shows that no other saving remains. Summing the 120 limiting intensities gives $15c^3$. The limit concerns the difference from the freely cancelled word, since at this scale ordinary opposite cancellations are already numerous. With holding probability one half, each specified signed label has probability $1/(4n)$ on a given draw. At $t\sim c n^{2/3}$ total clock steps this changes the limiting parameter to $15c^3/8$. On the birthday scale the corresponding opposite-pair parameter is $c^2/16$, with distance measured against the actual number of nonholding steps.

## A three-step shortcut certifies a fixed exponent in the original group

There are absolute constants $H_0,\delta>0$ with the following consequences. Every nontorsion algebraic unit $\alpha$ with $\ln M(\alpha)<H_0$ has no nonzero vanishing Laurent polynomial of coefficient one-norm at most five. Coefficients may repeat a generator with either sign. At every sufficiently large prime and every multiplier of order at least $(\log_2 p)^2$, a nonformal zero of this cost on the original $n$ sites implies $K_n(y)\ge p^\delta$ for ordinary binary digits. In particular a three-step word whose freely cancelled length is three, but whose graph distance is smaller, is sufficient.

For the algebraic assertion, reduce $H_0$ below Smyth's bound so that any candidate is reciprocal. Cancel formal opposite occurrences, delete an initial monomial, and divide coefficients by their gcd. Five distinct sites have unit coefficients, so the five-term factor gap applies. Four distinct sites have unit coefficients or magnitudes $2,1,1,1$. The latter four-term polynomial cannot be reciprocal up to sign because its four nonzero coefficients would have to come in equal-magnitude pairs. The bounded-coefficient quadrinomial theorem says its exponent width after division by the gcd $\ell$ of the exponents is bounded absolutely. Thus $\beta=\alpha^\ell$ has bounded degree. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Signed five-term factor gap](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Quadrinomial theorem with bounded coefficients](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-bound-in-the-coefficient-height-for-reciprocal-factors-of-quadrinomials.md)

For three sites put $A+Bu+Cv=0$ with $u=\alpha^m$ and $m>0$. Reciprocal conjugation gives $A+B/u+C/v=0$. Multiplication of $A+Bu=-Cv$ by its reciprocal conjugate shows $u+u^{-1}=(C^2-A^2-B^2)/(AB)$. Hence $\beta=u$ has degree at most two. Two sites would give a rational power of a unit and force torsion. To handle all the bounded-degree powers above, let $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$ and $\gamma=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}(\alpha)$. Since $\gamma^\ell=\beta^e$ for $\beta=\alpha^\ell$, this is a nontorsion algebraic unit of bounded degree. Multiplying absolute values in the fibers of the embeddings gives $M(\gamma)\le M(\alpha)$. The positive bounded-degree minimum finishes the exclusion.

For the finite-field implication suppose $\ln K_n(y)<\delta\ln p$. At width $n+1$ the dissociated rank is at most $1+\ln K_n(y)/\ln2$. The finite-rank source theorem gives a marked nontorsion unit of degree $d\ll1+\delta n$ and log measure $H\ll\delta+1/n$. For small absolute $\delta$ both $H<H_0$ and $d\ln5+(n-1)H<\ln p$ hold at every sufficiently large prime. The norm test lifts any putative original relation to this unit, contradicting the exclusion. [Rank source estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

At each fixed unit with $H<H_0$, profitable components therefore require at least four surviving original terms. Applying the gap test above separately to $r=4$ and to $r\ge5$ gives $F_t=D_t$ along the entire path up to any $t=o(n^{3/4})$, with probability tending to one. For moving units the same holds if the norm test is valid and $(1+d/H)t=o(n^{3/4})$. Thus the algebraic shortening visible at the degree-ten Lehmer number at time $n^{2/3}$ is also a diagnostic separating it from putative units with measure arbitrarily close to one.

## The entire speed curve at irreducible radicals

For a fixed nontorsion unit of measure less than two, define
```math
            v_\alpha(\tau)=\lim_{n\to\infty}\frac{\mathbb E D_{\lfloor\tau n\rfloor}}{n},
                    \qquad \tau\ge0 .
```
This limit exists both natively and on the reducing primes above. It is a $1$-Lipschitz function of $\tau$, and $D_{\lfloor\tau n\rfloor}/n$ converges to it in probability at each fixed $\tau$. Moreover $v_\alpha(\tau)/\tau\to1$ as $\tau$ decreases to zero. To see existence, put independent Poisson numbers of signed steps with mean $\tau$ at the $n$ sites and let $a_n(\tau)$ be the expected native distance. Two adjacent ranges can use their separate shortest representations. Multiplication by a fixed power of the unit preserves the intrinsic metric of each translated list. Hence $a_{n+m}(\tau)\le a_n(\tau)+a_m(\tau)$. The subadditive limit exists. Coupling the total number of jumps to the deterministic time costs at most $1+\sqrt{\tau n}$ in expected distance. Bounded differences gives concentration about that mean. Varying the time by one changes the distance by at most one, giving the Lipschitz bound. If the sparse-time limit failed for $v_\alpha$, take a violating sequence $\tau_j\to0$ and, by existence at fixed $\tau_j$, choose widths tending to infinity fast enough to contradict the first assertion of this note.

Let $\alpha^m=\beta$ with $[\mathbb Q(\alpha):\mathbb Q(\beta)]=m$. Powers in different residue classes modulo $m$ lie in the independent summands $\alpha^j\mathbb Q(\beta)$. Native distance is exactly the sum of the native distances in the lanes, at the corresponding lane widths $n_j$. The Poissonized expected distance is therefore $\sum_{j=0}^{m-1}a_{n_j}^{\beta}(\tau)$. In particular
```math
                         v_\alpha(\tau)=v_\beta(\tau) .
```
The normalized expectation tends to this common value even for varying $m$ when the minimum lane width tends to infinity. The concentration and the deterministic-time de-Poissonization error remain uniform. At a prime where the norm test above holds, the original finite graph has exactly the same fixed-time distance distribution. For the full-degree radical of a fixed source one has $d_\alpha=m d_\beta$ and $M(\alpha)=M(\beta)$, so this includes all $m=o(n/\ln n)$ and all sufficiently large reducing primes. [Wider prime-transfer estimates for growing radicals](escape-speed-and-binary-growth-at-growing-roots-of-one-unit.md)

For full-degree radicals of the Lehmer root the same Poisson parameter $15c^3$ holds even with varying $m=o(n)$ whenever the prime norm test applies. A minimal nonformal zero must lie in one lane. In the interval estimate sum over possible starting sites in all lanes, of which there are at most $n$, and measure the span in lane coordinates with $d_\beta/H_\beta$ throughout. Each of the 120 patterns has $n-O(m)$ valid translates with all replacement terms inside their lane. Distinct overlapping translates in the same lane still have bounded relative offsets in lane coordinates and a fourth prescribed symbol. The same factorial moments follow. This family has unbounded algebraic degree, while its Mahler measure, its speed curve, and its first algebraic shortening law stay fixed.
