# The square-root eigenvalue count on the ordinary binary endpoints

For $y\ne0$ let $A_n$ be the set of distinct ordinary subset sums of $1,y,\ldots,y^{n-1}$, with $`A_0=\{0\}`$. On the nonzero endpoints use multiplication by $y$ and its inverse with weight $1/2$ each, killing exits. Write $Y_n=|A_n|$ and $N_n(k)$ for the number of eigenvalues in $[\cos(\pi/(k+1)),1]$, counted with multiplicity.

For every prime, every mark of order greater than two, and $n\ge4$, the finite path-count inequality gives
```math
       N_n(\lfloor n/2\rfloor)\ge
              \frac{\sqrt{Y_n}-1}{2(\lfloor n/2\rfloor+1)} .
```
Indeed $Y_n\le Y_{n-k+1}^2$ for $k=\lfloor n/2\rfloor$, and each of the $Y_{n-k+1}-1$ nonzero shorter endpoints starts a run of $k$ vertices. The spectral inequality counts these starts with the stated loss, including for complete cycles. [Finite binary path estimate](mahler-measure-from-one-step-on-the-thickened-binary-subset-sums.md#a-finite-spectral-bound-on-the-original-binary-set)

An improvement of the exponent by any fixed positive amount at the remaining slow marks would suffice for Lehmer. More precisely, the conjecture is equivalent to the existence of $a,\eta>0$ such that, at all sufficiently large primes with $n=\lfloor\log_2p\rfloor$ and every $x$ of order greater than $p^{1/3}$,
```math
        Y_n\ge e^{an}\qquad\text{or}\qquad
        N_n(\lfloor n/2\rfloor)\ge Y_n^{1/2+\eta}.
```
Under the conjecture use the ordinary support criterion. Otherwise one can choose a fixed nontorsion unit $\beta$ with $0<H=\log M(\beta)<\min(a,\log 2)$ arbitrarily small. Write $h=\inf_m m^{-1}\log Y_m(\beta)$. Along any such sequence with $H\to0$ one has $h/H\to1$, by the independent support comparison $`h\ge v\mathop{\mathrm{arctanh}}(v)-H`$, $v=\sqrt{1-e^{-2H}}$, and $h\le H$. Choose the source so that $H/2<(1/2+\eta)h$. There are arbitrarily large high-order degree-one reducing primes, and the whole one-step graph transfers since $H<\log2$. Each counted eigenvalue can be charged to a different start of a run of $k$ vertices; packing the box of simultaneous endpoints gives $N_n(k)\ll_\beta(1+n)^u e^{(n-k+1)H}$ for $k\le n$, with $u$ neutral real dimensions. Meanwhile $Y_n\ge e^{nh}$ and $Y_n\le e^{nH+O_\beta(\log n)}$. The two claimed alternatives both fail eventually for this source. [Support comparison](../2026-12-09/a-two-dilate-expansion-test-on-the-original-prime-cycle.md#what-a-sequence-of-small-units-forces-at-actual-primes) · [Criterion and high-order primes](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

## All spectral intervals at a positive expanding conjugate

Suppose a fixed algebraic unit has a positive real conjugate $\beta>1$. Use that embedding throughout this proof. Then, for every $2\le k\le n$,
```math
                         N_n(k)\asymp_\beta Y_{n-k+1}.
```
No assumption on the support entropy is required. For an upper bound, take a start $t$ of $k$ consecutive vertices. Positivity and the bound on the last vertex give
```math
     1\le t\le \beta^{1-k}\frac{\beta^n-1}{\beta-1}.
```
Every occupied site in a word for $t$ has value at most $t$. Thus $t\in A_{n-k+1+C}$ with $C$ a fixed nonnegative integer depending on $\beta$. By submultiplicativity $Y_{n-k+1+C}\le 2^C Y_{n-k+1}$. For $k>n+C'$ there are no starts, by the same inequality with $t\ge1$. The number of counted eigenvalues is at most the number of starts, by the path spectrum.

Here is how to remove the earlier factor $k+1$ in the lower estimate. Choose integers $D,E$ so that $\beta^D>2$ and $\beta^E>1/(\beta-1)$. Subset sums with sites $E,E+D,E+2D,\ldots$ are separated by at least $\beta^E$: the greatest differing power dominates the sum of all earlier ones by at least this amount. Translating the entire width-$`m`$ word by $\beta^m$ times these choices inside $j$ additional sites gives disjoint copies. In particular $Y_{m+j}\ge c_\beta e^{a_\beta j}Y_m$ at all $m,j\ge0$, for constants $a_\beta,c_\beta>0$.

Let $b_k$ count the starts of $k$ consecutive vertices. We have $b_k\ge Y_{n-k+1}-1\ge Y_{n-k+1}/2$. Choose a fixed positive integer $J>C+C'+2$ sufficiently large. If $k+J\le n+C'$ and $m'=n-k-J+1+C\ge0$, then $b_{k+J}\le Y_{m'}\le c_\beta^{-1}e^{-a_\beta(J-C)}Y_{n-k+1}\le Y_{n-k+1}/4$. Increase $C$ first if necessary so that $m'\ge0$ whenever $k+J\le n+C'$. The same bound holds trivially if $k+J>n+C'$. On each path of at least $k$ vertices the difference between its contributions to $b_k$ and $b_{k+J}$ is at most $J$; shorter paths contribute zero. There are therefore at least $(b_k-b_{k+J})/J\gg_\beta Y_{n-k+1}$ paths contributing their first eigenvalue. This proves the estimate. It transfers simultaneously for every $k$ at every sufficiently large degree-one prime reduction when $H<\log2$.

## The longest path at a real reciprocal pair

If the source has two distinct positive real conjugates $b>c>0$, each ordinary nonzero word $t$ satisfies
```math
              1\le t(b)/t(c)\le(b/c)^{n-1} .
```
The ratio is a weighted average of $(b/c)^i$ over its occupied sites, with strictly positive weights $c^i$. A shift by $s$ powers multiplies this ratio by $(b/c)^s$. Thus every run has at most $n$ vertices. A run of $n$ vertices must start at ratio one, which forces its word to use site zero alone. There is exactly one such path, $1,y,\ldots,y^{n-1}$. The largest eigenvalue is exactly $\cos(\pi/(n+1))$ and has multiplicity one. In particular this holds at every Salem number below $2$ and every sufficiently large degree-one reduction thereof.

More generally, for a fixed positive expanding conjugate and a fixed integer $L$, the starts of $n-L$ successive vertices stabilize as $n\to\infty$. With $\Sigma(b)$ denoting all nonzero finite ordinary binary sums of nonnegative powers of $b$, the eventual set of starts is exactly
```math
                    \Sigma(\beta)\cap\beta^L\Sigma(\beta^{-1}).
```
The first and last vertices give the two inclusions for every $n$, by reversing the last word. The candidate intersection is finite since its positive elements are bounded above by $\beta^L/(1-\beta^{-1})$ and any positive-power word for such a value has bounded largest site. Fix finite representations of a candidate $t$ at both ends. Shifting its first word supplies all $\beta^s t$ from $s=0$ through $n-O_t(1)$; shifting the reciprocal word for $t/\beta^L$ supplies the remaining vertices from $O_t(1)$ to $n-1-L$. These ranges meet at large $n$. Finiteness makes this argument uniform over the candidates.

At a positive reciprocal pair $b>1,c=1/b$ the next path size is also exact. For $n\ge3$ the only starts of $n-1$ successive vertices are $1,b,1+b$, with the embedding used to name the elements. Indeed the starting ratio is at most $b^2$. If the ratio equals $b^2$, the final ratio attains its maximum, so the final vertex is the single highest monomial and the start is $b$. If the ratio is strictly below $b^2$, the digits satisfy $\sum_i a_i(b^i-b^{2-i})<0$. Only site zero contributes negatively, site one contributes zero, and each occupied site $i\ge2$ contributes at least the entire absolute value of the possible term at site zero. Thus a word with strict inequality uses only sites zero and one. All three listed starting values work by shifting the word. The unique $n$-vertex path accounts for two of these starts. There is exactly one path with $n-1$ vertices. The two largest eigenvalues are therefore simple and equal to $\cos(\pi/(n+1))$ and $\cos(\pi/n)$.

For example take $p=2^{89}-1$ and $x=73305401628558440997814828$, a reduction of Lehmer's degree-ten Salem number. At natural width $88$ the two simple eigenvalues are $\cos(\pi/89)$ and $\cos(\pi/88)$. The mark has order $(p-1)/2$. For this specific prime every possible additional one-step edge would give a nonzero signed word difference of degree at most $88$ whose absolute norm is at most $89^{10}(1177/1000)^{88}<p$, using the Salem root bound. Thus edge transfer already holds at this width. [Exact prime and norm checks](verify_one_step_subset_sum_spectrum.py)
