# How two-block carries bound the upper edge of the ordinary graph

Let $A_m$ be the set of ordinary subset sums on $1,x,\ldots,x^{m-1}$ in a field, $Y_m=|A_m|$, $D_m=A_m-A_m$, and
```math
       C_m=D_m\cap x^{-m}D_m .
```
Here $x\ne0$. A carry $v\in C_m$ is exactly a possible difference of upper block endpoints between two decompositions of the same $2m$-site word, because both $v$ and $x^m v$ are in $D_m$. The sets $C_m$ increase with $m$. Indeed for $s\ge m$, $x^s v=x^{s-m}(x^m v)\in D_s$. They contain zero.

On $`A_n\setminus\{0\}`$ use the symmetric multiplication walk with directions $x,x^{-1}$, killing exits. Write $N_n(k)$ for the eigenvalue count in $[\cos(\pi/(k+1)),1]$. At every finite mark of order greater than two and $n\ge4$, with $k=\lfloor n/2\rfloor$, one has
```math
 \frac{\sqrt{Y_n}-1}{2(k+1)}
       \ \le\ N_n(k)\ \le\ 4\sqrt{Y_n}\,|C_n|^{3/2}.
```
The upper estimate also holds for infinite-order marks. For path components, every eigenvalue counted can be assigned to a different run of $k$ vertices. For a cycle every vertex starts such a run if repeated rotation is permitted, and there are at most as many eigenvalues as vertices. Put $r=k-1$. A start $t$ belongs to $A_n$, as does $x^r t$. Choose two decompositions
```math
        t=a+x^{n-r}b,\qquad x^rt=c+x^rd ,
      \qquad a,d\in A_{n-r},\quad b,c\in A_r.
```
Then $x^n b=c+x^r(d-a)\in D_n$, so $b\in C_n$ and the number of starts is at most $Y_{n-r}|C_n|$. More generally in any split $a+x^s b$ with lower and upper widths at most $n$ and lower width $s$, the difference $v$ of two upper values at the same endpoint is in $D_n$, and $x^s v\in D_s$. It follows that $x^n v\in D_n$. Fixing one decomposition bounds all multiplicities by $|C_n|$. In particular $Y_k^2\le |C_n|Y_{2k}\le |C_n|Y_n$, while $Y_{n-r}\le4Y_k$. This proves the upper estimate. The lower estimate counts the shorter prefixes starting runs and uses the exact path and cycle spectra. [All-mark lower bound](the-square-root-eigenvalue-count-on-the-ordinary-binary-endpoints.md)

## The size of the carry set at a fixed source

Let $x=\beta$ be an algebraic unit of infinite order. Put $H=\log M(\beta)$ and let $u$ be the real dimension of its neutral embeddings. At expanding places $|v|$ for $v\in C_n$ is bounded by the geometric series for $x^{-n}D_n$, and at contracting places by the geometric series for $D_n$. At neutral places it is at most $n$. These are order points in a box of product of radii $O_\beta((1+n)^u)$. The number of points is $O_\beta((1+n)^u)$, by norm separation after rescaling each place. At natural width $n=\lfloor\log_2 p\rfloor$ the whole induced graph transfers if $H<\log2$, since the norm of a nonzero difference in the one-step test is at most $\exp((n+1)H+O_\beta(\log n))$. The carry set and its cardinality transfer if $2H<\log2$, by applying the same argument to $x^n v-w$ with $v,w\in D_n$.

Consequently $N_n(\lfloor n/2\rfloor)/\sqrt{Y_n}$ is at most $O_\beta((n+1)^{3u/2})$ at every fixed source in every signature and at all its sufficiently large graph-preserving reductions. In the upper bound on the native starts the terminal block $b$ can also be counted directly in $O_\beta((1+r)^u)$: the bound on $x^r t$ gives $|t_v|\ll_\beta |\beta_v|^{n-r}$ at an expanding place, so $b=x^{-(n-r)}(t-a)$ is bounded there; at the other places use $b\in A_r$. The same idea bounds the number of decompositions into $s$ consecutive blocks of width $m$ at one endpoint by $[C_\beta(1+m)^u]^{s-1}$, stripping the last block each time. This gives
```math
              e^{mh}\le Y_m\le C_\beta(1+m)^u e^{mh},
             \qquad h=\inf_{j\ge1}\log(Y_j)/j.
```
Indeed $Y_{sm}\ge Y_m^s/[C_\beta(1+m)^u]^{s-1}$ and subadditivity gives the limit along these multiples. All entropy and graph comparisons here concern the ordinary support, including when $h<H$. [Fixed-width block packing](ordinary-binary-products-from-divisibility-in-consecutive-blocks.md)

## A weaker gain sufficient for the full gap

Fix **any** positive function $G(n)$ with $\log G(n)/\log n\to\infty$. Lehmer is equivalent to the existence of an absolute $a>0$ such that at every sufficiently large prime and mark of order above $p^{1/3}$,
```math
           Y_n\ge e^{an}
              \quad\text{or}\quad N_n(\lfloor n/2\rfloor)\ge\sqrt{Y_n}\,G(n).
```
For example one can take $G(n)=n^{\log\log\log(n+20)}$. Under Lehmer the ordinary all-prime support criterion implies the first alternative. If it fails, choose a fixed unit of $H<\min(a,(\log2)/2)$ and pass to its arbitrarily large high-order reducing primes. The word box bounds $Y_n\le\exp(nH+O_\beta(\log n))$, and the proved polynomial upper bound contradicts the second alternative. The same equivalence holds with the second alternative replaced by $|C_n|\ge G(n)$, using the carry transfer. A proof of either dichotomy at the remaining slow marks is open. [All-prime support criterion and high-order reductions](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

There is a direct finite restriction on a failure of the carry dichotomy. For $1\le m\le n/2$, put $s=\lfloor n/m\rfloor$. When stripping successive width-$`m`$ blocks the preceding width is always at most $n$, so the finite carry count gives
```math
            Y_n\ge Y_{sm}\ge Y_m^s/|C_n|^{s-1}.
```
If $Y_n<e^{an}$ and all $2^m$ words of width $m$ give distinct values, this forces $\log|C_n|\ge (\log2-3a)m$: use $n<(s+1)m\le3(s-1)m$ for $s\ge2$. Thus for $a<(\log2)/3$, marks with $|C_n|<G(n)$ cannot have a free prefix as long as $\lceil\log G(n)/(\log2-3a)\rceil$, provided this length lies between one and $n/2$. They satisfy a nonzero signed polynomial relation of degree below that bound. This eliminates all other slow marks from the carry formulation by an all-prime finite inequality.

## Run counts across the spectrum at every fixed unit

Let $b_j$ count the starts of $j$ consecutive nonzero vertices. For $2\le k\le n$ and $m=n-k+1$,
```math
 \frac{c_\beta Y_m}{1+\log(k+1)}\le N_n(k)
                \le C_\beta(1+k)^u Y_m.
```
The upper estimate is the terminal-block bound, and $b_k\ge Y_m-1\ge Y_m/2$. For the lower estimate first choose any expanding conjugate of modulus $R>1$. For integers $D,E$ with $R^D>2$ and $R^E>2/(R-1)$, the binary sums at positions $E,E+D,E+2D,\ldots$ are separated by at least $R^E$ even in the complex plane, by the reverse triangle inequality at their largest differing position. Inserting these choices in the last $l$ sites of a larger word gives disjoint translates of $A_s$ of width $s+l$. Hence $Y_{s+l}\ge c_\beta e^{\gamma l}Y_s$ uniformly in $s,l$, for some $\gamma>0$ that may be decreased to satisfy $\gamma\le H$.

For $J\le m-1$ we have $b_{k+J}\ll_\beta(1+k+J)^uY_{m-J}\ll_\beta(1+k+J)^u e^{-\gamma J}Y_m$. If $J\ge m$, a start has expanding moduli $O_\beta(|\beta_v|^{m-J})$, bounded contracting moduli, and neutral moduli at most $n$. Norm separation bounds the number of *nonzero* such points by $O_\beta((1+n)^u e^{(m-J)H})$: when the bounding volume is too small there are none. Since $n<k+J$ and $Y_m\gg_\beta e^{\gamma m}$, this gives the same upper estimate. Choose $J=\lceil C_\beta(1+u\log(k+1))\rceil$ sufficiently large to have $b_{k+J}\le Y_m/4$. Each path with at least $k$ vertices contributes at most $J$ to $b_k-b_{k+J}$ and gives a counted eigenvalue. This proves the result and removes the logarithmic loss in hyperbolic signatures ($u=0$).

## Exact arithmetic models for the remaining finite marks

Take a high-order mark at natural width $n$ and put $z=1+\log |C_n|$, $s=\log Y_n/n$. Along sequences with $z\log n=o(n)$ and $s$ less than a sufficiently small absolute constant, the mark is the reduction of an infinite-order algebraic unit $\beta$ of degree $O(z)$ with
```math
      I(\log M(\beta))\le (1+O(1/\log n))s+O(z\log n/n),
      \quad I(H)=v\mathop{\mathrm{arctanh}}(v)-H,\quad v=\sqrt{1-e^{-2H}}.
```
All signed words of width $2n$ with any fixed coefficient cap have exactly the same zero test at $x$ and $\beta$ for large $n$. The ordinary graph, the carry set, and the entire binary partition on $2n$ sites therefore lift to this one source, including when the source varies with the prime.

To see this, choose $m=\lceil 4z/\log2\rceil$. The preceding block bound excludes a free prefix of this width if $s\le(\log2)/12$ at large $n$. A signed binary collision after trimming its initial monomial gives a monic integer polynomial $F$ of degree below $m$ and constant term $\pm1$ vanishing at $x$ (change the overall sign if necessary). Choose any monic irreducible factor $P$ vanishing at the mark; it is an integral unit polynomial. It cannot be cyclotomic: a primitive cyclotomic order $l$ would be divisible by the order of the mark, and $`\varphi(l)\ge\varphi(\mathop{\mathrm{ord}}_p x)\ge\sqrt{\mathop{\mathrm{ord}}_p x/2}>m`$ eventually. Its root $\beta$ has degree $d<m$ and log measure $H\le \log M(F)\le\tfrac12\log m$ by the coefficient second moment.

Put $L=\lfloor n/(4\log n)\rfloor$. Any signed word $W$ of width $L$ has $|N W(\beta)|\le L^d e^{LH}$. Its logarithm is at most $o(n)+n/8<\log p$. Thus every modular binary equality of this width already lifts at $\beta$ and $Y_L(\beta)=Y_L(x)$. Applying the carry block bound with $s'=\lfloor n/L\rfloor$ gives
```math
             \frac{\log Y_L(\beta)}{L}
                \le \frac{n}{s'L}s+\frac{\log|C_n|}{L}.
```
The characteristic-zero binary support bound $I(H)\le L^{-1}\log Y_L(\beta)$ proves the claimed inequality. Since $I$ increases continuously from zero, take the upper bound on $s$ sufficiently small that $2H<(\log2)/2$ eventually. Now any word $V$ of width $2n$ with coefficient cap $K$ has $|N V(\beta)|\le(2Kn)^d e^{2nH}<p$ for fixed $K$. This proves exact transfer, requiring only the one short relation given by the finite carry count and the native binary support estimate. [Native binary support estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For example take $G(n)=n^{\log\log\log(n+20)}$. At every sufficiently large prime, the number of high-order marks left by $Y_n<e^{an}$ and $|C_n|<G(n)$ is $n^{o(1)}$, for a sufficiently small fixed absolute $a$. Indeed all the lifted polynomials have bounded measure and degree $D=O(\log G(n))$, giving at most $\exp(O(D/\log(2D)))$ possible polynomials and at most $D$ roots at a prime from each. For this choice of $G$ the logarithm of the resulting bound is $o(\log n)$. This leaves open whether there can be a single such sequence for arbitrarily small $a$. [Bounded-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## How far the finite dichotomy reaches uniformly

Put $f(t)=(\log\log(t+e^e)/\log(t+e^e))^3$. Dobrowolski's bound, the degree $O(z)$ above and the monotonicity of $I$ give the unconditional bound $s+O(z\log n/n)\gg f(z)$ when $z\log n=o(n)$ and $s$ is small. The elementary inequality $I(H)\ll H$ near zero and $I(H)\gg H$ there follow by its expansion at zero. For bounded degree use finiteness of the bounded-measure polynomial list. For degrees tending to infinity apply Dobrowolski and $I'(0)=1$. In particular every high-order mark at a sufficiently large prime satisfies
```math
       \frac{\log Y_n}{n}\gg
          \left(\frac{\log\log\log n}{\log\log n}\right)^3
        \quad\text{or}\quad
          |C_n|\ge G(n),\qquad G(n)=n^{\log\log\log(n+20)} .
```
[Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

If one may test several widths, let $T$ be any integer with a sufficiently large absolute lower bound and $T\le\sqrt n$. There is an absolute $c>0$ such that
```math
        \log Y_n\ge c n f(T)
          \quad\text{or}\quad
        |C_t|\ge G(t)\text{ for some }T\le t\le n .
```
Only one predetermined chain of widths is needed. Start at $t=n$. As long as $t>2T$, replace it by $j=\max(T,\lceil(\log t)^4\rceil)$. Suppose that on this chain every tested $C_t$ has size less than $G(t)$. The block inequality gives, with $s_i=(\log Y_i)/i$,
```math
             s_j\le \frac{t}{j\lfloor t/j\rfloor}s_t+
                     \frac{\log G(t)}{j}.
```
Except for a possible final step to $T$, the multiplicative factors are $1+O((\log t)^4/t)\le1+O(1/\sqrt t)$. Since the widths decrease by a factor at least two, their product is bounded absolutely. The possible final step has factor at most $3/2$ because $t>2T$. The additive costs are $O(j^{-2/3})$: use $\log t\le j^{1/4}$ and $\log G(t)=(\log t)\log\log\log(t+20)$. Their sum is $O(T^{-2/3})$ by the same geometric decrease. Hence at the final width $l\in[T,2T]$ we have $s_l\le C s_n+O(T^{-2/3})$.

For completeness $s_l\gg f(l)$ unconditionally in this range. If the prefix is free use $s_l=\log2$. Otherwise a signed relation gives a nontorsion marked unit polynomial of degree below $l$ and log measure at most $\tfrac12\log l$ as above. Every signed comparison at width $l$ lifts, since its nonzero norm has log size at most $2l\log(l+1)=o(\log p)$ uniformly for $l\le2\sqrt n$. The native binary support comparison followed by Dobrowolski gives the stated bound. As $f(l)\gg f(T)\gg T^{-2/3}$ for all sufficiently large $T$, the multiscale dichotomy follows.

In particular the exponent in the first branch can decay as slowly as prescribed if the starting scale $T(n)\to\infty$ is chosen sufficiently slowly. The lower bound before choosing $T$ is quantitative. A fixed positive rate for a scale cutoff tending to infinity remains open. For each fixed arithmetic source only finitely many of its native widths can satisfy $|C_t|\ge G(t)$.

## Measuring the degree at one width with a polynomial digit cap

For $K\ge1$ put $D_{n,K}=K(A_n-A_n)$, using the iterated additive sum, and $Z_{n,K}=D_{n,K}\cap x^{-n}D_{n,K}$. Each is defined directly in the prime field. Introduce the measured quantity
```math
                         r=\frac{\log |Z_{n,n}|}{\log n}.
```
There is an absolute $c>0$ such that at every sufficiently large prime and every mark of order above $p^{1/3}$ one has
```math
                        \frac{\log Y_n}{n}\ge c f(1+r).
```
In particular for any prescribed $R(n)\to\infty$ as slowly as desired, already at **one width** either $\log Y_n\gg n f(1+R(n))$ or $|Z_{n,n}|>n^{R(n)}$. For every fixed infinite-order unit of $2H<\log2$ one has $|Z_{n,n}|\ll_\beta n^{d+u}$, natively and at all sufficiently large degree-one reducing primes: the carry box scales by $n$ in every real dimension, and the digit norm bound still has logarithmic additive error. Thus replacing the proved rate by a fixed positive rate in this dichotomy is equivalent to the full gap.

Here are details for the finite inequality. If $r>n^{1/3}$ use the every-mark free-subset estimate of $\gg n f(n)$ positions, since $|Z_{n,n}|\le p$ gives $r\le n$ for large $n$ and $f(1+r)\ll f(n)$ in this range. Otherwise $\log|C_n|\le r\log n$ and the preceding exact inverse applies if $s=\log Y_n/n$ is below a sufficiently small absolute constant. It yields a source of degree $d\ll1+r\log n$, $2H\le(\log2)/2$, and
```math
            I(H)\le (1+O(1/\log n))s+
                         O((1+r\log n)\log n/n).
```
Since $r\le n^{1/3}$, $d\log n=o(n)$. Thus the same norm argument also transfers all zero tests at width $2n$ with coefficient cap $2n$: their nonzero norms have logs at most $2nH+d\log(4n^2)<\log p$. In particular $Z_{n,n}$ itself transfers. [Every-mark free-subset estimate and arithmetic input](../2026-12-09/distance-travelled-by-the-random-walk-on-the-original-power-generators.md#how-far-the-walk-already-travels-at-every-eligible-prime)

The short signed polynomial $F=\sum_{j=0}^e f_j T^j$ selected in the inverse already satisfies $F(\beta)=0$, $f_e=1$, and $d\le e<n$. Each cut at $1\le j\le e$ gives the carry
```math
       q_j=\sum_{i=j}^e f_i\beta^{i-j}
            =-\sum_{i=0}^{j-1}f_i\beta^{i-j}.
```
Its two displayed signed words are respectively on the positive and negative sides of the seam of width $n$. The $d$ values $q_e,q_{e-1},\ldots,q_{e-d+1}$ are a triangular integral basis of the power order: in ascending degree each has leading coefficient one. Taking linear combinations of these $d$ carries with all coefficients chosen independently from $0,\ldots,\lfloor n/d\rfloor$ keeps both digit caps at most $n$. All results are distinct and lie in $Z_{n,n}$. Hence
```math
                  (1+\lfloor n/d\rfloor)^d\le |Z_{n,n}|=n^r .
```
In particular $d\le O(1+r)$ here: the earlier $d\ll1+r\log n$ ensures $\log(n/d)\ge(1/2)\log n$ eventually. For $r=n^{o(1)}$ this sharpens to $d\le (1+o(1))r$. Applying Dobrowolski with this degree and using $I'(0)=1$ now proves $s\gg f(1+r)$; the additive error above is $O(n^{-2/3}(\log n)^2)$, negligible uniformly in this range. If $s$ was bounded below at the outset the conclusion already holds.

For fixed sufficiently small $a>0$ and any $R\to\infty$ with $R=n^{o(1)}$, there are at most $\exp(O(R/\log(2R)))$ high-order marks *at each prime* with $s<a$ and $r\le R$. Indeed the exact inverse bounds the measure by a fixed constant and, by the triangular-basis bound, the degree by $2R$ eventually. Count polynomials and their roots as above. This residual census can diverge as slowly as prescribed by the choice of $R$. It is still an upper bound that permits exceptional marks.

There are source-independent error estimates on the residual marks. For every fixed or varying unit of degree $d$ and every width $m$,
```math
                0\le\log Y_m-mh\le d\log(Cm)
```
with $C$ absolute. In a split of arbitrary lower width $a$ and upper width $m$, at each embedding of modulus at most $1+1/m$ a difference of upper blocks has modulus at most $em$ directly. At a place of modulus $R>1+1/m$, use the difference of lower words divided by $\beta^a$, giving the bound $1/(R-1)<m$. Thus all the upper-block differences from one chosen decomposition lie in an archimedean box of radius at most $em$ in each coordinate. Partition the real coordinates of the order into intervals of length $1/2$, including both components at each complex place. Distinct algebraic integers in the same resulting grid cell would have difference of norm less than one; there are at most $(Cm)^d$ possible differences. Repeating equal blocks and taking the limiting rate gives the estimate.

In a run with $k$ vertices, put $r'=k-1$ and $m=n-r'$. At places of modulus $R\le1+1/r'$ use the bound $er'$ for the endpoint $b\in A_{r'}$ in the decomposition $t=a+\beta^m b$. At the other places use the last endpoint and $a\in A_m$ to get
```math
       |b_v|\le R^{-n}|(\beta^{r'}t)_v|+R^{-m}|a_v|
                      \le 2/(R-1)<2r'.
```
The same grid gives $N_n(k)\le (Ck)^dY_m$. The elementary path lower bound $N_n(k)\ge(Y_m-1)/(k+1)$ and the preceding entropy estimate prove
```math
           \big|\log N_n(k)-(n-k+1)h\big|\le C' d\log(C'n)
                  \qquad (2\le k\le n)
```
with an absolute constant. On all the slow marks above with measured $r\le n^{1/3}$ the exact lift and degree $d\ll1+r$ therefore give
```math
      N_n(\lfloor n/2\rfloor)
           = Y_n^{\,1/2+O((1+r)(\log n)^4/n)}
```
uniformly in the primes and moving fields. Here $s\gg (\log n)^{-3}$ already suffices in the denominator, and $h\le\log 2$. Thus within this measured dimension range, a fixed improvement of the square-root exponent is impossible at sufficiently large width. To establish the disjunction with that fixed improvement one would have to prove the exponential ordinary-support branch on these marks.

At every mark a short bounded-height recurrence can also be obtained directly from $r$, independent of the ordinary growth. Write $\ell$ for the minimum degree of a nonzero integer polynomial of coefficient height at most $n$ vanishing at $x$ modulo $p$. For large $p$ there is no constant relation of this height. The digits $0,\ldots,n$ on the first $\ell$ positions give $(n+1)^\ell$ distinct values, so $\ell\le\log p/\log(n+1)$. Take $s'=\lfloor n/\ell\rfloor$ consecutive blocks of this width, using the same digits. Equal totals at each split force all differences of the upper block to belong to $Z_{n,n}$ by the earlier argument with the enlarged alphabet. Therefore
```math
                   (n+1)^{s'\ell}\le p |Z_{n,n}|^{s'-1}.
```
Since $s'\gg\log n$ and $\log p=(n+O(1))\log2$, this yields $\ell\le(1+O(1/\log n))r$ uniformly. This auxiliary recurrence may have coefficients different from those of the monic signed relation used in the exact lift.

On the slow marks with $r\le n^{1/3}$, the recovered log measure itself satisfies a single finite count formula
```math
             nH=\log\frac{|D_{n,n}|}{|Z_{n,n}|}
                        +O((1+r)\log(2+r)).
```
Indeed put $R_\rho(l)=\sum_{j<l}|\rho|^j$ for each conjugate $\rho$, over $0\le j<l$. For $H\le\log2$, $l\ge4d$ and $K\ge200d^2$, the uniform interpolation bound supplies a nonzero scalar $Q(\beta)$ and positive constants $c_\rho$ of product $\ge e^{-O(d\log(2d))}$. Every power-order point $w$ with local radii $Kc_\rho R_\rho(l)$ gives $Q(\beta)w\in D_{l,K}$. The triangle upper bound uses radii $K R_\rho(l)$ for $D_{l,K}$ itself. For the carry set divide both sets of radii by $\max(1,|\rho|^l)$: in the inner box both $w,\beta^l w$ meet the original inner bounds, and the same two output values are multiplied by the same $Q(\beta)$. Norm packing and the centered-box lower count give log cardinality with absolute error $O(d\log(2d))$ for both sets. Their box log volumes differ by exactly $lH$. At $l=K=n$ the hypotheses hold eventually since $d=O(1+r)$, and exact transfer applies. [Uniform interpolation and centered-box count](reading-mahler-measure-from-the-motion-of-two-incoming-binomial-steps.md#uniform-counts-at-one-fold-height-and-one-predetermined-step)

The same formula for $Z_{l,n}$, with $4d\le l\le n$, resolves conjugate moduli on a logarithmic scale:
```math
       \log |Z_{l,n}|-d\log n
          =\sum_\rho\min\left(\log l,
                 \log^+\frac1{|\log|\rho||}\right)+O(d\log(2d)).
```
A neutral place contributes $\log l$. For the other places put $v=|\log|\rho||$; the geometric sum in the carry radius is $\sum_{0\le j<l}e^{-vj}$, times $e^{-v}$ at an expanding place. The log of this sum differs from $\min(\log l,\log^+(1/v))$ by $O(1)$, and the extra terms at expanding places add to $-H$. At fixed $0<a<b\le1$ with $\lfloor n^a\rfloor\ge4d$, the difference of two measurements at $n^a,n^b$, divided by $(b-a)\log n$, therefore gives the number of places with $|\log|\rho||\le n^{-b}$ plus a contribution between zero and one for each place in the intervening annulus, up to $O(d\log(2d)/((b-a)\log n))$. This statement also covers varying degrees and permits a useful relative error when $r=n^{o(1)}$.

## Comparing normalized counts at two observed widths

The polynomial bound on a fixed source also gives a relative criterion with a subpolynomial gain. For $t\ge4$ put $P_t=N_t(\lfloor t/2\rfloor)/\sqrt{Y_t}$. Fix any $c>0$. It suffices that some $a>0$ give, at every sufficiently large prime and high-order mark,
```math
 Y_n\ge e^{an}\quad\text{or}\quad
        P_n\ge P_{\lfloor\sqrt n\rfloor}^2
                         \exp(c\log n/\log\log n).
```
The same criterion holds on replacing $P_t$ by $|C_t|$ at both observed widths. If the gap fails choose a fixed unit with $2H<\log2$ and $H<a$. In each sufficiently large dyadic prime interval $[2^n,2^{n+1})$ there is a high-order degree-one reducing prime: the splitting-prime density in that dyad is positive, while primes where the order can be at most $2^{(n+1)/3}$ divide a product of norms whose log is $O_\beta(2^{2(n+1)/3})$. Thus all large native widths would satisfy the second alternative. At $n_j=2^{2^j}$ the normalized logs $\log P_{n_j}/\log n_j$ would grow by at least $c/\log\log n_j$ each step. The sum diverges, contradicting their proved upper bound depending on the fixed source. The carry case is identical. Under Lehmer the first branch holds by the all-prime criterion. The proven square-root bound gives no such strict relative drift uniformly over slow marks.

## Recovering the polynomial from the prime and mark alone

Let $n=\lfloor\log_2 p\rfloor$ and $D=\lfloor\sqrt n/2\rfloor$. Assume some monic irreducible polynomial $P$ of degree $d\le D$ and $M(P)\le\sqrt2$ reduces to zero at $x$. The following deterministic algorithm, polynomial in $n$, recovers $P$ up to sign. In particular it applies on the slow marks above with $r\le n^{1/3}$ once $n$ is sufficiently large.

For $j=1,\ldots,D$ compute a reduced basis with LLL parameter $3/4$ for the lattice of coefficient vectors of polynomials $W$ of degree at most $j$ with $W(x)=0\pmod p$. A basis consists of $p$ and $T^i-(x^i\bmod p)$ for $1\le i\le j$. Stop and output the first reduced vector when its Euclidean length is at most $2^{2j}$.

Indeed any such output satisfies
```math
    \log_2|\mathop{\mathrm{Res}}(P,W)|
    \le d\big(2j+\tfrac12\log_2(j+1)\big)+j/2\lt n
```
if the resultant is nonzero, for all sufficiently large $n$ and $j,d\le D$. The product over conjugates uses $`\|W\|_1\le\sqrt{j+1}\|W\|_2`$. The common root modulo $p$ forces the resultant to vanish, so no $j<d$ gives an output. At $j=d$ the shortest lattice vector has length at most $`\|P\|_1\le2^d M(P)`$. The LLL guarantee therefore bounds the first vector by $2^{d/2}2^d M(P)\le2^{2d}$. The output is an integer multiple of $P$, because $P$ is monic and the degrees agree. A basis vector is primitive in its own lattice, and $P$ belongs to that lattice, so the multiple is $\pm1$. All input entries have $O(n)$ bits. On arbitrary marks the algorithm returns either one candidate or none. Any verification of its exact Mahler measure is separate from this recovery guarantee. [LLL approximation and complexity](https://cseweb.ucsd.edu/classes/wi24/cse206A-a/LecLLL.pdf)

For example at $p=2^{61}-1$ and $x=p-133391536975810261$, exact lattice reduction gives first reduced vectors $(105711585,-199546226)$ and $(384404,-1099751,-538211)$ at degrees one and two. The degree-three first vector is $(-1,-1,0,1)$, recovering $T^3-T-1$.
