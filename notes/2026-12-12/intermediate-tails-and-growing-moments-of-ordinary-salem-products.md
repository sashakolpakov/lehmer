# Intermediate tails and growing moments of ordinary Salem products

Fix a Salem number $1<\lambda<\sqrt2$, put $H=\log\lambda$, and let $A_n$ be the ordinary width-$`n`$ binary endpoints, with $Y=|A_n|$. For fixed $k\ge2$, let $r_k(z)$ count ordered $k$-factor representations of $z\ne0$ and let $T_n(L)$ count the products with $r_k(z)\ge e^L$. Fix $\epsilon>0$. If $L/\log n\to\infty$ and $\limsup L\log n/n<kH\log k$, then
```math
 \log\frac{Y^k}{T_n(L)}
     =(1+o(1))\frac{L}{\log k}\log\left(\frac L{\log n}\right).
```
In particular, if $k=2$ and $L=n^{\gamma+o(1)}$ for fixed $1/2<\gamma<1$, the log deficit in the number of targets is asymptotic to $L\log L/\log2$. Every counted target has at least $\exp(L-O(\sqrt n))$ distinct formal integer polynomial products with that value, for **any** choice of a single representative binary word per endpoint. This last assertion follows from the uniform bound on multiplicities of a single formal product. [Bound for formal binary factorizations](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)

For integer $q\to\infty$ with $M=k^q\le n/(\log n)^{1+\epsilon}$ there is also a sharp growth estimate,
```math
 \log\left(\frac{\sum_{z\ne0}r_k(z)^q}{Y^k}\right)
                       =(1+o(1))M\log(n/(M\log M)).
```
The transition for the ratio of successive moments occurs when $k^q\log n/n$ is of constant order. Its entire limiting profile, given below, involves the exponential integral and is uniform over the moment order at fixed source. All statements hold at every sufficiently large degree-one prime reduction of this fixed source with $n=\lfloor\log_2p\rfloor$ when $kH<\log2$. Product comparisons there transfer for order $k$, independently of $q$. All limits take the source fixed. [Native product transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#more-than-two-factors) · [Fixed moments and the native window](fixed-moments-of-the-number-of-ordinary-salem-factorizations.md)

## An upper bound uniform in the moment

Use $K=\mathbb Q(\lambda)$, $d=[K:\mathbb Q]$ and $X=\lambda^{n-1}n^{d-2}\asymp_\lambda Y$ from the binary window. An array of $q$ rows of $k$ ordinary factors with common product gives $M=k^q$ integral cell ideals by aligning prime exponents across the rows as in the fixed moment proof. Its vector of nonnegative floored log norms has sum at most $k\log(CX)$. The number of these vectors is at most $\binom{\lfloor k\log(CX)\rfloor+M}{M}$. For each one, the number of cell assignments is $\le C_K^M(CX)^k$ by the ideal count in each dyadic interval. For each factor ideal the actual number of eligible generators is $O_K((1+n)^{O_K(1)})$. Thus with constants depending only on $K,k$,
```math
 \log\frac{\sum_zr_k(z)^q}{Y^k}
          \le M\log(n/M)+O(M+q\log n)
```
when $M\le n$. In the growing-moment range the error is $o(M\log(n/M))$. For the tail take $q=\lfloor\log_k(L/\log n)\rfloor$. The upper bound on the log moment excess is $O(L)$, since $M\le L/\log n$ and $q\log n=O(L)$. Each counted target contributes at least $e^{qL}$. This proves the lower bound on $\log(Y^k/T_n(L))$.

## Many different choices of the small prime factors

Let $m$ be a multiple of $k$ with $m\log k=L+C\log n+O_k(1)$ for a sufficiently large fixed $C$. The lag $O(\log n)$ pays for the log boxes used below. Take $m$ distinct degree-one prime ideals in the narrow identity class, with norms in
```math
                         [m^2,\,\exp(nH/(4m))].
```
Exclude the divisors of $D=[O_K:\mathbb Z[\lambda]]$. Write their norms as $Q_i$. Choose totally positive generators whose moduli at the neutral places are at most one and whose two real logarithms are $\tfrac12\log Q_i+O_K(1)$. One obtains these bounds by aiming at fixed negative neutral logarithms, sharing the remaining prescribed norm equally at the two real places and using the unit lattice.

Partition the $m$ primes into $k$ labeled groups each of size $m/k$. There are $k^m/\exp(O_k(\log m))$ choices. Write $b_j$ for the product of the selected generators in group $j$. Put their two real logs in unit intervals, simultaneously in all $k$ groups. All logs are $O_K(n)$, so some prescribed boxes retain $>e^L$ ordered partitions. If $h_{j,+},h_{j,-}$ are the lower edges of these boxes, each pair sum is at most $nH/4+O_K(m)$, and
```math
        \sum_{j=1}^k(h_{j,+}+h_{j,-})\le\sum_{i=1}^m\log Q_i+O_K(m).
```
The first inequality follows even if all the small primes are put into one group.

For each group multiply every retained $b_j$ by the same $D$ times a totally positive generator of a new degree-one prime ideal. Choose its norm $P_j$ in $[Z_j,2Z_j]$, where
```math
       \log Z_j=(n-1)H-h_{j,+}-h_{j,-}-C_0
```
and $C_0$ is a sufficiently large fixed constant for the field. The unit-placement construction chooses the multiplier's expanding log near $(n-1)H-h_{j,+}-C_1$, its contracting log near $-h_{j,-}-C_1$ and its neutral logs near $-C_1$. Taking $C_0=d C_1+d\log D$ and adding $\log(P_j/Z_j)$ at the expanding place makes the weighted sum exactly $d\log D+\log P_j$. The log error from unit balancing is bounded independently of $n$. Choose $C_1$ larger than this error plus three. All resulting factors lie in the native binary window with both normalized real values in a fixed compact subinterval of $(0,1)$ and bounded neutral moduli. [Native window and prime scalars](how-many-ordinary-salem-products-have-many-factorizations.md#building-independent-families-of-binary-factors)

The large prime norms exceed $e^{nH/2}$ for large $n$. The narrow-class prime theorem supplies $\gg_K Z_j/\log Z_j$ choices for each of the $k$ scalar primes. Their product with the fixed seed gives a target with at least $e^L$ ordered factorizations. Ideal factorization recovers the small seed primes exactly and the multiset of large scalar primes after removing $(D)^k$. There are at most $k!$ orderings of the latter. Hence the contribution of all seeds is at least
```math
       Y^k e^{-O_{K,k}(m+\log n)}
              \sum_{\{\mathfrak p_1,\ldots,\mathfrak p_m\}}
                                \prod_i(N\mathfrak p_i)^{-1}.
```
First take $L\le\sqrt n$. By partial summation in the prime ideal theorem for this fixed narrow class, the sum $S$ of inverse norms in the seed interval is $\gg_K\log n$. Indeed the upper endpoint contributes a constant multiple of $\log(nH/(4m))\ge (1/2+o(1))\log n$ and the lower endpoint costs $O_K(\log\log m)$. Higher residue degrees cost only a bounded reciprocal sum. The weighted sum over distinct seeds is at least $(S-m/m^2)^m/m!$, by sampling in order and excluding the previously used terms. This proves
```math
 \log(Y^k/T_n(L))\le m\log(m/\log n)+O_{K,k,\epsilon}(m+\log n),
```
which gives the asserted asymptotic. [Landau's theorem for strict ideal classes](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

For $L>\sqrt n$ one deterministic seed suffices. Choose the first $m$ admissible primes in the narrow class, of norms $O_K(m\log(2m))$. Each group of $m/k$ then spends at most $(m/k)(\log m+O_K(\log\log m))<(1-\eta)nH$ in its real logs eventually, for some fixed $\eta>0$ by the hypothesis on $L$. The scalar norms are now at least $\exp(\eta nH/2)$ and still exceed every seed norm. Using this seed in the construction gives log deficit at most $m\log m+O_K(m\log\log m+\log n)$. Here $\log m\sim\log(L/\log n)$, giving the remaining range.

## An Euler product near the change in moment growth

Write $E_q=\sum_zr_k(z)^q$. Put $f(e)=\binom{e+k-1}{k-1}$, so $f(1)=k$, $f(e)\le k^e$ and $f(e)\le(e+1)^{k-1}$. In the upper count one may first choose the common product ideal of norm $\le(CX)^k$. A prime of exponent $e$ in it has $f(e)^q$ choices across the rows. The endpoint generator choices cost $\exp(O_K(kq\log n))$. Hence for $1<\sigma\le2$,
```math
 E_q\le e^{O_{K,k}(q\log n)}(CX)^{k\sigma}
            \prod_{\mathfrak p}\sum_{e\ge0}
                   \frac{f(e)^q}{(N\mathfrak p)^{\sigma e}}.
```
Put $V=M^{1/\sigma}$. The contribution to the log Euler product from primes of norm $Q\le2V$ is $O_{K,k}(V)$ as $q\to\infty$. Up to $\sqrt V$, each local log is $O_k(q\log(q+2))$ by maximizing $(e+1)^{q(k-1)}2^{-e/2}$ and summing the residual geometric series. For $\sqrt V<Q\le2V$, split off $Q^{-\sigma e/2}$ and use $Q^{\sigma/2}\ge k^{q/4}$ to bound each log by $O_k(q)$. The fixed-field prime count $O_K(V/\log V)$ finishes this range.

For $Q>2V$, summing the geometric majorant from $f(e)^q\le M^e$ gives a total log at most
```math
         M\sum_{Q>2V}Q^{-\sigma}+O_K(V).
```
The quadratic error sums to $O_K(M^2V^{1-2\sigma})=O_K(V)$. If $\theta=\sigma-1$ has $\theta\log V<1$, the prime ideal Mertens estimate gives $\sum_{Q>2V}Q^{-1-\theta}\le\log(1/(\theta\log V))+O_K(1)$. Indeed split at $e^{1/\theta}$, use $\sum_{Q\le u}1/Q=\log\log u+O_K(1)$ below that point and partial summation above it. If $\theta\log V\ge1$, partial summation from $2V$ instead bounds that sum by $O_K(V^{-\theta}/(\theta\log V))$. These prime estimates follow from the prime ideal theorem. [Prime ideal theorem](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

In the stated subcritical range take $\theta=M/n$. Then $V=M^{1+o(1)}$, $\theta\log V=o(1)$, and the sharper upper bound is
```math
        \log(E_q/Y^k)\le M\log(n/(M\log M))+O_{K,k}(M+q\log n).
```
The error is $o(M\log(n/(M\log M)))$. For $M\le\sqrt n$ this follows from $q/M\to0$, and above $\sqrt n$ it follows from $\log(n/(M\log M))\gg_\epsilon\log\log n$.

## Populating the cell arrays when the moment grows

For the matching moment lower bound, let $b=M/k$ be the number of cells in a margin. Put $t_0=\lfloor(\log X-3M)/b\rfloor\asymp_{K,k}n/M$. In particular $t_0\gg_{K,k}(\log n)^{1+\epsilon}$. We construct integral log-norm arrays $t_v$ indexed by $`v\in\{1,\ldots,k\}^q`$ whose margins all equal $b t_0$ and whose individual entries are between $t_0/2$ and $2t_0$.

Fix an integer $r\ge2$ before taking the limit; eventually $q\ge r$. Partition the cells into slices by fixing the last $q-r$ coordinates. In each slice require every one-coordinate margin for the first $r$ coordinates to equal $k^{r-1}t_0$. As in the fixed-moment proof, the integer kernel of this fixed margin matrix supplies at least $c_{k,r}t_0^{k^r-1-r(k-1)}$ choices in the indicated interval about the constant array. The total in each slice is $k^r t_0$, so the margins for the last $q-r$ coordinates also hold after the slices are combined. There are consequently at least
```math
 \exp\left[\left(1-\frac{1+r(k-1)}{k^r}\right)M\log t_0-O_{k,r}(M)\right]
```
distinct global arrays. Each has sum $M t_0=k\log X-O_k(M)$.

For each cell $v$ we need pairwise coprime, narrow-principal integral ideals with norms in the half-open interval $[e^{t_v},e^{t_v+1})$. The simultaneous number of choices is at least $\exp(\sum_v t_v-M\log\log n-O_K(M))$. To prove this, take $Z=n^3$. First count the ideals in each interval with all prime ideal divisors of norm greater than $Z$. A fixed box in the Minkowski space near a positive real vector in every embedding can be chosen so that all real coordinates are positive and the absolute norm is strictly between one and $e$. Dilating that box by $e^{t_v/d}$ yields $\asymp_K e^{t_v}$ integral elements in the desired norm interval. Each ideal represented there has only $O_K(1)$ such generators by bounded unit ratios.

For an ideal $\mathfrak a$, the number in the box divisible by $\mathfrak a$ is its volume divided by $N\mathfrak a$ and the covolume of $O_K$, with error
```math
              O_K(1+(e^{t_v}/N\mathfrak a)^{1-1/d}).
```
Indeed $\mathfrak a$ is a scalar times one of finitely many fixed ideal lattices; a unit balances that scalar to have all sizes comparable to $(N\mathfrak a)^{1/d}$. Counting translated fundamental domains intersecting the boundary gives this estimate, also after the bounded rotations at complex places. Apply the lower Bonferroni bound for excluding primes of norm $\le Z$, truncating at an odd integer $j\asymp (\log\log n)^2$. The independent local product is $\gg_K1/\log n$, since $\sum_{N\mathfrak p\le Z}1/N\mathfrak p=\log\log Z+O_K(1)$ by the prime ideal theorem. The tail error in this product is at most $\sum_{i>j}(C_K\log\log n)^i/i!$, smaller than every fixed negative power of $\log n$. The number of ideals in the truncated inclusion-exclusion is $\exp(O_K(j\log n))$, so the summed lattice errors are $o(e^{t_v}(\log n)^{-C_K})$. This uses $t_v\gg_{K,k}(\log n)^{1+\epsilon}$ uniformly. Thus each cell admits $\gg_K e^{t_v}/\log n$ sifted ideals.

Choose independently from those ideal sets. At a prime of norm $Q>Z$, the chance that a particular chosen ideal is divisible by it is $\ll_K(\log n)/Q$, by the unsifted count of ideals of norm at most $e^{t_v+1}/Q$. The expected number of pairs of cells sharing a divisor prime is at most $O_K(M^2(\log n)^2/Z)$, comparing the convergent square tail with $O_K(1/Z)$. This tends to zero. Retaining pairwise coprime arrays gives the claimed count.

## Choosing one row product for all the factorizations

For an array of cell ideals let $\mathfrak a_{ij}$ be its margin products. At every margin,
```math
     \log X-O_k(M)\le\log N\mathfrak a_{ij}\le\log X-M .
```
All margins are narrow principal. We place a generator of each margin in the ordinary endpoint set while retaining equality of the actual row products.

Write $R$ for a covering radius of the totally positive unit log lattice. Prescribe a fixed negative log at the contracting real place and $\log(cn)$ at every neutral place for each margin generator, with $c>0$ a small fixed number. Prescribe the expanding log by the norm of that margin. The sums of the target vectors are the same in every row, since the row ideals have the same norm and there are $k$ factors per row. Choose a totally positive generator of the common row ideal within log distance $R$ of this sum. In each row choose generators of its first $k-1$ margins within $R$ of their targets, and obtain the last by division into the common generator. Its ideal is integral and its log error is at most $kR$. Multiplication of all margins by $D$ puts them in the order $O$ and preserves row-product equality.

Here are details of the binary window in this placement. The contracting target is negative enough that every contracted value after multiplication by $D$ lies in a fixed compact subinterval of $(0,1)$. At the expanding place assign each margin its own integer width $j$ so that the log of its prescribed value, including $\log D$, minus $(j-1)H$ lies in $[-C,-C+H]$, where $C>kR+H+1$ is fixed. Its true normalized value therefore lies in another fixed compact subinterval of $(0,1)$. Both intervals can be chosen independently of $c$. From the margin norm bounds the corresponding widths satisfy $n-O_{K,k}(M)\le j\le n$ for large $n$ since $M\to\infty$. The native two-wing construction allows all neutral moduli $\le c'j$ for some $c'>0$ when the two normalized reals are in these compact intervals. In that construction the symmetric inner box has neutral radius proportional to $j$, and the extra wings for reaching the specified real compact intervals have fixed length, hence bounded neutral cost. Shrinking the original proportional neutral radius proves the assertion. Choose $c$ so that $D e^{kR}cn$ is within this bound for $j\ge n/2$, allowing also for the fixed complex dimension. Each factor now belongs to $A_j\subseteq A_n$. [Two-wing construction](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

The resulting tuple determines the cell ideals: divide its entry ideals by $(D)$, then read the vector of column labels containing any given prime. Pairwise coprimality identifies its unique cell and exponent. The norm intervals are disjoint and recover the integer array too. Thus the retained counts multiply without loss. After division by $Y^k$ the log lower bound is
```math
 \left(1-\frac{1+r(k-1)}{k^r}\right)M\log(n/M)-M\log\log n-O_{K,k,r}(M).
```
For $M\le\sqrt n$, both $\log\log n$ and $\log\log M$ are negligible compared with $\log(n/M)$. For $M>\sqrt n$, $\log\log M=\log\log n+O(1)$ and $\log(n/M)\le C_\epsilon\log(n/(M\log M))$. First let $n\to\infty$ and then $r\to\infty$. This proves the growing-moment assertion.

## The consecutive moment ratio at the critical order

Suppose the integer orders satisfy
```math
     q\log k=\log n+a\log\log n+o(\log\log n)
```
for a fixed $a>-1$. Then
```math
 \log(E_q/Y^k)=(kH(1+a)+o(1))\frac{n\log\log n}{\log n},
 \qquad
 \log(E_{q+1}/E_q)=(kH\log k+o(1))\frac n{\log n}.
```
Thus the ratio of two successive ordinary multiplicity moments already attains the coefficient of the largest ordinary multiplicity at $q=\lfloor\log_k n\rfloor$. For fixed $a< -1$ the log ratio is $o(n/\log n)$ by the subcritical upper bound and $E_q\ge(Y-1)^k$. The next section resolves the narrower transition when $a=-1$.

For the upper bound choose $\sigma=(\log M)/\log(n/\log n)$. For large $n$ it exceeds one and satisfies $\sigma-1=(1+a+o(1))\log\log n/\log n$, so $V=n/\log n$ and $(\sigma-1)\log V\to\infty$. The Euler-product estimates above bound its log by $O_{K,k}(V)$. Thus the leading excess of the log moment over $k\log Y$ is at most $k(\sigma-1)\log X$, giving the announced upper coefficient.

Fix $0<\theta<1$ and then $0<\eta<1-\theta$. Take $m$ a multiple of $k$ with $m=\theta kH n/\log n+O_k(1)$. In the seed construction use degree-one narrow-principal primes with norms in
```math
          [m(\log m)^2,\,\exp((1-\eta)k nH/m)] .
```
Their reciprocal norm sum is bounded below by a positive constant depending on $K,\theta,\eta$. Indeed the upper and lower log cutoffs have ratio tending to $(1-\eta)/\theta>1$ and partial summation in the narrow-class prime theorem gives the positive limit. Taking distinct primes loses at most $1/(\log m)^2$ in the available reciprocal sum at each step. Each individual group spends at most $(1-\eta)nH+O_K(m)$ in its two real logs. The scalar primes are therefore exponentially large compared with the seed primes. The seed proof gives at least $Y^k\exp[-m\log m-O_{K,k,\theta,\eta}(m+\log n)]$ different targets, each of multiplicity at least $\exp(m\log k-O_{K,k}(\log n))$. Consequently
```math
 \log(E_q/Y^k)\ge m(q\log k-\log m)-O_{K,k,\theta,\eta}(m+q\log n).
```
Now $\log m=\log n-\log\log n+O_{K,k,\theta}(1)$. Letting $\theta\uparrow1$ proves the first formula. For the ratio use convexity of $q\mapsto\log E_q$. Fix any $0<\delta<1+a$ and compare the unit-length slope with the two secant slopes a distance $\lfloor\delta\log_k\log n\rfloor$ on either side (or one more step on the upper side). The first formula at the three orders gives the same leading slope $kH(\log k)n/\log n$.

For $k=2$ this makes the finite target especially simple. At the remaining high-order marks of slow growth it would suffice to bound $\log(E_{q+1}/E_q)$ below by a fixed positive multiple of $n/\log n$ at $q=\lfloor\log_2 n\rfloor$, since the moment ratio is a weighted average of the individual multiplicities. The fixed-source coefficient found here equals $2(\log 2)\log\lambda$. A uniform positive lower bound for the full finite problem remains open.

## The entire transition on its natural scale

There is an explicit limit at the boundary as well. Define $c_n=k^q\log n/n$. For $c>0$ let $u=u(c)>0$ solve $u e^u=c/(kH)$ and put
```math
  \Phi(c)=kH u+c\int_1^\infty e^{-uv}\frac{dv}{v},
  \qquad F(c)=\Phi(kc)-\Phi(c).
```
Whenever $c_n\to c\in(0,\infty)$,
```math
           \frac{\log(E_q/Y^k)}{n/\log n}\longrightarrow\Phi(c).
```
As a consequence,
```math
  \sup_{q\in\mathbb Z_{\ge1}}
  \left|\frac{\log(E_{q+1}/E_q)}{n/\log n}-
           F\left(\frac{k^q\log n}{n}\right)\right|\longrightarrow0 .
```
Here $F$ increases strictly from zero to $kH\log k$.

For the upper bound use $\sigma=1+u/\log n$ in the earlier Euler product. The primes of norm $Q\le2V$, $V=M^{1/\sigma}\asymp M$, now cost $o(M)$ in its logarithm. Below $V/(\log V)^3$ use the earlier individual bound $O_k(q\log(q+2))$. In the interval from $V/(\log V)^3$ to $2V$ the term $e=1$ is at most $(\log V)^6$. For all $e\ge2$ one has $f(e)\le k^{\nu e}$ with some $\nu<1$ depending on $k$. Indeed the successive ratios $f(e+1)/f(e)=(e+k)/(e+1)$ decrease and $\sqrt{f(2)}<k$. The higher terms are bounded by a convergent geometric series with ratio tending to zero. Hence each local log costs $O_k(\log\log V)$ in this latter interval, which suffices by the prime ideal count. Above $2V$ the quadratic Euler-product error is $O_K(V/\log V)$ by the prime count and partial summation. Finally,
```math
     \sum_{Q>2V}Q^{-1-u/\log n}\longrightarrow
                              \int_1^\infty e^{-uv}\frac{dv}{v}.
```
This follows from the prime ideal theorem by splitting into $v=\log Q/\log n$ in fixed compact intervals, since $\log(2V)/\log n\to1$. The contribution of $v>B$ is $O_{K,u}(e^{-uB}/B)$ uniformly for fixed $B\ge2$. The norm cutoff $X^{k\sigma}$ contributes $kHu$ on the normalized scale. This proves the upper bound. [Prime ideal theorem](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

### Realizing the same Euler integral with ordinary endpoints

Fix any $B>1$. Allow as seeds all prime ideals with $n\le Q\le n^B$, in every ideal class. For any seed subset $S$ set $D(S)=\sum_{\mathfrak p\in S}\log N\mathfrak p$. Fix any $\delta>0$ and temporarily restrict to $D(S)\le(kH-\delta)n$. The following estimate uses a single polynomial loss per assignment family, uniformly in $S$:
```math
 \frac{E_q}{Y^k}\ge n^{-O_{K,k,B,\delta}(q+1)}
       \sum_{S:D(S)\le(kH-\delta)n}\frac{M^{|S|}}{\prod_{\mathfrak p\in S}N\mathfrak p}.
```

To prove it, randomly assign the primes of $S$ independently to $k$ labeled slots. With probability at least $1/2$, every slot spends at most $(H-\delta/(2k))n$ of log norm. Its expectation is at most $(H-\delta/k)n$ and its variance is $O_{K,B}(n\log n)$ by the bound on an individual prime's log. Among these assignments keep one class and one unit log-norm interval $[h_j,h_j+1)$ for the ideal in each slot, where class means the narrow ideal class. There are $O_{K,k}(n^k)$ such choices. Thus at least $k^{|S|}/O_{K,k}(n^k)$ assignments remain.

For slot $j$ take a large prime ideal in the inverse narrow class with norm in $[Z_j,2Z_j]$, where $\log Z_j=(n-1)H-C-h_j$. All $Z_j$ exceed $\exp(\delta n/(3k))$ eventually. There are $\gg_{K,k,\delta}e^{(n-1)H-h_j}/n$ choices by the narrow-class prime theorem, if desired only of degree one. After the slot primes are chosen the total product ideal is fixed across all retained assignments, and every slot ideal including its large prime has a totally positive generator. Its log norm lies between $(n-1)H-C$ and $(n-1)H-C+1+\log2$.

We choose the generators of the final slot ideals after forming the assignment. Prescribe a fixed negative log $-C_1$ at the contracting and all neutral places, and prescribe the expanding log from the individual ideal norm. Their sums across the slots are the same for every assignment. Choose one totally positive generator of the common product ideal with error at most $R$ in the total log vector. In each assignment choose the first $k-1$ slot generators within $R$ of their own targets and obtain the last by division. The last error is at most $kR$ and its generator is integral. Multiply all factors by the order index $D$. Take $C_1$ large enough in terms of $D,kR$, then take $C$ large enough in terms of $d,C_1,D,kR$. Both real coordinates of each factor after the usual normalization now lie in a fixed compact subinterval of $(0,1)$, and all neutral coordinates have bounded modulus. The binary window therefore supplies every factor at width $n$. The product of their actual values agrees for all assignments. Distinct assignments give distinct tuples since their small prime slot valuations distinguish them. A resulting product recovers its seed set and its unordered large primes by its ideal after cancellation of $(D)^k$. Thus large-prime orderings cost at most $k!$. Multiplying the numbers of scalar choices and using $\sum_j h_j\le D(S)$ proves the estimate, since $Y^k=e^{k(n-1)H}n^{O_K(k)}$.

For the weighted sum of seed sets take independent Bernoulli choices for the primes with odds $M Q^{-1-u/\log n}$. Their partition function is the product of one plus each of these odds. The largest odds are $O(1/\log n)$, so its logarithm divided by $n/\log n$ tends to $`c\int_1^B e^{-uv}\,dv/v`$ by the prime ideal theorem. The mean of $D(S)$ divided by $n$ tends to $`\mu_B=c\int_1^B e^{-uv}\,dv`$, and its variance is $O_{K,B}(n\log n)$ since each selected log is at most $B\log n$. This mean limit is strictly below $kH$ for every fixed $B$ because $c e^{-u}/u=kH$. Choose a fixed $\delta>0$ smaller than $kH-\mu_B$. With probability tending to one, $D(S)\le(kH-\delta)n$ and $D(S)\ge(\mu_B-o(1))n$. On these sets multiplying the Bernoulli weights by $\exp(uD(S)/\log n)$ removes the suppression $Q^{-u/\log n}$ and costs no cutoff. The normalized log lower bound is therefore at least
```math
      c\int_1^B e^{-uv}\frac{dv}{v}+u\mu_B .
```
First let $n$ tend to infinity, then $B$ to infinity. This proves the formula for $\Phi$.

### Consecutive orders

For $c_n\to c\in(0,\infty)$ the limit of the normalized log ratio is $\Phi(kc)-\Phi(c)$ by applying the formula at the two orders. Differentiation gives $`\Phi'(c)=\int_1^\infty e^{-uv}\,dv/v`$, since the derivative with respect to $u$ in the defining expression vanishes. Hence
```math
        c\Phi'(c)=kH\int_0^\infty e^{-z}\frac{u}{u+z}\,dz .
```
This increases strictly from zero to $kH$. Integrating $c\Phi'(c)$ over an interval of log length $\log k$ proves the stated monotonicity and both limits of $F$.

It remains to control orders whose $c_n$ tends to an endpoint. The sums $E_q$ are log convex, so $E_{q+1}/E_q$ increases with $q$. Given any $C>0$, the first integer with $k^q\log n/n\ge C$ has its parameter in $[C,kC]$ for large $n$. On this compact interval the pointwise subsequential limit is the continuous function $F$. For $c_n\to0$, compare from above and let $C\downarrow0$, using also $E_{q+1}\ge E_q$. For $c_n\to\infty$, compare from below and let $C\to\infty$; each ratio is at most the largest multiplicity, whose normalized log has limit $kH\log k$. The resulting subsequence bounds prove uniformity over all orders. [Largest ordinary multiplicity](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#more-than-two-factors)

The analytic expression uses the fixed field only through $H$ in its leading coefficient. The width threshold remains source-dependent. In particular $F(c)$ itself tends to zero with $H$ at any fixed $c>0$, as follows from $0<F(c)<kH\log k$.

## Counting the targets to second order on the maximal-fiber scale

Put $g=n/\log n$. Fix $0<b<kH\log k$ and write $v=b/\log k$. Choose $c>0$ so that $c\Phi'(c)=v$, and again let $ue^u=c/(kH)$. This choice is unique by the strict monotonicity proved above. Then
```math
 \log\frac{T_n(bg)}{Y^k}
     =-v g\log g
       +\big[kH u+v(1-\log c)\big]g+o(g).
```
For $k=2$ every one of these targets has at least $\exp(bg-O(\sqrt n))$ genuinely different formal products for any choice of one binary representative of each endpoint. The hypothesis $b<2H\log2$ is precisely the fixed-source restriction on this coefficient.

The critical pressure formula extends to real $q\ge1$ when $k^q/g\to c\in(0,\infty)$. For its upper bound, each product ideal has only $n^{O_{K,k}(1)}$ generators in the product box and each $r_k(z)$ is at most $n^{O_{K,k}(1)}\tau_k((z))$, where $\tau_k$ counts the ordered ideal factorizations. This yields the identical Euler-product bound when raised to a real power. The lower estimate uses $r_k(z)\ge k^{|S|}/O_{K,k}(n^k)$ and also applies at real powers. Thus Markov's bound at $q=\log_k(cg)$ gives the asserted upper bound, since $\Phi(c)-v\log c=kHu+v(1-\log c)$.

For a matching count, fix $B>1$. Write
```math
  I_B=\int_1^B e^{-uz}\frac{dz}{z},\qquad
  J_B=\int_1^B e^{-uz}\,dz,\qquad \mu_B=vJ_B/I_B .
```
One has $\mu_B<kH$. Indeed $J_B/I_B$ is the mean of $z$ under the positive weight $e^{-uz}/z$ on $[1,B]$ and increases strictly as $B$ increases. Its limiting multiple by $v$ is $kH$, by the two defining equations for $c,u$.

Take $m=\lceil v g+C_2\log n\rceil$. Draw $m$ prime ideals independently from $[n,n^B]$ in norm, with probabilities proportional to $Q^{-1-u/\log n}$. The sum of these weights tends to $I_B$ and the mean of $\log Q/\log n$ tends to $J_B/I_B$ by the prime ideal theorem. The probability of all draws being distinct is at least $\exp(-O_{K,B,u}(m^2/n))=\exp(-o(g))$, since each point mass is $O(1/n)$ and $m/n\to0$. For any fixed small $\eta>0$, the chance that the sum of the log norms lies outside $[(\mu_B-\eta)n,(\mu_B+\eta)n]$ is at most $\exp(-\Omega_{K,B,u,\eta}(m))$, by the exponential concentration inequality for independent variables in $[1,B]$ applied to the normalized logs. Consequently at least $\exp(-o(g))$ probability remains for distinct draws within the displayed interval. Take $\eta<kH-\mu_B$. The common-product construction for all narrow classes now applies with a strict total budget. Its $O_{K,k}(\log n)$ loss in the log multiplicity is covered by a sufficiently large fixed $C_2$, as the number of class-and-interval choices is $O_{K,k}(n^k)$.

Dividing the weight of the ordered draws by $m!$, and removing the tilt by multiplying by at least $\exp(u(\mu_B-\eta)g)$, bounds the sum of inverse norm products of these seeds from below. The large scalar primes from the construction give at least $Y^k/n^{O_{K,k,B,\eta}(1)}$ times this sum in distinct targets. By Stirling's formula,
```math
 \liminf_{n\to\infty}
   \frac{\log(T_n(bg)/Y^k)+v g\log g}{g}
       \ge v(1+\log I_B-\log v)+u(\mu_B-\eta).
```
Here replacing $m$ by $v g$ in the logarithmic terms costs only $O((\log n)^2)=o(g)$. Let $\eta\downarrow0$ and then $B\to\infty$. One has $I_\infty=\Phi'(c)=v/c$ and $\mu_B\to kH$, proving equality with the upper bound.

One also obtains a thin-band count. For fixed $t>0$ and the same interior threshold $b$, the fraction of the targets counted by $T_n(bg)$ which exceed the higher threshold $\log r_k\ge bg+t n/(\log n)^2$ is
```math
              \exp\left[-\left(\frac{t}{\log k}+o(1)\right)
                                    \frac n{\log n}\right].
```
Indeed the proof of the second-order formula applies to sequences $b_n\to b$, with the first term $-(b_n/\log k)g\log g$ kept exact and the second coefficient converging to the one at $b$. The comparison follows by taking $b_n=b+t/\log n$. In particular nearly every counted target lies inside that narrow band.

## Transfer of the critical profile to other native windows

The critical function $\Phi$, the uniform neighboring-moment profile $F$, and the second-order target count hold more generally under the following full-box hypothesis. In a fixed number field, let $A_n\subset O_K$ lie in $|a_v|\le C s_{n,v}$ at each archimedean place. Let $X$ be the weighted product of the $s_{n,v}$ and suppose $\log X/n\to H>0$. Assume that $A_n$ contains all points of a fixed finite-index sublattice of $O_K$ in an archimedean product box about $y_n$, with $|y_{n,v}|\asymp s_{n,v}$ and with a fixed positive relative margin at every coordinate. Scaling by a unit reduces counting in these boxes to ordinary lattice counting and gives $Y\asymp X$. The upper Euler estimate and the largest-fiber upper bound follow from the ideal and unit counts, with the same leading coefficients. For actual ordinary powers, a bounded gap back to an admissible window width gives such boxes at every large width by inclusion. This covers in particular the native multi-place theorem wherever its hypotheses hold. [Native windows with several expanding places](a-native-binary-window-with-several-expanding-places.md)

Here is the modification of the all-class seed lower bound which attains its original polynomial loss despite arbitrarily narrow archimedean boxes. Fix $D$ such that $D O_K$ lies inside the given lattice. At fixed $B,\delta$ keep assignments of the primes in $[n,n^B]$ with every assigned ideal of log norm at most $(H-\delta/(2k))n$, as above. First retain one tuple of their narrow classes and multiply each slot by a fixed ideal $C_j$ in the inverse class. The resulting ideals are narrow principal and their common product is now fixed. Choose one totally positive generator of that common product, with its log moduli within $R$ of the common log norm divided by $d$ in every place. In each allocation balance generators $b_j$ of its first $k-1$ slots in the same way, and obtain the last by division. This bounds all the errors by $kR$ and keeps $\prod_j b_j$ identical. The log moduli of each $b_j$ are $O(n)$. Group these generators jointly by log and angular boxes of sufficiently small fixed relative diameter in each of the $k$ slots. Real signs are already fixed. At most $n^{O_{K,k}(1)}$ boxes occur, so some tuple of boxes retains at least $k^{|S|}/n^{O_{K,k}(1)}$ assignments.

For each selected slot box choose a representative $`b_j^*`$ in it. The target multiplier $`t=y_n/b_j^*`$ in the Minkowski space has weighted absolute norm $`W\asymp X/N((b_j^*))\gg\exp(\delta n/(3k))`$. The following construction gives $\gg_K W/\log W$ distinct multipliers in $D O_K$ approximating $t$ with any fixed small relative error. Choose a large fixed integer $J$ and take each narrow-principal degree-one prime of norm in $[W/J^d,2W/J^d]$. Some totally positive generator $g$ has archimedean moduli within fixed factors of $|t_v|/J$ simultaneously, by unit balancing and a bounded norm correction. Thus each coordinate modulus of $t/g$ is between two fixed positive multiples of $J$. Choose $\eta\in D O_K$ within the fixed covering radius of this target vector in the full real Minkowski space. For sufficiently large fixed $J$, $\eta g$ meets the desired relative error at every place, including complex phases and real signs. All the corrections $\eta$ lie in a single finite set independent of $n$, the seed and the large prime. In particular the large prime dividing $(\eta g)$ identifies the prime chosen. This counts the indicated multipliers without an angular prime-distribution assumption.

Multiplying each $b_j$ by the common multiplier for its slot gives ordinary entries in the prescribed lower box (or entries in $A_n$ in the abstract box formulation). The retained common product and distinct assignments work as before. The final product ideal identifies all small seed primes and the unordered large primes, since the $C_j$ and the correction factors have support in one fixed set of primes while all seeds have norm at least $n$. A product of the slot counts supplies $\gg X^k/(n^{O_{K,k}(1)}\prod_{\mathfrak p\in S}N\mathfrak p)$ different targets up to the $k!$ orderings. This proves the seed estimate used for the critical pressure and the second-order tail. For ordinary words in the indicated number-field windows the same prime transfer holds when $kH<\log2$.
