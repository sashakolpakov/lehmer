# Isolation of centered subset sums without changing the worst growth exponent

For a prime $p$ put $n=\lfloor\log_2 p\rfloor$. For a multiplier $x$ let $S_n(x)$ consist of the ordinary subset sums of $1,x,\ldots,x^{n-1}$, and let $B_n(x)$ consist of the ordinary subset sums of $1-x^i$ on the same sites. Fix any nonnegative function $f(n)=o(n)$. The optimal uniform exponent for $|S_n(x)|$ on a density-one set of primes with $\mathrm{ord}_p(x)>n^2$ is unchanged on restricting to multipliers at which

```math
     B_n(x)\cap x^{-u}B_n(x)=\{0\}
                    \quad(1\le u\le f(n)).                              \tag{1}
```

The result concerns the optimal exponent, including the possibility that it is zero. It leaves its positivity open. The [three-point lower bound](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#numerical-exponent-for-three-consecutive-ordinary-sums) covers multipliers with a nonzero triple at consecutive offsets. The restriction (1) rules out even a pair throughout a growing window.

For the stronger construction, fix a nontorsion algebraic unit $\beta$ and its ordinary binary growth rate

```math
      b=b(\beta)=\lim_{j\to\infty}j^{-1}\log_2 |S_j(\beta)|
                =\inf_{j\ge1}j^{-1}\log_2 |S_j(\beta)|.
```

The limit follows from $S_{a+c}=S_a+\beta^a S_c$. If $b<1/2$, fix $0<\eta<1/2-b$. On a set of primes of positive relative natural density there are $x$ of order greater than $p^{1/3}$ and primes $\ell>f(n)$ such that $|S_n(x)|=p^{b+o(1)}$ and

```math
    1\le u\le p^\eta,\quad
    (B_n(x)\cap x^{-u}B_n(x))\setminus\{0\}\ne\varnothing
                          \quad\Longrightarrow\quad\ell\mid u.           \tag{2}
```

Thus in any interval of exponents of length at most $p^\eta$, the times at which an arbitrary nonzero multiplicative orbit $a x^j$ visits $B_n(x)$ all belong to a single class modulo $\ell$. All the visits in such an interval lie in a cluster of span $O_\beta(n)$, and their number is $O_\beta(1+n/\ell)$. In the exact-rate construction the number can be kept below any prescribed $g(n)\to\infty$ for all sufficiently large $n$. For any fixed slack $\epsilon>0$, one can instead take $\ell\ge c_{\beta,\epsilon,\eta}n$ while keeping the finite exponent between $b-o(1)$ and $b+\epsilon+o(1)$. For example at Lehmer's degree-ten Salem number $\tau$ the exact-rate construction gives exponent $\log_2\tau=0.2342\ldots$ and allows any $\eta<1/2-\log_2\tau$. The ordinary support rate there follows from the expanding real place and the embedding-lattice upper bound. [Binary rate at the Salem seed](moving-radicals-preserve-the-exact-cost-of-a-quadratic-trace-power.md#excluding-modular-savings-throughout-the-longer-range)

## A coordinate restriction at every width

Let $K=\mathbb Q(\beta)$, and choose an integer $\ell\ge2$ and $\alpha^\ell=\beta$ with $[K(\alpha):K]=\ell$. Then $M(\alpha)=M(\beta)$, since each conjugate of $\beta$ is replaced by all its $`\ell`$th roots. Fix an embedding of $K(\alpha)$ at which $\rho=|\alpha|<1$. Such a place exists by the unit product formula and Kronecker's theorem. Expand an element $v$ uniquely in the basis $1,\alpha,\ldots,\alpha^{\ell-1}$ and at this embedding write $q_r(v)=\rho^r|v_r|$ for the weighted modulus of its $`r`$th coefficient.

For every nonzero $v\in B_n(\alpha)$, discard site zero from any representation, since its contribution vanishes. If $m>0$ positive sites remain, then

```math
      |v_0-m|+\sum_{r=1}^{\ell-1}q_r(v)
                    \le\sum_{i\in A}\rho^i\lt m,
      \qquad q_0(v)>\sum_{r=1}^{\ell-1}q_r(v).                         \tag{3}
```

Indeed the coefficient contribution of $-\alpha^i$ in coordinate $i\bmod\ell$ has weighted modulus $\rho^i$. Multiplication by $\alpha^u$ shifts the weighted moduli cyclically by $u$ and multiplies them all by $\rho^u$, including when an exponent wraps around, because $|\beta|=\rho^\ell$. If $v,\alpha^uv$ are both nonzero centered sums their unique largest coordinate must in both cases be coordinate zero. Therefore $\ell\mid u$. This holds for all widths, arbitrary positive integral multiplicities and even different widths for the two sums.

There is an upper bound for the quotient $q=u/\ell$ as well. Write $r=|\beta|<1$ at the chosen embedding. A nonzero centered value has $1-r\le |v_0|\le2n$. If any site is outside residue class zero its unit contribution to $m$ already gives $\mathop{\rm Re} v_0\ge1$, since the remaining terms from class zero have nonnegative real part. If all sites are in class zero, each positive site contributes $1-\beta^j$ with $j\ge1$. For a nonzero centered pair of width $n$, multiplication by $\alpha^{q\ell}=\beta^q$ scales its zeroth coordinate by $r^q$ in modulus. Consequently
```math
                  0\le q\le\frac{\ln(2n/(1-r))}{\ln(1/r)}.
```
A second embedding bounds the number of possible quotients even when $\ell$ grows almost linearly in $n$. Put $L=\lfloor n/\ell\rfloor$ and take an expanding seed embedding of radius $R>1$. For each centered sum of $k$ positive sites the modulus of the difference of its zeroth coefficient from $k$ is at most $A=1+\sum_{j=1}^L R^j$. Only the distinct sites that are positive multiples of $\ell$ contribute to that difference. At the contracting seed embedding its zeroth coefficient has modulus between $(1-r)k$ and $(1+r)k$; each positive site in class zero contributes $1-\beta^j$, and every other positive site contributes one. If $V=\beta^q W$ with respective site counts $k_V,k_W>0$, comparison at the contracting place gives $k_V\le C_\beta r^q k_W$. When $k_W>2A$, the expanding place then gives $R^q k_W/2\le k_V+A\le(C_\beta+1/2)k_W$, so $q=O_\beta(1)$. When $k_W\le2A$, the contracting place and $k_V\ge1$ give $q=O_\beta(\ln(2A))$. Hence $q=O_\beta(1+L)$ in both cases. This gives the stated linear cluster span for $\ell\le n$ and the visit bound by applying (2) to each difference of visit times.

If $\beta$ has a neutral conjugate, at that embedding the zeroth coefficient differs from the site count by at most $L$. Thus $|k_V-k_W|\le2L$ since the two zeroth coefficients have equal moduli there. For $q$ large enough that $C_\beta r^q<1/2$ this implies $k_W\le4L$, so $q=O_\beta(\ln(2+L))$. If $\beta$ has two contracting conjugates of radii $r_1<r_2$, comparison at those places gives
```math
      (r_2/r_1)^q\le
         \frac{(1+r_1)(1+r_2)}{(1-r_1)(1-r_2)}.
```
This gives a constant bound on the number of visits for these seeds at the exact rate.

The same basis gives the exact finite identity, with $`S_0=\{0\}`$,

```math
      |S_n(\alpha)|=\prod_{r=0}^{\ell-1}|S_{m_r}(\beta)|,\qquad
      m_r=\#\{0\le i\lt n:i\equiv r\pmod\ell\}.
                                                                    \tag{4}
```

For all sufficiently large prime $\ell$ the required extension degree equals $\ell$. Otherwise $s=[K(\alpha):K]<\ell$ and $N_{K(\alpha)/K}(\alpha)^\ell=\beta^s$. Since $s$ and $\ell$ are coprime, Bézout gives $\beta\in K^{\times\ell}$. Such $\ell$ are bounded: the possible $`\ell`$th roots of $\beta$ in $K$ have bounded degree and height, hence form a finite set by Northcott's theorem, and their positive heights would tend to zero. [Independent exponent classes in radicals](splitting-one-prime-power-list-without-losing-a-fixed-fraction-of-its-sums.md#a-radical-amplifies-the-loss-for-every-division)

## Prime selection and comparison of pairs

Work on the dyad $2^n\le p<2^{n+1}$ and write $X=2^n$. Choose $m=m(n)\to\infty$ slowly enough that $n/m\gg\sqrt n$ with ratio tending to infinity and $n/m\gg 1+f(n)$ with ratio tending to infinity. For instance use the integer part of the minimum of $\ln n$ and $\sqrt{n/(1+f(n))}$. Taking its minimum also with $\sqrt{g(n)}$ gives $m=o(g(n))$ for the stated visit bound. By Bertrand's postulate choose two distinct primes $\ell_1,\ell_2$ of order $n/m$ from disjoint intervals between $n/m$ and $5n/m$, for large $n$. The number of integers on the dyad congruent to one modulo $\ell_1\ell_2$ is $O(1+X/(\ell_1\ell_2))=o(X/n)$.

Take the primes splitting completely in the fixed normal closure of $K$, of positive density by Chebotarev. Exclude the preceding congruence class. For one of the two prime degrees $\ell$ the power map to exponent $\ell$ is a permutation of $\mathbb F_p^\times$. Thus any reduction of $\beta$ has an $`\ell`$th root $x$ in the prime field, giving a reduction map on $\mathbb Z[\alpha]$ because the monic polynomial of $\beta$ evaluated at $T^\ell$ is the minimal polynomial of $\alpha$. Requiring all reduced roots of $\beta$ to have order above $p^{1/3}$ costs $O_\beta(X^{2/3}/n)$ further primes: bound the total log norms of $\beta^j-1$ through $j\le(2X)^{1/3}$ by $O_\beta(X^{2/3})$. The resulting $x$ also has order above $p^{1/3}$. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) · [Order sieve for a fixed unit](one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md#the-equivalent-finite-field-obstruction)

For each of the two radicals (4) gives $Y=|S_n(\alpha)|=2^{n(b+o(1))}$, since all nonempty component lengths tend to infinity and sum to $n$. Keep one original polynomial representative per distinct ordinary value. The number of distinct centered values is at most $(n+1)Y$ by recording a subset's cardinality and ordinary value. Keep a single original centered polynomial per centered value. All native equalities of representatives persist at the chosen reduction.

A nonzero difference of ordinary representatives has log absolute norm at most $d\ell\ln(2n)+n\ln M(\beta)$, where $d=[K:\mathbb Q]$. For centered representatives $V,W$ and $1\le u\le R=(2X)^\eta$, a nonzero $V(\alpha)-\alpha^u W(\alpha)$ has log absolute norm at most

```math
                      d\ell\ln(4n)+(n+u)\ln M(\beta).
```

This follows by bounding each polynomial at each conjugate by its coefficient one-norm times the larger of one and the modulus of that conjugate raised to the degree. Any prime admitting a spurious equality divides that nonzero integer norm. Testing all two-list pairs and lags removes at most

```math
      n^{O_\beta(1)}Y^2(1+R)^2
                  = X^{2b+2\eta+o(1)}=o(X/n)
```

dyadic primes, including the ordinary comparisons. On the remaining split primes the modular ordinary count is exactly $Y$. For a nonzero centered pair the representative $W(\alpha)$ is nonzero because its reduction is nonzero. Its native equality is now exact, and (3) gives (2). Removing $o(X/n)$ primes in each dyad removes a relative-density-zero set. For the linear variant choose $m$ sufficiently large and fixed, so that every component length has rate at most $b+\epsilon'$ where $0<\epsilon'<\epsilon$ and $2(b+\epsilon')+2\eta<1$. All component rates are at least $b$. The same count proves that variant.

There is a second range covering any fixed $\beta$ with $M(\beta)<2$, even when $b\ge1/2$. Take $\ell_1,\ell_2$ of order $c n/\ln n$, with $c>0$ sufficiently small in terms of the fixed degree and measure. Take $R=c'n$ with $c'>0$ small enough that $(1+c')\ln M(\beta)<\ln2$. Then the two log norm bounds above are strictly below $n\ln2$ for suitably small $c$. Every nonzero norm is already smaller than $p$, so all ordinary and centered comparisons transfer at every chosen reducing prime. With (4) this gives the exact exponent $b$, with no nonzero pairs throughout a gap interval of length $\gg_\beta n/\ln n$.

## The optimal exponent after the restriction

Let $\Gamma$ be the supremum of $a$ such that on a set of primes of relative density one, all sufficiently large primes satisfy $|S_n(x)|\ge p^a$ for every $x$ of order greater than $n^2$. Let $\Gamma_f$ denote the same supremum with condition (1) imposed on the multipliers. Then $\Gamma\le\Gamma_f$, and the construction at $\tau$ gives $\Gamma_f\le\log_2\tau<1/2$.

Suppose $\Gamma<\Gamma_f$ and choose $\Gamma<a<a'<\Gamma_f$. The primes admitting a multiplier of the stipulated order with $|S_n(x)|<p^a$ have positive upper relative density. For any fixed $a<1/2$, outside a relative-density-zero set of primes every such mark admits a nontorsion algebraic unit $y$ with $|S_n(y)|=|S_n(x)|$. The order bound excludes cyclotomic factors in the exact partition theorem. Choose one such prime sufficiently large that $b(y)\le n^{-1}\log_2|S_n(y)|<a'$. Apply (2) at this fixed $y$. It gives positive-density primes with (1) and exponent tending to $b(y)<a'$, contradicting the definition of $\Gamma_f$. Thus $\Gamma_f=\Gamma$. The same proof allows the order cutoff on the restricted side to be increased to $p^{1/3}$. A uniform positive lower bound under these restrictions remains unproved. [Density-one matching of binary partitions below exponent one half](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

In fact the same optimal exponent is obtained if (1) is supplemented by the requirement that each interval of length $p^\eta$ contain at most $g(n)$ visits to $B_n(x)$ on each nonzero orbit, for any prescribed $g(n)\to\infty$ and $0<\eta<1/2-\Gamma$. To see this, if the further restricted supremum were larger, choose $a,a'$ strictly between $\Gamma$ and the smaller of that supremum and $1/2-\eta$. The same source then has $b(y)<a'$ and meets the hypothesis $\eta<1/2-b(y)$. Use the version of the construction with $m=o(g(n))$. In particular every fixed $\eta<1/2-\log_2\tau$ in this statement is available unconditionally.
