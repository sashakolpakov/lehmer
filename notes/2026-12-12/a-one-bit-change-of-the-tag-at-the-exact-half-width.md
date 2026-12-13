# A one-bit change of the tag at the exact half width

Put $n=\lfloor\log_2 p\rfloor$, $j=\lfloor n/2\rfloor$, $b=\lfloor j/2\rfloor$. There is an explicit sequence of pairs $P_n(T),P_n(T)+T^b$ of ordinary binary polynomials of degree at most $j$ with the following property. Write $A$ for the nonzero ordinary subset sums on $1,x,\ldots,x^{n-1}$. Lehmer's conjecture is equivalent to the existence of $a>0$ such that for every sufficiently large prime and every $x\in\mathbb F_p^\times$ of order above $p^{1/3}$, at least one of the following holds.

- $|A|\ge e^{an}$.
- Some element of $A$ belongs to both $P_n(x)A$ and $(P_n(x)+x^b)A$.

The degree sum of the two tags is at most $n$ at even widths and at most $n-1$ at odd widths. Each pair differs at the prescribed middle digit. In proving the reverse implication it suffices to find infinitely many widths for each fixed source, because arbitrarily high-order reductions occur in **each** sufficiently large dyadic prime interval for a fixed source. The construction below uses that freedom. [Earlier binomial criterion](two-prescribed-binomial-steps-into-one-ordinary-endpoint.md) · [All-prime support criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## Norm budget at the two ends

Fix a nontorsion algebraic unit $\beta$, with $H=\log M(\beta)>0$, and $u$ neutral embeddings counted with multiplicity. For each expanding embedding put $v_\sigma=(\sigma\beta)^{-1}$, and for each contracting one put $v_\sigma=\sigma\beta$. On each of these two sets $S$ of embeddings separately put
```math
 K_S=\max_{e_i\in\{0,1\}}\prod_{\sigma\in S}
                  \left|\sum_{i\ge0}e_i v_\sigma^i\right|,
 \qquad K=K_{\rm exp}K_{\rm con}.
```
The maxima exist by uniform convergence on the space of digit sequences. Both exceed one. Some positive $k$ has $`\mathop{\mathrm{Re}}(v_\sigma^k)>0`$ at every embedding in $S$, by recurrence of simultaneous rotations of a finite torus. The two digits at $0,k$ then give a product greater than one. Every ordinary endpoint $t$ of width $n$ satisfies
```math
                       |N t|\le K e^{(n-1)H} n^u .
```
Indeed at the expanding embeddings factor out $(\sigma\beta)^{n-1}$ and reverse the digits. The contracting embeddings require no reversal. Each neutral factor is bounded by $n$.

Choose finite binary end patterns, denoted $E_-$ and $E_+$ as polynomials starting at degree zero, so that the product of their respective absolute values on the contracting and reversed expanding embeddings exceeds $\sqrt K$. Truncating maximizing sequences permits this because $K>1$. Use $E_-(T)$ as the initial digits and $T^j E_+(1/T)$ as the final digits. If all intervening nonzero digits and the toggled bit are at distances tending to infinity from both ends, then for each tag the product over its nonneutral embeddings is $e^{jH}$ times a quantity tending to this chosen product. The convergence is uniform in the intervening bits by the geometric series at each fixed shrinking modulus.

## Complementary sign words in the middle

Start with the two length-one sign words $R_1=S_1=1$, and define
```math
    R_{2m}=R_m+T^m S_m,\qquad S_{2m}=R_m-T^m S_m .
```
At any unit-modulus $z$, the parallelogram identity gives $|R_m(z)|^2+|S_m(z)|^2=2m$. Change the signs to binary digits by putting $F_m=(R_m+D_m)/2$, $G_m=(S_m+D_m)/2$, where $D_m=1+T+\cdots+T^{m-1}$. At any fixed $z\ne1$ of modulus one, $D_m(z)$ stays bounded. Consequently $\max(|F_m(z)|,|G_m(z)|)\ge \sqrt m/3$ for every sufficiently large power of two $m$.

Choose one representative $z_i$ of each conjugate pair of neutral embeddings, with $1\le i\le r=u/2$. None is a root of unity. For every large integer $L$ we can choose a binary polynomial $B$ of degree below $L$ with
```math
                     |B(z_i)|\ge c_\beta L\quad (1\le i\le r).
```
Indeed select the indices $k<L$ for which $`\mathop{\mathrm{Re}}(z_i^k)>1/2`$ for all $i$. These times have positive lower density. For example the orbit closure is a compact group, and finitely many backward translates of the open neighborhood of the identity given by the strict inequalities cover it, so return gaps are bounded. The real part of the corresponding sum is at least half the number of selected times.

For fixed $L$, each $z_i^L$ is also nontorsion. For every sufficiently large power of two $m$ one choice of $`h\in\{0,\ldots,r\}`$ gives
```math
     |F_m(z_i^L)+z_i^{mL+h}G_m(z_i^L)|\ge c'_\beta\sqrt m
         \quad(1\le i\le r).
```
Here $c'_\beta>0$ is independent of $L$, though the starting $m$ may depend on it. To see this, the $z_i^h$ are distinct over the $r+1$ choices and have a fixed positive minimum separation at each $i$. If $|G_m(z_i^L)|<\sqrt m/6$, every choice works with bound $\sqrt m/6$. Otherwise a sufficiently small multiple of $\sqrt m$ is violated by at most one $h$ at that $i$, by the separation. Discarding the at most $r$ exceptional choices yields the assertion.

Use the middle polynomial
```math
 B(T)\left(F_m(T^L)+T^{mL+h}G_m(T^L)\right).
```
Every coefficient is binary: the $B$-blocks inside either summand have disjoint positions, and the summands have disjoint ranges. If $m\gg n/L$, the magnitude at each $z_i$ for the successful $h$ is at least a fixed source constant times $\sqrt{Ln}$. Taking $L$ large enough ensures this exceeds $2\sqrt n$. The bounded contributions of the two end patterns and the toggle preserve a lower bound $\sqrt n$ at large widths. When $r=0$ the middle construction can use $B=0$.

## A fixed pair at each width

Fix an enumeration of all triples of finite binary words $(E_-,E_+,B)$ with $B$ a word of positive length $L$, retaining its zeros. For instance use increasing total length then lexicographic order with length tie breakers. In the stage $2^v\le n<2^{v+1}$ choose the triple of index $1+\nu_2(v)$, with one-based indexing. Every triple occurs in infinitely many stages. Put $N=2^v$, $g=\lfloor N/16\rfloor$, and take $m$ the largest power of two at most $N/(16L)$. Take $h$ to be the remainder of $n-N$ modulo $v+1$. Define
```math
 P_n(T)=E_-(T)+T^jE_+(1/T)
     +T^g B(T)\big(F_m(T^L)+T^{mL+h}G_m(T^L)\big).
```
For widths too small for $m$ to exist or for these prescribed position ranges and $b$ to be pairwise disjoint inside $[0,j]$, use $P_n=0$. For each fixed triple every sufficiently large one of its stages meets the range conditions, since the middle positions end below $3N/16+v$ and $b\ge N/4-O(1)$. This fallback also covers the finitely many initial widths before the first indexed stage.

For the triple chosen for the fixed $\beta$, in each sufficiently large stage its first $r+1$ widths try all required $h$ with the same $m$ and $m\ge N/(32L)$. Thus one width has both tags of absolute norm greater than $\sqrt K e^{jH} n^{u/2}$. When $u=0$ every large width in this stage works from the end patterns alone. The ideals generated by the two tags are coprime, since their difference is the unit $\beta^b$. Their product ideal has norm strictly larger than $K e^{2jH} n^u\ge K e^{(n-1)H}n^u$. No nonzero native ordinary endpoint is divisible by both.

If $2H<\log 2$, a modular tagged equality at a degree-one reduction lifts for sufficiently large $n$. A nonzero difference between a tagged ordinary endpoint and an ordinary endpoint has absolute norm at most $\exp((n+j)H+O_\beta(\log n))<p$. The ordinary endpoints and tags themselves also retain their zero status. The prime ideal theorem for the fixed field gives $\gg_\beta X/\log X$ distinct rational primes in $[X,2X)$ with a degree-one reduction. Primes there of order at most $(2X)^{1/3}$ for any such reduction divide the integer $\prod_{k\le(2X)^{1/3}} |N(\beta^k-1)|$, whose logarithm is $O_\beta(X^{2/3}+X^{1/3}\log X)$. Therefore every sufficiently large selected width supplies high-order reducing primes. Under failure of Lehmer take $H<\min(a,(\log 2)/2)$. The usual word box gives $|A|\le\exp(nH+O_\beta(\log n))$, and both alternatives fail on the chosen reductions. Under Lehmer the first alternative holds by the all-prime support criterion. The unproved finite-group assertion concerns the common endpoint at the remaining slow marks.

## How sparse the two tags can be

For the same fixed unit let $W_n$ be the maximal absolute norm of an ordinary endpoint of width $n$. For $b=\lfloor j/2\rfloor$ let $V_{j,s}$ be the largest absolute norm product of a pair $P(\beta),(P+T^b)(\beta)$, where $P$ is an ordinary binary polynomial of degree at most $j$, its bit at $b$ is zero, and $P$ has at most $s$ nonzero digits. If $s\to\infty$ and $s=o(j)$, then
```math
 V_{j,s}=(K^2+o_\beta(1))e^{2jH}s^{2u},
 \qquad W_n\asymp_\beta e^{(n-1)H}n^u .
```
The upper bound for $V_{j,s}$ follows by applying the archimedean end bounds to both tags and using at most $s+1$ digits at neutral places. For the lower bound choose the two end patterns within any fixed error of the maxima at the nonneutral places. Choose the remaining $s-O(1)$ digits in the middle third, excluding $b$, at indices $k$ where $`\mathop{\mathrm{Re}}(z_i^k)>1-\epsilon`$ for every neutral pair. There are $\gg_{\beta,\epsilon}j$ such sites by the same bounded-gap argument. Both tags therefore have real part at least $(1-\epsilon)s-O(1)$ at each neutral embedding. Their middle digits have vanishing effect on the end estimates. Taking the limits and then sending the approximation errors to zero proves the asymptotic. For $W_n$ the same construction with a positive fraction of the $n$ sites, the first and last bits fixed to one, proves the stated lower bound; the middle proportion can depend on the field.

There is a sharper upper constant for ordinary endpoints:
```math
             W_n\le (K\pi^{-u}+o_\beta(1)) e^{(n-1)H}n^u .
```
For each neutral $z$ and any binary word $a$, align a unit complex multiplier with the argument of $a(z)$. Then $|a(z)|$ is at most the sum over $0\le k<n$ of the positive parts of $`\mathop{\mathrm{Re}}(e^{it}z^k)`$ for the aligning $t$. Irrational rotation gives the asymptotic $n/\pi+o(n)$, uniformly in $t$ by equicontinuity and compactness. The nonneutral factors still satisfy the original sharp end bound.

In particular the number of toggled pairs needed for the *family* version can be reduced by restricting to $s=\lceil\sqrt{n/\pi}\rceil$. At $j=\lfloor n/2\rfloor$ the comparison $V_{j,s}>W_n$ holds eventually at every fixed source because $2j\ge n-1$ and $K^2>K$. Thus an alternative sufficient to exponential growth at all slow prime marks is that **every** pair in this sparse family has a common incoming ordinary endpoint. Its size is at most $\exp(O(\sqrt n\log n))$. At a neutral source $u>0$, no pair with $s=o(\sqrt n)$ can exceed the maximum ordinary endpoint norm at this half width. More generally, when $j\sim n/2$, the sign of
```math
             (2j-(n-1))H+2u\log(s/\sqrt n)
```
determines which maximum is larger whenever the displayed expression tends to positive or negative infinity. This gives a matching tradeoff between the degree and the number of occupied sites for this norm test. It compares the two arithmetic maxima; an individual divisibility failure can also have other causes.

## Frequency of norm witnesses among sparse pairs

Take $j=\lfloor n/2\rfloor$, $s=\lceil\sqrt{n/\pi}\rceil$, and choose exactly $s$ sites uniformly in $`[0,j]\setminus\{b\}`$ for $P$. Say the pair is a norm witness if its absolute norm product exceeds $W_n$. For every fixed source with $u>0$ the probability of this event is $\exp(-\Theta_\beta(\sqrt n))$.

For the lower bound prescribe the finitely many occupied end-pattern sites close enough to the end maxima, then choose all other sites in the middle third from the positive-density simultaneous return set with $`\mathop{\mathrm{Re}}(z_i^k)>1-\epsilon`$. Take the fixed $\epsilon$ small enough to preserve the strict margin $K^2>K$. The two tags then exceed the norm budget. If there are $d$ prescribed bits and at least $c_\beta j$ eligible middle bits, the probability is at least
```math
             \binom{\lfloor c_\beta j\rfloor}{s-d}/\binom js
                      \ge \exp(-O_\beta(s+\log j)).
```
The same lower bound works without neutral places by taking every middle bit eligible.

For the upper bound when $u>0$, the lower estimate on $W_n$ and the nonneutral bound for the two tags force $|P(z_i)|\ge c'_\beta s$ for at least one neutral representative at any norm witness, since $|P(z_i)+z_i^b|\le |P(z_i)|+1$ and $s\asymp\sqrt n$. For each fixed $i$ the mean of the sum of the sampled phases is $O_\beta(s/j)$ by the geometric series, including the one excluded position. Its tail at $c'_\beta s$ is at most $4\exp(-c''_\beta s)$. Indeed, reveal the $s$ positions without replacement and use the martingale of the final expected sum. Each real or imaginary increment is bounded by two, since it is a factor at most one times the difference between a sampled coordinate and the previous mean of the unrevealed coordinates. The bounded-increment inequality applies to both signs and coordinates. Taking the union over the fixed neutral pairs proves the bound.

Thus another finite sufficient alternative at slow marks is that all but an $\exp(-\omega(\sqrt n))$ fraction of these sparse one-bit pairs have a common incoming endpoint, with the rate uniform over the marks. The norm witnesses alone produce exponentially small but matching-order exceptional fractions at each fixed neutral source. For sources without neutral places the same sufficient condition follows from the lower probability bound.

The same sampling test has a full range of intermediate scales. For $u>0$ and integer sequences with $\lceil\sqrt{n/\pi}\rceil\le s=o(n)$ the norm-witness probability is
```math
                              \exp(-\Theta_\beta(n/s)).
```
On the upper side, at least one neutral value must have magnitude $\gg_\beta\sqrt n$ by the lower estimate on $W_n$ and the upper bound on both nonneutral products. Apply the same martingale inequality with this threshold. On the lower side, for $s$ bounded by a fixed source-dependent multiple of $\sqrt n$, the preceding forced-site proof applies, at cost $\exp(-O_\beta(s))=\exp(-O_\beta(n/s))$.

For larger $s$, condition first on the two fixed near-maximizing end patterns, including sufficiently long fixed zero guards. This costs at most $O_\beta(1+\log(n/s))$ in negative log probability, since only finitely many bits are prescribed. Further bits after the guards can perturb the nonneutral values by less than the strict margin by the geometric tail bound. The remaining ground set has $J=j-O_\beta(1)$ sites and $s'=s-O_\beta(1)$ sites to be sampled. Partition it into the simultaneous return set $E$, where every neutral real part exceeds $1/2$, and its complement. Let $d=|E|/J$. Bounded gaps give $d\gg_\beta1$. Also $1-d\gg_\beta1$ since the first neutral phase is equidistributed around the circle. At each neutral representative the mean of its real parts on $E$ exceeds $1/2$, and the mean over the entire remaining ground set is $O_\beta(1/J)$.

Condition on selecting between $d s'+B\sqrt n$ and $d s'+B\sqrt n+\sqrt{s'}$ sites in $E$, for a sufficiently large fixed $B$. This event has probability $\exp(-O_\beta(n/s))$ when $s\ge C_\beta\sqrt n$ for sufficiently large $C_\beta$. To verify this lower bound, the hypergeometric counts have variance at most $s'$ and their mode lies within two of $d s'$, as follows by taking the ratio of successive probabilities. Chebyshev's inequality gives total mass at least $3/4$ in the central $O(\sqrt{s'})$ sites and hence mode mass $\gg1/\sqrt{s'}$. For a count $k=d s'+D$ above the mode the ratio of the probability at $k+1$ to that at $k$ is
```math
       \frac{(dJ-k)(s'-k)}
              {(k+1)((1-d)J-s'+k+1)}
       \ \ge\ \exp(-C'_{\beta}(D+1)/s')
```
for $0\le D\le B\sqrt n+2\sqrt{s'}$, by substitution, $d,1-d\gg_\beta1$ and $D/s'$ sufficiently small. Starting within two of the mean only changes a constant. Thus every integer in the chosen interval has at least $\exp(-O_\beta(n/s))/\sqrt{s'}$ mass. Summation proves the claim.

Conditional on each such count the two samples in $E$ and its complement are separately uniform. The resulting mean at each neutral real coordinate exceeds $cB\sqrt n$, for an absolute $c>0$ and all large widths, by comparing the two class means. The conditional variance is $O(s')$ from sampling without replacement in each class. By Chebyshev and a union bound, with probability tending to one all neutral values of both tags have real part greater than $\sqrt n$ for $B$ fixed sufficiently large. The end and toggle contributions have bounded magnitude there. This exceeds the norm budget as before, proving the lower bound. If $u=0$, conditioning on the end patterns alone gives at least the same $\exp(-O_\beta(n/s))$ lower bound.

Consequently a sufficient finite alternative at slow marks is an exceptional fraction at most $\exp(-\omega(n/s))$ for any chosen sparsity in the stated range. For example $s=\lfloor n/\log n\rfloor$ requires a common incoming endpoint for all but a superpolynomially small fraction of these tag pairs. The exponent here concerns samples of prescribed digit positions, so coinciding evaluated tag values receive their sampling multiplicities.
