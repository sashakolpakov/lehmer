# Two prescribed binomial steps into one ordinary endpoint

Let $n=\lfloor\log_2 p\rfloor$, $x\in\mathbb F_p^\times$ have order above $p^{1/3}$, and $A_n$ be the nonzero sums of subsets of $1,x,\ldots,x^{n-1}$. Use the prescribed consecutive index pair
```math
       j=\left\lceil n/2+(\log n)^2\right\rceil,\qquad j+1 .
```
Lehmer's conjecture is equivalent to the existence of $a>0$ such that, at every sufficiently large such mark, at least one of the following holds:
 
- The subset sums have $|A_n|\ge e^{an}$.
- There is an element of $A_n\cap(1+x^j)A_n\cap(1+x^{j+1})A_n$.

The second alternative asks for one vertex with both specified incoming multiplicative steps. If one takes exponents $i,i+1$ with $i\ge2$ and $2i+1<n$, the same intersection always contains $(1+x^i)(1+x^{i+1})$: its four sites are distinct and fit in the original window. The mark order ensures neither tag is zero for large $p$. The statement above tests the opposite side of that degree boundary. A lower bound ensuring this one vertex at every remaining slow mark is unproved.

## Why two simultaneous arrivals exclude a small fixed source

Fix a nontorsion algebraic unit $\beta$ with $H=\log M(\beta)>0$, and let $K=\mathbb Q(\beta)$. Write $U_i=1+\beta^i$. For all $i$,
```math
            \log |N_{K/\mathbb Q} U_i|=iH+O_\beta(\log(2i)).
```
At an expanding modulus factor out $\beta_v^i$, and at a contracting one the log is bounded. At a neutral conjugate $z$, which cannot be torsion, the fixed-conjugate lower bound for $|1-z^{2i}|$ from the theorem on linear forms in logarithms gives the assertion after using $|1-z^i|\le2$. [Stewart, estimates for cyclotomic values](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/aa155-4-05.pdf)

The gcd ideal of $U_j,U_{j+1}$ divides $(\beta^2-1)$, since each divides the corresponding $\beta^{2j}-1$ or $\beta^{2(j+1)}-1$, and subtracting $\beta^2$ times the former from the latter gives $\beta^2-1$. Thus their ideal least common multiple has log norm at least $(2j+1)H-O_\beta(\log n)$. This exceeds $nH+O_\beta(\log n)$ for large $n$ because $(2j+1-n)H$ grows on the scale $(\log n)^2$ for the fixed source. Every nonzero ordinary endpoint has absolute norm at most $\exp(nH+O_\beta(\log n))$. Therefore no such endpoint can be divisible by both tags in the maximal order. This argument works also for $j=n/2+s_n+O(1)$ with $s_n/\log n\to\infty$ and $j+1<n$.

If $2H<\log2$, the native nonexistence transfers to every sufficiently large degree-one reduction at natural width. A modular equality $w=(1+x^i)u$ compares one lifted endpoint with the product of a width-$`n`$ endpoint and a binomial of degree $i<n$. Every nonzero such difference has norm at most $\exp(2nH+O_\beta(\log n))<p$ and so cannot vanish at the reducing prime. All nonzero endpoints remain nonzero after reduction.

Under Lehmer the all-prime ordinary-support criterion supplies the first alternative. If Lehmer fails, fix a nontorsion unit of log measure below $\min(a,(\log2)/2)$. Arbitrarily large primes admit its degree-one reduction of order above $p^{1/3}$. Along these primes the embedding box gives $|A_n|\le\exp(nH+O_\beta(\log n))<e^{an}$ eventually, and the lift just proved excludes the second alternative as well. This proves the equivalence. [Ordinary support criterion and high-order reducing primes](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

## An alternative if the common target may be any residue

The same equivalence holds if the second alternative is replaced by nonemptiness of
```math
    (1+x^{n-3})A_n\ \cap\ (1+x^{n-2})A_n\ \cap\ (1+x^{n-1})A_n .
```
Here the common target can be any nonzero residue. Natively the binomial tags have total log norm $(3n-6)H+O_\beta(\log n)$. Pairwise ideal gcds have bounded norm, since the corresponding exponents differ by at most two and their common ideals divide $(\beta^{2\gcd(i,i')}-1)$. Consequently their ideal least common multiple has log norm $3nH-O_\beta(\log n)$. A single tag times an ordinary endpoint has log norm at most $2nH+O_\beta(\log n)$, yielding a contradiction at large width. The same degree-two-product comparison transfers arbitrary modular tagged equalities. Two tags with no condition on the target would always work by taking the product of the tags themselves. [Whole intervals of two-site steps](the-incidence-graph-of-ordinary-endpoints-and-coprime-binary-tags.md#a-source-obstruction-for-all-two-site-tags-in-the-last-half-of-the-prefix)

## A three-site version with an elementary norm estimate

There is another pair of ordinary steps with the same equivalence and an elementary source obstruction. Keep the same prescribed $j$ and use $V_i(x)=1+x^i+x^{i+1}$ for $i=j,j+1$. The second alternative becomes $A_n\cap V_j(x)A_n\cap V_{j+1}(x)A_n\ne\varnothing$. A zero step cannot satisfy this alternative because zero was omitted from $A_n$.

At a fixed nontorsion unit $\beta$, write $V_i=1+(1+\beta)\beta^i$. At every neutral conjugate $z$,
```math
  |1+(1+z)z^i|\ge \big||1+z|-1\big|>0 .
```
Indeed $|z|=|1+z|=1$ forces $z$ to be a primitive cube root of unity, which cannot be a conjugate of $\beta$. At contracting places $V_i$ tends to one. At expanding places $\log|V_i|=i\log|\beta_v|+O_\beta(1)$, since $1+\beta_v\ne0$. Thus $\log|N V_i|=iH+O_\beta(1)$ at large $i$ without a lower bound for linear forms in logarithms. Also $V_{j+1}-\beta V_j=1-\beta$, so the common ideal divisor divides the fixed nonzero ideal $(1-\beta)$. The log norm of the least common multiple is at least $(2j+1)H-O_\beta(1)$, too large for any one ordinary endpoint as above. The finite transfer and the proof of equivalence then use precisely the same degree and order bounds.

## How much cyclotomic degree all incoming binomial steps can occupy

For a nonzero endpoint $t$ in the prime field put
```math
  J_t=\{1\le i\lt n:1+x^i\ne0,\ t/(1+x^i)\in A_n\},\qquad
  D_t=\deg\mathop{\mathrm{lcm}}_{i\in J_t}(1+T^i)
```
over $\mathbb Q[T]$, taking zero degree for an empty list. At every fixed nontorsion algebraic unit $\beta$ the corresponding native statistics satisfy, for every fixed $\eta>0$,
```math
          \max_{t\in A_n}D_t\le n+O_{\beta,\eta}(n^{1/2+\eta}).
```
The estimate transfers to all sufficiently large degree-one reductions at natural width whenever $2H<\log2$. Thus another equivalent sufficient alternative to large ordinary support is the existence of a single ordinary endpoint with $D_t\ge n+n^{0.51}$, by choosing $\eta<0.01$ in the fixed-source estimate. The exponent $0.51$ may be replaced by any fixed exponent greater than $1/2$.

For $d\le2n$ write $B_d$ for the part of the ideal $(\Phi_d(\beta))$ consisting of prime ideal factors at which the residue of $\beta$ has multiplicative order exactly $d$. These ideals are pairwise coprime as $d$ varies. Uniformly in $d$,
```math
 \log NB_d = H\varphi(d)+O_\beta(\tau(d)\log(2d)),
```
where $\tau$ counts positive divisors. Indeed $\log|N(\beta^j-1)|=jH+O_\beta(\log(2j))$ by the same archimedean argument as for $U_j$. The cyclotomic product formula and Möbius inversion give the stated estimate before removing the prime ideals of residue order below $d$.

Here are details for the removal. A prime ideal $\mathfrak p$ of residue characteristic $q$ dividing $\Phi_d(\beta)$ has residue order equal to the prime-to-$`q`$ part $r$ of $d$, by reduction of cyclotomic polynomials. If $q\mid d$, write $d=r q^a$ with $a\ge1$. The valuation of $\Phi_d(\beta)$ is the valuation increase from $\beta^{r q^{a-1}}-1$ to $\beta^{r q^a}-1$, since every other new cyclotomic factor at this stage has a different prime-to-$`q`$ index. This increase equals $v_{\mathfrak p}(q)$ once the starting valuation is greater than $v_{\mathfrak p}(q)/(q-1)$, by the binomial expansion. For all $q>[K:\mathbb Q]+1$ this holds for every positive starting valuation. For each remaining prime ideal, $r$ is fixed and the starting valuation increases by at least one at each stage, so the finitely many earlier differences can be absorbed into a fixed constant depending on $\beta$. Thus the log norm deleted is $O_\beta(1)+[K:\mathbb Q]\sum_{q\mid d}\log q=O_\beta(\log(2d))$. This proves the estimate.

The polynomial lcm is a product of distinct cyclotomic polynomials with indices in a set $E\subseteq[1,2n]$. Its degree $D$ is $\sum_{d\in E}\varphi(d)$. Each ideal $B_d$, for $d\in E$, divides $(t)$ since at least one of the incident binomials has $\Phi_d$ as a factor. The total number of indices is $O(\sqrt D)$: the elementary bound $`\#\{q:\varphi(q)\le y\}=O(y)`$ implies that the sum of any $h$ different totients with their indices distinct is $\gg h^2$. The maximal divisor estimate gives $\max_{d\le2n}\tau(d)\log(2d)=O_\eta(n^\eta)$ for every fixed $\eta>0$. Therefore
```math
    nH+O_\beta(\log n)\ \ge\ \log|Nt|
       \ \ge\ \sum_{d\in E}\log NB_d
       \ \ge\ H D-O_{\beta,\eta}(\sqrt D\,n^\eta).
```
First take $\eta<1/2$ to obtain $D=O_\beta(n)$ at large width, then substitute this bound back with any required positive $\eta$. A modular tag incidence lifts by the same comparison of two ordinary factors as before. [Elementary totient counting bound](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md#counting-divisors-of-a-formal-product)

For a bounded list of at most $k$ labels, the sharper bound $D\le n+O_{\beta,k}(\log n)$ holds. To see this, for a nonempty sublist of indices of gcd $g$, if all have the same 2-adic valuation, the gcd ideal of their binomial values is $(1+\beta^g)$. All indices divided by $g$ are odd, so this element divides all the values. Conversely take integers $c_i$ with $\sum c_i i=g$. Then $\sum c_i$ is odd, and modulo the common ideal one has $\beta^g=(-1)^{\sum c_i}=-1$, using invertibility of $\beta$. When the 2-adic valuations differ, the common ideal divides $(2)$: the same Bézout argument gives $\beta^g=\pm1$ in the quotient, while some even power of this element must equal $-1$. The formal gcd is respectively $T^g+1$ or one by the same argument over $\mathbb Q[T]$. Inclusion–exclusion for the log norm of the lcm, using minima and maxima of the individual valuations, now gives $HD+O_\beta(2^k\log(2n))$. This bound in particular recovers the test with two prescribed consecutive labels.
