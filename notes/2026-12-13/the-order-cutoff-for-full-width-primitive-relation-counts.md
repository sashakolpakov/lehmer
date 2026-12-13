# The order cutoff for full-width primitive relation counts

Put $n=\lceil\log_2p\rceil$. Count primitive signed relations on the sites $0,\ldots,n-1$ up to translation and simultaneous sign change. Give a pattern of exponent diameter $s$ weight $1-s/n$, so its contribution equals its number of placements divided by $n$. Let $C_{\rm prime}(f)$ be the infimum of the constants $K$ such that outside a set of primes of relative density zero every multiplier of order at least $f(n)$ has weighted count at most $K^{t-1}$ at every weight $t\ge2$. Write $C_{\rm alg}$ for the corresponding supremum of the unrestricted normalized primitive count bases at nontorsion algebraic units. [Definitions and the full-width transference theorem](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md)

For any $1\le f(n)\le n^{O(1)}$, both weighted and unweighted counts satisfy
```math
 C_{\rm prime}(f)=
 \begin{cases}
 C_{\rm alg},&\displaystyle\liminf_{n\to\infty}\frac{\ln f(n)}{\ln n}\ge1,
 \\ +\infty,&\displaystyle\liminf_{n\to\infty}\frac{\ln f(n)}{\ln n}<1 .
 \end{cases}                                                        \tag{1}
```
In particular the first line allows $f(n)=n^{1-e_n}$ for every prescribed $e_n\ge0$ tending to zero, as well as $f(n)=n$. It also applies to the original order condition $`\mathop{\mathrm{ord}}_p x\ge(\log_2p)^2`$, by bounding that threshold between $(n-1)^2$ and $n^2$. The value and finiteness of $C_{\rm alg}$ are open. [Base-two order condition in the finite-field formulation](https://arxiv.org/pdf/1810.13363#page=2)

## Removing all cyclotomic witnesses near the binary width

If a signed polynomial of degree below $n$ has a cyclotomic factor $\Phi_m$ vanishing at $x$ modulo $p$, its order $q$ divides $m$. Hence $\varphi(q)\le\varphi(m)<n$. Two elementary bounds give
```math
       q\le 2\varphi(q)^2<2n^2,\qquad
       \frac{q}{\varphi(q)}\le1+\log_2q,\qquad
       q\le n(\ln n)^2\quad(n\ \text{sufficiently large}).                 \tag{2}
```
For the first bound use the prime-power factors of $\varphi(q)^2/q$. Only the prime two can contribute a factor below one, and its contribution is at least $1/2$. For the second, the $`i`$th distinct prime divisor of $q$ is at least $i+1$, so their Euler factors telescope to an upper bound of $1+\omega(q)\le1+\log_2q$.

On the dyad $X=2^{n-1}<p<2X$ assume $q\ge n^{1-e_n}$. Set $y=n^{1-e_n}/2$, $z=n(\ln n)^2$. An order satisfying (2) supplies a divisor of $p-1$ in $(y,z]$. Here $y\to\infty$, $y\le\sqrt{2X}$, $2y\le z\le y^2$ eventually, and $u=\ln(z/y)/\ln y\to0$. Ford's shifted-prime upper bound for the shift $-1$, followed by his integer divisor estimate, bounds the exceptional dyadic proportion by $O(u^{\delta}(\ln(2/u))^{-3/2})=o(1)$ with $\delta=1-(1+\ln\ln2)/\ln2>0$. This single exceptional set removes all marked cyclotomic factors in the whole word, at all weights and all the eligible marks. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Earlier shifted-prime exclusion around the word width](../2026-12-09/how-many-radicals-can-stay-near-the-limiting-dissociated-rank.md)

The resultant sieve in the transference theorem now applies to every remaining mark, since each chosen irreducible factor vanishing at the mark is now nontorsion. When $\liminf\ln f(n)/\ln n\ge1$, use $e_n=\max(0,1-\ln f(n)/\ln n)$. The converse direction of that theorem realizes every finite algebraic witness on a positive-density set of primes at orders greater than $\sqrt p/(\ln p)^2$, which eventually exceed any such polynomially bounded $f$. This proves the first line of (1).

## Prime factors of the order below a fixed power of the width

Fix $0<a<b<1$. On the same dyad the fraction of primes for which $p-1$ has a prime factor in $[n^a,n^b]$ tends to
```math
                              1-a/b .                                        \tag{3}
```
Indeed let $D(p)$ count the distinct prime divisors in this interval and take the uniform law on primes of the dyad. For each fixed integer $j\ge1$, expand the falling factorial $(D)_j$ over ordered, distinct prime tuples. Each contributes the progression $p\equiv1\pmod{q_1\cdots q_j}$ with modulus at most $n^{bj}$. Siegel–Walfisz replaces its probability by $1/\varphi(q_1\cdots q_j)$ with total error $o(1)$ even after summing over all tuples. There are at most $n^{bj}$ of them and the progression error saves every fixed power of $\ln X$. By Mertens' reciprocal-prime estimate and summability of $1/q^2$,
```math
            \sum_{\substack{n^a\le q\le n^b \\ q\ {\rm prime}}}\frac1{q-1}
                 \longrightarrow \ln(b/a).
```
Repeated-index terms in its fixed powers contribute $o(1)$ since $\sum_{q\ge n^a}(q-1)^{-2}=o(1)$. Thus $\mathbb E(D)_j\to(\ln(b/a))^j$. Bonferroni's bounds for the probability $D=0$, followed by letting the fixed truncation tend to infinity, prove (3). The same factorial moments give convergence to the Poisson law with mean $\ln(b/a)$. [Siegel–Walfisz theorem, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html) · [Mertens' prime product](https://mathworld.wolfram.com/MertensTheorem.html)

For each of these primes take a multiplier of exact prime order $q\in[n^a,n^b]$. The order is odd eventually. The normalized two-term relations are exactly $1-T^{jq}$ for $1\le j\le J=\lfloor(n-1)/q\rfloor$, as no power of $x$ is $-1$. All are primitive. Their unweighted and weighted counts are respectively
```math
                  J= n/q+O(1),\qquad
                  J-\frac q{2n}J(J+1)=\frac n{2q}+O(1).                       \tag{4}
```
Both diverge uniformly. The original binary subset-sum support $Y_n(x)$ also satisfies
```math
              Y_n(x)\le (\lceil n/q\rceil+1)^q\le(n/q+2)^q,
              \qquad \ln Y_n(x)/n\longrightarrow0 .                         \tag{5}
```
Each exponent class modulo $q$ contributes its multiplicity of chosen sites, an integer between zero and $\lceil n/q\rceil$. For the limit use $q\le n^b$ and $n^{b-1}\ln(n+2)\to0$.

If $f(n)\le n^a$ eventually, (3)–(5) give a positive lower relative density of primes simultaneously crossing any fixed count threshold and having a multiplier with vanishing support exponent. If $\liminf\ln f(n)/\ln n<1$, choose $0<a<b<1$ with $f(n)\le n^a$ along infinitely many $n$. Each corresponding dyad still has proportion $1-a/b+o(1)$ of such primes, and at its upper endpoint it contains asymptotically one half of all primes below that endpoint. The resulting positive upper relative density rules out every finite cutoff in the definition of $C_{\rm prime}(f)$. This proves the second line of (1).

The same moment proof with upper endpoint $n/\ln n$ gives limiting dyadic proportion $1-a$ for a prime divisor in $[n^a,n/\ln n]$. The moduli are at most $n^j$, and the reciprocal-prime sum tends to $\ln(1/a)$. On these primes the weighted count is at least $\tfrac12\ln n-O(1)$, and (5) gives $\ln Y_n(x)/n\le \ln(\ln n+2)/\ln n$ since $\ln(v+2)/v$ decreases for $v>0$. In particular if $f(n)=n^{o(1)}$, these two inequalities hold at an eligible mark on a set of primes of relative density one. Indeed every fixed $a>0$ eventually bounds $\ln f(n)/\ln n$ from above, so the failure proportion on complete dyads has limsup at most $a$. Let $a$ tend to zero. The negligible count on these dyads also gives relative density zero for the failures up to any real endpoint.
