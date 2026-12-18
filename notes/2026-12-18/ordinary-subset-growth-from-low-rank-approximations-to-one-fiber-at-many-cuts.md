# Ordinary subset growth from low-rank approximations to one fiber at many cuts

At an odd prime $p$ put $n=\lceil\log_2 p\rceil$ and take $x\in\mathbb F_p^\times$ of order at least $n$. Give the first $n$ powers independent fair binary digits $B_i$ and let $Y$ count the distinct endpoints. For any nonempty endpoint fiber $`F\subseteq\{0,1\}^n`$ put $D_F=\ln(2^n/|F|)$. For each cut $1\le i<n$ flatten the indicator of $F$ into a matrix with the first $i$ bits as row index and the remaining bits as column index. Let $\Lambda_i(L)$ be the fraction of its squared Frobenius norm captured by its largest $L$ singular values. The best rank-$`L`$ approximation at each cut may be chosen independently.

**Theorem.** There is an absolute $C$ such that for every positive integer $L$,

~~~math
    \sum_{i=1}^{n-1}\Lambda_i(L) \le C L^{2/3}(1+D_F).
    \tag{1}
~~~

If all unordered pair sums of the powers in the window are distinct, allowing repetitions, one may replace $L^{2/3}$ by $L^{2/5}$. In particular for a largest fiber, without testing any pair sums,

~~~math
     \ln Y\ \ge\ \min\left\{\frac{n}{55},
         \frac{\sum_{i=1}^{n-1}\Lambda_i(L)}{C L^{2/5}}-1\right\}.
     \tag{2}
~~~

Indeed $D_F\le\ln Y$ for such a fiber. Failure of the pair-sum condition gives a nonzero relation of coefficient cost at most four in the original window, which already gives $\ln Y>n/55$. [All-prime growth from an equal pair sum](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Hence, if on $\delta n$ cuts the best rank-$`L`$ approximations to one largest fiber capture a fraction at least $\kappa$ of its squared norm, the original set has a positive exponential growth rate for every fixed $\delta,\kappa>0$ and fixed $L$. For a conditional upper bound, if $\ln Y\le n/55$ and $\Lambda_i(L)\ge\kappa$ on $\delta n$ cuts, then $L\ge(c\delta\kappa n/(1+\ln Y))^{5/2}$ with an absolute $c>0$. No assumption on order beyond the stated lower bound enters (1) or (2).

## The independent walk and its moving target sets

Write $W_i=\sum_{j<i} B_j x^j$. From any present state, the law $j$ steps later is the $j$-site law translated and multiplied by a nonzero scalar. For every $j\le n$, if $h=1$, or if $h=2$ under the pair-sum hypothesis, its largest atom obeys

~~~math
        \beta_j \le \frac1p+Cj^{-(h+1/2)}.
        \tag{3}
~~~

To verify this, put $`f(a)=\sum_{\ell<j}\|a x^\ell/p\|_{\mathbb R/\mathbb Z}^2`$, using integer representatives in the numerator. On $`A_{cj}=\{a:f(a)\le cj\}`$ the real part of $\sum_{\ell<j}\exp(2\pi i a x^\ell/p)$ is at least $j/2$ for sufficiently small absolute $c>0$. Orthogonality bounds the $`2h`$th moment summed over $a$ by $2pj^h$. For $h=1$ the powers are distinct. For $h=2$ each ordered pair sum has at most two representations. Thus $|A_{cj}|\le 2^{2h+1}p/j^h<p$ once $j$ is sufficiently large.

For $0<t\le cj$ the triangle inequality gives $kA_t\subseteq A_{cj}$ for $k=\lfloor\sqrt{cj/t}\rfloor$. Cauchy–Davenport therefore gives $|A_t|\le 1+C p j^{-h-1/2}\sqrt t$. Fourier inversion bounds the largest atom by $p^{-1}\sum_a\exp(-2f(a))$ since $`|\cos(\pi u)|\le\exp(-2\|u\|_{\mathbb R/\mathbb Z}^2)`$. Integrate the bound for $|A_t|$ against $2e^{-2t}dt$, using $|A_t|\le p$ on the remaining tail. This gives (3) after increasing $C$ to absorb small $j$.

Take arbitrary deterministic target sets $A_i\subseteq\mathbb F_p$ of size at most $L$ and let $N=\sum_{i=1}^{n-1}\mathbf1_{W_i\in A_i}$. From any time and state the conditional expected number of future hits is at most

~~~math
   G=\sum_{j=1}^n\min(1,L\beta_j)\ll L^{1/(h+1/2)} .
~~~

Indeed write $a=h+1/2$. The sum with upper bounds $\min(1,CL j^{-a})$ costs $O(L^{1/a})$ by splitting at $L^{1/a}$. For $L<n^a$, the additional term $nL/p\le n^{a+1}/p$ is bounded absolutely since $p>2^{n-1}$. For $L\ge n^a$ the total number of times is at most $L^{1/a}$.

From a stopping time with its past fixed, the new bits are still independent. Markov's inequality therefore bounds the probability of at least $m=\lceil 2G\rceil+1$ further hits by $1/2$. Restart after each successive group of $m$ hits. Induction gives $\Pr(N\ge jm)\le2^{-j}$ for each integer $j\ge1$. On an event of probability $e^{-D}$ this tail gives conditional expected hits $O(m(1+D))$ by summing $\min(1,e^D2^{-j})$.

## Singular values and cyclic rotations

Suppose $F$ is the fiber with endpoint $y$. For every feasible prefix value $u$ at cut $i$, its rows and the suffixes completing it make an all-ones rectangle. Different feasible values have disjoint rows and columns. Its one nonzero squared singular value is the number of words in the rectangle. Since the squared Frobenius norm is $|F|$, the squared singular value divided by $|F|$ is precisely $\Pr(W_i=u\mid F)$. Taking $A_i$ to be the $L$ most likely prefix values under this conditioning gives $\mathbb E(N\mid F)=\sum_i\Lambda_i(L)$. The moving-target estimate now gives (1). An exact deterministic read-once branching program recognizing the fiber with at most $L$ live states at a given cut has rank at most $L$ there. For a deterministic program, each state contributes one rectangle consisting of its arriving prefixes and its accepting continuations. Thus bounded width on a positive fraction of levels of such a program is one concrete sufficient condition for (2).

The moving-list test can also be expressed by rotating the original words. Move the first $i$ low-order bits to the end and call the resulting left cyclic shift $\sigma^i$. Its endpoint satisfies

~~~math
               x^i T(\sigma^i B)=T(B)+(x^n-1)W_i,
               \qquad T(B)=W_n .
~~~

If $x^n\ne1$, conditioning on $T(B)=y$ makes the values at rotation $i$ an affine bijective image of the possible $W_i$. Thus (1) applies with the same constants to the expected number of agreements on $F$ with any prescribed lists of $L$ rotation values. For instance, if at least $\eta$ of the words of a largest fiber agree with prescribed rotation values at least $\delta n$ times, (2) with $L=1$ gives $\ln Y\gg\eta\delta n- O(1)$, or the stronger tail version $\ln Y\ge c\delta n-\ln(2/\eta)$ with an absolute $c>0$ after adjusting constants. The latter follows directly from the unconditioned hit tail. At $x^n=1$ the rotation equation determines every rotated endpoint from $y$ alone, while the cut singular-value theorem still applies.

The earlier conditioned difference-walk bound averages the probability that two colliding words agree separately at a cut. Here the target values may move with the cut, and (1) controls each individual fiber, with the Sidon improvement available simultaneously at all slow multipliers. The lower bound (2) covers inputs with this concentration. It supplies no uniform lower estimate on the sum of the captured masses for arbitrary multipliers. [Paired-word return estimate](../2026-12-12/how-often-an-ordinary-collision-splits-at-an-intermediate-prefix.md)

## A nearly logarithmic cost for the rank

For $v\ge0$ put $f(v)=(\ln(e^e+v)/\ln\ln(e^e+v))^3$ and $\ell=\ln(2L)$. Uniformly over every eligible prime and every fiber one has the stronger estimate

~~~math
      \sum_{i=1}^{n-1}\Lambda_i(L)
            \le C(1+D_F)\,\ell f(\ell).
      \tag{4}
~~~

In particular if $\Lambda_i(L)\ge\kappa$ on $\delta n$ cuts of a largest fiber, set $T=\delta\kappa n/(1+\ln Y)$. For all sufficiently large $T$,

~~~math
                L\ge \tfrac12\exp\!\left(\frac{cT}{f(T)}\right).
      \tag{5}
~~~

Indeed (4) gives $\ell f(\ell)\ge cT$. Either $\ell\ge T$ or monotonicity gives $f(\ell)\le f(T)$, proving (5). On inputs with small growth exponent, a rank growing only polynomially in its reciprocal therefore captures a vanishing average fraction as that exponent tends to zero.

The arithmetic input is the uniform dissociation theorem for all $1\le j\le n$ at the same prime. At least $cj/f(j)$ of the $j$ sites have all binary sums distinct. Its hypotheses hold with $j\le2\ln p$ and $\mathop{\mathrm{ord}}_p(x)\ge j$ for every sufficiently large prime here. Fixing the digits outside these sites proves $\beta_j\le\exp(-c'j/f(j))$. The finitely many smaller primes can be absorbed by enlarging the absolute constant in (4). [All-width dissociation, first step of the logarithmic-width theorem](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

It remains to bound the expected hits before conditioning. Take $J=\lceil K\ell f(\ell)\rceil$ for a sufficiently large fixed $K$. For each fixed $K$, $f(J)/f(\ell)\to1$ as $\ell\to\infty$. Uniformly for $u\ge0$ and large $J$, the logarithms in $f$ give $f(2^{u+1}J)\le C(1+u)^3 f(J)\le C'2^{u/2} f(J)$ with absolute constants. Thus on $2^u J\le j<2^{u+1}J$ we have $c'j/f(j)\ge 2^{u/2}2\ell$ for sufficiently large $K$ and then sufficiently large $\ell$. The indices below $J$ cost at most $J$. The remaining dyadic intervals together cost at most $J\sum_{u\ge0}2^u L\exp(-2^{u/2}2\ell)\ll J$. Bounded $\ell$ are covered by summability of $\exp(-c'j/f(j))$. Substitution of $G\ll\ell f(\ell)$ in the stopping-time estimate proves (4).

## Expected visits to one fixed set

For an integer $L\ge2$, let $V(L)$ be the supremum, over the eligible primes and multipliers above and the sets $A\subseteq\mathbb F_p$ of size at most $L$, of

~~~math
                    \sum_{i=1}^{n}\Pr(W_i\in A).
~~~

The walk starts at zero. Here the same set is used at every time, without conditioning on the endpoint. The preceding estimate gives $V(L)\ll \ell f(\ell)$. Taking $A=\mathop{\mathrm{supp}}W_n$ gives $V(Y)\ge n$ because every shorter prefix lies in the full support. In particular $V(L)\ll\ln L$ for every $L$ would prove uniform exponential growth. Conversely, if $\ln Y\ge cn$ uniformly at the natural prime widths, submultiplicativity gives $\ln Y_j\ge cn/\lceil n/j\rceil\ge cj/2$ throughout each window, where $Y_j=|\mathop{\mathrm{supp}}W_j|$. The lexicographically least representatives of distinct sums have VC dimension at most the size of the largest dissociated set: a collision on a shattered set would allow the larger pattern on it to be replaced in a least representative. The Sauer–Shelah bound therefore gives at least $c'j$ dissociated sites at each $j$ for some $c'>0$. This gives $\beta_j\le2^{-c'j}$ and $V(L)\ll\ln L$. Finitely many small primes may be absorbed in the constants. [Shattering argument for arbitrary lists](../2026-12-15/disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-lower-bound-for-every-list)

It also suffices to control this fixed-target occupation time on any unbounded sequence of set sizes. Write $h=\inf_P\ln M(P)$ over minimal polynomials of nontorsion algebraic units. With $1/0=+\infty$,

~~~math
                     \liminf_{L\to\infty}\frac{V(L)}{\ln L}\ \ge\ \frac1h .
      \tag{6}
~~~

Fix such a unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)<\ln2$. Its native subset sums at width $m$ number at most $C_d m^d e^{mH}$. Indeed their moduli at each embedding are at most $m\max(1,|\sigma(\alpha)|^m)$. Partition the real coordinates, taking both coordinates of a complex pair once, into boxes of side $1/3$. Two different algebraic integers in the same box would have all conjugate differences of modulus less than one, contradicting their nonzero integral norm. The number of boxes meeting the embedding bounds is at most the stated quantity.

For fixed $0<\epsilon<1$ take $m=\lfloor(1-\epsilon)\ln L/H\rfloor$. At all sufficiently large $L$ the native support has at most $L$ members. Take a sufficiently large prime having a root $x$ of the minimal polynomial of $\alpha$ with natural width $n\ge m$. There are arbitrarily large such primes by Schur's theorem on prime divisors of polynomial values. At every such sufficiently large prime the order exceeds $n$, since an order $j\le n$ would give $p\mid N(\alpha^j-1)$ with $0<|N(\alpha^j-1)|\le2^d e^{nH}<p$. The scalar image of the width-$`m`$ native support contains every modular prefix endpoint through time $m$. Taking this image as the single target gives $V(L)\ge m$. Let $\epsilon$ tend to zero and $H$ decrease to the infimum, which lies below $\ln2$ already at the degree-ten benchmark. This proves (6).

Thus $\liminf_{L\to\infty}V(L)/\ln L\le K<\infty$ would give the explicit positive gap $h\ge1/K$. The remaining factor $f(\ln(2L))$ in the established upper bound grows with $L$. The logarithmic upper bound along even one unbounded sequence remains open.

## The lower bound from Shannon entropy

Let $H_k(\alpha)$ denote the Shannon entropy in natural logarithms of the sum of the first $k$ fair bits weighted by the powers of a nontorsion algebraic unit $\alpha$. Disjoint blocks are independent and the endpoint is a function of their two sums, so $H_{k+l}(\alpha)\le H_k(\alpha)+H_l(\alpha)$. Define
~~~math
 b_{\rm Sh}=\inf_\alpha\lim_{k\to\infty}\frac{H_k(\alpha)}k
           =\inf_{\alpha,k}\frac{H_k(\alpha)}k .
~~~
The support estimate in the proof of (6) gives $b_{\rm Sh}\le h$. In fact
~~~math
                  \liminf_{L\to\infty}\frac{V(L)}{\ln L}
                         \ \ge\ \frac1{b_{\rm Sh}}\ \ge\ \frac1h .
                  \tag{7}
~~~

Fix $\alpha,k$ and $\varepsilon>0$. Let $\mu$ be the native $k$-site block sum law, with entropy $H_k=H_k(\alpha)$. For $r$ independent block outcomes, keep the sequences whose product probability is at least $\exp(-r(H_k+\varepsilon))$. At most $\exp(r(H_k+\varepsilon))$ sequences qualify, and their total mass tends to one by the weak law for the independent finite-valued variables $-\ln\mu(B)$ with $B\sim\mu$. At time $i=rk+t$, $0\le t<k$, these sequences and all choices of the last $t$ bits give a native set of size at most $2^k\exp(r(H_k+\varepsilon))$. The endpoint is the sum of the block outcomes with their prescribed powers of $\alpha^k$, followed by the final partial block.

For $0<\eta<1$ put $m=\lfloor(1-\eta)k\ln L/(H_k+\varepsilon)\rfloor$. The union of these endpoint sets for $1\le i\le m$ has cardinality at most $m2^k L^{1-\eta}\le L$ for all sufficiently large $L$. It captures probability $1-o(1)$ at every time between $\sqrt m$ and $m$, uniformly since the minimum number of complete blocks there tends to infinity. The target is one fixed set across all these times.

For arbitrary fixed $\alpha$, arbitrarily large eligible scalar reductions exist. The primes splitting completely in the splitting field of its minimal polynomial have positive density. In $X<p\le2X$, a prime where any root has order at most $\lceil\log_2 p\rceil$ divides the product of the nonzero integer norms $N(\alpha^j-1)$ for $1\le j\le\lceil\log_2(2X)\rceil$. Its log absolute value is $O_\alpha((\ln X)^2)$ by the norm estimate above. Thus $O_\alpha(\ln X)$ primes in the dyad are excluded, a set of density zero. Choose a remaining split prime large enough that its natural width is at least $m$. Reducing the union to this prime preserves its cardinality upper bound and all the captured probabilities as lower bounds. [Chebotarev's theorem for completely split primes](https://math.berkeley.edu/~apaulin/NumberTheoryNotes.pdf#page=36)

Consequently $V(L)\ge(1-o(1))m$. Divide by $\ln L$, let $\eta,\varepsilon$ tend to zero and take the supremum over $\alpha,k$ to prove (7), including when $b_{\rm Sh}=0$.
