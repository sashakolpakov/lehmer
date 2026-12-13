# Typical ordinary endpoints as shifts of large product fibers

Let $\beta$ be a fixed nontorsion algebraic unit, $K=\mathbb Q(\beta)$, $H=\log M(\beta)>0$. Write $A_n$ for the distinct sums of subsets of its first $n$ powers, including zero. Suppose its ordinary support is saturated in the sense that $\inf_j j^{-1}\log |A_j|=H$. Fix an integer $l\ge2$. For a uniformly random *distinct endpoint* $w\in A_n$, let $P_l(w)$ be the largest number of ordered $l$-tuples in $(A_n-w)^l$ with one common nonzero product. Then
```math
             \frac{\log n}{n}\log P_l(w)
                         \longrightarrow l(\log l)H
                         \quad\text{in probability}.
```
The same limit holds deterministically for the maximum multiplicity on the signed subset sums $A_n-A_n$. The upper estimates are uniform in every $w\in A_n$. At $lH<\log2$ these results transfer to every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$.

For each fixed $0<\theta<1$, write $T_{n,l}(w,\theta)$ for the number of distinct nonzero targets having at least $\exp(\theta l(\log l)nH/\log n)$ ordinary ordered factorizations after shifting every factor by the same $w$. Then also
```math
         \frac{\log T_{n,l}(w,\theta)}{n}
                      \longrightarrow l(1-\theta)H
                           \quad\text{in probability}.
```
Here $\log0$ may be read as minus infinity. The construction needs no uniform mixing estimate modulo a divisor. It uses the occupation of the residue class already containing the sampled endpoint. [Related unshifted consecutive-block construction](ordinary-binary-products-from-divisibility-in-consecutive-blocks.md)

## The occupation count

Choose $0<\eta<1$ and let $k$ be a multiple of $l$ with $k=\eta l nH/\log n+O_l(1)$. Choose $k$ distinct narrow-principal prime ideals of norms in $[X,2X]$, with $X=C_K k\log(2k)$, using the prime ideal theorem in the narrow class. Thus $\log X=\log n+O_{K,\eta,l}(1)$. Take generators $a_i$ whose archimedean log moduli are $d^{-1}\log X+O_K(1)$ at each place, by Dirichlet unit balancing, where $d=[K:\mathbb Q]$. For an ordered partition $(I_1,\ldots,I_l)$ of the primes into blocks of size $k/l$, put $b_j=\prod_{i\in I_j}a_i$. Each $b_j$ has
```math
                 \log |N b_j|=\eta nH+O_K(k+1).
```
The product of all the $b_j$ is fixed. Label the partition by the unit-width intervals containing every archimedean log modulus of its $l$ products. Only polynomially many interval lists occur. Keep the largest family of partitions with one fixed list. Its size $D$ satisfies $\log D\ge k\log l-O_{K,l}(\log n)$ by the multinomial formula. [Prime supply and balancing](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

Write $Y=|A_n|$. For any fixed $b=b_j$, reducing the endpoints in $\mathcal O_K/b\mathcal O_K$ gives at most $|Nb|$ residue classes. For $0<\delta<1$, at most $\delta Y$ endpoints are in classes containing fewer than $\delta Y/|Nb|$ points. Consequently for a uniform $w\in A_n$, the expected fraction of the retained partitions failing this occupancy in any one of their $l$ classes is at most $l\delta$. With probability at least $1-\sqrt{l\delta}$, at most a fraction $\sqrt{l\delta}$ of partitions fail. Take $\delta=1/\log(n+2)$. For every remaining partition and every $j$, there are at least $\delta Y/|Nb_j|-1$ nonzero scalars $g\in\mathcal O_K$ with $w+g b_j\in A_n$. This follows by subtracting the one choice equal to $w$ and dividing each other difference by $b_j$. Since $Y\ge e^{nH}$ and $\eta<1$, the subtracted one is negligible uniformly.

For a given $j$, all its allowed scalars, across the retained family and every shift, lie in a common product of archimedean balls. Divide the upper word-difference radii by the smallest modulus of $b_j$ in the prescribed log intervals. The product of their weighted radii is $O_K(e^{nH}(1+n)^u/|N b_j|)$ for every retained partition, where $u$ is the real dimension of the neutral places. A lattice packing bound gives the same upper bound plus a constant for the number $G_j$ of nonzero algebraic integers in the box: the product of radii bounds the absolute norm, and differences of integral points have absolute norm at least one. The fraction of the $G_j$ choices accepted by each good partition is at least $n^{-O_{K,l}(1)}$. Thus independent uniform scalars in the $l$ boxes realize, in expectation, at least $Dn^{-O_{K,l}(1)}$ of the ordered partitions for each typical $w$. For fixed scalars all realized tuples have the common nonzero product $\prod_j g_j\prod_i a_i$. Distinct partitions yield distinct ordered tuples by ideal factorization. Letting $\eta$ increase to one gives the lower bound for $P_l(w)$ in probability.

For the target count, a fraction at least $n^{-O_{K,l}(1)}$ of scalar tuples realizes at least $Dn^{-O_{K,l}(1)}$ partitions. This follows since the count never exceeds $D$ and its mean has that lower order. Each individual box has at least $\exp((1-\eta)nH-O_K(k+\log n))$ choices by the good occupancy count. Hence there are at least $\exp((l(1-\eta)H-o(1))n)$ successful scalar tuples. Their scalars have integral norms and bounded archimedean log moduli of size $O_K(n)$. In particular each fixed scalar product has at most $\exp(O_{K,l}(n/\log n))$ representations by such tuples, by the ideal allocation and unit bound below. Choose $\eta>\theta$ to exceed the required multiplicity cutoff and then decrease $\eta$ to $\theta$. This proves the lower target count.

## Uniform upper estimates

The log absolute norm of any nonzero element of $A_n-A_n$ is at most $nH+O_K(\log n)$. The archimedean log moduli are bounded in magnitude by $O_K(n)$ by integrality and the word bounds. Each product has norm at most $\exp B$ with $B=l nH+O_{K,l}(\log n)$. Each ideal has $n^{O_{K,l}(1)}$ possible generators at the relevant archimedean bounds. For the integral ideal divisor count of order $l$, a prime power of exponent $e$ permits $\binom{e+l-1}{l-1}$ allocations, at most $l^e$. Prime ideals of norm at most $B/(\log B)^3$ cost $o(B/\log B)$ in the log count, using the polynomial-in-$`e`$ local bound. The remaining exponents sum to at most $(1+o(1))B/\log B$. This proves the uniform maximum upper bound.

For completeness, the number of ideals of norm at most $e^B$ with log allocation count at least $\theta(\log l)B/\log B-o(B/\log B)$ is at most $\exp((1-\theta+o(1))B)$. Split at $Q=B/(\log B)^3$ as before. The part supported on primes of norm $\le Q$ admits at most $\exp(o(B))$ choices by counting each exponent up to $O(B)$. If the remaining total number of prime factors with multiplicity is $s$, the cutoff implies $s\ge(\theta-o(1))B/\log B$. Fix $0<\tau<1$ and $a>1$ and put $v=(1-\tau)\log B$. Rankin's bound for the count of the large-prime parts is
```math
   \exp(a B-v(\theta-o(1))B/\log B)
       \prod_{N\mathfrak p>Q}
                  (1-e^v (N\mathfrak p)^{-a})^{-1}.
```
The Euler product has log $o(B)$: its largest local parameter tends to zero, and the sum of parameters is at most $B^{1-\tau}\sum_{\mathfrak p}(N\mathfrak p)^{-a}=o(B)$. Let $a\downarrow1$ and $\tau\downarrow0$ for the stated exponential rate. The archimedean generator count for product targets and their possible factors is polynomial, preserving this estimate. This bounds $T_{n,l}(w,\theta)$ uniformly, and completes both limits.

Signed endpoints contain every translate $A_n-w$ for $w\in A_n$ and obey the same upper estimates. At reducing primes the norm of any nonzero difference between two compared products of signed endpoints is at most $\exp(l nH+O_{K,l}(\log n))<p$ if $lH<\log2$. All the shifted and signed product comparisons consequently hold there, including exclusion of a zero factor. For $l=2$ a single $w$ and product $t$ describe the involution $u\mapsto w+t/(u-w)$ on the original endpoints. An absolute lower bound on the $n/\log n$ scale for such an overlap at every slow high-order multiplier would suffice for Lehmer by the existing uniform upper estimates at small fixed sources. The coefficient for the present typical shifts is source-dependent. [Finite projective test and divisor upper bound](split-and-nonsplit-projective-graphs-on-the-ordinary-subset-sums.md)

## A uniform multiplicative walk after a typical shift

Put $`S_w=(A_n-w)\setminus\{0\}`$. For a finite symmetric set $D$ of nonidentity multipliers in $K^\times$, let $\rho_D$ be the largest eigenvalue of the uniform walk on $D$ killed upon leaving $S_w$, and set $Q(S_w)=\sup_D |D|\rho_D^2$. Write $t_n=n/\log n$. At every saturated source as above, for each $\varepsilon>0$ there is a $c>0$ such that for all sufficiently large $n$
```math
   \Pr_w\!\left(\left|t_n^{-1}\log Q(S_w)-2H\log2\right|>\varepsilon\right)
                    \le e^{-c t_n}.
```
The same estimate holds with $Q$ replaced by $P_l$ and the limit replaced by $lH\log l$ for each fixed $l$. For the target count, for each fixed $\theta\in(0,1)$ and $\varepsilon>0$, the probability that $n^{-1}\log T_{n,l}(w,\theta)$ differs from $l(1-\theta)H$ by more than $\varepsilon$ is at most $e^{-c t_n}$ for some $c>0$. The walk coefficient holds deterministically on the nonzero signed sums by containment. The walk transfers at $2H<\log 2$, since all ratio comparisons of two points of $S_w$ are pair-product comparisons. [Comparison between the walk and the fourth moment](which-uniform-multiplicative-walk-recovers-the-sharp-product-count.md#correlations-of-a-single-vector)

For the walk lower bound fix $0<\eta<1$ and $0<\gamma<1/4$. Put $s=\lfloor\eta H t_n\rfloor$ and $k=\lceil s/\gamma\rceil$. Choose $k$ prime generators as in the occupation argument. All $s$-subsets give products $b_S$ with log norm $\eta nH+O_{K,\eta,\gamma}(k+\log n)$. Retaining the largest list of unit-width archimedean intervals costs at most a polynomial factor among the $\binom ks$ subsets. Put $\delta=e^{-a t_n}$ with $a>0$ fixed. With probability at least $1-\sqrt\delta$ in $w$, all but a fraction $\sqrt\delta$ of the retained subsets have at least $\delta Y/|Nb_S|-1$ nonzero scalar choices in a common box, as above. Averaging the scalar uniformly in this box supplies a single $g\ne0$ for which
```math
      B=\{g b_S\in S_w: |S|=s\}
          \quad\text{satisfies}\quad
        |B|\ge \alpha\binom ks,\qquad
        \alpha\ge \delta n^{-O_{K,\eta,\gamma}(1)}.
```
Distinct prime ideals make the vertices distinct. After division by $g^2$, each pair product of $B$ is a monomial of total degree $2s$ in these generators, allowing repetitions. Thus $|BB|\le\binom{k+2s-1}{2s}$. If $E(B)$ counts ordered equal pair products, Cauchy–Schwarz on the product counts gives
```math
    \frac{E(B)}{|B|^2}
       \ge \frac{|B|^2}{|BB|}
       \ge \alpha^2\binom{2s}{s}\exp(-C s^2/k)
       \ge \frac{\alpha^2 4^s}{2s+1}\exp(-C s^2/k)
```
for an absolute $C$. The middle inequality follows by bounding the ratio of factorial products after the central binomial coefficient below by $((k-s+1)/(k+2s))^{2s}$. The fourth-moment comparison cited above gives $E(B)/|B|^2\le 1+(1+2\log |S_w|)Q(S_w)$. The loss in the lower coefficient compared with $2H\log2$ is at most $2(1-\eta)H\log2+C\gamma\eta H+2a+o(1)$. Choose $\eta$ close to one, then $\gamma$ and $a$ small for the prescribed $\varepsilon$. The upper bound follows uniformly from $Q\le P_2$.

For the concentration of $P_l$ and the target count use $\delta=e^{-a t_n}$ in the partition proof. The fraction of partitions achieved by the scalar average is at least $\delta^l n^{-O(1)}$ up to a fixed factor, and the exceptional probability is at most $\sqrt{l\delta}$. This subtracts at most $la+o(1)$ from the $t_n$-scaled lower coefficient for the multiplicity. For the target count the loss in the logarithm of the number of successful scalar tuples is $O_{K,\eta,l,a}(t_n+\log n)=o(n)$. Choose $\eta>\theta$ sufficiently close to $\theta$ for the prescribed target-count error and then $a$ small enough that the product multiplicity still exceeds its threshold. Both upper bounds hold deterministically.

## Deleting endpoints at a prescribed multiplicity

For $0<\theta<1$ let $R_{n,l}(w,\theta)$ be the minimum number of points of $S_w$ whose deletion makes every nonzero product have fewer than $\exp(\theta lH (\log l)t_n)$ ordered $l$-factor representations. Then for each $\varepsilon>0$ there is $c>0$ with
```math
  \Pr_w\!\left(\left|n^{-1}\log R_{n,l}(w,\theta)
                          -(1-\theta)H\right|>\varepsilon\right)
                 \le e^{-c t_n}
```
for all sufficiently large $n$, with the same convention for $\log0$. At $l=2$ this remains true for the minimum deletion lowering $Q$ below $\exp(2\theta H(\log2)t_n)$. Both limits hold deterministically for the signed sets and transfer to degree-one reductions when $lH<\log2$.

For the lower bound use $\eta>\theta$ close to $\theta$ and an occupancy parameter $\delta=e^{-a t_n}$ with $a$ sufficiently small for the multiplicity margin. Every good factor class has at least $\exp((1-\eta)nH-O_{K,\eta,l,a}(t_n+\log n))$ admissible points. Removing fewer than half this lower bound preserves at least half the admissible choices simultaneously in every good class, for any particular deletion set. The scalar average loses at most $2^l$ and therefore still produces the required product. The same argument on the $s$-layer preserves its density up to a factor of two for the walk lower bound. Choose $\gamma,a$ small enough that the walk coefficient exceeds the prescribed threshold. Taking $\eta$ sufficiently near $\theta$ gives the asserted lower rate.

For the upper bound fix $0<\xi<\theta$. Delete every nonzero point $z$ whose integral principal ideal has $l$-fold allocation count $\tau_l((z))\ge\exp((\theta-\xi)H(\log l)t_n)$. The ideal tail estimate with the single-factor budget $nH+O_K(\log n)$, including polynomially many possible generators, bounds the deletion size by $\exp((1-\theta+\xi+o(1))nH)$. For any remaining product $z_1\cdots z_l$, its ideal allocation count is at most $\prod_j\tau_l((z_j))$. For each prime this follows because every weak composition of a sum of exponents is the sum of weak compositions of the individual exponents. Generator choices cost only a polynomial, so every surviving product has fewer than the threshold number of factorizations when $n$ is large. This bounds the walk as well by $Q\le P_2$. Let $\xi$ decrease to zero. For signed sets, any one typical shift supplies the deletion lower bound by containment, and the ideal tail upper bound already applies to all signed endpoints.
