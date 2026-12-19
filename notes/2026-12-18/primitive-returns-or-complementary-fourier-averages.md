# Primitive returns or complementary Fourier averages

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ and $g_i=x^i$ for $0\le i<N$. For a mask $J$ of positions write $Z_J(z)$ for the sum of $z^{|v|}$ over signed words $v$ supported in $J$ with $\sum_i v_i g_i=0$, where $|v|$ counts nonzero entries. Write $Z=Z_{[0,N)}$. With $\xi$ uniform in $\mathbb F_p$, put

~~~math
    C_J(\xi)=\frac1N\sum_{i\in J}e^{2\pi i\xi g_i/p}.
~~~

All masks use the same denominator $N$. All logarithms are natural.

Suppose $a\to0$, $M=aN\to\infty$, $z_0=a/2$, $\ln Z(z_0)=o(M)$ and at weight $k\sim M$ we have a family of returning words

~~~math
                       |\mathcal F|z_0^k\ge e^{-o(M)}.                 \tag{1}
~~~

These are precisely the conditions in the [half-word estimate](the-entropy-of-half-of-a-critical-return.md). A primitive word has no nonempty proper subset of its signed terms summing to zero. The application uses the [small critical value family](a-single-weight-at-the-critical-value-or-more-primitive-returns.md), so every primitive part inherits a large gap and a lower weight cutoff.

## The alternative

At least one of the following holds.

* At some $t\sim M$ there are at least $(2/a)^t e^{-o(M)}$ distinct primitive words of weight $t$ occurring as parts of words in $\mathcal F$.
* Along a subsequence there is a fixed $u\in(0,1)$ with the following property for **every** sequence of partitions into $m=o(M)$ masks $J_j$. There are nonnegative vectors $b,b'$ such that

~~~math
   \sum_j b_j=u+o(1),\qquad
   \sum_j\left|b_j+b'_j-\frac{|J_j|}{N}\right|=o(1).
~~~

For some radii $\epsilon_M\to0$, the two probabilities satisfy

~~~math
 \boxed{\begin{aligned}
  \Pr\left\{\sum_j |C_{J_j}(\xi)-b_j|\le\epsilon_M\right\}
       &=e^{-uM+o(M)},
  \\ \Pr\left\{\sum_j |C_{J_j}(\xi)-b'_j|\le\epsilon_M\right\}
       &=e^{-(1-u)M+o(M)} .
 \end{aligned}}                                                        \tag{2}
~~~

The two events may use different frequencies. The vectors can depend on the partition. In particular with just one mask, a strictly stronger upper exponent at one of each pair of complementary levels forces the primitive conclusion. At a fixed level a strict saving means some fixed neighborhood has probability at most $e^{-(u+c)M}$ for a constant $c>0$ for all sufficiently large indices, using the appropriate level in place of $u$.

If a subfamily still satisfying (1) admits decompositions into primitive parts of maximum weight $s=o(M)$, then for **every** fixed $0<u<1$ and every partition with $ms=o(M)$, (2) holds with

~~~math
                 b_j=u|J_j|/N,\qquad b'_j=(1-u)|J_j|/N .                \tag{3}
~~~

The number of masks may grow. Thus an obstruction made entirely of small parts requires sharp intermediate Fourier averages even when the local averages are prescribed.

## From a coefficient to a positive angular average

Suppose returning words with prescribed weights $k_j$ on the masks have total weight at $z_0$ at least $e^{-o(M)}$, with $\sum_j k_j\le 2M$. We claim that with $b_j=k_j/M$,

~~~math
       \Pr\left\{\sum_j |C_{J_j}-b_j|\le\epsilon_M\right\}
                            =\exp\left(-\sum_j k_j+o(M)\right)          \tag{4}
~~~

for some $\epsilon_M\to0$.

First, with $B_j=N\Re C_{J_j}$ and arbitrary complex numbers $\omega_j$ of modulus one,

~~~math
       \mathbb E\exp\left(M\sum_j\Re(\omega_j C_{J_j})\right)
           \le\mathbb E\exp\left(a\sum_j B_j\right)
           \le e^{O(Na^2)}Z(z_0)=e^{o(M)}.
~~~

Indeed expanding the exponential into characters and taking absolute values removes the phases. For the second inequality use $e^{ay}\le(1+ay)e^{O(a^2)}$ on $[-1,1]$. Maximizing over phases on an increasingly fine grid with log size $o(M/m)$ per mask and using $\sum_j|C_{J_j}|\le1$ gives

~~~math
                     \mathbb E e^{M\sum_j|C_{J_j}|}\le e^{o(M)}.       \tag{5}
~~~

Set $h_j=\lfloor k_j/2\rfloor$. Orthogonality gives nonnegative mixed moments of the $B_j$. Therefore

~~~math
   \mathbb E\prod_j
          e^{aB_j/2}\frac{(aB_j/2)^{h_j}}{h_j!}\ \ge\ e^{-o(M)}.       \tag{6}
~~~

Indeed in the exponential expansion retain total degree $k_j$ on each mask. The terms with all indices distinct contribute the prescribed signed coefficient weighted by $z_0^{\sum k_j}$ times
$\prod_j 2^{-k_j}\binom{k_j}{h_j}$. This last product is at least $\prod_j(1+k_j)^{-1}$, whose negative log is at most $m\ln(1+2M/m)=o(M)$.

To control the sign in (6), write $s_j=a|B_j|/2$. The absolute integrand equals

~~~math
     e^{M\sum_j|C_{J_j}|}
       \prod_j
       \exp\left(-M\left(|C_{J_j}|-|\Re C_{J_j}|
                              +(-\Re C_{J_j})_+\right)\right)
       \Pr\{\mathrm{Pois}(s_j)=h_j\},
~~~

where the Poisson factors are inside the product. The bound on one Poisson mass is

~~~math
       \Pr\{\mathrm{Pois}(s)=h\}
           \le \exp\left(-\frac{(h-s)^2}{2(h+s)}\right).
~~~

Use the exponential Markov bound with the optimizing parameter, then $h\ln(h/s)-h+s\ge(h-s)^2/(2(h+s))$ by integrating the second derivative $1/h$ between $s$ and $h$. Use the limiting conventions at zero.

By Cauchy–Schwarz the total Poisson exponent costs at least $(\sum_j|h_j-s_j|)^2/(2\sum_j(h_j+s_j))$ when the denominator is positive. Also

~~~math
    \left(\sum_j|\Im C_{J_j}|\right)^2
              \le 2\sum_j(|C_{J_j}|-|\Re C_{J_j}|).
~~~

As $\sum_j(h_j+s_j)=O(M)$ and $\sum_j|2h_j-k_j|\le m=o(M)$, the factors after the leading exponential cost at least $c_\epsilon M$ in the negative logarithm whenever $\sum_j|C_{J_j}-b_j|>\epsilon$, for each fixed $\epsilon>0$ and all large indices. In detail, if that cost divided by $M$ tends to zero, the imaginary parts and the negative real parts tend to zero in total, and $\sum_j||\Re C_{J_j}|-k_j/M|\to0$.

By (5) the excluded region contributes exponentially little to (6). Shrink $\epsilon$ sufficiently slowly. Inside the event the absolute integrand is at most $\exp(\sum_j k_j+o(M))$, proving the lower bound in (4). The matching upper bound follows from (5).

## Splitting into two parts

Fix one decomposition into disjoint primitive returns per word. The number of possible weights below $2M$ is $O(M)$. If for some $\eta_M\to0$ a subfamily of relative size $e^{-o(M)}$ contains a primitive part of weight at least $(1-\eta_M)M$, choose one such part per word. The part and the complementary return determine the word. The complement has total available weight at most $Z(z_0)=e^{o(M)}$, so pigeonholing the part's weight proves the first alternative.

Otherwise pass to a subsequence with a fixed $\eta>0$ on which at least half the words have every part of weight below $(1-\eta)M$. Such a subsequence exists, since otherwise we could take the threshold to one slowly and use the preceding paragraph. For these words group whole parts until the weight first reaches $\eta M/3$. Both groups have weights bounded below by a positive fraction of $M$. Pigeonhole the total weight of the first group, then pass to a limit of its ratio to $M$. This fixes $u$ before any masks are chosen.

For any given partition into $m=o(M)$ masks the number of weight profiles of one group is at most $\binom{\lfloor 2M\rfloor+m}{m}=e^{o(M)}$. Pigeonhole the two profiles, retaining total critical weight $e^{-o(M)}$. The two subwords recover the original word and have multiplicative weights. Each marginal therefore has total available weight at least $e^{-o(M)}$ since the other is bounded by $Z(z_0)$. Apply (4) separately.

It remains to check the complementary profile assertion. Under the probability on all returning words weighted by $z_0^{|v|}$, the probability of simultaneously occupying $h$ prescribed sites is at most $a^h$, by the [nonnegative Fourier factor bound](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#removing-internal-subsums). For any mask $A$ the count $K_A$ therefore satisfies

~~~math
           \mathbb E e^{tK_A}\le\exp\big(a|A|(e^t-1)\big)
                        \qquad(t\ge0).
~~~

The probability of exceeding $a|A|$ by $\epsilon M$ is exponentially small for fixed $\epsilon>0$, uniformly in $A$. Apply this to all $2^m=e^{o(M)}$ unions of masks. The retained profile has total critical weight $e^{-o(M)}$, so its total positive discrepancy is $o(M)$, by taking the union of masks with positive discrepancy. The sum of all discrepancies is $k-M=o(M)$, giving the required absolute bound.

For the last assertion of the alternative, assign whole primitive parts independently to the first group with probability $u$. If a mask contains $l_j$ occupied sites, its first-group count has mean $ul_j$ and variance at most $s l_j$ since no part contributes more than $s$. The expected sum of absolute deviations is at most $\sqrt{msk}=o(M)$. Choose an assignment achieving this bound for each word and use the same profile argument. Replacing the two profiles by (3) costs only $o(1)$ in the radii.

## What all fixed strides force

Fix a positive integer $q$ and let $J_j$ be the classes of sites modulo $q$ for $0\le j<q$. Suppose

~~~math
                        \sum_{j\lt q}\ln Z_{J_j}(qz_0)=o(M).              \tag{7}
~~~

For these masks every profile of total available critical weight $e^{-o(M)}$ with at most $2M$ occupied sites is asymptotically uniform across the classes. More precisely, if its total weight is $h$ and its counts are $h_j$, then

~~~math
                          \sum_{j\lt q}|h_j-h/q|=o(M).                   \tag{8}
~~~

Indeed let $s_j>0$ with $\sum s_j=q$ and put $\lambda_j=s_j/q$. The nonnegative Fourier integral for couplings $s_j z_0$ on $J_j$ is at most

~~~math
      \mathbb E\exp\left(a\sum_j s_j B_j\right)
         \le\prod_j\left(\mathbb E e^{qa B_j}\right)^{\lambda_j}
         \le e^{o(M)} .
~~~

Use Hölder and (7), paying $O(q^2Na^2)=o(M)$ in logarithmic Taylor errors. The profile alone supplies $e^{-o(M)}\prod_j s_j^{h_j}$. Thus $\sum_j h_j\ln s_j\le o(M)$ uniformly in the choices. Taking $s_j=q h_j/h$ by a limit when $h>0$ proves (8), by positivity of relative entropy away from the uniform distribution when $h/M$ is bounded below. When $h=o(M)$ it is immediate.

In particular (2) must use the uniform profiles (3) on these masks even when the parts are large. There is a further consequence for the words themselves. For every fixed $\epsilon>0$, outside an exponentially small fraction of $\mathcal F$, **every vanishing subsum** of a word has counts with $\sum_j|h_j-h/q|<\epsilon M$. Indeed a violating profile has total critical weight at most $e^{-c_{\epsilon,q}M}$ by the same tilt. Sum over the $e^{o(M)}$ possible profiles and allow the complementary word its full weight $Z(z_0)$. This counts every word with such a subsum at least once.

When $q$ is even, the two unions of any $q/2$ classes each satisfy the [prescribed cut condition](the-entropy-of-half-of-a-critical-return.md#a-prescribed-cut-in-place-of-a-random-half), by taking $s_j=2$ or zero. Hence each of these restrictions becomes dissociated after deleting $o(M)$ sites for all but a vanishing fraction of the family.

There is a direct way to test (7). The restricted partitions are just the ordinary signed partitions at $x^q$ on widths $\lfloor N/q\rfloor$ or $\lceil N/q\rceil$, since the initial multiplier is invertible. For the [exact reductions of units without torsion quotients](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison) with $H=\ln M(\alpha)\sim a$, the unit $\alpha^q$ has measure logarithm $qH$ because its conjugates remain distinct. Thus (7) follows if that powered unit satisfies either [vanishing](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) or [maximal](the-sparse-pressure-at-maximal-projection-fourth-moment.md) limiting projection fourth moment. The [arithmetic sufficient condition](the-fourth-moment-from-products-of-conjugates.md) persists at every fixed power since all the log moduli and their sum scale by the same factor.

## A simultaneous test up to a growing stride

In fact the estimates above hold uniformly for $1\le q\le Q$ if

~~~math
     Q=o(M),\qquad Qa=o(1),\qquad
     \sup_{q\le Q}\frac1M\sum_{j\lt q}\ln Z_{J_j}(qz_0)=o(1),             \tag{9}
~~~

where the masks refer to each current $q$. In the Hölder bound the logarithmic Taylor error is at most

~~~math
           O\big((qa)^2\lceil N/q\rceil\big)=O(QaM+(Qa)^2)=o(M),
~~~

since the exponents $\lambda_j$ sum to one. The relative entropy saving for $\sum_j|h_j-h/q|\ge\epsilon M$ is uniform in $q$. Indeed the log-sum inequality applied on the set of positive discrepancies and its complement reduces the relative entropy to a binary one, at least twice the squared difference of the two probabilities by the second derivative bound four. The saving is at least $\epsilon^2 M^2/(2h)\ge\epsilon^2 M/4$. The profile count for each $q$ is bounded by $\binom{\lfloor2M\rfloor+Q}{Q}=e^{o(M)}$. Union bounds over all $q$ and all $2^q$ choices of classes therefore still work.

Consequently one can keep a fraction tending to one of the words in (1) and impose **simultaneously** the following conditions.

* Every vanishing subsum in its given signs is balanced as in (8) for every $q\le Q$.
* For every even $q\le Q$ and every union of half its classes, the restriction contains no signed relation of size comparable to $M$, even after arbitrary sign changes. The exceptional probabilities in the prescribed cut proof are exponentially small for each fixed positive size fraction. A diagonal choice yields a uniform $o(M)$ bound. In particular every relation of weight at least a fixed fraction of $M$ on the support must meet more than half the residue classes at each even stride.

The Fourier averages can likewise be imposed simultaneously for the same $\xi$ in each event of (2). In fact for every fixed $\epsilon>0$ the probability that a uniform frequency satisfies both

~~~math
     \Re C_{[0,N)}\ge u-o(1),\qquad
           \sum_{j\lt q}|C_{J_j}-u/q|\ge\epsilon
~~~

for at least one stride $q\le Q$ is at most $e^{-(u+c_\epsilon)M}$. Here $c_\epsilon>0$ may depend on $u$ and the $o(1)$ in the threshold is any prescribed sequence tending to zero. To see this, the same Hölder proof as above, with arbitrary phases removed by the positive expansion, gives

~~~math
 \mathbb E\exp\left(M\sum_{j\lt q}s_j\Re(\omega_j C_{J_j})\right)
       \le e^{o(M)}\qquad
       (s_j\ge0,\ \sum_j s_j=q,\ |\omega_j|=1).
~~~

If $q\max_j |C_{J_j}|\le u+\rho$, put $z_j=qC_{J_j}$. Then

~~~math
           \frac1q\sum_j |z_j-u|^2\le (u+\rho)^2-u^2+o(1).
~~~

Choose $\rho$ small enough. A violation requires $q|C_{J_j}|>u+\rho$ for some $j$, which costs at least $(u+\rho/2)M$ in the negative log probability up to $o(M)$ by concentrating all the weight there and using a fixed fine grid of phases. Sum over all classes and strides. Apply the same argument at $1-u$ for the other event.

## Why the growing-stride test is available in a reduction

Suppose ordinary exponential growth fails. Use [units with no torsion quotients of distinct roots](primitive-returns-beyond-an-exponential-weight-cutoff.md#one-coefficient-on-an-arbitrarily-slowly-growing-interval) and log measures $H\to0$. There are two possibilities.

If there is **any** such sequence for which $P_\alpha(H)/H$ stays bounded below by a positive constant, we can force the [large critical value conclusion](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#large-critical-value-gives-a-strict-gain-in-the-base) at an appropriate width, as follows. Here $P_\alpha$ is the [cosine pressure](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#statement). At fixed unit the limiting signed log partition per site at $H/2$ differs from $P_\alpha(H)$ by $O(H^2)$ by the uniform logarithmic Taylor bound. Thus along exact reductions of sufficiently large bit length $n$, with $a/H\to1$, we may arrange $\ln Z_n(a/2)\ge 8\gamma an$ for some fixed small $\gamma>0$. The change of parameter costs at most $n|a-H|$ since each target partition is bounded by the zero partition, giving $\partial_z\ln Z_n\le2n$. Choose $\delta$ in that theorem sufficiently small so that its $\gamma$ qualifies. Use the whole width $n$ instead of its first crossing $N$ and keep its $W$. The block deletion and primitive decomposition still apply. To truncate the tail at $z_0$, (5) of that proof gives an exponentially small **relative** tail for $Z_n(z_0)$, hence also for the reduced sum $Q(z_0)$ since the deletion costs at most $2\gamma an$ and $2\gamma<\delta^2/8$. Thus its proof of (1) still gives at one large weight $t$ at least $((2+\gamma)/a)^{t-1}$ anchored primitive patterns. This argument needs no upper bound at the first crossing.

Otherwise $P_\alpha(H)/H\to0$ on all such sequences. In particular for **any** choice of $Q$ with $QH\to0$, the ratios $P_{\alpha^q}(qH)/(qH)$ tend to zero uniformly over $1\le q\le Q$. A violating choice of $q$ would itself give the first possibility, since the powered unit still has no torsion quotients and has log measure $qH$. Use exact reductions of the original units with $a/H\to1$. The upper bound $n^{-1}\ln Z_n(t/2)\le P_\alpha(t)$ and the 1-Lipschitz property of pressure give the small critical value hypothesis at every width. Using the same two bounds for each power gives (9) whenever $Q=o(M)$, by summing the class lengths. Equality of the restricted signed returns is inherited from the original width.

One may take $N$ to be the first crossing in the single-weight theorem, decreasing $\delta$ sufficiently slowly. For fixed $\delta$ that theorem gives $M\gg_\delta d(a\ln(1/a))^{-1/3}$. The [degree lower bound from Dobrowolski's estimate](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights) gives $\ln(2d)\gg H^{-1/3}$, so $1/a=o(M)$ still holds on a sufficiently slow diagonal. In particular the simultaneous constraints are available up to any $Q=o(1/a)$ there. This is a dichotomy for a reduction, with no assumption that the first alternative has been excluded.

## What is still needed

A large primitive coefficient near weight $M$ and the paired intermediate Fourier levels are two possible requirements on a sequence defeating exponential growth. The proof does not rule either out. In particular a whole-width Fourier estimate alone can miss concentration on a shorter consecutive interval. The simultaneous profile condition is designed to retain that information.
