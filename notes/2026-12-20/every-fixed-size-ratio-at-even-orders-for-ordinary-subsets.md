# Every fixed-size ratio at even orders for ordinary subsets

We recover a consecutive ratio at every prescribed subset size in the sparse scaling limit, with no binomial averaging. The proof first predicts a set of positions from one representation of the sum. We then show that the Fourier mass of an integer power of the counting function concentrates at a specific radius.

## Statement

Use a nontorsion algebraic unit $\beta$ with degree $d$ and log Mahler measure $H$. Let $g_i=\beta^i$ for $0\le i<n$, or use $g_i=x^i$ at a prime $p$ admitting a reduction $\beta\mapsto x$. We allow fixed sign changes at any positions. Assume

~~~math
     H\to0,\qquad M=nH\to\infty,\qquad d\ln(6n)=o(M).
~~~

For the prime version take an $n$-bit prime. This suffices for the [selected inputs under failure of growth](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them). All equalities of list readings used here transfer exactly, since the absolute norm of a nonzero difference with coefficient one-norm at most $4n$ is bounded by $(4n)^d e^{nH}<p$ eventually.

Let $Q_j$ be the sum law of a uniform $j$-subset of the positions, or of $j$ uniform draws with replacement. Fix a positive integer $k$, put $r=2k$, $r'=r/(r-1)$ and $Z_j=\sum_y Q_j(y)^r$. Thus $Z_j$ is the probability that $r$ independent sums agree.

**Theorem.** For either sampling rule and every $j/M\to\lambda\in(0,\infty)$,

~~~math
      \boxed{\displaystyle
           \frac{Z_j}{Z_{j-1}}\longrightarrow s^r,\qquad
                         s=\min(1,r'\lambda).}                        \tag{1}
~~~

In particular for ordinary subsets let $N_j$ count the ordered $r$-tuples of $j$-sets with a common sum. Then

~~~math
                 \frac{j}{n-j+1}\left(\frac{N_j}{N_{j-1}}\right)^{1/r}
                               \longrightarrow s .
~~~

For example, for four sets of size $j\sim3M/8$ the probability ratio tends to $1/16$. The [binomial averaging argument](a-pointwise-ratio-for-random-subsets-of-available-positions.md#pointwise-recovery-at-all-real-orders) treated all real orders but used random subset sizes. With replacement the [local log convexity estimate](local-log-convexity-for-every-real-moment-of-the-list-sum.md) still allowed exceptional intervals at orders above two.

## The radius carrying the Fourier mass

In both settings use counting measure on the additive group of the labels, normalized Haar measure on its dual and the transform $\widehat f(\xi)=\sum_y f(y)\xi(y)$. Write

~~~math
      V_B(\xi)=|B|^{-1}\sum_{i\in B}\xi(g_i),\quad V=V_{[0,n)},\qquad
      h_j=Q_j^k/\sqrt{Z_j}.
~~~

The function $h_j$ is a unit vector in $\ell^2$. We prove

~~~math
     \boxed{\displaystyle
       \int_{\{||V|-s|>\epsilon\}}|\widehat h_j|^2\,d\xi=o(1)
                            \qquad(\epsilon>0).}                     \tag{2}
~~~

This is a statement for the original sum of all the phases. The set used to find its radius can depend on the observed list.

We need one exponential estimate. For any coefficients $|c_i|\le1$,

~~~math
        \int \exp\left(H\sum_i\Re(c_i\xi(g_i))\right)d\xi
                                     \le\exp(o(M))                    \tag{3}
~~~

uniformly. Expand the exponential in the characters and their conjugates. Taking absolute values of the coefficients removes rotations, signs and attenuations. For the native group the result follows from the [pressure bound at the critical argument](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). In the prime version, terms of total order at most $4n$ give exactly the native equalities. The rest cost at most $e^M\Pr(\mathrm{Pois}(M)>4n)=o(1)$ by the exponential Markov bound. Rounding the directions to a grid of $n$ points on the circle costs $\exp(o(M))$ even for two independent directions since $\ln n=o(M)$. Hence

~~~math
        \int\exp\left(H\left(
             \left|\sum_{i\in B}\xi(g_i)\right|
            +\left|\sum_{i\notin B}\xi(g_i)\right|\right)\right)d\xi
                                 \le e^{o(M)}                          \tag{4}
~~~

for every deterministic $B$.

## Using one prefix for all the representations

Draw $Y$ from $\pi_j=Q_j^r/Z_j$. Given $Y$, draw $k$ independent lists with sum $Y$ by the original conditional law, ordering a subset uniformly. The [real moment theorem and mass extraction](from-real-moments-to-the-positions-in-a-list.md#extracting-individual-masses) give

~~~math
     \ln\|Q_j\|_r=j\ln s-sM/r'+o(M),\qquad
     \mathsf H(Y)=sM+o(M),\quad \mathsf H(W)=j\ln(sn)+o(M)
                                                                         \tag{5}
~~~

for each list $W$. In particular the [inverse theorem for one sum](from-real-moments-to-the-positions-in-a-list.md#an-inverse-theorem-for-one-sum) applies.

There is a prefix length $b=o(j)$ and a set $B$ of $\lfloor sn\rfloor$ positions determined by the first $b$ slots of the **first** list such that, with probability $1-o(1)$, each of the $k$ lists has at most $b'=o(j)$ entries outside $B$, with $b'$ deterministic. Indeed the proof of that theorem gives [agreement of the prefix estimate with the sum estimate](from-real-moments-to-the-positions-in-a-list.md#why-the-predicted-sets-agree) in expected symmetric difference $o(n)$ at any fixed sufficiently small positive prefix fraction. To use smaller fixed fractions in that proof replace $1/6$ by such a fraction, retaining the same two block lengths. For the first list, unobserved slots are predicted by the prefix. For each other list, conditional independence given $Y$ and the total variation assertion of the inverse theorem put all but $o(j)$ expected slots in the same set. Send the prefix fraction to zero sufficiently slowly, counting every prefix slot as an exception, and use Markov's inequality. If $s=1$ take all positions and an empty prefix.

Put $F=Q_j^k$. For each value $a$ of the prefix let $F_a(y)$ be the probability in the **original independent** experiments, conditional on that prefix alone, that all $k$ readings equal $y$ and each list has at most $b'$ exceptions off $B=B(a)$. Average $F_a$ against the original prefix probabilities to obtain $F_0$. Then $0\le F_0\le F$ and

~~~math
       \frac{\|F-F_0\|_2^2}{Z_j}
          \le\sum_{y:F(y)>0}\pi_j(y)\left(1-\frac{F_0(y)}{F(y)}\right)
          =o(1).                                                     \tag{6}
~~~

The last expression counts the failure event under the tilted experiment. It suffices to prove (2) with $F_a/\sqrt{Z_j}$ in place of $h_j$, with an error uniform in the prefix. Averaging first and then using (6) avoids charging for the number of possible prefixes.

## Bounds for each fixed prediction

For a fixed prefix $F_a$ is a product of $k$ nonnegative functions $f$ of $y$. Each is a sum law restricted to the event of at most $b'$ exceptions, without renormalizing. For the first factor a translation and omission of $b$ slots are understood. Without replacement remove the already used positions from its available population.

Uniformly for these factors, with $\eta=\exp(-2)$,

~~~math
        \|f\|_1\le\exp(j\ln s+o(M)),\qquad
        |\widehat f(\xi)|\le\exp(j\ln s+o(M))
                              \max(\eta,|V_B(\xi)|)^j .               \tag{7}
~~~

Indeed summing over at most $b'$ exceptions costs $\exp(o(M))$ choices of their slots, and all other slots must fall in $B$. This has probability at most $(s+o(1))^{j-o(j)}$. Condition also on all the outside choices. The remaining $l=j-o(j)$ slots sample the allowed part of $B$ uniformly, whose average phase differs from $V_B$ by $o(1)$ uniformly. With replacement this proves the assertion directly.

Without replacement let $N$ be the remaining population size in $B$, with phases $z_i$ of modulus one and mean $\bar z$. The Fourier factor is the degree $l$ coefficient of $\prod_i(1+u z_i)$ divided by $\binom Nl$. For $v=\max(\eta,|\bar z|)$ take the Cauchy circle $|u|=l/(Nv)=o(1)$. On it the product has modulus at most $\exp(l+O(l^2/N))$ by expansion of the logarithm. The coefficient estimate divided by the binomial coefficient is at most

~~~math
                   v^l\exp(O(l^2/N+\ln(l+1))).
~~~

This proves (7) since $N\sim sn$, $j=o(n)$ and the logarithm on $[\eta,1]$ is Lipschitz.

Let $t=|V_B|$. By (4) we have $`\int e^{sMt}\,d\xi\le e^{o(M)}`$. For $t\ge\eta$, the function $r'\lambda\ln t-st$ has unique maximum $-s$ at one since $r'\lambda\ge s$. Also $r'\lambda\ln\eta-st\le-2s$ on the lower range $0\le t\le\eta$. Consequently for each fixed $\delta>0$,

~~~math
 \begin{aligned}
          \|\widehat f\|_{r'}&\le e^{j\ln s-sM/r'+o(M)},
          \\ \|\mathbf1_{\{|V_B|\le1-\delta\}}\widehat f\|_{r'}
               &\le e^{j\ln s-sM/r'-c_\delta M+o(M)}
 \end{aligned}                                                       \tag{8}
~~~

for some $c_\delta>0$. These follow by multiplying the pointwise bound to power $r'$ by $e^{-sMt}$ and integrating against $`e^{sMt}\,d\xi`$.

## Passing through the integer power

The Fourier transform of $F_a$ is the convolution of the $k$ transforms. Young's inequality maps these $k$ copies of $L^{r'}$ to $L^2$ since $k/r'-(k-1)=1/2$. By (8) and (5) we may restrict every factor to $|V_B|>1-\delta$ at total $L^2$ cost $o(\sqrt{Z_j})$. For each of the $k$ frequencies kept, the phases on $B$ have mean squared distance at most $2\delta$ to a fixed unit complex number depending on the frequency. For the sum of the frequencies multiply the phases. The triangle inequality in mean square gives distance at most $k\sqrt{2\delta}$ to the corresponding product of constants. Thus the restricted convolution is supported on

~~~math
                        |V_B|\ge1-k^2\delta .                         \tag{9}
~~~

To control the remaining positions, Fourier inversion and Hausdorff–Young give $`\|f\|_r\le\|\widehat f\|_{r'}`$. Interpolate this bound with (7) to estimate $`\|f\|_k`$, including $k=1$ directly. Hölder then gives

~~~math
        \|F_a\|_1\le\prod_f\|f\|_k
                 \le \exp(kj\ln s-(k-1)sM+o(M))
                 =\sqrt{Z_j}\exp(sM/2+o(M)).
~~~

This bounds the **original** transform uniformly. Where (9) holds and $||V|-s|>\epsilon$, we must have $|\sum_{i\notin B}\xi(g_i)|\ge\epsilon n/2$ for $\delta$ sufficiently small in terms of $\epsilon,k$. The measure of this region is at most $\exp(-(s+\epsilon/4)M+o(M))$ by (4), decreasing $\delta$ again if needed. Its contribution to $\int|\widehat F_a|^2$ is $o(Z_j)$. Outside (9) the convolution error already gives this bound. This proves (2).

## Deleting a position

Let $T$ denote convolution by $Q_1$, so Parseval and (2) at length $j-1$ give $`\|Th_{j-1}\|_2^2\to s^2`$. With replacement put $Q^{(i)}=Q_{j-1}$. Without replacement let $Q^{(i)}$ be the sum law of a $(j-1)$-set avoiding position $i$. In either case

~~~math
 \frac1n\sum_i Q^{(i)}=Q_{j-1},\qquad
 Q^{(i)}\le c Q_{j-1},\quad c=\frac{n}{n-j+1}=1+o(1),
 \qquad Q_j(y)=\frac1n\sum_i Q^{(i)}(y-g_i).
~~~

Put $G(y)=n^{-1}\sum_i Q^{(i)}(y-g_i)^k$. Then

~~~math
                   \|G/\sqrt{Z_{j-1}}-Th_{j-1}\|_2=o(1).
~~~

Indeed, on the support of $Q_{j-1}$ the ratios $Q^{(i)}/Q_{j-1}$ have mean one over $i$ and lie in $[0,c]$, so their mean square distance to one is at most $c-1$. Raising them to the fixed power $k$ preserves an $O_k(c-1)$ mean square error. Multiply by $Q_{j-1}^{2k}$, sum, and use translation invariance and convexity of the squared norm on averaging.

Write $a_j=Z_j/Z_{j-1}$. On the support of $Q_j$ let

~~~math
 q_i(y)=\frac{Q^{(i)}(y-g_i)}{Q_j(y)},\qquad
        U(y)=\frac1n\sum_i q_i(y)^k,\qquad
        D(y)=\frac1n\sum_i q_i(y)^r .
~~~

Thus $q_i(y)/n$ is the conditional probability of a specified first slot $i$. We have

~~~math
   a_j\mathbb E_{\pi_j} U^2\to s^2,\qquad
   \mathbb E_{\pi_j}D
       =\frac{\sum_i\|Q^{(i)}\|_r^r}{nZ_j}
       =\frac{1+o(1)}{a_j}.                                        \tag{10}
~~~

The first assertion follows from the norm of $G$ and the second from Jensen and the pointwise upper comparison by $c$. No terms are lost outside the support by the formula for $Q_j$.

For $k=1$ we have $U=1$. For $k>1$ interpolation with the first moment one gives

~~~math
     U^2\le D^{(r-2)/(r-1)},\qquad
         a_j\mathbb E_{\pi_j} U^2
                      \le (1+o(1))a_j^{1/(r-1)} .
~~~

Hence $a_j$ stays bounded away from zero. Now $\mathbb E_{\pi_j}D=O(1)$ so $U^2$ is uniformly integrable. The [one-slot prediction](from-real-moments-to-the-positions-in-a-list.md#an-inverse-theorem-for-one-sum) approximates $q_i$ in mean absolute error by a density constant on $\lfloor sn\rfloor$ positions and zero elsewhere. Truncate at a large fixed level $K$ and use $n^{-1}\sum_{q_i>K}q_i^k\le D/K^k$. We obtain $U\to s^{1-k}$ in probability. Substituting in (10) proves (1).

In particular the contribution of $q_i>K$ to $\mathbb E_{\pi_j}D$ tends to $s^{-r}-s^{1-r}$ for every fixed $K>1/s$. This also gives the [conditional moment transition](adjacent-real-moments-and-the-rare-large-conditional-probabilities.md#a-transition-at-the-tilting-order) at all lengths for these orders under either sampling rule.

The proof uses the integer power at (6) and (9). It gives a necessary spectral concentration for inputs with log measure tending to zero. Excluding those inputs uniformly remains open.
