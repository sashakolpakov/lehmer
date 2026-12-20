# Equal mean returns and two local visit counts

A large variance of the total length could come from a mixture of lists of different lengths. Uneven use of the positions is a further complication for local counts. We make the expected number of visits exactly the same at every position, then examine the visits in a translate of a short set. Along inputs forced by failure of uniform growth the count, divided by twice its mean, approaches a fair bit when the parameter $\theta$ is one half. The conclusion holds for almost every translate separately.

## A finite experiment with equal marginals

Let $p$ be an odd $n$-bit prime and $x$ of order at least $n$. Use the first [disjoint factorial crossing](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test) $q$. Thus $q$ is the first positive $h$ for which the probability that disjoint $h$-sets have equal sums is at least $(2h)!/(2h)^{2h}$. Assume $q$ exists and put $a=2q/n$. Fix $0<\theta<1$, for example $\theta=1/2$.

A return $w$ is an ordered list of $l\le n$ positions in $[0,n)$ with repetitions allowed and a sign at each visit, such that the signs sum to zero and the signed sum of the powers is zero modulo $p$. Include the empty list. Write $N_i$ for the visit count at $i$. Define

~~~math
     P(t)=\sum_{w}\frac1{l!}\prod_{i\lt n}(t_i/2)^{N_i(w)},\qquad
     t_i\partial_i P(t)=\theta a P(t)\quad (0\le i\lt n).               \tag{1}
~~~

Give each signed list probability equal to its summand divided by $P(t)$. Use the unique strictly positive solution of (1). Indeed, in coordinates $v_i=\ln t_i$, minimize

~~~math
                     \ln P(e^v)-\theta a\sum_i v_i.
~~~

The Hessian is the covariance of the counts and is positive definite since the support contains zero and $2\lfloor n/2\rfloor e_i$ on every axis. The target vector lies strictly inside their simplex for $2\theta q<2\lfloor n/2\rfloor$, which we assume. The objective therefore grows to infinity as $`\|v\|\to\infty`$ by keeping these terms. This proves existence and uniqueness. For rational $\theta$ everything in (1) uses polynomial equations with rational coefficients. The total expected length is $2\theta q$.

For a set $B\subseteq[0,\lfloor n^{2/3}\rfloor]$ write

~~~math
          X_y=\sum_{i\in y+B}N_i,\qquad b=a|B|.
~~~

Translate positions modulo $n$, so $\mathbb E X_y=\theta b$ for **every** $y$. The values attached to the positions are always the original powers.

**Theorem.** If uniform exponential growth fails, there is a sequence of inputs with $q\to\infty$ and $a\to0$ and deterministic sets $B$ as above with $b\to\infty$ such that

~~~math
    \boxed{\begin{aligned}
       \frac1n\sum_y \mathbb E
           \min\{X_y/b,|1-X_y/b|\}&\longrightarrow0,
       \\ \frac1n\sum_y\big|\Pr(X_y>b/2)-\theta\big|&\longrightarrow0 .
    \end{aligned}}                                                   \tag{2}
~~~

In particular the average of $\mathrm{Var}(X_y)/b^2$ has lower limit at least $\theta(1-\theta)$. At $\theta=1/2$ the two alternatives are zero and twice the mean. There is also a [limit at any fixed mean](#keeping-the-mean-bounded).

A sufficient upper bound for uniform exponential growth is
$\frac1n\sum_y\mathrm{Var}(X_y)\le (1/4-\epsilon)b^2$ at $\theta=1/2$, for all such $B$ with $b$ sufficiently large and all sufficiently large eligible inputs with $a$ sufficiently small, for an absolute $\epsilon>0$. This remains open. The [signing test on two independent lists](a-rank-one-test-on-the-union-of-two-returns.md) instead uses only counts of signings after pooling the lists.

## How much the weights move

Use [long reductions](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) at units $\beta$ of degree $d$ with $H=\ln M(\beta)\to0$. Choose $n$ arbitrarily large after fixing each unit, so in particular $d/H=o(n^{2/3})$, $d\ln(6n)=o(M)$ with $M=nH$, and $a\sim H$. Here and below the scalar $M$ denotes $nH$. We claim

~~~math
      \boxed{\displaystyle
            \sum_i|t_i-H|=o(M),\qquad \ln P(t)=o(M).}                 \tag{3}
~~~

Write $T=\sum_i t_i$. We first give a lower bound valid at **any** positive weights of sum $T\le 2M$,

~~~math
                    \ln P(t)\ge (T-M)_+-o(M).                       \tag{4}
~~~

Take two independent lists with Poisson lengths of mean $T/2$ each and visit probabilities $t_i/T$. The chance that lengths and sums agree and each length is at most $n/2$ is $e^{-T}P(t)$, by summing over interleavings. The probability that a single list has length at most $n/2$ tends to one. Such lists have at most $e^{M+o(M)}$ different pairs of length and sum by [embedding count and norm packing](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). Indeed at a conjugate $z$ the sum has modulus at most $n\max(1,|z|)^n$, so cells of diameter below one in each embedding give at most $(C n)^d e^M$ readings before reduction. Include the $n+1$ possible lengths. Apply Cauchy–Schwarz and use also $P(t)\ge1$.

At the constant vector $H$ the log polynomial is $o(M)$ by the [critical transform bound (5)](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#following-a-specified-target-through-changes-of-width). Measure the objective relative to the constant linear term by writing it as $\ln P(t)-\theta a\sum_i\ln(t_i/H)$. On the surface $T=2M$ it is at least $(1-\theta\ln2-o(1))M$ by (4) and Jensen. The minimizer must lie inside that surface, since otherwise the segment in log coordinates from the constant vector to it contradicts convexity at the first intersection. Now put $r=T/M$. At the minimizer,

~~~math
               (r-1)_+ -\theta(a/H)\ln r\le o(1).
~~~

The limiting function is strictly positive off one and tends to infinity at zero. Thus $r\to1$ and the Jensen defect tends to zero. Explicitly $\frac1n\sum_i(t_i/H-1-\ln(t_i/H))\to0$. This gives (3) by Cauchy–Schwarz on $t_i/H\le2$ and the linear lower bound above two, followed by the minimizing inequality.

## A common set of nearly aligned positions

Extend $P$ to the full series $Z$ with no length cutoff. Since $T\sim M=o(n)$ the removed terms, even with any fixed power of the length, sum to at most $e^{-2n}$ eventually by the tail of $\sum_l T^l/l!$. Consider uniform $\xi\bmod p$ and $\phi\bmod 2\pi$, and put

~~~math
   c_i=\cos(2\pi \xi x^i/p+\phi),\qquad
   C=\sum_i c_i,\qquad
   d\nu=Z(t)^{-1}\exp\left(\sum_i t_i c_i\right)d\mathrm{Haar}.
~~~

Orthogonality gives the normalizer and $\mathbb E_\nu t_i c_i=\mathbb E_Z N_i$, with subscript $Z$ for the full return law. Consequently

~~~math
       \frac{\mathbb E_\nu C}{n}\to\theta,\qquad
       \frac{d\nu}{d\mathrm{Haar}}\le \exp(HC+o(M))                  \tag{5}
~~~

by (1) and (3), uniformly in the second inequality. We do not assume concentration of $C/n$.

We need a random set $A$ chosen from a deterministic list of size $\exp(o(M))$, with

~~~math
      |A|-C=o_{\Pr}(n),\qquad \sum_{i\in A}(1-c_i)=o_{\Pr}(n).          \tag{6}
~~~

Here and for the rest of the proof we may take a further subsequence. We explain why the [subset sampling proof (5)–(9)](the-phases-at-a-fraction-of-the-factorial-crossing.md#sampling-a-subset-from-a-large-frequency) applies at this varying level. Given the phases choose $J$ independently over sites with odds $H(1+c_i)$. Its marginal $\mu$ has insertion odds bounded by $2H$. The denominator in its conditional probability is $\exp(M+HC+O(nH^2))$. Hence (5) cancels the entire varying exponent and gives

~~~math
      \mu(J)\le e^{-M+o(M)}H^{|J|}\mathbb E_{\rm Haar}
           \prod_{i\in J}(1+c_i)
               \le e^{-M+o(M)}(2H)^{|J|} C_\beta(J).
~~~

Here $C_\beta(J)$ is the collision probability of two independent fair binary sums on $J$. Expanding the product and dropping the balance constraint proves the last inequality since every binary equality lifts.

For completeness, the [short description inequality (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) gives a profile $F\in[0,1]^n$ from a list of expected size $\exp(o(M))$ depending only on an independent seed, with

~~~math
       \mathbb E[-\ln C_\beta(J)]\ge
          \mathbb E\left[(\ln2)\sum_{i\in J}(1-F_i)+H\sum_i F_i\right]-o(M).
~~~

Take the seed independent of both phases and sampling. Let $\pi_F$ have independent odds $H2^{F_i}$. Taking logarithms in the marginal bound and substituting the last estimate yields

~~~math
       H\mathbb E\sum_i(1+F_i-2^{F_i})
               +\mathbb E D(\mu_{J\mid F,\mathrm{seed}}\Vert\pi_F)
                       \le o(M).
~~~

Indeed the information about $J$ in $F$ given the seed is bounded by the expected log list size. The first summand controls $H\mathbb E\sum_i\min(F_i,1-F_i)$ up to an absolute factor. Round to $`A=\{i:F_i\ge1/2\}`$. The independent exponential bounds for $|J|,|J\cap A|$ under $\pi_F$ transfer by the divergence bound. Their centers are $M+H|A|$ and $2H|A|$ up to $o_{\Pr}(M)$. Under the actual conditional sampling the centers are $M+HC$ and $H\sum_{i\in A}(1+c_i)$ up to $O(nH^2)$. These latter concentration estimates hold simultaneously on the list, by independence of the seed and the list size bound. Comparing the two centers gives (6). Fix a seed with at most twice the expected list size and vanishing probability of failure at a sufficiently slowly shrinking tolerance, then select a suitable member given the phases. This gives (6) for a deterministic list.

## From aligned sites to counts

For the projection coefficients $b_l$ of the [missing translate estimate (4)–(5)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#an-explicit-cost-for-missing-translates) at stride one put

~~~math
              \Delta(A)=\sum_{l\ge1}b_l^2|A\triangle(A+l)|.
~~~

Then $\mathbb E_\nu\Delta(A)=o(M)$. Indeed on the good event of (6) the density bound in (5) is at most $\exp(H|A|+o(M))$. For any fixed $\delta>0$ and listed set with $\Delta(A)\ge\delta M$, take the parameter in the missing translate estimate large enough that its error coefficient is below $\delta/8$. Markov's inequality on the alignment event bounds its Haar probability by $\exp(-H|A|-\delta M/8+o(M))$ for each fixed angle, hence also after integration. Sum over the list. This gives convergence in probability and $\Delta(A)\le 2n(1-e^{-2H})$ gives convergence in mean.

The [construction of offsets](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#producing-many-offsets) now gives deterministic $B$ as in the theorem with

~~~math
             b=a|B|\to\infty,\qquad
         \sup_{h\in B}\mathbb E_\nu |A\triangle(A+h)|=o(n).           \tag{7}
~~~

In detail, the distribution $b_l^2/(1-e^{-2H})$ has maximum atom at most $2H$ and mean $O(d/H)=o(n^{2/3})$. Select positive offsets of mass $1-o(1)$ with maximum $o(n^{2/3})$ and uniformly small expected discrepancy. Their number is at least $(1-o(1))/(2H)$. Sum a sufficiently slowly increasing number of copies of this set. The triangle inequality preserves the discrepancy estimate and the integer sumset inequality gives (7). Reduction of translates modulo $n$ can only decrease the discrepancy.

For a uniform independent $y$ define

~~~math
       T_y=\sum_{i\in y+B}t_i,\qquad F_y=\sum_{i\in y+B}t_i c_i .
~~~

By (3), $\mathbb E_y|T_y/b-1|=o(1)$. Restrict to a deterministic set of good translates of proportion $1-o(1)$ with $T_y/b=1+o(1)$ uniformly. On these translates

~~~math
       \mathbb E_{y,\nu}\left[{\bf1}_{y\in A}|1-F_y/b|\right]=o(1)
~~~

by replacing $t_i$ by $a$ in average using (3), then using (6)–(7). The mean of $\mathbf1_{y\in A}$ tends to $\theta$ by (5)–(6). Differentiation of the full exponential series gives, for each integer $r\ge1$,

~~~math
          \mathbb E_Z (X_y)_r=\mathbb E_\nu F_y^r\le T_y^r,           \tag{8}
~~~

where $(x)_r=x(x-1)\cdots(x-r+1)$. This identity marks visits in the translate, multiplying their weights by one common variable. We obtain on average over good translates

~~~math
                     \mathbb E_{y,Z}(X_y/b)^2\ge\theta-o(1).
~~~

On the other hand the falling factorial bounds give $\mathbb E_Z e^{v X_y}\le\exp(T_y(e^v-1))$ for $v>0$. Thus above $1+\epsilon$ the upper tail of $X_y/b$ is exponentially small in $b$ for each fixed $\epsilon>0$, and its fourth moment is bounded. The mean tends uniformly to $\theta$ by (1) and the cutoff estimate. Any limiting law on the good translates is supported on $[0,1]$ with second moment at least its first, so it is the Bernoulli law of parameter $\theta$. This proves convergence of the first line of (2) on good translates by uniform integrability. The omitted translates contribute $o(1)$ since their mean is also $\theta$ after normalization and truncation. The second line follows by comparison with the indicator of $X_y>b/2$ using (1). The second moments on good translates give the stated lower bound on the average variance. These arguments use only (7) for the choice of $B$.

## Keeping the mean bounded

For every fixed $b_0>0$ and every deterministic $B_0$ of size $\lfloor b_0/a\rfloor$ inside $[0,\lfloor n^{2/3}\rfloor]$ satisfying the discrepancy condition in (7), write $X^0_y$ for the corresponding count. Such sets exist by taking subsets of $B$. We have

~~~math
    \frac1n\sum_y
         \left\|\mathcal L(X^0_y)-
                     ((1-\theta)\delta_0+\theta\,\mathrm{Poisson}(b_0))
         \right\|_{\rm TV}\ \longrightarrow0 .                       \tag{9}
~~~

Here is a direct proof. The unweighted average of $c_i$ on $y+B_0$ differs from one on $y\in A$ by $o(1)$ in mean by (6)–(7). Off $A$, expand its square. The diagonal contributes at most $1/|B_0|$. Each off-diagonal term has average $o(1)$ over $y,\nu$ off $A$, uniformly in the two distinct offsets.

Indeed the cosine product uses the two nonzero multipliers $x^h\pm x^{h'}$, with $h,h'\in B_0$ and $2|h-h'|<n$. Wraparound costs $o(1)$. On $A$ both shifted phases are aligned by (6) and (7). If the sum off $A$ of either corresponding character had magnitude above $\epsilon n$, orient that outside sum by one of four quarter turns. Use the orientation on $A$ making its real part $|A|-o(n)$, given by zero or $2\phi$ in the phase additions. The combined real part would exceed $|A|+\epsilon n/2$. For fixed $\phi$ and a fixed list member the [critical exponential bound (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count) makes its Haar probability at most $\exp(-H|A|-\epsilon M/2+o(M))$. As in the proof for $\Delta$, (5)–(6) and summation over the list rule this out in probability. All errors are uniform in the choice of a single pair by the uniform bounds on expected discrepancies. This proves the square estimate.

Thus the unweighted average differs from $\mathbf1_{y\in A}$ by $o(1)$ in mean absolute value. Restoring the weights on $B_0$ using (3), for the new sum $F^0_y$ we have $`\mathbb E_{y,\nu}|F^0_y-b_0{\bf1}_{y\in A}|=o(1)`$. Consequently $\Pr_\nu(y\in A)$ differs from $\theta$ in mean absolute value over $y$ by $o(1)$, using (8) at one and the equal marginals.

For all but $o(n)$ translates the new total weight tends uniformly to $b_0$ and the last approximations hold with uniform vanishing errors. For every $0\le z\le1$ the generating function under $Z$ is $\mathbb E_\nu\exp((z-1)F^0_y)$. It converges on these translates to $1-\theta+\theta\exp((z-1)b_0)$. Bounded first moments give tightness, and every subsequential limit is identified by its generating function. On the nonnegative integers this gives convergence in total variation. Truncation has vanishing cost. This proves (9).

## When the offsets can be consecutive

If a contracting conjugate carries a fixed positive fraction of $H$, the [Blaschke product argument (2)–(5)](consecutive-shifts-from-a-single-large-contraction.md#from-missing-translates-to-all-the-shifts) applies directly to $\mathbb E_\nu\Delta(A)=o(nH)$. Only the missing translate estimate is needed in its Parseval step. It gives a bounded stride and the discrepancy condition in (7) for every shift on this stride through $C/H$ for each fixed $C$. Take $C$ tending to infinity slowly. After the [bounded power choice](consecutive-shifts-from-a-single-large-contraction.md#small-rotations-of-the-blaschke-product) one can take stride one, recomputing the crossing and means there. In this case (2) and (9) hold for consecutive offsets, with lengths tending to infinity in units of $1/a$ sufficiently slowly for (2), and lengths $\lfloor b_0/a\rfloor$ for (9).
