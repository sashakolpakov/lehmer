# The cost of the phase bias at each position of a large Fourier set

At a prime $p$ put $n=\lceil\log_2 p\rceil$ and take any $x$ of order at least $n$. For uniform $\xi$ let $t_i=\xi x^i/p\bmod1$, $0\le i\lt n$. Use the [local cutoff](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold)

~~~math
   \gamma=\min\big(\{1/100\}\cup
        \{\ln M(P):P(x)=0\bmod p,\ \deg P\le n/20\}\big),
~~~

where $P$ ranges over minimal polynomials of nontorsion algebraic units. Take any $0\lt\sigma\le\gamma$ with $\sigma\to0$, $M=n\sigma\to\infty$. A second setting is Haar probability on the additive characters of $\mathbb Z[\beta]$, with $t_i$ the turns at $\beta^i$ for a nontorsion unit of log measure $H\to0$. There use $\sigma=H$ and $d\ln(3n)=o(M)$ with $d$ the degree.

## Three tail estimates

Write $`\|t\|`$ for distance to the nearest integer. For an independent sampling fraction $q$, put

~~~math
    G_q(t)=1-\tfrac{2q}3(1-\cos(2\pi t)),\qquad
    D_q=-\sum_{i\lt n}\ln G_q(t_i),\qquad
    c_* =\ln\frac8{3+2\sqrt2},\qquad
    c_{1/2}=\frac{\ln(6/5)}{\log_2(4/3)} .
~~~

The integral of $e^{-D_q}$ is the return probability of the ternary experiment with independent sampling. In either setting, for fixed $0\lt u\lt1$,

~~~math
  \boxed{\begin{aligned}
   \ln\Pr\left(\sum_i\|t_i\|^2\le un/15\right)&\le -(1-u)M+o(M),
   \\ \ln\Pr(D_{1/2}\le u c_{1/2}n)&\le -(1-u)M+o(M),
   \\ \ln\Pr(D_{3/8}\le u c_* n)&\le -(1-u)M+o(M).
  \end{aligned}}                                                       \tag{1}
~~~

In the Haar setting and at the [selected primes under failure of uniform growth](../2026-12-19/all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with $M$ taken as the log binary support, the last line is an equality up to $o(M)$. In those settings the first and second lines have the matching **lower** estimates with $1/15$ replaced by $1/12$ and $c_{1/2}$ replaced by $\ln(6/(2+\sqrt3))$. Thus for the first line the coefficient of the allowed squared energy in the upper exponent is $15$ versus $2\pi^2$ from the first cosine alone. Further, in those settings for all fixed $s\ge0$,

~~~math
   \boxed{\displaystyle
        \lim\frac1M\ln\mathbb E e^{-s(M/n)D_{3/8}/c_*}=-\min(s,1).}   \tag{2}
~~~

The rate is on scale $M$. For the fixed fraction question the outstanding issue is to obtain a rate on scale $n$ uniformly.

## An inequality for every frequency event

Fix a positive integer $B$. Let $E$ be any event of positive probability and set

~~~math
      b_i=\max_{1\le l\le B}
                   |\mathbb E(e^{2\pi\mathrm i l t_i}\mid E)|.
~~~

We will use a conditioning refinement. For every $\varepsilon\gt0$ there is $E'\subseteq E$ with $\Pr(E')\ge e^{-\varepsilon M}\Pr(E)$ such that **with the $b_i$ computed on $E'$**,

~~~math
    \boxed{\displaystyle
     -\ln\Pr(E')\ge \sigma\sum_{i\lt n}\log_2(1+b_i)
                                   -O_B(\varepsilon M)-o(M).}         \tag{3}
~~~

The gain over a linear bound for the bias is strict at every intermediate bias. We will also prove (3) with the selected-prime normalization $\sigma=M/n$.

### Conditioning to control deterministic linear tests

Let $X$ be the real vector of cosines and sines through harmonic $B$ at every site. Its squared norm is $Bn$. We can choose $E'$ as above so that, writing $v=\mathbb E_{E'}X$, for every deterministic $w$ of norm at most $\sqrt{Bn}$,

~~~math
          \Pr_{E'}(|w\cdot(X-v)|\gt\varepsilon n)\le e^{-c M}          \tag{4}
~~~

for some $c=c(\varepsilon,B)\gt0$ and all large inputs.

Here are details. Let $a=\varepsilon^2/(100B)$, taking $0\lt\varepsilon\lt1$. Split a log probability budget $\varepsilon M$ into $K\gt 4B/a$ equal steps. Among events inside $E$ using at most $j$ steps, let $V_j$ be the supremum of the squared norm of the conditional mean divided by $n$. Since $0\le V_j\le B$, some $j\lt K$ has $V_{j+1}-V_j\lt a$. Choose an event using at most $j$ steps with mean $v_0$ within $a$ of this supremum in normalized squared norm. Restrict to $v_0\cdot(X-v_0)\ge-an$. This retains at least $a/(2B+a)$ of its probability by the zero mean and bounded range. Call this event $E'$. On every subevent using at most $j+1$ steps in total the mean differs from $v_0$ by at most $2\sqrt{an}$, by expanding the squared norm. This includes $v$ itself. If (4) failed, one sign of the violation would give another such subevent for $c=\varepsilon/(3K)$, but its mean would have to differ from $v$ by more than $\varepsilon\sqrt{n/B}$. This is impossible.

### Sampling according to the actual phases

Choose $l_i$ attaining the conditional maximum and rotations $\psi_i$ so that

~~~math
           g_i=1+\cos(2\pi l_i t_i-\psi_i),\qquad
                     \mathbb E_{E'}g_i=1+b_i .
~~~

Put $a=\sigma/\ln2$ in the remainder of the proof. On $E'$ restrict once more to the event $E''$ where $|\sum_i(g_i/(1+b_i)-1)|\le\varepsilon n$. This loses a fraction at most $e^{-cM}$ by (4). Draw a frequency given $E''$ and then a random mask $J$ with conditionally independent inclusion odds $a g_i/(1+b_i)$. Denote its marginal by $\mu$, and let $\pi$ use independent odds $a$. The law satisfies $`\mu(J\cup\{i\})\le2a\mu(J)`$ for $i\notin J$. For each deterministic $f\in[0,1]^n$,

~~~math
  \Pr_\mu\left(\left|\sum_{i\in J} f_i-a\sum_i f_i\right|
                           \gt C\varepsilon M\right)\le e^{-c' M} .    \tag{5}
~~~

Indeed (4) applies to the linear test with coefficients $f_i/(1+b_i)$ and the chosen rotations. Converting odds to probabilities costs $O(na^2)=o(M)$ in the mean. The remaining fluctuation is controlled by the exponential bound for independent bounded variables of total variance $O(M)$. The same estimates hold for the mean absolute error by the second moment bound $\mathbb E_\mu |J|^2=O(M^2)$.

For any mask use the normalized collision integral

~~~math
       W(J)=\mathbb E\prod_{i\in J}(1+\cos(2\pi l_i t_i)).
~~~

It equals $2^{|J|}$ times the collision probability of independent fair bits with digits $0,l_i$ on $J$. It is at least one. By expansion, removing the rotations increases the integral of the product. Dropping the restriction to $E''$ in this nonnegative integral gives

~~~math
       \frac{\mu(J)}{\pi(J)}
          \le \frac{e^{O(\varepsilon M)+o(M)}}{\Pr(E'')}
                  W(J)\prod_{i\in J}(1+b_i)^{-1}.
~~~

Indeed the log ratio of the products of the normalizing factors on $E''$ is at most $a\varepsilon n+O(na^2)$. Take logarithms and average under $\mu$. Relative entropy is nonnegative, and (5) applies to $f_i=\log_2(1+b_i)$. This proves (3) once we show

~~~math
                      \mathbb E_\mu\ln W(J)\le
                              O_B(\varepsilon M)+o(M).               \tag{6}
~~~

### Bounding the collision under the changed mask law

First work at the unit. The [short description inequality (7) for several harmonics](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-entropy-estimate-with-several-harmonics) applies by the insertion bound, with the digit sets fixed in advance. For every fixed tolerance $\eta\gt0$ on a further subsequence of every subsequence it gives

~~~math
       \mathbb E_\mu\ln W(J)\le
        \mathbb E\left[(\ln2)\sum_{i\in J} F_i-H\sum_i F_i\right]
                                                      +\eta M .
~~~

The vector $F\in[0,1]^n$ is chosen from a list of expected length $\exp(o(M))$ depending only on an independent seed. Thus (5) applies simultaneously to all list members by a union bound. Exceptional contributions are negligible by Cauchy–Schwarz. As $a\ln2=H$, (6) follows on sending $\eta$ to zero.

At the selected primes the [common lift](../2026-12-19/a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) has $H\sim M/n$ and $d\ln(3n)=o(M)$. Bounded digit differences lift exactly by the norm bound $nH+d\ln(Bn)=o(n)$. Thus the preceding proof works there too, with $a\ln2=H+o(H)$.

### Transfer to every eligible prime

Pass to a subsequence on which the minimum log binary support per site over all nonempty subsets of $[0,n)$ has a limit. If this limit is positive, the [large support case of the alphabet estimate](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#passing-to-every-prescribed-set-at-a-prime) gives $\ln\mathbb E W(J)=O_B(n a^2)$ for independent inclusion probability $2a$, with the implicit constant also depending on the positive limit. This dominates the mean under $\mu$ by its conditional construction and monotonicity of $W$. Jensen gives (6).

Otherwise the [common lift and its projection bound](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) give a unit with $H\to0$, $H\ge\sigma$ and

~~~math
                   W(J)\le e^{o(|J|)}W_{\beta}(J)
~~~

uniformly, by the same bounded-digit comparison as in the alphabet estimate. Here $W_{\beta}$ is the normalized integral at the unit. This comparison costs $o(M)$ in (6). We need the short description at a sufficiently long width and on the scale of $H$.

Take $r=\lfloor H/\sigma\rfloor$. On each of $K$ successive blocks of $n$ positions independently take the union of $r$ independent copies of $J$ drawn from $\mu$, using the same digit choices on all copies and blocks. Choose $K$ sufficiently large that $N=Kn$ satisfies $d\ln(3N)=o(NH)$. Denote the union mask by $U$. Its inclusion odds conditional on the other sites are at most $(1+2a)^r-1=O(H)$, by conditioning on the other sites in each individual copy. For a deterministic $f\in[0,1]^N$ the upper bound

~~~math
        \sum_{i\in U}f_i\le \frac{H}{\ln2}\sum_{i\lt N}f_i
                                      +O(\varepsilon NH)
~~~

fails with probability at most $e^{-c'' NH}$. Indeed we may count repeated sites with multiplicity. For one copy the centered error in (5) has moment generating function at a sufficiently small fixed positive $s=s(\varepsilon,B)$ at most $\exp(C s\varepsilon M+o(M))$. Split at the threshold in (5) and use Cauchy–Schwarz on the exception, since $\mathbb E_\mu e^{2s|J|}\le\exp(O(sM))$ for $s\le1$. Multiply over copies and use $KrM\asymp NH$ and $ra\le H/\ln2$. This proves the stated concentration by exponential Markov. The short description now gives $\mathbb E\ln W_\beta(U)\le O(\varepsilon NH)+o(NH)$ as before.

For disjoint masks the normalized integral of the union is at least the product of the normalized integrals, by nonnegative Fourier coefficients. Deleting one site costs at most $\ln2$ in its logarithm, by the pointwise bound on a factor. The expected number of deleted repetitions is $O(Nr^2 a^2)=o(NH)$, and translation preserves the integral since $\beta$ is a unit. This proves (6) after division by $Kr$, completing (3).

## From the individual biases to the tails

Use any probability law on turns $t$. Put $X=\cos(2\pi t)$ and $b=\max_{1\le l\le B}|\mathbb E e^{2\pi\mathrm i l t}|$ for $B\ge2$. Then $\mathbb EX\le b$ and $\mathbb EX^2\ge(1-b)/2$. For any decreasing function $f$ on $[-1,1]$ with $f''\ge2a\ge0$, Taylor expansion at $b$ gives

~~~math
          \mathbb E f(X)\ge f(b)+a((1-b)/2-b^2)_+ .                 \tag{7}
~~~

For $f(x)=\arccos^2 x$ we have

~~~math
   2/3\le f''(x)=4\int_0^\infty\frac{s\,ds}{(s^2+2xs+1)^2}
                             \le \frac{8}{3(1+x)^2}
~~~

in the interior, by comparing the denominator before squaring with $(s+1)^2$ and $(1+x)(s+1)^2/2$. The identity follows by differentiating the integral of the reciprocal quadratic. Thus

~~~math
    f(b)+\tfrac13((1-b)/2-b^2)_+\ \ge                     \frac{4\pi^2}{15}\log_2\frac2{1+b}.
~~~

Indeed the difference is concave on $[0,1/2]$ and $[1/2,1]$. Checking the three endpoints uses $\pi^2\lt10$ and $2^{19}\lt3^{12}$. With (7) this proves $`15\mathbb E\|t\|^2\ge1-\log_2(1+b)`$.

For the other two bounds take $f(x)=-\ln(1-\alpha+\alpha x)$ with $\alpha=1/3$ or $1/4$, and $C=c_{1/2}$ or $`c_*`$ respectively. We claim

~~~math
                  \mathbb E f(X)\ge C\log_2\frac2{1+b}-O(2^{-B}).
~~~

On $[1/3,1]$ use (7) with $a=\alpha^2/2$. The difference of that bound and the target is concave on either side of $1/2$, since $f''(b)(1+b)^2\le4\alpha^2\lt C/\ln2$. At $1$ the difference vanishes. At $1/2$ it vanishes for $\alpha=1/3$ and exceeds $0.002$ for $\alpha=1/4$. At $1/3$ it exceeds $0.003$ in both cases.

On $[0,1/3]$ put $r=(1-\alpha-\sqrt{1-2\alpha})/\alpha$. Expanding $f(\cos y)=2\ln(1+r)-2\Re\ln(1+r e^{\mathrm i y})$ gives

~~~math
           \mathbb E f(X)\ge 2\ln(1+r)+2b\ln(1-r)-O(2^{-B}).
~~~

The difference before the error is concave after subtracting the target, nonnegative at zero and greater than $0.005$ at $1/3$. The decimal inequalities above also follow by the expansion $\ln x=2\sum_{j\ge0}u^{2j+1}/(2j+1)$ with $u=(x-1)/(x+1)$, taking twenty terms and bounding the remaining absolute sum by $2|u|^{41}/(41(1-u^2))$.

Apply the respective estimates to the individual conditional phase laws in (3), with $E$ the tail event. Sum over the sites, use the event restriction on $E'$, then send $\varepsilon$ to zero and $B$ to infinity. This proves (1).

## Attaining the rates

In the two long-width settings take $0\lt v\lt u$. The [prescribed interval estimate](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#the-estimate) gives a probability at least $\exp(-(1-v)M-o(M))$ for phases uniformly small on a prefix of proportion $1-v$ and equidistributed on the rest to any fixed tolerance. For Haar characters the same estimate follows by using the finite quotients $\mathcal O/L\mathcal O$ for arbitrarily large integers $L$, where $\mathcal O=\mathbb Z[\beta]$. Their dual grids tend to Haar measure, and one can take the events given by closed inequalities for the three costs at the desired thresholds. The bound is uniform in these quotients once their size exceeds $e^M$. At the selected primes $M\sim nH=o(\ln p)$.

The Haar means of the three costs per site are respectively $1/12$, $\ln(6/(2+\sqrt3))$ and $`c_*`$. Letting $v$ increase to $u$ gives the asserted lower bounds. Finally a fixed fine partition of $`D_{3/8}/(nc_*)`$ between zero and one gives (2) from (1) and the matching probabilities, sending the mesh to zero. Values above one cost at least $sM$ in the exponent. Thus one obtains the full linear tail at a fixed ternary sampling fraction even though the logarithm of its Fourier transform has alternating harmonic coefficients.
