# Deleting positions after seeing the signs

## A finite test with a choice of deletions

Fix one integer $k\ge256$. At an $N$-bit prime $p$ consider a multiplier $x$ of order at least $N$, the positions $`F=\{0,\ldots,N-1\}`$, and the set $A$ of binary sums on these positions. Test only

~~~math
                         2^N\le |A|^k\le 4^N .
~~~

Give the powers independent fair signs $`\sigma_j`$. For $i$ in the middle half $I=F\cap[N/4,3N/4)$, put

~~~math
     d_i(\sigma)=\min\left\{|D|:D\subseteq F\setminus\{i\},
               \ x^i\notin
            \sum_{j\in F\setminus(D\cup\{i\})}\{0,\sigma_j x^j\}\right\}.
~~~

Thus $`d_i`$ is the minimum size of a set meeting every representation of $x^i$ by signed powers off $i$. The deletion set is chosen **after** seeing every sign. In particular $`d_i=0`$ is the [missing event](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#the-forcing-event). Changing signs to reach that event takes at least $`d_i`$ changes, since a representation avoiding all changes survives.

**Sufficient inequality.** It would suffice to prove, for some $i\in I$,

~~~math
                   \boxed{\Pr(d_i(\sigma)\le k)\ge 2^{-k/16}.}        \tag{1}
~~~

It suffices that at arbitrarily large $N$, outside an $o(1)$ fraction of $N$-bit primes, **every** multiplier under test admits such a position. A lower bound on the fraction of signings within Hamming distance $k$ of the missing event also works, with the same threshold.

**Theorem.** Under these quantifiers (1) implies $\ln M(\alpha)>(\ln2)/(100k)$ for every nontorsion algebraic unit, and hence uniform exponential growth in the prime-cycle problem. Conversely uniform growth makes the test range empty for all sufficiently large fixed $k$. Inequality (1) is open.

There is a second consequence if the log measure bound fails. At a positive fraction of primes at every sufficiently large bit length there will be a tested multiplier with the following two properties.

* At every $i\in I$ the strict reverse of (1) holds.
* With probability at least $1-e^{-k/26}$ over one signing, there is a set $G\subseteq I$ of size at least $`(1-e^{-k/26})|I|`$ with the following property. After the signing and $G$ are known, delete any $\lfloor k/20\rfloor$ or fewer positions. Request any list of up to $\lfloor k/64\rfloor$ targets of the form $\pm x^i$ with $i\in G$, allowing repetitions. All the requests have **pairwise disjoint** representations by subsets of the remaining signed powers. Each representation omits its own target position.

For example take the original binary word $`B_j=(1+\sigma_j)/2`$. On the same event one may choose any $\lfloor k/64\rfloor$ or fewer positions of $G$ and prescribe their bits arbitrarily while preserving the original sum and freezing up to $\lfloor k/32\rfloor$ other bits. Indeed, forbid every prescribed and frozen site in the representations, using $k/64+k/32\le k/20$. For each prescribed site $i$ that must change, request $`-\sigma_i x^i`$. Flipping those sites and every site in their disjoint representations has zero effect on the sum. This holds for all choices at once for the same sampled word, with different completions allowed.

## A finite inequality for any signed list

Use any list of weights $`v_j`$ in an abelian group and the corresponding definitions, with $`v_i`$ replacing $x^i$. At fixed $i$ select a set $`J\subseteq F\setminus\{i\}`$ by independent retention at rate $q$, independently of the signs. Let

~~~math
 \begin{aligned}
     F_i(q)&=\Pr\left(v_i\notin\sum_{j\in J}\{0,\sigma_j v_j\}\right),
     \\ u_i(q)&=\mathsf I\left(B_i\,;\, B_i v_i+\sum_{j\in J}B_jv_j
                                                     \ \middle|\ J\right).
 \end{aligned}
~~~

The bits are fair and independent. Use nats for the information. For $`0<q<1`$,

~~~math
              \boxed{\mathbb E(1-q)^{d_i}\le F_i(q)
                                           \le \frac{u_i(q)}{\ln2}.} \tag{2}
~~~

Indeed, for each signing choose one minimum deletion set. If $J$ avoids this set, every representation is excluded. This accounts for all choices of deletions without a binomial factor.

For the other inequality fix $J$. Put $`y=\sum_{j\in J}B_j v_j`$ and let $`A_J`$ consist of the ordinary binary sums on $J$. The signed sums form $`y-A_J`$. Thus the absence of $`v_i`$ means the reading with $`B_i=0`$ forces that bit. By complementing the bits the same probability applies conditional on $`B_i=1`$. The posterior divergence from a fair bit is $\ln2$ on this event and nonnegative elsewhere. Average over $J$.

We will also need the version in which each weight off $i$ is first retained at rate $b$ independently. Call the retained set $C$ and the deletion number in this restricted signed list $`d_i(C)`$. For $`0<q<b\le1`$, retain a further fraction $q/b$ independently inside $C$. The resulting mask has law of rate $q$, so

~~~math
               \Pr(d_i(C)\le L)\le (1-q/b)^{-L}F_i(q)
                                    \qquad(L\ge0).                   \tag{3}
~~~

## A sharp scalar estimate for the masked collision integral

Write $`L_s=\ln(1/(1-s))`$ for $`0<s<1`$. We claim that the **largest** constant $c(s)$ such that

~~~math
        1-s\sin^2 y\le e^{-c(s)y^2}\qquad (|y|\le\pi/2)
~~~

is

~~~math
                       c(s)=\min\{s,4L_s/\pi^2\}.                   \tag{4}
~~~

The two upper bounds on the constant follow at zero and at $\pi/2$. For the other direction let $u=\sin^2 y$. The [arcsine expansion](an-abel-inequality-for-the-degrees-of-the-predictions.md#the-effect-of-a-fraction-of-an-extra-word) gives

~~~math
       -\ln(1-su)-c(s)(\arcsin\sqrt u)^2
            =\sum_{m\ge1}\big(s^m-c(s)A_m\big)\frac{u^m}{m},
       \qquad A_m=\frac{4^m}{2m\binom{2m}m}.
~~~

The ratios between successive terms of $`s^m/A_m`$ are $s(2m+1)/(2m)$, decreasing to $`s<1`$. Since $`s/A_1\ge c(s)`$, the coefficients in the series are first nonnegative and then negative. The sum at one is $`L_s-c(s)\pi^2/4\ge0`$. If $`m_0`$ is the first negative index, the sum at $u$ is bounded below by $`u^{m_0}`$ times the sum at one, proving (4).

## A sharp comparison using all integer multiples of a character

Write $D(y)$ for the distance to $\pi\mathbb Z$ and $`g_s(y)=-\ln(1-s\sin^2 y)`$. In the collision integral we can use nonnegative sums of Gaussian exponents at several integer multiples of the phase. Consider

~~~math
           g_s(y)\ge\sum_{m\ge1} w_m D(my)^2
                     \quad(y\in\mathbb R),\qquad w_m\ge0 .
~~~

Let $`a_j=\pi/2^j`$ for $j\ge1$. For $`0<s\le2/3`$ the exact maximum of $`\sum_m w_m`$ is

~~~math
           c_*(s)=\frac3{\pi^2}\sum_{j\ge1}g_s(a_j).                \tag{4a}
~~~

Indeed, summing the scalar inequality at all $`a_j`$ proves this upper bound for **every** $s\in(0,1)$. For each $m$ write $m=2^b u$ with $u$ odd. Then $`D(ma_{j+b})\ge a_j`$ since $u$ is odd, and $`\sum_{j\ge1}a_j^2=\pi^2/3`$.

For attainment put $`R_0=0`$ and $`R_j=g_s(a_j)/a_j^2`$. On $[0,\pi/2]$ the second derivative

~~~math
         g_s''(y)=\frac{2s(1-(2-s)\sin^2 y)}{(1-s\sin^2 y)^2}
~~~

is nonincreasing. Its derivative with respect to $\sin^2 y$ has sign given by $3s-2-s(2-s)\sin^2 y\le0$. Thus $`g_s(y)/y^2=\int_0^1(1-v)g_s''(vy)\,dv`$ is nonincreasing there. Take $`w_{2^{j-1}}=4^{1-j}(R_j-R_{j-1})\ge0`$, other weights zero. The sum telescopes to (4a).

Here is the pointwise inequality. Start with $y\in[0,\pi/2]$ by reflection and periodicity. For $j=1,2,\ldots$ fold the current interval $`[0,a_j]`$ into $`[0,a_j/2]`$ by replacing $`a_j/2+v`$ by $`a_j/2-v`$ for $`0\le v\le a_j/2`$. Every term from a multiple $2^j$ or higher power of two is unchanged. The first $j$ terms together equal $`R_j y^2`$ on the current interval. The difference

~~~math
      g_s(a_j/2+v)-g_s(a_j/2-v)
                     \ge \frac{2v}{a_j}g_s(a_j)
~~~

follows by concavity in $v$ from the monotonicity of $`g_s''`$ and the endpoint values. The right side equals the corresponding difference of $`R_j y^2`$. Thus folding cannot increase the residual after subtracting the sum, even for any finite truncation before its last fold. After the last fold the residual for that truncation is nonnegative since $`g_s(y)/y^2\ge R_j`$ there. Pass to the limit to finish the proof.

## How the one-step shift controls the worst interior target

Take $`v_j=\alpha^j`$ at a nontorsion algebraic unit with $H=\ln M(\alpha)$. Define $`\ell_N(t)`$ to be $1/N$ times the expected entropy in nats of the sum on the whole list with sites retained independently at rate $t$, and the mask disclosed. Adding a bit at any fixed site to a fixed mask increases entropy by its information in the new sum. This gain decreases as the other mask grows by data processing. Differentiating the multilinear mask average on the diagonal gives

~~~math
             \ell_N'(q)=\frac1N\sum_i u_i(q),\qquad
             \ell_N'(q)\le \frac{\ell_N(q)-\ell_N(s)}{q-s}
                                \quad(0\lt s\lt q<1).
~~~

Every term $`u_i(q)`$ depends just on the distances to the ends. Indeed, scale the sum by $\alpha^{-i}$, leaving an experiment with target $1$ in the interval $[-i,N-1-i]$. Extending either end can only decrease the information. If $u(q)$ is the infimum over all these intervals, we have $`u_i(q)\to u(q)`$ uniformly for $i\in I$, since each interval contains the same growing centered window. In particular the maximum over $I$ is at most $`\ell_N'(q)+o(1)`$.

The upper bound $`\ell_N(q)\le H+o(1)`$ follows from the [embedding box count](exponential-precision-at-the-abel-maximum.md#the-rate-before-reduction). For every positive integer $r$,

~~~math
        \ell_N(s)\ge H-\frac{2}{r(e^A-1)},\qquad
                      A=\pi^2 c(s) r e^{-2rH}.                       \tag{5}
~~~

Indeed Shannon entropy dominates collision entropy and Jensen allows averaging the collision probability before taking the negative log. The average collision integral has factors $`1-s\sin^2 y_j`$ with $`\chi(\alpha^j)=e^{2\mathrm i y_j}`$ and $`|y_j|\le\pi/2`$ on the character torus. Use the [reflected Gaussian bound (5)](../../research/lehmer-mahler-measure/what-random-thinning-retains-at-one-slow-prime-multiplier.md#a-finite-lower-bound-from-the-masked-collision-kernel) with its pointwise majorant replaced by (4). In that argument the factors raised to power $r$ are now bounded by $`e^{-2\sigma^2 y_j^2}`$ with $\sigma^2=rc(s)/2$. This gives the lower bound $`r^{-1}\ln(D_\sigma/D_{\sigma e^{-rH}})`$ after dropping a nonnegative rank term, where $`D_a=\sum_{l\in\mathbb Z}e^{-l^2/(2a^2)}`$. Poisson summation gives an error below $H$ of at most $`r^{-1}\ln(1+2\sum_{l\ge1}e^{-A l^2})\le 2/[r(e^A-1)]`$, as claimed.

More generally, (5) holds with $c(s)$ replaced by any total weight $C>0$ from the preceding scalar comparison. For finite weights the collision integral is bounded above by

~~~math
   \int \prod_{m:w_m>0}
           \left(\exp\left(-C\sum_j D(m y_j)^2\right)\right)^{w_m/C}
                      \,d\chi
     \le \int\exp\left(-C\sum_j D(y_j)^2\right)\,d\chi .
~~~

Indeed apply Hölder and use that $\chi\mapsto\chi^m$ preserves Haar probability on the character torus, for every $m\ne0$. The same Gaussian calculation applies to the right side. For infinitely many weights truncate first and pass to the limit in the estimate (5).

Combining with (2), at fixed unit, parameters and stride,

~~~math
         \limsup_{N\to\infty}\max_{i\in I} F_i(q)
                    \le \frac{2}{r(q-s)(\ln2)(e^A-1)} .             \tag{6}
~~~

For perspective, choose $r=\lfloor1/(2H)\rfloor$ for small $H$ and use (3) with $b=1$ and $L=a/H$. For any fixed $`0<s<q<1`$ and total weight $C$ as above, the bound for the limsup of the probability is

~~~math
      O_{s,q}\left(H\exp\left\{
           -\frac{\pi^2 C/(2\mathrm e)-a L_q}{H}
                                \right\}\right).
~~~

Taking $C=c(s)$ in (4) already allows all $`0<a<2/\mathrm e`$. With (4a) the range extends to

~~~math
     0\lt a<\frac3{2\mathrm e}\sum_{j\ge1}\sin^2(\pi/2^j)
                       = 0.936\ldots .
~~~

In fact this endpoint is the supremum of $`\pi^2 C/(2\mathrm e L_q)`$ over all the indicated integer-multiple comparisons and $`s<q`$. The upper bound follows by summing at $`a_j`$ and using $`g_s(y)\le L_s\sin^2 y`$ by convexity in $\sin^2 y$. For the reverse take $s\downarrow0$ and $q=s+s^2$, using $`g_s(y)/L_s\to\sin^2 y`$ and dominated convergence in (4a).

## The explicit deletion bound

Suppose some nontorsion unit has log measure at most $(\ln2)/(100k)$. The [construction of a source](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#choosing-a-source-in-the-band) gives a fixed unit with

~~~math
              1.01(\ln2)/k\le H\le 1.02(\ln2)/k .
~~~

Take $r=\lfloor k/(2.04\ln2)\rfloor$. Then $r\ge0.70k$ and $2rH\le1$. In (6) take $s=7/8$ and $q=s+1/(8k)$. Since $`4\ln8/\pi^2<7/8`$,

~~~math
        A\ge \frac{6}{1.02\mathrm e}\,k-\frac{4\ln8}{\mathrm e}
                              \ge 2.16k-3.1 .
~~~

For every sufficiently large $N$ the bound (6) gives $`F_i(q)\le40e^{-A}`$ uniformly over $I$, using $r(q-s)\ge0.70/8$ and $k\ge256$. As $(1-1/k)^{-k}\le4$, (3) gives

~~~math
        \Pr(d_i\le k)\le 160\exp\big(k\ln8-2.16k+3.1\big)
                                       <2^{-k/16}.
~~~

This proves the required strict inequality at the unit.

## Many requests chosen after the signing

For the same $r$ take

~~~math
          m=\lfloor k/16\rfloor,\qquad T=k/m\ge16,\qquad
          b=1/m,\qquad s=5b/8,\qquad q=3b/4 .
~~~

Here $c(s)\ge4s/\pi^2$, giving $A\ge (5/2)(0.70)T/\mathrm e>0.64T$ and $r(q-s)\ge0.70T/8$. Hence (6) gives $`F_i(q)\le 2.5e^{-0.64T}`$ at every sufficiently large $N$, uniformly over $I$.

Independently assign each position one uniform color among $m$. Fix the target position $i$. Call a color bad if, using just its sites off $i$, some deletion of at most $T/5$ sites prevents representing at least one of $x^i,-x^i$ in the prime cycle, or $\alpha^i,-\alpha^i$ when working at the unit. For now work at the unit. The mask of a single color has rate $b$. By (3) and symmetry in the signs, the chance this color is bad is at most

~~~math
                  5 e^{-0.64T}4^{T/5}\lt e^{-T/4}.                     \tag{7}
~~~

This bound also controls simultaneous failures. For any specified list of $l$ distinct colors the probability all are bad is at most $e^{-lT/4}$. To prove this, average over the signs conditional on the color classes. The events for the different colors are then independent since they use disjoint sites. Their conditional probabilities are decreasing functions of the respective sets, since adding sites cannot destroy resilience to deletion.

For clarity, the membership indicators of the color classes have nonpositive covariance between any two increasing functions of disjoint sets of indicators. At one position at most one indicator can be one. Subtract the respective function values at all zeroes, leaving nonnegative functions whose product is zero. For multiple positions condition on all but one position. The conditional covariance is nonpositive by the one-position result. The two conditional means still depend increasingly on disjoint sets of remaining indicators, so induction gives the claim. Applying it to negatives gives the same conclusion for decreasing functions. A product of nonnegative decreasing functions is decreasing, so iterating proves the stated probability bound using (7).

Thus the chance that at least $m/2$ colors are bad for $i$ is at most

~~~math
                2^m e^{-k/8}\lt e^{-k/13}.
~~~

By averaging over $i$ and Markov's inequality, except with probability $e^{-k/26}$, the set $G$ of targets with more than $m/2$ good colors has size at least $`(1-e^{-k/26})|I|`$. The conclusion concerns the signs alone, since the probability a signing admits such a coloring is at least the joint success probability.

Now fix the coloring and the signing. Any deletion of at most $k/20$ sites removes more than $T/5$ sites from fewer than $m/4$ colors. Thus for every $i\in G$ more than $m/4$ of its good colors can still be used. For at most $\lfloor k/64\rfloor=\lfloor m/4\rfloor$ requests, assign a distinct available good color to each request greedily. Each assigned class supplies a representation, and the distinct colors give disjointness. No independence over the requests or over the target positions was required.

## Transfer to the prime cycle

The [partition preservation and prime count](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) give a positive proportion of $N$-bit primes at every sufficiently large bit length with reducing roots satisfying the size and order tests. For each representation in this note the target position itself is excluded, so the signed equality is a difference of two binary sums. The whole binary partition is preserved. This transfers all representations, their absence, the minimum deletion numbers and the simultaneous disjointness assertions without a union loss. The strict reverse of (1) at every tested position of these inputs contradicts the proposed inequality, proving the theorem.
