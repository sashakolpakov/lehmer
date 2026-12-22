# The Abel remainder and a Gaussian crossing after a few cuts

Use the [variance experiment](the-variance-at-a-random-crossing-of-the-abel-bound.md#a-finite-test-with-a-non-strict-bound-at-every-input) at an odd $n$-bit prime $p$. We allow any list of nonzero residues $`y_i`$ in place of the powers $x^i$, $`0\le i\lt n`$. Put

~~~math
 f(v)=\frac4{5-3\cos(2\pi v)},\quad F_i(r)=f(r y_i/p),\quad
 G=\frac1n\sum_i F_i,\quad
 Z_k=\mathbb E_{r\in\mathbb F_p}\prod_{l=1}^k F_{I_l}(r).
~~~

The $`I_l`$ are independent uniform positions. Write $`\nu_k`$ for the frequency law proportional to the product, $`b_k=\nu_k(G)-1`$, $`u_k=\mathbb E b_k`$ and $`V_k=\mathop{\mathrm{Var}}_{\nu_k}G`$. The expectation outside the frequency law is over positions. Define

~~~math
 P(z)=(1-z)\sum_{k=0}^{n-1}u_k z^k+z^n,\qquad
 \mathcal A(z)=\tfrac14-P(z)+P(z^2).
~~~

## The unconditional bound

For every list, including every genuine power sequence, and $n\ge8$,

~~~math
 \boxed{\displaystyle
   \mathcal A(e^{-1/h})\gg h/n\quad(1\le h\le n),\qquad
   \liminf \frac n h\mathcal A(e^{-1/h})\ge\frac{2\ln2-1}{32}
       \quad(h\to\infty,\ h=o(n)).}                                  \tag{1}
~~~

This improves the [remainder from transition width](smoothing-the-variance-by-forcing-repeated-positions.md#uniform-estimates). The constant in (1) is sharp even if multiplication by one fixed residue within the list is interrupted only an arbitrarily slowly growing number of times. The proof below also gives the limiting distribution of the crossing in that example. A fixed positive margin for genuine powers on all the small scales remains open.

Indeed the [positive covariance proof](the-variance-at-a-random-crossing-of-the-abel-bound.md#positivity-normalization-and-the-sharp-bound) applies verbatim to this list. Each $`\nu_k(F_i)`$ increases weakly along every path from at least one to at most two. Write $`Q_k=\mathbb E\ln Z_k`$ and $`g_k=Q_{k+1}-Q_k=\mathbb E\ln\nu_k(F_{I_{k+1}})`$. Then $`g_k`$ is nondecreasing and $`u_{k+1}-u_k\le\mathbb E V_k`$.

After seeing $i$ at least once, place one occurrence first, which preserves the final law on frequencies. Monotonicity then bounds its final mean from below by

~~~math
 \frac{\mathbb E_r F_i^2}{\mathbb E_r F_i}
 \ge\frac{5/4}{1+2/(3^p-1)}=1+\alpha_p .
~~~

Here $`f(v)=\sum_{d\in\mathbb Z}3^{-|d|}e^{2\pi\mathrm i dv}`$, so the second moment dominates $`\int_0^1 f^2=5/4`$. Thus $`\alpha_p\ge1/8`$ and $`\alpha_p\to1/4`$. With $`r_k=1-(1-1/n)^k`$, comparison of each mean with $`1+\alpha_p`$ on visited sites and one elsewhere gives

~~~math
 0\le u_k-\alpha_p r_k
 \le 2\big(g_k-r_k\ln(1+\alpha_p)\big),\qquad
 1-u_k\le 2(\ln2-g_k).                                                \tag{2}
~~~

Let $R$ have cumulative probabilities $`u_k`$ for $`0\le k\lt n`$ and one at $n$. Then $\mathcal A(z)=\mathbb E(z^R-1/2)^2$. For $8\le h\le n$ the event $R\le\lfloor h/4\rfloor$ has probability $\gg h/n$ by (2). For $1\le h\le8$ use $R\ge8$, of probability $`1-u_7\ge4^{-7}\mathbb E_r(2-G)\gg1`$, since each multiplier is in $[1/2,2]$. For the limiting constant, use the nonincreasing function $`(z^R-1/2)_+^2`$ and the cumulative lower bound $`\alpha_p r_k`$. This gives

~~~math
 \mathcal A(e^{-1/h})\ge
 \frac{\alpha_p}n\sum_{j=1}^{n-1}(1-1/n)^{j-1}(e^{-j/h}-1/2)_+^2.
~~~

The limiting coefficient of $h/n$ on the right is $`\frac14\int_0^{\ln2}(e^{-v}-1/2)^2\,dv=(2\ln2-1)/32`$.

## Sharpness after a few cuts

Take integers $q\to\infty$ with $q^3(\ln n)^2=o(n)$ and put

~~~math
 a=\lfloor e^{\sqrt q}\rfloor,\qquad m=\lfloor n/q\rfloor,\qquad
 B=a^{100m},\qquad C=\ln(Ba^m)=101m\ln a.
~~~

Choose any $n$-bit prime with $`\mathop{\mathrm{ord}}_p(a)\ge n`$. Such primes exist for large $n$ by the prime number theorem since $`\prod_{j=1}^{n-1}(a^j-1)`$ has only $O(n^2\ln a)$ prime divisors. There are lists starting at one, satisfying $`y_{i+1}=a y_i`$ except at most $q$ times, with all entries distinct and **no** nonzero relation on at most $m$ sites with integer coefficients of absolute value below $a$. They satisfy the following estimates.

The log number $S$ of binary sums is $C+O(q\ln n)$, so $S\sim101n/\sqrt q=o(n)$. There is a deterministic center $`k_\star`$ with

~~~math
 k_\star=\frac S{\ln2}+
     \left(\frac{\ln(5/4)}{2\ln2}+o(1)\right)
           \frac{(S/\ln2)^2}{n},\qquad T=\frac{k_\star}{\sqrt n}.
~~~

For $`h=k_\star/\ln2`$, the expression $(n/h)\mathcal A(e^{-1/h})$ converges to the constant in (1).

With $\Phi$ the standard normal distribution function and $\sigma=\ln(5/4)/\sqrt2$, at every fixed real $v$,

~~~math
  u_{\lfloor k_\star+vT\rfloor}\longrightarrow
              \Phi(v\ln2/\sigma).                                    \tag{3}
~~~

The same limit holds for the probability that $`b_k`$ has crossed any fixed level in $(0,1)$ by this time. In particular the order $`k_\star/\sqrt n`$ of the [lower bound on transition width](smoothing-the-variance-by-forcing-repeated-positions.md#uniform-estimates) is attained, and some $`k=k_\star+O(T)`$ has $`\mathbb E V_k\gg\sqrt n/k_\star`$.

## Comparing the prime integral to independent block integrals

Use $q$ full blocks of length $m$ and a final shorter block if needed. Initially take

~~~math
 y_{b,s}=Y_b a^s,\qquad 0\le s\lt \text{length of block }b,
~~~

with independent uniform integer seeds $`Y_b`$ in $[1,B]$. A common rescaling at the end makes the first entry one and preserves every assertion. All sums with coefficients of magnitude below $a$ have absolute value $`\le n e^C\lt p`$ for large $n$. In a nonzero relation at least one block coefficient of $`Y_b`$ is nonzero by reducing at its first nonzero digit modulo $a$. Thus the probability of any of the forbidden sparse relations is at most $(en/m)^m(2a)^m/B=o(1)$, by padding the support to $m$ sites. This includes repeated entries.

For a fixed list of draws let $`L_k`$ be the log integral obtained by replacing $`rY_b/p`$ by independent uniform circle variables $`\theta_b`$, so a site contributes $`f(a^s\theta_b)`$. Set $`\phi_k=k\ln2-L_k`$. With independent integer digits of law $`\Pr(\xi=d)=3^{-|d|}/2`$, write $`C_b=\sum_{l:I_l=(b,s)}\xi_l a^s`$, summing over all occurrences in block $b$. Fourier expansion gives, conditional on positions and seeds,

~~~math
 e^{-\phi_k}=\Pr(C_b=0\ \text{for all }b),\qquad
 2^{-k}Z_k=\Pr\left(\sum_b Y_b C_b=0\bmod p\right).                    \tag{4}
~~~

In particular $`0\le L_k\le\ln Z_k\le k\ln2`$. Also for $k\le n$, summing over $0\le r\le p e^{-C}/n$ gives

~~~math
        \ln Z_k\ge k\ln2-C-O(\ln n)                                   \tag{5}
~~~

since every $`F_i(r)/2`$ there is at least $1-O(n^{-2})$.

We show there is a choice of seeds with the sparse property and claimed support estimate, for which uniformly at $`k_0=\lfloor C/(2\ln2)\rfloor\le k\le n`$,

~~~math
 \begin{aligned}
 Q_k&=\mathbb E\max(L_k,k\ln2-C)+O(q\ln n),
 \\ \Pr\big(\phi_k\lt C-\delta,\ Z_k/e^{L_k}>1+\epsilon\big)
    &\le n^{-10}+\epsilon^{-1}\exp(-\delta+O(q\ln n))
           \qquad(\delta,\epsilon>0).
 \end{aligned}                                                        \tag{6}
~~~

Call a list good if, for every $0\le t\le m$, both the first $t$ and the last $t$ levels across the $q$ full blocks have at least

~~~math
                  12t\log_2 a - K\ln n
~~~

distinct occupied sites each, with $K$ a large absolute constant. The probability of failure is $\le n^{-10}$ already at $`k_0`$. Indeed first take independent Poisson counts of mean $`k_0/n`$ per site. The expectation in either test is $`qt(1-e^{-k_0/n})\ge25t\log_2 a`$ for large $n$. The binomial lower tail bound, summed over the $2m$ tests with positive threshold, suffices even after conditioning the total to be $`k_0`$ at cost $O(\sqrt n)$ by Stirling's formula. Goodness is preserved on adding draws. A list using each site once is also good.

For every fixed good list of length at most $n$, we bound the seed expectation of the extra probability in (4), meaning the contribution from coefficient vectors other than zero. The same estimate will hold with digits given by differences of two independent fair bits. Discarding $`|\xi_l|>n^2`$ costs $O(n3^{-n^2})$, and all congruences on the remaining event are integer equalities since $`n^3e^C\lt p`$. For a nonzero vector put $`A=\max_b|C_b|\le n^3 a^m`$ and $`d=\gcd_b|C_b|`$. The probability over the seeds is at most $2d/(BA)$. Indeed omit one maximizing seed. The others must give zero modulo $A$, with probability $d/A$ for uniform residues by the size of the image subgroup. The actual probability is at most $(1+A/B)^{q+1}\le2$ times this. The omitted seed then has at most one possible value.

Take integers $0\le t\le v$ with $`a^t\le d\lt a^{t+1}`$ and $`a^v\le A\lt a^{v+1}`$. For any fixed $d$ in this range the digit probability of these conditions and the cap is bounded by

~~~math
  \exp(O(q\ln n))\,a^{-4(t+m-v)}.                                    \tag{7}
~~~

To see this, at each occupied site reserve one digit, exposing its integer quotient on division by two but leaving the parity random. Expose every other digit. The remaining bits are independent with atoms at most $3/4$, since probabilities of adjacent digits have ratio at most three in either direction. For differences of fair bits just expose the second bit and reserve the first. Use the cap only as a necessary condition, without conditioning the bits on it.

First count the possible bit assignments at levels $s\ge v+1$. In each block the contribution there divided by $a^{v+1}$ is an integer of magnitude at most $1+n^3$, since all the lower terms together are bounded by $n^3 a^v$ and $`|C_b|\lt a^{v+1}`$. Distinct assignments give distinct integers by base $a$ expansion. For each such choice, expose all remaining bits except those at levels $`s\lt t`$. In each block divisibility by $d$ allows at most one assignment to these bottom bits since their variable sum is nonnegative and less than $a^t\le d$. The high and low levels are disjoint. Goodness thus bounds the probability by

~~~math
  \exp(O(q\ln n))\,(3/4)^{12((m-v-1)_++\min(t,m))\log_2 a}.
~~~

This gives (7) since $`12\log_2(4/3)>4`$, $v\le m+3\ln n/\ln a$, and $\ln a=O(q\ln n)$.

Multiply (7) by $2a^{t+1-v}/B$ and sum over at most $a^{t+1}$ choices of $d$ in the bin. As $2t-v-4(t+m-v)\le-m+O(\ln n/\ln a)$, summing over the polynomially many bins bounds the extra probability by $\exp(-C+O(q\ln n))$.

Apply Markov's inequality with a factor $n^3$ to the mean extra probability over good lists, counting bad lists as zero, at each $k$. Apply it also to the fair-bit difference probability on the list using every site once. With probability $1-o(1)$ all these bounds hold with the factor absorbed, so fix such seeds avoiding the sparse relations. For fair-bit differences the local probability is $2^{-n}$ by uniqueness within each block. Cauchy–Schwarz therefore gives $S\ge C-O(q\ln n)$, while the integer range gives $S\le\ln(1+n e^C)$.

Finally, writing $`E_k=2^{-k}Z_k-e^{-\phi_k}\ge0`$, the excess of $`\ln Z_k`$ over the maximum in (6) is at most $`\ln(1+e^C E_k)`$. On good lists apply Jensen's inequality with $`E_k`$ set to zero off those lists. Bad lists cost at most $n^{-10}k\ln2$. Together with (5) this gives the first assertion of (6). The second follows by Markov since the indicated event requires $`E_k>\epsilon e^{-C+\delta}`$.

## The effect of repeated draws in the block integral

Let $`M_i`$ count the occurrences of a site among $k$ draws, $`D_k=\sum_i\binom{M_i}2`$, $w=\ln(5/4)$ and $`\mu_k=\mathbb E L_k`$. For $k\sim C/\ln2$ we claim

~~~math
 \mu_k=(w+o(1))\binom k2/n,\qquad
 \frac{L_k-\mu_k}{k/\sqrt n}\ \Longrightarrow\ N(0,w^2/2).             \tag{8}
~~~

When the next draw is $i=(b,s)$, we have the deterministic bound

~~~math
 |L_{k+1}-L_k-wM_i|
 \ll M_i\,1_{\{M_i\ge2\}}
      +\sum_{s'\ne s}M_{b,s'}a^{-|s'-s|}.                            \tag{9}
~~~

For $`M_i\ge2`$ this follows from $1/2\le f\le2$. Otherwise push the integral in block $b$ to $`y=a^s\theta_b`$ modulo one. The product at lower levels becomes a weight obtained by averaging over branches $`\theta_b=(y+l)/a^s`$, $`0\le l\lt a^s`$. Its log oscillation on $`0\le y\lt 1`$ is bounded by a constant times $`\sum_{s'\lt s}M_{b,s'}a^{s'-s}`$ by the bounded log derivative of $f$ on every branch. Removing this weight costs at most that oscillation in the log ratio. If the next occupied higher level is $s+r$, the remaining higher product is invariant under translation by $a^{-r}$. Thus for the numerator and denominator we can average $`f(y)^{M_i+1}`$ and $`f(y)^{M_i}`$ over that grid. These averages differ from their integrals by $O(a^{-r})$ uniformly, also in log by positivity. If there is no higher level the integrals are exact. Their log ratio is $`wM_i`$ for $`M_i=0,1`$, proving (9).

For an independent uniform site and $k\le n$, both the mean and second moment of the right hand side of (9) are $O((k/n)^2+k/(an))$. Indeed $`M_i^2 1_{\{M_i\ge2\}}\le2M_i(M_i-1)`$, and a single draw contributes weight with first and second moments $O(1/(an))$ to the sum. Independence gives the assertion. In particular $`\mu_{k+1}-\mu_k=O(k/n)`$ and summation gives the first formula in (8). Resampling one draw amounts to two insertions into a common list of length $k-1$. The Efron–Stein variance bound by the sum of mean squared resampling differences gives

~~~math
 \mathop{\mathrm{Var}}(L_k-wD_k)
          \ll k\left((k/n)^2+k/(an)\right)=o(k^2/n).
~~~

For completeness, expand the $`j`$th moment of $`D_k-\mathbb E D_k`$ using centered equality indicators of pairs of draws. For each multigraph of the $j$ edges with $v$ incident vertices and $c$ components, an isolated single edge gives zero, so $c\le j/2$. The expected product is $`O_j(n^{c-v})`$ since replacing an indicator by $-1/n$ increases the number of components by at most one. After summing the labelings and normalizing by $(k/\sqrt n)^j$, this gives

~~~math
 O_j\big((k/\sqrt n)^{2c-j}(k/n)^{v-2c}\big).
~~~

Here $k/\sqrt n\to\infty$ and $k/n\to0$, leaving only disjoint doubled edges. Their contribution for even $j$ tends to $`(j-1)!!\,2^{-j/2}`$ by pairing the edge slots and using $\binom k2\sim k^2/2$ choices per pair with variance $(1-1/n)/n$. These are the normal moments of variance $1/2$, proving (8) by the method of moments. The normalized second moments stay bounded.

## Center, profile and exact Abel constant

Take $`k_\star`$ to be the first $k$ with $`k\ln2-\mu_k\ge C`$. The left hand side increases weakly with increments at most $\ln2$ by (4), since the local integral grows by a factor in $[1,2]$ by Fourier positivity and the bound on $f$. The increment estimate after (9) gives $`k_\star\sim C/\ln2`$. Then (8) yields the stated center since $q\ln n=o(T)$ and $`T=o(k_\star^2/n)`$.

For $`k=\lfloor k_\star+vT\rfloor`$, (8) and the increment estimate give

~~~math
 \frac{\phi_k-C}{T}\ \Longrightarrow\ v\ln2-\sigma Z,\qquad
 \frac{Q_k-\mu_k}{T}\longrightarrow
                  \mathbb E(v\ln2-\sigma Z)_+ ,
~~~

where $Z$ is standard normal. The second convergence follows from (6) and bounded second moments in the first. Since $`g_k`$ is nondecreasing, take secants to either side at $v\pm\epsilon$, then send $\epsilon$ to zero. The contribution from the increments of $`\mu_k`$ tends to zero, giving $`g_k\to(\ln2)\Phi(v\ln2/\sigma)`$.

On $`\phi_k\lt C-\epsilon T`$ the next log increment $`\ln\nu_k(F_{I_{k+1}})`$ tends to zero in probability, meaning its probability of exceeding any fixed positive number together with this event tends to zero. Indeed $`\phi_{k+1}\le\phi_k+\ln2`$, so (6) compares both partition functions to the local ones there, and the local log increment tends to zero in mean by (9). Send $\epsilon$ to zero using continuity of the limiting law. Since the log increment lies in $[0,\ln2]$ and its mean tends to $\ln2$ times the limiting probability of $`\phi_k>C`$, its distance in mean from $`(\ln2)1_{\{\phi_k>C\}}`$ tends to zero. Exponentiating and conditioning on the first $k$ draws gives

~~~math
              \mathbb E|b_k-1_{\{\phi_k>C\}}|\longrightarrow0 .
~~~

This proves (3) and the assertion on crossing times by monotonicity. The variance assertion follows by summing $`u_{k+1}-u_k\le\mathbb E V_k`$ between $v=-1$ and $v=1$.

At $v=0$ we have $`Q_{k_\star}=\mu_{k_\star}+O(T)`$, while $`\sum_{j\lt k_\star}r_j\sim\binom{k_\star}2/n`$. By (2) and (8),

~~~math
 \sum_{j\lt k_\star}(u_j-\alpha_p r_j)
 \le 2\left(Q_{k_\star}-\ln(1+\alpha_p)\sum_{j\lt k_\star}r_j\right)
       =o(k_\star^2/n).
~~~

Also (2) and (5) give

~~~math
 \sum_{j=k_\star}^{n-1}(1-u_j)
 \le 2\big((n-k_\star)\ln2-Q_n+Q_{k_\star}\big)
       =O(T+\ln n)=o(k_\star^2/n).
~~~

The displayed upper bound uses $`k_\star\ln2-\mu_{k_\star}\ge C`$. Thus replacing $`u_j`$ by $`\alpha_p r_j`$ before $`k_\star`$ and by one thereafter changes each of $P(z),P(z^2)$ by $`o(k_\star/n)`$ at $`z=2^{-1/k_\star}`$. The replacement puts all remaining probability at the exact zero $`R=k_\star`$ of $(z^R-1/2)^2$. Its remainder is exactly the lower sum used in (1) at $`h=k_\star/\ln2`$. This proves sharpness.

The example needs independent choices of the initial powers of the blocks. It shows that even the combination of long runs with a common ratio, absence of small sparse relations and the general moment and covariance inequalities permits a transition of relative width $1/\sqrt n$. The missing fixed margin for one uninterrupted orbit requires a stronger restriction.
