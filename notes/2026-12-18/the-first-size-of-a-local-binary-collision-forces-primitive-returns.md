# The first size of a local binary collision forces primitive returns

Choose a uniform set of $k$ positions. Ask whether a binary word on it has the same sum as its complement, subject to a uniqueness test inside each short block. This is an existence test. The first size at which its probability crosses the threshold below has two properties.

* Almost every successful mask at that size has **exactly two words** at half its total sum, and these give opposite primitive returns.
* Up to that size, returns of smaller weight have so little total activity that the estimate also rules out proper vanishing subsums with high probability at **every shifted target**, simultaneously on every smaller mask.

The first size is chosen by the test. It may be much smaller than the [weight supplied by a nearly maximal coefficient](a-single-weight-at-the-critical-value-or-more-primitive-returns.md). This distinction matters because [disjoint unions can attain the sharp exponent](entropy-at-shorter-widths-and-disjoint-returns-at-prescribed-densities.md) at that nearly prescribed weight.

## The binary test

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, $g_i=x^i$ and $I$ a set of positions partitioned into blocks $J$. Fix $0\lt a\lt 1/2$, $0\lt \tau\lt 1/10$ and

~~~math
      z_0=a/2,\qquad z=(1+\tau)z_0,\qquad
      f(t)=\frac{t}{\ln(\mathrm e+t)},\qquad h(t)=e^{-f(t)}.
~~~

Call a mask $E\subseteq I$ successful if there is a subset $A\subseteq E$ satisfying both conditions below.

1. In $\mathbb F_p$ we have $\sum_{i\in A}g_i=\frac12\sum_{i\in E}g_i$.
2. In each block $J$, the subset $A\cap J$ is the **only** subset of $E\cap J$ with its reading.

Let $p_s$ be the chance of success for a uniform $s$-element subset of $I$. Look for

~~~math
 \boxed{\displaystyle
      k=\min\left\{s\ge1:\ \binom{|I|}{s}p_s z^s\ge h(s)\right\}.}      \tag{1}
~~~

Only $s\le |I|$ are tested. The second condition concerns ordinary binary sums inside one block at a time. It does not ask for global uniqueness.

A signed word $v$ on $I$ has coefficients $0,1,-1$, weight $|v|$ equal to its number of occupied sites, and reading $S(v)=\sum_i v_i g_i$. Call the word locally admissible if no nonempty subsum within one block vanishes, using the given signs. A return has reading zero. A primitive return is nonempty with no nonempty proper vanishing subsum, again using the given signs.

On $E$ assign sign plus on $A$ and minus on $E\setminus A$. Flipping the bits of a subset changes the binary reading by the negative of its signed sum. Thus the two conditions in the test say precisely that this is a locally admissible return. In particular every subword of a locally admissible word is locally admissible.

## The conclusion on a finite list

Assume that all nonempty locally admissible returns have weight greater than $T$, where $T$ is sufficiently large. Suppose (1) exists. Then $k>T$ and, with absolute constants $c,C>0$, the following statements hold.

**Earlier sizes.** Let $A_s$ count all locally admissible returns of weight $s$, with both orientations. Then

~~~math
          A_s z_0^s\le 3(1+\tau)^{-s} h(s)
                           \qquad(1\le s\lt k).                          \tag{2}
~~~

For fixed $\tau$ this is an exponential saving at every smaller positive size.

**The selected size.** Put $\eta_T=C\exp(-cT/\ln^2(\mathrm e+T))$. Except for a fraction at most $\eta_T$ of the successful $k$-masks, the full binary fiber at half the total consists of a complementary pair. Both words give primitive returns. In particular the number of distinct supports of locally admissible primitive returns at this one size is at least

~~~math
             \boxed{\displaystyle
              (1-\eta_T)e^{-f(k)}
                          \left(\frac{2}{(1+\tau)a}\right)^k .}       \tag{3}
~~~

Among all locally admissible signed returns at size $k$, the fraction with a nonempty proper vanishing subsum is also at most $\eta_T$.

**Every target and every truncation.** Take any $I'\subseteq I$, any $y\in\mathbb F_p$, any $0\lt u\le z$ and any integer $1\le l\le k$. Choose a nonempty locally admissible word on $I'$ of reading $y$ and weight at most $l$, with probabilities proportional to $u^{|v|}$, whenever this family is nonempty. Then

~~~math
     \Pr\{\text{some nonempty proper signed subsum vanishes}\}
                  \le C\exp(-cT/\ln(\mathrm e+T)).                     \tag{4}
~~~

The bound is uniform in all these choices. For example, with $`I'=I\setminus\{i\}`$ and $y=-g_i$ almost all the weighted representations give primitive returns on adjoining $(i,+)$. Indeed a proper vanishing subsum containing the new term would have a nonempty vanishing complement. The assertion (4) concerns the cumulative law through $l$. Only the zero target at the selected size is claimed to satisfy the separate fixed-size conclusion above.

## Why the penalty removes the decompositions

Write $B_s=\binom{|I|}{s}p_s z^s$ and $W_s=A_s z^s$. A primitive signing on a given support allows only itself and its opposite as returning signings there. Any other signing would flip the signs on a nonempty proper subset of zero signed sum, since $p$ is odd. Thus the primitive contribution to $W_s$ is at most $2 B_s$.

Every nonprimitive word counted by $W_s$ splits into two nonempty locally admissible returns with inherited signs. Their activity factors multiply and the ordered pair recovers the word. Dropping disjointness gives

~~~math
             W_s\le 2 B_s+\sum_{T\lt j\lt s-T} W_j W_{s-j}.                \tag{5}
~~~

The second term alone bounds the weight of all nonprimitive words.

For integers $1\le j\le r$,

~~~math
 \begin{aligned}
   f(j)+f(r)-f(j+r)
       &\ge j\left(\frac1{\ln(\mathrm e+j)}
                         -\frac1{\ln(\mathrm e+2j)}\right)
        \ge \frac{c_0j}{\ln^2(\mathrm e+j)}
 \end{aligned}
~~~

for an absolute $c_0>0$. The first inequality uses $r\ge j$ in the term with numerator $j$ and drops a nonnegative difference in the term with numerator $r$. Consequently

~~~math
        \sum_{T\lt j\lt s-T}h(j)h(s-j)\le \epsilon_T h(s),\qquad
        \epsilon_T=2\sum_{j>T}
                 \exp\left(-\frac{c_0j}{\ln^2(\mathrm e+j)}\right).
~~~

This tail is bounded by $C\exp(-cT/\ln^2(\mathrm e+T))$. Split the exponent in half, use eventual monotonicity for the first half and summability for the second.

At every positive $s\lt k$ the first term on the right of (5) is less than $2h(s)$. Induction gives $W_s\le3h(s)$ for positive $s\lt k$, since $9\epsilon_T\le1$ eventually. This proves (2). At $k$ the nonprimitive weight is at most $9\epsilon_T h(k)\le9\epsilon_T B_k$. Each successful mask without a primitive signing supplies at least one such nonprimitive word. This proves the fraction estimate on masks, and $W_k\ge B_k$ gives the estimate on words. The lower bound (3) follows from (1).

Finally the sum of $W_s$ over $1\le s\lt k$ is at most $3\sum_{s>T} h(s)\le C\exp(-cT/\ln(\mathrm e+T))$. To count a bad word in (4), remove any one proper nonempty vanishing subsum by a deterministic rule. The residue still belongs to the family in (4), and the removed part is counted at some positive size below $k$ on the full $I$. The two words recover the input. Allowing every such pair and dividing by the total weight of the family proves (4).

## Existence in a slow prime cycle

Put $n=\lceil\log_2p\rceil$, $F=[0,n)\cap\mathbb Z$, and suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Use

~~~math
   a=\frac1n\ln\#\left\{\sum_{i\in A}x^i:A\subseteq F\right\},\qquad
              L=\ln(1/a),\qquad M=an .
~~~

Assume $a\to0$ and $a\le5H_n/4$, with $H_n$ the least positive log Mahler measure of a nontorsion unit of degree at most $n$. One can instead use the [exact reductions of units with decreasing positive log measure](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison). In both settings $M\to\infty$, since the singletons already give $n$ different readings.

For each fixed $\tau$ as above there is a choice of $I$ and its blocks such that

~~~math
         \boxed{\displaystyle
             T=\exp((aL)^{-1/4})\lt k\le(1+2\tau)M.}                     \tag{6}
~~~

Every selected primitive return has a gap of at least $1/a$ between consecutive occupied positions. We need no upper bound on the critical partition for this assertion.

Take $\rho=\tau^2/100$. The [separated blocks construction](primitive-representations-through-a-prescribed-site.md#producing-gaps-and-removing-local-returns) gives $I\subseteq F$ consisting of consecutive blocks $J$ separated by gaps of at least $1/a$, with

~~~math
        |F\setminus I|\le\rho n,\qquad
            \sum_J\ln Z_J(2a)\le\rho M .
~~~

Here $Z_J(v)$ denotes the partition of all signed returns supported on $J$, including zero, with weight $v$ per occupied site. The same construction gives the required lower cutoff $T$ for any primitive return crossing the blocks. Every nonempty locally admissible return contains a primitive return of this type, since within-block subsums are forbidden.

At the activity $z$ in (1), the biased binary collision estimate gives

~~~math
          \ln Z_F(z)\ge n\ln(1+2z)-M=(\tau-O(a))M .
~~~

Indeed for bit bias $q$ with $q(1-q)=z/(1+2z)$ the collision probability is $Z_F(z)/(1+2z)^n$, at least $e^{-M}$ by Cauchy–Schwarz. The Fourier factors $1+2z\cos y$ are nonnegative. Hence the partition at any target is at most the partition at zero, by taking absolute values under Fourier inversion. Deleting one site loses at most a factor $1+2z$, giving

~~~math
             \ln Z_I(z)\ge(\tau-O(a)-(1+\tau)\rho)M .
~~~

Under the return law on $I$ with activity $z$ the chance that any prescribed $r$ positions are all occupied is at most $(2z)^r$ by the same target bound. Expanding the product for the exponential moment of the weight $K$ gives

~~~math
            \mathbb E e^{sK}\le\exp((1+\tau)M(e^s-1)),\qquad s>0.
~~~

With $s=\tau/4$ and $e^s-1\le s+s^2$ this implies
$\Pr(K>(1+2\tau)M)\le e^{-\tau^2M/8}$.

From each word of weight at most $U=\lfloor(1+2\tau)M\rfloor$ remove vanishing subsums internal to blocks until none remains. Make all choices deterministically. The remainder and the removed words, grouped as one return per block, determine the original word. The remainder is locally admissible and has weight at most $U$. Thus

~~~math
        1+\sum_{1\le s\le U} W_s
          \ge \frac{(1-e^{-\tau^2M/8})Z_I(z)}{\prod_J Z_J(z)}
          \ge e^{\tau M/2}
~~~

for sufficiently small $a$ at fixed $\tau$. If no size through $U$ passed (1), the induction following (5) would bound the left side by $1+3\sum_{s>T}h(s)=1+o(1)$, a contradiction. This proves (6).

## Testing at the earlier width

The same first-size rule applies directly at the [first crossing width](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#the-two-widths). Write $N$ for that width. Use its fixed parameters $\delta,\beta,\gamma$, put $\tau=\beta$ in (1) and write $M_N=aN$. Use the [blocks of that construction](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#removing-internal-subsums). They lose at most $\gamma N/2$ sites and satisfy $\sum_J\ln Z_J(z)\le\gamma M_N$. The initial lower bound $\ln Z_N(z)\ge(\beta-\gamma)M_N$ therefore gives

~~~math
       \ln Z_I(z)-\sum_J\ln Z_J(z)
          \ge (\beta-3\gamma)M_N .
~~~

Apply the same upper tail bound directly to $Z_I(z)$ and then remove the internal subsums. For fixed $\delta$ and sufficiently small $a$ this gives

~~~math
      \exp\big(c_\delta(aL)^{-1/3}\big)
                       \lt k\le (1+2\beta)M_N,
~~~

using the larger gap cutoff proved for these blocks. Thus the first-size criterion and the earlier-size savings apply without extending the interval to the full bit length.

## What the first size leaves open

By taking $\tau\to0$ sufficiently slowly, (3) gives at one test-selected size $k$ at least $(2/a)^k e^{-o(k)}$ distinct primitive supports. For fixed $\tau$ every earlier positive size has the strict exponential saving in (2). The rate $\ln(1+\tau)$ of that saving decreases on the diagonal. The cutoff in (6) still allows $k=o(M)$, and the proof counts different translates separately. It gives neither a lower bound comparable to $M$ for this first size nor the uniform positive rate for ordinary subset sums.
