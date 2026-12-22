# Deletions and disjoint windows

Let $`v_i=x^i`$ for $`0\le i<N`$, where $x$ is any nonzero multiplier in a prime field. Let $`B_i`$ be independent fair bits, $`X_i=2B_i-1`$ and

~~~math
 Y=\sum_i B_i v_i,\qquad A(I)=\left\{\sum_{i\in I} b_i v_i:b_i\in\{0,1\}\right\},
 \qquad g=\frac1N\ln|A([0,N))|.
~~~

Every rate bound below also holds with $\mathsf H(Y)/N$ in place of $g$. We strengthen the [estimate for arbitrary deletions](the-cost-of-predicting-all-the-bits-at-the-determinant-crossing.md#translating-the-sums-on-arbitrary-deleted-positions) in three ways.

* Every prescribed set of $k$ sites has all its sign patterns in the fiber of a random word, except with probability exponentially small in $1/g$, for $k\le c/g$.
* The conditional frequencies of the patterns are uniformly $1+o(1)$ times their independent probabilities, in probability, whenever $k=o(1/\sqrt g)$.
* On average over patterns the relative error tends to zero in mean square even for $k=o(1/g)$.

These assertions apply at the original width. They do not require an algebraic lift or a bound on the multiplicative order.

## Two estimates for an arbitrary set of sites

For $S\subset[0,N)$, $`k=|S|\ge1`$, put $`C_S=\{y:y-A(S)\subseteq A(S^c)\}`$. Take $q=\lfloor(\ln 2)/(64g)\rfloor$. Then

~~~math
 \boxed{\displaystyle 4k\le q\quad\Longrightarrow\quad
                   \Pr(Y\notin C_S)\le k\,2^{-q}.}                    \tag{1}
~~~

In particular, if the remaining sums after deleting $S$ contain no translate of $A(S)$, then

~~~math
                      |A([0,N))|>2^{N/(256k)} .                       \tag{2}
~~~

Indeed $-A(S)$ is a translate of $A(S)$ by complementation, and $`k2^{-q}<1`$ for $q\ge4k$. For a prescribed family of sets with $`4|S|\le q`$, one output works for all members with probability at least $`1-2^{-q}\sum_S|S|`$.

Our second estimate controls the entire vector of conditional probabilities. Put $t=k\sqrt g$. Then

~~~math
 \boxed{\displaystyle
 \left\|\max_{\epsilon\in\{-1,1\}^S}
    \big|2^k\Pr(X_S=\epsilon\mid Y)-1\big|\right\|_{L^2}
 \le \sum_{j\ge1}\frac{(2e t)^j}{\sqrt{j!}} .}              \tag{3}
~~~

The right side is at most $9t$ for $0\le t\le1/16$ by summing a geometric series. A missing pattern gives discrepancy at least one. Thus (3) applies also to a test that only checks the relative sizes of the fibers after fixing prescribed bits.

## Information from one color

We use the [masked endpoint argument](../2026-12-19/unscaled-integer-boxes-from-disjoint-changes-across-shorter-gaps.md#each-target-as-the-next-bit-of-a-progression). Here the masks may serve targets anywhere in the word. For an auxiliary integer $b\ge1$ retain each position independently with probability $1/b$. Write $`h_l`$ for the expected entropy of the sum on the retained sites of a length-$`l`$ interval given the mask. Translation of the interval scales the output by a nonzero scalar. Thus $`h_l`$ depends only on length, $`h_0=0`$, and $`h_l\le Ng`$ by adding back the other independent summands.

For each site $i$ choose the longer interval with endpoint $i$ extending to either end of the word. Its length $l$ is at least $N/2$. In this interval except at $i$ use the random mask $D$. For any fixed $D$ avoiding $i$ let

~~~math
 Z_D=\sum_{j\in D} B_j v_j,\qquad
 J_i(D)=\mathsf I(X_i; Z_D+B_i v_i).
~~~

Then

~~~math
             b^{-1}\mathbb E_D J_i(D)=h_l-h_{l-1}\le 2g.              \tag{4}
~~~

For the equality, condition on whether the endpoint is retained. The increments are nonincreasing because extending at the opposite end adds independent noise at fixed masks. This proves the inequality by averaging. Adding further sites to $D$ can only reduce $`J_i(D)`$.

## A shared collection of disjoint changes

Take $1\le q\le\lfloor(\ln2)/(64g)\rfloor$ and use independent uniform colors from $1$ through $q$ on **all** sites, independently of the bits. Fix $i$. For each color use as its mask $D$ just its sites in the chosen interval excluding $i$. Call the color good for $i$ at this word if both $`Z_D+v_i`$ and $`Z_D-v_i`$ belong to $A(D)$.

Given one mask its failure probability $`f_i(D)`$ satisfies

~~~math
                       f_i(D)\le 2J_i(D)/\ln 2 .
~~~

In fact $`Z_D+v_i\notin A(D)`$ makes $`B_i`$ certain from the augmented sum when $`B_i=1`$. The minus failure does the same when $`B_i=0`$. Each contributes its probability times $(\ln 2)/2$ to the lower bound on the mutual information, since the two certainties occur on disjoint events. Also $`f_i`$ is decreasing under adding sites. Every successful change extends to the larger mask by keeping the new bits unchanged. By (4) its mean for any one color is at most $4qg/\ln2\le1/16$.

For any fixed list of $a$ distinct colors the probability they all fail is at most $16^{-a}$. Indeed given the masks the probabilities multiply, since the masks are disjoint. For completeness, the expectation of a product of nonnegative decreasing functions, one on each color's mask, is at most the product of their expectations. Condition on all assignments but one. At that site the values of the functions equal their values without the site times factors $`1-r_j\mathbf 1_{\{\text{color}=j\}}`$, with $`0\le r_j\le1`$ and a zero value remaining zero. The expected product of factors is $`1-\sum_j r_j/q\le\prod_j(1-r_j/q)`$. This replaces the functions by their separate one-site averages, still decreasing. Repeat over the independent sites.

Thus the probability that $i$ has fewer than $q/2$ good colors is at most $2^q 16^{-\lceil q/2\rceil}\le2^{-q}$. The set $T$ of all sites with at least $q/2$ good colors satisfies

~~~math
             \Pr(i\notin T)\le 2^{-q},\qquad
             \mathbb E|[0,N)\setminus T|\le N2^{-q}.                  \tag{5}
~~~

Choose all the successful changes to the two neighboring values once, before deciding which sites to delete. Simultaneously for **every** $S\subseteq T$ and every forbidden set $F\supseteq S$ with $`|F|\le q/2`$, we have

~~~math
 Z_{F^c}+\left\{\sum_{i\in S}a_i v_i:
       a_i\in\mathbb Z,\ \sum_{i\in S}|a_i|\le q/2-|F|\right\}
                        \subseteq A(F^c).                             \tag{6}
~~~

Discard the colors meeting $F$. Assign one remaining good color to each unit of each requested coefficient, greedily without reuse. This works since each target has at least $`q/2-|F|`$ available colors before assignment. Each unit uses a separate mask, so all the assigned changes commute. In fact the targets in $S$ can be assigned colors successively as the requests arrive. For fixed $S$ take $F=S$. The coefficient $`B_i-b_i`$ corrects the sum for changing the prescribed bit to $`b_i`$. When $4k\le q$ every such correction fits. Equation (5) and a union bound prove (1). The coloring is auxiliary and the conclusion in (1) depends only on the original sum.

For instance there exists one coloring for which the expected number of exceptional sites under the fair word is at most $N2^{-q}$. With that coloring, outside probability $2^{-q/2}$ at most $N2^{-q/2}$ sites are exceptional. If $N2^{-q}$ is small then all sites are good simultaneously outside probability at most $N2^{-q}$.

## The parity on any prescribed sites

For each nonempty $T\subseteq S$, put $`j=|T|`$. The same coloring argument gives

~~~math
 \boxed{\displaystyle
      \mathbb E\left[\mathbb E\left(\prod_{i\in T} X_i\ \middle|\ Y\right)^2\right]
           \le (4 e j g)^j .}                                         \tag{7}
~~~

This time color $T^c$ independently and uniformly with $j$ colors indexed by $T$, giving classes $`D_i`$. At a fixed coloring report the vector of readings $`Z_{D_i}+B_i v_i`$. They are independent, their sum is $Y$, and the target signs are conditionally independent given this vector. Hence conditioning on the whole vector instead of $Y$ bounds the left side of (7) above by

~~~math
 \prod_{i\in T}\delta_i(D_i),\qquad
 \delta_i(D)=\mathbb E\left[\mathbb E(X_i\mid Z_D+B_i v_i)^2\right] .
~~~

Each factor is decreasing under adding sites by conditional Jensen and independence of the added summands, and $`\delta_i(D)\le 2J_i(D)`$ by binary divergence. Average the product over colorings. By the separate averaging argument above this costs at most the product of the averages. Before excluding the other $j-1$ targets, (4) bounds the mean of $`J_i`$ for a random mask with retention $1/j$ on all sites except $i$ by $2jg$. Conditioning on excluding the other targets costs at most $e$, since $(1-1/j)^{j-1}\ge e^{-1}$ for $j>1$. For $j=1$ no conditioning is needed. This proves (7).

Let $`f(\epsilon)=2^k\Pr(X_S=\epsilon\mid Y)`$. Its Walsh coefficients are precisely the inner expectations in (7), together with the constant coefficient one. Walsh inversion and the triangle inequality give

~~~math
 \left\|\max_\epsilon|f(\epsilon)-1|\right\|_{L^2}
 \le \sum_{j=1}^k\binom kj(4 e j g)^{j/2}
 \le \sum_{j\ge1}\frac{(2 e k\sqrt g)^j}{\sqrt{j!}},
~~~

using $j^j/j!\le e^j$. This proves (3). By Parseval we also get, for $`4e^2kg<1`$,

~~~math
 \boxed{\displaystyle
 \mathbb E\,2^{-k}\sum_\epsilon |f(\epsilon)-1|^2
 \le\sum_{j=1}^k\binom kj(4 e j g)^j
 \le\frac{4e^2kg}{1-4e^2kg}.}                                         \tag{8}
~~~

For example, for two independent patterns drawn from the same conditional law on the random fiber, the probability of matching on all of $S$ is between $2^{-k}$ and $2^{-k}/(1-4e^2kg)$. This follows by summing squares of the conditional probabilities.

## The full range between the two scales

For a sufficiently small absolute $`c_0>0`$, suppose $`kg\le c_0`$. Then with absolute constants $C,c>0$, for every $u\ge0$,

~~~math
 \boxed{\displaystyle
 \Pr\left(\exists\,\epsilon:\ f(\epsilon)\notin
                      [e^{-u}/2,e^u]\right)
       \le C e^{C k^2 g-cu}+C e^{-ck}.}                               \tag{9}
~~~

In particular if $k\sqrt g\to\infty$ and $kg\to0$, with probability $1-\exp(-\Omega(k^2g))$ **every** pattern on the prescribed set has conditional mass $2^{-k}\exp(O(k^2 g))$, with the log error bounded on both sides. Here the log error is $o(k)$. The upper tail in (9) follows from (3) since Cauchy–Schwarz using weights $2^{-j}$ gives $`\|\max_\epsilon f(\epsilon)\|_2\le\sqrt2\exp(4e^2k^2g)`$.

For the lower tail take $b=4k$ colors on $S^c$ with classes $`D_c`$. Write

~~~math
 U_{ic}=\mathbb E(X_i\mid Z_{D_c}+B_i v_i),\qquad
 \delta_{ic}=\mathbb E U_{ic}^2,\qquad i\in S .
~~~

These expectations are computed for fixed colors. As in (7), $`\mathbb E_{\rm colors}\delta_{ic}\le8bg`$, and $`\delta_{ic}`$ decreases under enlarging $`D_c`$.

For each injection $\pi$ of $S$ into the colors, reveal all the color sums with $`B_i v_i`$ added to color $\pi(i)$ for each $i$. As in (7) the target signs are conditionally independent given this vector, which determines $Y$. Therefore, with the uniform average over injections on the same input word,

~~~math
 F_\epsilon=\mathbb E_\pi\prod_{i\in S}(1+\epsilon_i U_{i,\pi(i)}),
                   \qquad f(\epsilon)=\mathbb E(F_\epsilon\mid Y).
~~~

The latter expectation can also average over the independent random coloring.

### Repairing a uniform injection

Work with a fixed matrix $U$. In row $i$ call an entry bad if $`|U_{ic}|>1/2`$, and let $`r_i`$ count the bad entries. Suppose $`r_i\le b/4`$ for every row. Put

~~~math
 L_i=\left|b^{-1}\sum_c U_{ic}\right|+13 b^{-1}\sum_c U_{ic}^2 .
~~~

Then simultaneously for all patterns,

~~~math
                 F_\epsilon\ge\exp\left(-\sum_i L_i\right).            \tag{10}
~~~

Start from a uniform injection. Process the rows in order. When a row is assigned a bad color, replace its assignment by a uniformly chosen unused good color for that row. There are always at least $`b-k-r_i\ge b/2`$ choices. At this step the maximum point mass of the injection increases by a factor of at most $`1+2r_i/b`$. Indeed a resulting injection can arise unchanged, or from at most $`r_i`$ previous injections, each with transition probability at most $2/b$. Thus the output law has density at most $`\exp(2\sum_i r_i/b)`$ relative to the uniform law.

Each row keeps its original assignment if that assignment was good. For a good original entry $z$, the new log factor is $`\ln(1+\epsilon_i z)\ge\epsilon_i z-z^2`$. For a bad original entry it is at least $`-\ln2\ge \epsilon_i z-5z^2`$. Since the original row assignment was uniform, Jensen's inequality under the repaired law gives (10) after paying the density factor and using $`r_i\le4\sum_c U_{ic}^2`$.

### Probability of the repair cost

Condition on the true target signs $`X_S`$ and the coloring. The columns are then independent, and

~~~math
 \mathbb E(U_{ic}\mid X_S)=X_i\delta_{ic},\qquad
 \mathbb E(U_{ic}^2\mid X_S)\le2\delta_{ic}.
~~~

Indeed $`\mathbb E U_{ic}=0`$, $`\mathbb E X_i U_{ic}=\delta_{ic}`$, and only $`X_i`$ among the target signs enters this column entry. In particular the conditional chance of a bad entry is at most $`8\delta_{ic}`$. For each row and each fixed list of $a$ colors, the probability that all corresponding entries are bad is at most $(64bg)^a$ by multiplying conditionally and using the separate averaging argument on the decreasing functions $`\delta_{ic}`$. With $`c_0`$ sufficiently small this gives

~~~math
             \Pr(\exists i:r_i>b/4)
             \le k2^b(64bg)^{b/4}\le k2^{-b}.
~~~

For fixed $\lambda=1/16$ and either sign, the conditional expectation of $`\exp(\lambda(13 U_{ic}^2\pm U_{ic}))`$ is at most $`1+C\delta_{ic}`$ by the moment bounds and Taylor's inequality on $[-1,1]$. Multiply over the independent columns in a row, then average over the coloring using the same decreasing functions $`1+C\delta_{ic}`$. Summing the two choices of sign yields $`\mathbb E\exp(\lambda b L_i)\le2\exp(C b^2g)`$. Hölder over the $k$ rows now gives

~~~math
              \Pr\left(\sum_i L_i>u\right)
                  \le2\exp(C k^2g-4\lambda u).
~~~

Consequently outside probability $k2^{-b}+2\exp(Ck^2g-4\lambda u)$, all the $`F_\epsilon`$ are at least $e^{-u}$. Except on a set of outputs of at most twice this probability, the conditional probability of this common event given $Y$ is at least one half. The conditional expectation identity then proves the lower tail in (9).

## Additional readings at the same cost

The argument uses only that shifting the list one step applies an additive automorphism to every entry. Thus it applies to joint readings, for example

~~~math
          v_i=(x^i,1,i,\ldots,i^r)\in\mathbb F_p\times\mathbb Z^{r+1}.
~~~

Indeed the integer part shifts by a triangular matrix with diagonal one. For $N\ge2$ the rate to use is at most

~~~math
           g+\frac1N\sum_{j=0}^r\ln(1+N^{j+1})
               \le g+\frac{(r+1)(r+2)}{2N}\ln(2N).
~~~

Hence when $(r+1)(r+2)\ln(2N)\le 2Ng$, doubling $g$ in (1), (3) and (9) suffices to require the completions to preserve all these integer moments, including the cardinality. See also the [earlier recovery of moments by disjoint signed representations](../2026-12-13/disjoint-sets-that-recover-the-same-powers-after-puncturing.md). Here the representations realize prescribed choices on any fixed $S$ in the fiber of a typical original word.

The bounds still allow $g$ to approach zero. To obtain a uniform exponential rate from (2) one would need an obstruction with boundedly many deleted sites.
