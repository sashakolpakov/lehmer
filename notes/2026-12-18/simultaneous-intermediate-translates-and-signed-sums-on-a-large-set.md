# Simultaneous intermediate translates and signed sums on a large set

Let $p$ be an odd prime, $g_i=x^i$ in $\mathbb F_p$ for $0\le i<N$, and $\mathrm{ord}_p(x)\ge N$. Use natural logs, $L=\ln2$, $a\to0$ and $M=aN\to\infty$. For a uniform frequency $\xi$ write $\int$ for expectation and put

~~~math
     C_y(\xi)=\cos(2\pi\xi y/p),\qquad S_y(\xi)=\sin(2\pi\xi y/p).
~~~

Suppose the critical signed count is small,

~~~math
     \ln\int\prod_i(1+aC_{g_i})=o(M).
                                                                    \tag{1}
~~~

Independently retain each position with probability $a/L$ and call the resulting set $I$. Suppose for a fixed $0<\epsilon<1$ there is loss

~~~math
      \mathbb E\ln\int\prod_{i\in I}(1+C_{g_i})\ \ge\ \epsilon M.     \tag{2}
~~~

These are the two quantities in the [finite interpolation test](a-finite-interpolation-from-biased-bits-to-random-masks.md#what-has-to-be-proved-between-the-two-endpoints). In (2) the integrand after integration equals $2^{|I|}$ times the collision probability of fair binary sums on $I$. The order assumption is only used to separate distinct signed sums below.

## A necessary simultaneous condition for loss

Set $b=\epsilon a/64$, $\delta=\epsilon/32$. There exist disjoint sets of positions $U,J$ with $|U|\ge\delta N$ and $|J|\le 2M$, and a single probability density with respect to uniform frequencies,

~~~math
    \nu(\xi)=Z^{-1}\exp\left(b\sum_i C_{g_i}\right)
         \prod_{i\in U}(1+(e^a-1)C_{g_i})\prod_{i\in J}(1+C_{g_i}),
    \qquad R(y)=\int C_y\nu,
~~~

such that

~~~math
 \boxed{\begin{aligned}
    \ln Z&\ge\epsilon M/5,\qquad \|\nu\|_\infty\le e^{(1-\epsilon/8)M},
     \\ \delta&\le R(g_i)\le 1-\delta \qquad(i\in U).
 \end{aligned}}                                                     \tag{3}
~~~

Here $Z$ is the normalizing integral. Each $R(y)$ is a normalized translate overlap of the **same** probability distribution on the prime cycle. Indeed the binary factors after normalization at $\xi=0$ are squared Fourier magnitudes of single bits. The exponential after normalization is the squared Fourier magnitude of a sum of independent symmetric signed Poisson steps of mean count $b/2$ per position. For their combined sum distribution $\pi$ one has

~~~math
          R(y)=\frac{\langle\pi,\tau_y\pi\rangle}{\|\pi\|_2^2}
                            \in[0,1].
~~~

The matrix $G_{ij}=\int S_{g_i} S_{g_j}\nu$ and these overlaps satisfy

~~~math
 \boxed{\begin{aligned}
    0\preceq G&\preceq b^{-1}I_N,\qquad \mathrm{tr}\,G\ge \epsilon N/20,

    \\ \sum_i \big(R(y+g_i)-R(y-g_i)\big)^2
                    &\le \frac2b\big(1-R(2y)\big)
                             \qquad(y\in\mathbb F_p).
 \end{aligned}}                                                     \tag{4}
~~~

In particular the trace divided by the largest eigenvalue is at least $\epsilon^2 M/1280$. Removing any $o(M)$ eigenvectors still leaves trace of order $N$. For every probe $y$, at most $4/(b\eta^2)$ sites can behave differently by more than $\eta$ on changing a plus to a minus.

There is also a condition on whole families of sums. Fix any $\rho>0$. Simultaneously for every $V\subseteq U$ of size at least $\rho N$ and every even $2\le k\le c_\epsilon\ln M$, at least a fraction $\delta^k/4$ of ordered $k$-tuples drawn with replacement from $V$ consist of distinct sites and satisfy

~~~math
     \boxed{\displaystyle
         R\left(\sum_{j=1}^k \sigma_j x^{i_j}\right)
                  \ge \delta^k/4
             \quad\text{for all }\sigma\in\{1,-1\}^k.}               \tag{5}
~~~

All $2^k$ signed sums of each such tuple can be required to be distinct. For example, one may take $c_\epsilon=1/(4\ln(8/\delta^3))$.

The sets can be found on a random mask with probability at least $1-\exp(-c'_\epsilon M)$ by the procedure below. In fact at least $\delta N$ stages work on such a path. The sets $U$ need not be consecutive.

## Processing the least intermediate overlap first

Keep the exponential factor at all stages. Initially $t_i=a$ at each position and the binary factor there is $1+(e^{t_i}-1)C_{g_i}$. Write $D$ for the log integral including the exponential. Initially

~~~math
                   0\le D\le bN+o(M).
~~~

Indeed (1) handles $t_i=\ln(1+a)$ without the exponential. Increasing all these parameters to $a$ costs at most $N(a-\ln(1+a))=o(M)$ by the [one-site derivative bound](a-finite-interpolation-from-biased-bits-to-random-masks.md#the-extremal-inputs), and the exponential costs at most $bN$. The lower bound follows by Fourier positivity, since the constant term of every factor is at least one.

At each step omit the binary factor of an unprocessed site $i$ temporarily and write $r_i$ for the average of $C_{g_i}$ against this normalized density with the factor omitted. It lies in $[0,1]$ by Fourier positivity. Choose a site minimizing $r_i(1-r_i)$ among the unprocessed sites. Break ties by index. Replace $t_i$ by $L B$ where $B$ is a fresh Bernoulli variable of mean $q=a/L$. At the end the sites with $B=1$ give the law of $I$.

The change in $D$ at the chosen site is exactly

~~~math
     J_a(r_i)+(B-q)\ln(1+r_i),
       \qquad J_a(r)=q\ln(1+r)-\ln(1+(e^a-1)r).
~~~

The secant bound in [the interpolation identity](a-finite-interpolation-from-biased-bits-to-random-masks.md#an-exact-cost-for-every-order-of-replacement) gives $0\le J_a(r)\le a r(1-r)$. The extra exponential is held fixed, so this calculation is unchanged.

With probability at least $1-\exp(-c'_\epsilon M)$ all the following hold.

* The final $D$ is at least $7\epsilon M/8$.
* The absolute partial sums of the centered increments $(B-q)\ln(1+r_i)$ never exceed $\epsilon M/64$.
* The absolute partial sums of $(B-q)L$ never exceed $\epsilon M/64$.

For the first assertion the expectation of final $D$ is at least $\epsilon M$ by (2), since adding the exponential can only increase the integral by Fourier positivity. Reveal the final independent mask in a fixed order for this concentration estimate. A single change costs at most $L$ by the one-site formula, so the Doob martingale increments have the form $(B-q)v$ with predictable $|v|\le L$. This applies directly to the other two assertions in processing order. For any such sequence the conditional moment of $\exp(\lambda(B-q)v)$ is at most $\exp(2\lambda^2 q)$ for $|\lambda|\le1$ by Taylor expansion. Stop the resulting exponential supermartingale at the first crossing of the desired level. Since $qN=M/L$, a sufficiently small fixed positive or negative $\lambda$ gives each stated tail, with adjusted constants.

On this event the total of the $J_a$ terms exceeds $3\epsilon M/4$ for large $N$. Consider stages immediately before a step, when the sum so far is in $[\epsilon M/4,\epsilon M/2]$. The steps in this range contribute at least $\epsilon M/4-O(a)$, since one step costs at most $a$. Those with $J_a<\epsilon a/8$ contribute at most $\epsilon M/8$ altogether. Thus at least $\delta N$ stages have $J_a\ge\epsilon a/8$ in the range. At each such stage there are still at least $\delta N$ unprocessed sites, by the total cost and the upper bound per step.

Let $U$ be the unprocessed set and $J$ the retained processed set. The third concentration bound gives $|J|\le2M$ and $a|U|+L|J|\le M+\epsilon M/64$. The second gives $D=\ln Z\ge\epsilon M/5$. Thus $`\ln\|\nu\|_\infty\le bN+a|U|+L|J|-D\le(1-\epsilon/8)M`$. By the choice of the processed site, $r_i(1-r_i)\ge\epsilon/8$ for **all** $i\in U$. Restoring the omitted factor changes $r_i$ by at most $e^a-1$, since the change is $(e^a-1)$ times the omitted-law variance of $C_{g_i}$ divided by $1+(e^a-1)r_i$. This proves (3).

## Why the exponential was retained

For arbitrary real $v_i$ replace only the exponential in $Z$ by

~~~math
        \exp\left(b\sum_i
              \cos\left(2\pi \xi g_i/p+t v_i\right)\right).
~~~

The integral is maximal at $t=0$. Expand in characters before integrating. Each term at $t=0$ is nonnegative, and the shift multiplies each by a unit phase. The second derivative at zero is therefore nonpositive. Dividing by $bZ$ gives

~~~math
             b\int\left(\sum_i v_i S_{g_i}\right)^2\nu
                          \le\sum_i v_i^2 R(g_i).
~~~

This proves the upper bound on $G$. In the other direction, because $p$ is odd, (1) and the uniform Taylor error $O(Na^2)=o(M)$ give

~~~math
                       \int\exp\left(a\sum_i C_{2g_i}\right)
                                  =e^{o(M)}.
~~~

Jensen with respect to $\nu$ and (3) yield

~~~math
    a\sum_i R(2g_i)
        \le\ln\int\nu\exp\left(a\sum_i C_{2g_i}\right)
        \le (1-\epsilon/8)M+o(M).
~~~

Since $`2\,\mathrm{tr}\,G=N-\sum_i R(2g_i)`$, the trace assertion follows. For the last inequality in (4), the difference of overlaps equals $-2\int S_y S_{g_i}\nu$. The map from $v$ to $\sum_i v_i S_{g_i}$ has squared operator norm at most $1/b$ into $L^2(\nu)$. Apply its adjoint to $S_y$, whose squared norm is $(1-R(2y))/2$.

## All sign choices simultaneously

Take independent uniform sites $i_1,\ldots,i_k$ in $V$. Average also over independent signs. The expected overlap is

~~~math
                \int\left(\frac1{|V|}\sum_{i\in V} C_{g_i}\right)^k
                          \nu\ \ge\ \delta^k
~~~

by convexity for even $k$ and (3).

For each fixed sign choice change one sign at a time from the all-positive choice. With all other sites fixed, (4) bounds the mean square change by $4/(b|V|)$. Thus the mean square difference from the all-positive overlap is at most $4k^2/(b|V|)$. With failure probability at most

~~~math
                          \frac{256\cdot 2^k k^2}
                                {b|V|\,\delta^{2k}}
                            =o(\delta^k),
~~~

every overlap differs from the all-positive one by at most $\delta^k/8$. The equality in scale uses the stated range of $k$. In particular each differs from the sign average on the tuple by at most $\delta^k/4$. The sign average is in $[0,1]$ and has expectation at least $\delta^k$, so with probability at least $\delta^k/2$ it is at least $\delta^k/2$.

For two distinct sign choices, equality of their sums fixes the step at any one position of disagreement once the other sites are given, since two is invertible. Thus the chance of any equality is at most $4^k/|V|=o(\delta^k)$ by distinctness of the powers. A repeated site would give such an equality. Subtracting these failure probabilities proves (5). All estimates used only the size and inclusion conditions on $V$, so the same $\nu$ works for every such $V$.

## Exponentially many ordinary outputs with several power shifts

Here is a version at linear weights, allowing one common translation. Given any fixed integer $l\ge1$ and $A>0$, there are constants $c,\gamma>0$ and $W<\infty$ depending only on $\epsilon,l,A$ such that for the same density $\nu$ there are

* shifts $0=h_1\lt\cdots\lt h_l\le W$,
* a set of sites $V$ of positive density with $V+h_j\subseteq U$ for every $j$,
* a single $y_0\in\mathbb F_p$ and an integer $t\sim cM$

for which at least $\exp(A\gamma M)$ **distinct ordinary subset sums** $z$ of exactly $t$ powers from $V$ satisfy

~~~math
               \min_{1\le j\le l} R\big(x^{h_j}(z+y_0)\big)
                                     \ge \exp(-\gamma M).             \tag{6}
~~~

The constants can be small. In particular, the overlaps in (6) may decay exponentially.

To choose the shifts, take $l$ independent draws uniform on the integers from zero to $W$. Average over $0\le i<N$ the probability that each draw added to $i$ belongs to $U$. This is at least $((|U|-W)/N)^l$ by convexity. For sufficiently large fixed $W$ the probability of a repeated draw is less than $(\delta/2)^l/2$. Thus there are distinct draws and at least $\rho N$ admissible sites $i$, where $\rho=(\delta/2)^l/2$. Subtract the smallest draw from all the draws and add it to all the sites to get the desired shifts and $V$.

Choose small fixed $c>0$ and $m=\lfloor cM\rfloor$. Let $Y_+,Y_-$ be independent sums, each of $m$ independent uniform draws from the powers indexed by $V$. Put $Y=Y_+-Y_-$. For independent frequencies $\xi_j$ of density $\nu$, the expectation

~~~math
  \mathbb E\prod_{j=1}^l R(x^{h_j}Y)
    =\mathbb E_{\boldsymbol\xi}
     \left|\frac1{|V|}\sum_{i\in V}
        \exp\left(\frac{2\pi\mathrm i}{p}\sum_{j=1}^l\xi_j x^{i+h_j}\right)
                    \right|^{2m}
    \ \ge\ \delta^{2lm}
~~~

by Jensen and (3). Therefore with probability at least $\delta^{2lm}/2$ every factor is at least $\delta^{2lm}/2$.

Fix $Y_-$ and all repeated values and their locations in $Y_+$, leaving just the sites drawn exactly once in $Y_+$. We can do this so that $t=m-o(M)$ such sites remain and the conditional probability of the event is at least $\delta^{2lm}/4$. Indeed each draw in $Y_+$ has conditional probability at most $m/|V|=O(a)$ of hitting a previously drawn site. For $u=\lceil M/\sqrt{\ln(1/a)}\rceil$ the probability of at least $u$ such hits is at most $2^m(m/|V|)^u=o(\delta^{2lm})$. Fewer than $u$ hits involve fewer than $2u$ locations in repeated values. The claim now follows by averaging.

The unfixed sites form a uniform $t$-element subset of $V'$ obtained from $V$ by excluding the repeated values' sites. Their ordinary sum $z$ satisfies $Y=z+y_0$ for one fixed $y_0$. At any target $z$, its probability is at most

~~~math
       \frac{a^{-t}}{\binom{|V'|}{t}}
           \int\left|\prod_{i\in V'}(1+a e^{2\pi\mathrm i\xi g_i/p})\right|
       \ \le\ \frac{a^{-t}e^{o(M)}}{\binom{|V'|}{t}} .
~~~

Indeed count all subset sizes at weight $a$ per site by Fourier inversion, using positivity to dominate the single size. The modulus is bounded by $\exp(a\sum_{i\in V'} C_{g_i}+O(Na^2))$. Adding the remaining exponents only increases the integral of the exponential by Fourier positivity, and (1) applies.

It follows from the conditional event probability and the factorial estimate for $\binom{|V'|}{t}$ that the log number of distinct successful $z$ is at least

~~~math
           cM\left(1+\ln(\rho/c)-2l\ln(1/\delta)\right)-o(M).
~~~

Here $|V'|\ge\rho N-o(M)$ and $t\sim cM$, so no precision beyond $o(M)$ in the variable $t$ is needed after combining the power of $a$ and the binomial coefficient. Set $\gamma=3lc\ln(1/\delta)$. Taking $c$ sufficiently small makes the displayed lower bound exceed $A\gamma M$ and proves (6).

This places a simultaneous restriction on any failure of the random mask threshold under (1). Excluding the states (3) for the indicated sparse sets would prove that threshold. A general exclusion, and the positive absolute lower bound on ordinary growth, remain open.
