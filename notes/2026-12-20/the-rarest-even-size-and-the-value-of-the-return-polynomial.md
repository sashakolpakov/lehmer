# The rarest even size and the value of the return polynomial

A comparison between a single value of a polynomial and one coefficient of a second polynomial gives a test in the prime cycle. The two polynomials count the same relations, with and without multiplicity.

## Two polynomials

Take a prime $p\ge 11$, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$. Take $K\subseteq[0,n)$ and let $T(K)$ count the ways of giving each selected power $x^i$ a sign so the sum is zero modulo $p$ and there are equally many signs of each kind. Include the empty assignment. Put

~~~math
          F(z)=\sum_K T(K)z^{|K|},\qquad
          G(z)=\sum_{K:T(K)>0}z^{|K|}.
~~~

Define the probability $P$ and the fractions $U_k$ by

~~~math
      P=2^{-n}F(1/2),\qquad
      U_k=\frac{1+[z^k]G(z)}{1+\binom nk}
                     \quad(2\le k\le n,\ k\ {\rm even}).
~~~

The added trial keeps $U_k$ positive when the coefficient is zero. Let $B=-\ln P$ and $D=\max_k(-\ln U_k)$ over the displayed sizes. All logs are natural.

**Theorem.** If uniform exponential growth of ordinary binary sums fails, there is a sequence of eligible inputs with $B\to\infty$, $B=o(n)$ and

~~~math
     \boxed{\displaystyle
         \frac{D}{B}\longrightarrow\frac12,\qquad
         \frac{k_*}{B}\longrightarrow\frac12.}                        \tag{1}
~~~

The second conclusion holds for **every** choice of even $`k_*`$ with $`-\ln U_{k_*}=D-o(B)`$. Equivalently, the least fraction is $P^{1/2+o(1)}$. The same assertions hold if we restrict the maximum to sizes up to any fixed positive fraction of $n$.

A sufficient inequality for growth is therefore

~~~math
         \boxed{\displaystyle
             \min_k U_k\ \le\ P^{1/2+\epsilon}}                       \tag{2}
~~~

for some fixed $\epsilon>0$ at all sufficiently large inputs with $B/n$ sufficiently small. A bound in the other direction with exponent $1/2-\epsilon$ would also contradict (1). Alternatively it suffices to keep every maximizing size a fixed positive fraction of $B$ away from $B/2$ at those inputs. The theorem does not establish any of these separations.

## The value at one half

Two independent fair binary words have equal reading and equal weight with probability $P$. Indeed the set on which they differ is uniform over all subsets. Conditional on it, the signs of their differences are independent and fair. Write $S$ for the log number of ordinary binary readings. At every prime,

~~~math
                       S/96\le B\le S+\ln(n+1)\le 2S.                 \tag{3}
~~~

The lower bound follows by bounding the collision probability by the [largest binary atom](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group). For the upper bound use Cauchy–Schwarz over at most $(n+1)e^S$ colors and note that the empty set and all singletons have distinct readings. Thus one can express the small-rate condition entirely using $F$.

Assume growth fails and take the [long prime reductions](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment) of nontorsion units $\beta$ with degree $d$ and log measure $H\to0$. We may arrange

~~~math
        d\ln^2(6n)/n\le e^{-4/H},\qquad M=nH,\qquad S\sim M.
~~~

All binary equalities lift, so $F,G$ are unchanged by working at the unit. Here $B\sim M$ since $P$ is at most the ordinary collision probability, bounded by $\exp(-n\Phi_{\pi^2}(H))$ with $\Phi_{\pi^2}(H)\sim H$ by the [Gaussian collision estimate (2)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list). The upper bound on $B$ follows from (3).

## Sizes comparable with the log count

Take any sequence of even sizes with $k/M\to\lambda\in(0,\infty)$. Put $w(K)=2^{-|K|}T(K)$ and let $U_k^0$ be the unadjusted probability $\Pr_k(w>0)$ on uniform $k$-sets. The [first two moment formulas (1)](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law) give

~~~math
    \frac1k\ln\mathbb E_k w\to g(\lambda),\qquad
    \frac1k\ln\mathbb E_k w^2\to g(\lambda/2),\qquad
    g(t)=\begin{cases}\ln t-1 & t\le1,\\ -1/t & t\ge1.\end{cases}
~~~

The two bounds

~~~math
       \frac{(\mathbb E_k w)^2}{\mathbb E_k w^2}
               \le U_k^0\le 2^k\mathbb E_k w
~~~

follow by Cauchy–Schwarz and integrality of $T$. In particular $U_k^0\ge e^{-O(k)}$. Since $\ln\binom nk\ge k\ln(n/k)$, adding one trial has negligible effect here. Substitution gives

~~~math
 \begin{aligned}
       \frac{-\ln U_k}M &\longrightarrow
              \lambda(1-\ln(2\lambda)) &&(0<\lambda\le1),
    \\ \limsup\frac{-\ln U_k}M &\le
              2+\lambda(\ln(\lambda/2)-1) &&(1\le\lambda\le2),
    \\ \frac{-\ln U_k}M &\longrightarrow 0 &&(\lambda\ge2).
 \end{aligned}                                                        \tag{4}
~~~

The first function has derivative $-\ln(2\lambda)$ and unique maximum $1/2$ at $\lambda=1/2$. The second decreases from $1-\ln2<1/2$ to zero. It remains to control sizes escaping both ends of this range.

## The two escaping ranges

First suppose $k/M\to0$. For $k\le d\ln^2(6n)$ the bound $-\ln U_k\le\ln(1+\binom nk)=o(M)$ follows from the width assumption. For larger $k$ take $m=\lceil k/H\rceil<n$ and restrict to a block of $m$ powers. It has $d\ln(3m)=o(k)$ and $k/(mH)\to1$. Thus the first two moment bounds just used, now at width $m$ at the unit, give the **unadjusted** probability at least $e^{-O(k)}$ on that block. Consequently

~~~math
        U_k\ge U_k^0\ge\frac{\binom mk}{\binom nk}\,e^{-O(k)}
           \ge\exp\left(-k\ln(M/k)-O(k)\right)=e^{-o(M)}.             \tag{5}
~~~

The binomial ratio uses $(m/k)^k$ below and $(en/k)^k$ above. This avoids losing $\ln(1/H)$ on every selected site.

Now suppose $k/M\to\infty$. We can pass to a subsequence on which $q=k/n$ has a limit. If the limit lies strictly between zero and one, the [exact coefficient estimate (1)](signing-an-exact-number-of-positions-with-an-exponential-error.md#the-individual-coefficient) gives $-\ln U_k=o(M)$. If $q\to0$, the [balanced packing estimate (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) gives directly

~~~math
      \mathbb E_k w\ge \frac{e^{-S}}{k+1}-(38q)^{k/2}
                              \ge \exp(-(1+o(1))M).
~~~

The subtracted term has negative log much greater than $M$, and $\ln n=o(M)$. On the other hand the [second moment estimate (7)](signing-an-exact-number-of-positions-with-an-exponential-error.md#from-a-signed-count-to-a-count-of-sets) gives

~~~math
       \mathbb E_k w^2\le(n+1)\exp\left(-2M+
                          O\left(n\sqrt{qH}\,e^{-5q/(8H)}\right)\right)
                    =\exp(-2M+o(M)).
~~~

Only $q/H\to\infty$ is needed for this upper bound, as it uses the Gaussian integral at a parameter at least $5q$. Cauchy–Schwarz gives $-\ln U_k=o(M)$ again.
Finally suppose $q\to1$. If $1-q\le H^2$, then $-\ln U_k\le\ln(1+\binom nk)=O(nH^2\ln(1/H)+1)=o(M)$. For $1-q\ge H^2$ the [complex disk estimate](a-complex-disk-for-balanced-signings-near-the-full-size.md) gives $-\ln U_k=o(M)$ even before the extra trial. The disk allows continuation from the collision probability at density $1/2$ to a short arc near the desired density. Positivity of the coefficients and one reserved block then recover the exact even size. Neither end of the range can attain a positive fraction of $M$ in negative log.

Take an even size nearest $M/2$ for the lower bound on $D$. For the upper bound and localization pass from any sequence of near maximizers to a subsequence on which $k/M$ converges in $[0,\infty]$. By (4) and the escaping ranges the only possible limit is $1/2$, giving (1) since $B\sim M$.

## What can already be bounded from below

The [all-prime argument at a fraction of the dissociated size](a-single-test-over-all-even-sizes-in-the-prime-cycle.md#a-lower-bound-at-every-prime) gives an even $k\le n/32$ with $-\ln U_k\gg S/\ln(en/S)$. Hence

~~~math
                        D\gg\frac{B}{\ln(en/B)}
~~~

at every sufficiently large eligible input, using (3). This gives a positive bound in the direction of (2). It still allows the exact ratio in (1).

## A test using only existence of signings

One can remove $F$, the ordinary count and all multiplicities from the statement. Write $g_k=[z^k]G$ and let $l$ be the least even index minimizing $U_k$ over $2\le k\le n$. Use the same definition at every eligible prime.

**Criterion.** Uniform growth is equivalent to the existence of fixed constants $0<c<1/4$ and $\epsilon>0$ such that at every sufficiently large eligible input with $l<cn$, at least one of the following holds,

~~~math
       \boxed{\displaystyle
            g_{2l}< e^{-\epsilon l}g_l^2
                       \quad\text{or}\quad
            g_{2l}> e^{\epsilon l}g_l^2 .}                             \tag{6}
~~~

The two strict alternatives also specify the convention when a coefficient vanishes. In (6) one only tests if each subset has a balanced signing.

Indeed growth implies $D\gg n$ by (3) and the preceding lower bound. Since $D\le\ln(1+\binom nl)\le\ln2+l\ln(en/l)$, this forces $l\gg n$, so some $c$ works. In the other direction, on the sequence of (1) we have $l\sim M/2=o(n)$. For every sequence of even sizes with $k/M\to\lambda\in(0,1]$ we have

~~~math
        \frac1k\ln g_k
           =\ln(n/k)+1-\big(1-\ln(2\lambda)\big)+o(1)
           =\ln(2/H)+o(1).                                            \tag{7}
~~~

This uses (4) for the unadjusted fraction and Stirling's formula, since $k\to\infty$ and $k/n\to0$. Applying it at $l$ and $2l$ gives $g_{2l}=g_l^2 e^{o(l)}$, contradicting (6).

There is a version using only the minimum itself. It suffices to keep $U_l^{1/l}$ a fixed distance from $1/e$ whenever $l<cn$, since (1) forces $D/l\to1$. The open step is to exclude this behavior at a sublinear minimizing size. Neither integrality of the counts nor a strict inequality $g_{2l}\ne g_l^2$ by itself gives the exponential separation in (6).
