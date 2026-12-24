# Recovering a subset under fractional powers of its fiber size

## At every fixed multiple of the matching size

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)>0$ sufficiently small. Take $n$ positions and define the sum of a subset and its generating function by

~~~math
           Z(A)=\sum_{i\in A}\beta^i,\qquad
           F_t(z)=\sum_{A\subseteq[0,n):\,Z(A)=z} t^{|A|}.
~~~

Fix $`1<p<6/5`$ and $`0<c<C`$. Put $a=1/p$, $d=(2a-5/3)/100>0$. All constants may depend on $p,c,C$. Use natural logarithms.

**Theorem.** Uniformly in $n$ and $cH^2\le t^p\le C H^2$,

~~~math
       0\le\ln \sum_z F_t(z)^p-n\ln(1+t^p)
                        \ll n H^{2+d/2}.                             \tag{1}
~~~

In fact define a law on subsets with probabilities proportional to $`t^{|A|}F_t(Z(A))^{p-1}`$. Under this law,

~~~math
                  \mathsf H(A\mid Z(A))\ll n H^{2+d/2}.              \tag{2}
~~~

For the fixed-size version let $A$ now be a **uniform** $r$-subset with $c nH^2\le r\le C nH^2$. Let $`B_r(A)`$ count the $r$-subsets with its sum, including itself. Then

~~~math
       \boxed{\displaystyle
            \ln\mathbb E B_r(A)^{p-1}
                         \ll r H^{d/2}+\ln(2r).}                     \tag{3}
~~~

Thus at every fixed multiple of $nH^2$ tending to infinity, the Rényi entropy of $Z(A)$ of order $p$ is $\ln\binom nr-o(r)$. Equality of subset sums is all that matters here. These bounds hold as well for reductions to a prime field where every equality lifts, including the [arbitrarily long reductions in the matching problem](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list).

At order two the fiber moment can be much larger. At $r\sim K n H^2$ on those reductions with $K>1/4$, the [lower bound (1) for lists without repetitions](where-the-gaussian-moments-must-break-down.md#an-order-specified-by-the-ordinary-subset-count) gives

~~~math
          \ln\mathbb E B_r(A)\ge r\big(\ln(4K)-1+1/(4K)+o(1)\big).
~~~

Indeed each pair of subsets gives $(r!)^2$ pairs of lists and $`\ln((n)_r/n^r)=o(r)`$. For any $`0<\delta<\ln(4K)-1+1/(4K)`$ the source event $`B_r(A)\ge\exp(\delta r)`$ has probability at most $\exp(-(p-1)\delta r+o(r))$ by (3). Yet it accounts for all but an exponentially small fraction of the collision pairs. The estimates below do not reach order two.

## First estimates for the weighted law

Write $L=\ln(1/H)$, $`F=F_t`$ and $`D_p(t)=\sum_z F_t(z)^p`$. Throughout the proof use the law in (2) and write $`Q(z)=F(z)^p/D_p(t)`$ for the law of its sum. We first claim

~~~math
       \ln D_p(2t)\ll nH^2,\qquad
       \mathbb E|A|\ll nH^2,\qquad
       \mathsf H(Q)\le\mathsf H(A)\ll nH^2 L .                       \tag{4}
~~~

Take $`v=c_0 H`$ with $`c_0>0`$ sufficiently small. For a random Haar character $\chi$ of the additive group $\mathbb Z[\beta]$,

~~~math
 D_2(v)=\mathbb E\prod_{i\lt n}|1+v\chi(\beta^i)|^2
       \le e^{nv^2}\mathbb E\exp\left(2v\Re\sum_{i\lt n}\chi(\beta^i)\right)
       \le e^{O(n H^2)}
~~~

by the [quadratic bound (1)](quadratic-exponential-moments-by-reinserting-pairs.md). Choose $u$ with $(2t)^p=u^{2-p}v^{2(p-1)}$, so $u\asymp H^2$. Hölder within each fiber and then over fibers gives $`D_p(2t)\le D_1(u)^{2-p}D_2(v)^{p-1}`$. Here $`D_1(u)=(1+u)^n`$. This proves the first bound. Since $`\mathbb E 2^{|A|}\le D_p(2t)/D_p(t)`$ and $`D_p(t)\ge1`$, Jensen and the sum of binary entropies give the rest.

The following bounds refer to the original weighted subset law, before conditioning. For any $l$ prescribed distinct positions with sum $b$ of the corresponding powers,

~~~math
       \Pr(\text{all occupied})
        \le t^l\sum_z Q(z)^{1-a}Q(z-b)^a\le t^l.                      \tag{5}
~~~

Indeed remove these positions in $F$ and then allow every residual subset. Use Hölder for the last inequality.

### A shift averaged over translations

For $b\ne0$ in $\mathbb Z[\beta]$ put

~~~math
       u_i(b)=\sum_z\sqrt{Q(z)Q(z-\beta^i b)}.
~~~

We have

~~~math
                   \sum_{i\lt n}u_i(b)\ll n H L .                       \tag{6}
~~~

Indeed take the probability density $`W(\chi)=|\sum_z\sqrt{Q(z)}\chi(z)|^2`$ on the Haar torus. It integrates to one by orthogonality, and

~~~math
            \int W\ln W\le\mathsf H(Q).
~~~

For completeness apply Hausdorff–Young to $\sqrt Q$ at exponents $r,r/(r-1)$, $`1<r\le2`$. The inequality follows by interpolating the triangle inequality at $r=1$ and Parseval at $r=2$. Both norms equal one at $r=2$. Taking the derivative of the log inequality from the left there gives $-\int W\ln W/4\ge-\mathsf H(Q)/4$. The sums have finite support, so differentiation is justified.

Put $`X=\Re\sum_{i<n}\chi(\beta^i b)`$. Its Haar law is unchanged if $b$ is replaced by one, by injectivity of multiplication by $b$ and orthogonality of characters. For $`s=c_0 H`$ the same quadratic bound used in (4) and Jensen's inequality for the density $W$ give

~~~math
       s\sum_{i\lt n}u_i(b)=s\int W X
               \le \int W\ln W+\ln\int e^{sX}
               \ll nH^2 L .
~~~

This proves (6). For any fixed distinct offsets $`j_1,\ldots,j_l`$ in $[0,n)$ with $`\sum_h\beta^{j_h}\ne0`$, it follows that

~~~math
              \sum_{i\lt n}\Pr(i+j_1,\ldots,i+j_l\in A)
                           \ll n t^l(HL)^{2-2a}.                    \tag{7}
~~~

Sites outside the word are empty. In (5) apply Hölder to factor the sum as bounded by $`u_i(\sum_h\beta^{j_h})^{2-2a}`$, using the remaining power $2a-1$ on the translated law alone. Average by concavity. For two distinct offsets the nonvanishing condition is automatic by nontorsion.

For each $i$ allow **any** coupling of two words $A,B$ having the given weighted law and satisfying $Z(A)=Z(B)$. The coupling can be different at every $i$. Then for any positive offset $l$,

~~~math
              \sum_{0\le i\lt i+l\lt n}\Pr(i\in A,\ i+l\in B)
                          \ll n t H L.                               \tag{8}
~~~

Indeed at output $z$ the joint mass on this event is bounded by

~~~math
          t Q(z)^{1-a}
             \min\big(Q(z-\beta^i),Q(z-\beta^{i+l})\big)^a
~~~

by the removal used in (5), on each side separately. Replace the minimum by the geometric mean. Hölder on the three pairs of laws bounds the sum over $z$ by

~~~math
           t\,u_i(1)^{1-a}u_i(\beta^l)^{1-a}
                                u_i(\beta^l-1)^{2a-1}.
~~~

Indeed the three displayed exponents sum to one, and each law occurs in two square roots. Apply Hölder again over $i$ and use (6).

## Tests with a random sample of the positions

We use the [two deterministic tests and inequalities (3)–(6)](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#two-tests-from-one-list-of-coefficients) with a new way of subtracting the noise. We recall the inputs. There is a real sequence $v$ with $`v_0=1`$, $`|v_j|\le1`$ and $`\sum_{j\ge0} v_j^2\ll 1/H`$. Extend by zero on negative indices. Put

~~~math
 \begin{gathered}
    E_s=\{h\ge0:v_h\ge s\},\qquad g_s(j)=\sum_{h\in E_s}v_{j+h},
      \qquad r_U(i)=|U\cap[0,i)|,
    \\ \rho=1/128,\qquad b=\rho/100,\qquad z_0=b/4,\qquad
    P=\{h\ge0:v_h>1-\rho\}.
 \end{gathered}
~~~

The three lists $`f=v,g_{1/2},g_{2z_0}`$ are observable. Given $Z(A)$ and the membership bits $`X_j`$ of $A$ before site $i$, we can read $`\sum_{j\ge0} f(j)X_{i+j}`$ by subtracting the earlier powers and dividing by $\beta^i$. Here bits outside the word are zero. For fixed $s>0$, $`|E_s|\ll_s H^{-1}`$ and $`\sum_{j\ge0}g_s(j)^2\ll_s H^{-3}`$.

Set

~~~math
        R=H^{-2/3},\qquad \delta=H^d,\qquad
        T=\delta^2 R.
~~~

Let $\mathcal D$ contain zero, the distances $h\in\mathbb Z$ with $`\sum_{k\in E_{z_0}}|v_{h+k}|>T`$ and their negatives. Then $`|\mathcal D|\ll H^{-3}/T^2=H^{-5/3-4d}`$. For a positive near index $j\in P$ the first test gives

~~~math
   g_{1/2}(0)-g_{1/2}(j)\ge (1/2-\rho)r_P(j),\qquad
   |g_{1/2}(k)|\le T\quad(k-j\notin\mathcal D).                       \tag{9}
~~~

For $`0<j<k`$ with $k-j\notin\mathcal D$ the other gives, with $`g=g_{2z_0}`$,

~~~math
              g(0)-g(j)-g(k)
                      \ge (b/2)r_{E_b}(j)-O_b(T).                   \tag{10}
~~~

Mark both positions of every occupied pair at distance in $\mathcal D$. Write $M$ for the indicator vector of marked positions. By (7) its expected weight is

~~~math
           O(n t^2(HL)^{2-2a}|\mathcal D|)
                       \ll n H^{2a+1/3-4d} L
                       \ll n H^{2+2d}.
~~~

Consequently $\mathsf H(M)\ll nH^{2+d}$. Independently of the word, sample each site with probability $\delta$, using public bits $`\xi_i`$. Reveal all sampled bits of the word. By (4) their entropy given the sampling bits is $O(\delta nH^2 L)$.

For each test use $`R_v=1`$, $`R_{g_s}=R`$. At site $i$ modify the observable reading so that the coefficient of $`X_i`$ remains $f(0)$ and at positive offsets $j$ the term becomes

~~~math
        f(j)X_{i+j}
        \begin{cases}
          (1-\xi_{i+j}), & |f(j)|>\delta^2 R_f,
          \\ (1-\xi_{i+j}/\delta), & |f(j)|\le\delta^2 R_f .
        \end{cases}
~~~

These changes only require the sampled bits. With probability $1-O(H^{10})$ at any given $i$, for each of the three lists the sum of terms in the second line has magnitude at most $`\rho R_f/10`$. Indeed normalize by $`R_f`$ and put $s=200L/\rho$. Given the word, at either sign of $s$ each occupied position of the second line contributes at most $`1+C s^2 f(j)^2/(\delta R_f^2)`$ to the exponential moment since $s\delta=o(1)$. The sampling bits are independent. Expand the product and use (5) for every subset, giving a bound

~~~math
       \exp\left(C t s^2 \sum_{j\ge1} f(j)^2/(\delta R_f^2)\right)
            \le\exp\left(O(t L^2 H^{-5/3}/\delta)\right)=1+o(1).
~~~

Exponential Markov proves the assertion. This argument requires no independence of the occupied positions.

## Two words with the same disclosures

At site $i$ condition on the sampling bits, the sampled memberships, $M$, $Z(A)$ and all memberships before $i$. Draw two conditionally independent words $A,B$. Each marginal, after averaging the conditioning data, has the original joint law with the sampling bits. Thus the bounds for the modified readings apply to both. Their values agree exactly because all information used to compute them agrees. We bound $\Pr(i\in A,\ i\notin B)$ summed over $i$.

Discard the exceptional probabilities $O(n H^{10})$ for the second lines above. We can discard the cases where $i\in A$ and some positive offset occupied in $A$ has $`|f(j)|>\delta^2 R_f`$ for any of the three tests. There are $O(H^{-5/3-4d})$ such offsets by the sum of squares estimates, so (7) bounds their total probability by $O(nH^{2+2d})$. The three readings are now within $`\rho R_f/10`$ of $f(0)$, and every positive offset in $`E_b`$ occupied in $B$ is unmarked. Indeed $A$ has no occurrence there and the marks agree.

Call the first $\lceil 100R/b\rceil$ positive offsets in each of $P$ and $`E_b`$ early, using all if there are fewer. By (8) the cost of any occurrence in $B$ at an early offset is

~~~math
                  O(n R t H L)\ll n H^{2a+1/3} L
                                    \ll n H^{2+2d}.
~~~

At a positive offset in $B$ call an occurrence visible if the site is unsampled. For any $f$, the visible occurrences with $`|f(j)|>\delta^2 R_f`$ now contribute within $`\rho R_f/5`$ of $f(0)$ in total. This uses $i\notin B$.

**One near occurrence.** If a visible occurrence lies at $j\in P$, it is unmarked. Thus every other occurrence of $B$ is at distance outside $\mathcal D$ from it. By (9) no other occurrence can contribute in the first line of the modified $`g_{1/2}`$ test. It follows that

~~~math
                 g_{1/2}(0)-g_{1/2}(j)\le \rho R/5+T ,
~~~

contradicting (9) since $j$ is not early.

**Two large occurrences.** The probability cost of three or more occurrences in $B$ at positive offsets where $`|v_j|>\delta^2`$, summed over $i$, is bounded using (5) by

~~~math
               O(n t^3(H^{-1}\delta^{-4})^3)
                   \ll n H^{6a-3-12d}\ll n H^{2+2d}.
~~~

Otherwise, in the absence of a visible near occurrence, the $v$ test requires two visible occurrences at $`0<j<k`$ in $`E_b`$. Indeed their combined contribution must be at least $1-\rho/5$ and each is at most $1-\rho$. These sites are unmarked and $j$ is not early. Use (10) with $`g=g_{2z_0}`$. The contributions of $j,k$ to its first line differ from $g(j)+g(k)$ by at most $2T$. Hence

~~~math
    \sum_{\substack{l>0,\ l\ne j,k\\ |g(l)|>T}}
        |g(l)|\,{\bf1}_{i+l\in B}
                          \gg_b r_{E_b}(j).
~~~

Indeed the error $`O_b(T)+\rho R/5`$ is absorbed by the rank term for small $H$. First discard any case with three occupied sites at these offsets and $\beta^j+\beta^k+\beta^l=0$. For fixed $j,k$ there is at most one such $l$ by nontorsion. Since $`j,k\in E_b`$, (5) bounds the total cost by $O(n t^3 H^{-2})\ll nH^{2+2d}$. For the remaining triples multiply by the indicators of $i+j,i+k\in B$, divide by the rank and apply (7) after summing over $i$. There are $O(H^{-1})$ choices of $k$, the sum of reciprocal positive ranks of $j$ is $O(L)$, and $`\sum_{|g(l)|>T}|g(l)|\ll H^{-3}/T`$. Thus the total probability cost over $i$ is

~~~math
             O(n t^3 (HL)^{2-2a} H^{-4}L/T)
                   \ll n H^{4a-4/3-2d} L^2
                   \ll n H^{2+2d}.
~~~

All the power savings use $2a=5/3+100d$. This completes the disagreement estimate.

## Entropy and extraction of one size

By symmetry the sum of disagreement probabilities is $O(nH^{2+2d})$. The conditional Bayes error for each bit is bounded by the conditional disagreement of its two independent draws. Apply the chain rule after the disclosures, then the binary entropy bound and concavity. Including the costs of the marks and sampled bits gives (2), since $\delta L\ll H^{d/2}$.

The conditional law in each fiber is proportional to $`t^{|A|}`$. Therefore

~~~math
   \ln D_p(t)
      =\mathsf H(A)+p\,\mathbb E|A|\ln t
                      +(p-1)\mathsf H(A\mid Z(A)).
~~~

The first two terms together are at most $n\ln(1+t^p)$ by comparison with the independent law with odds $t^p$. This proves the upper bound in (1), and separating the summands before taking the power gives the lower bound.

Finally choose $t^p=r/(n-r)$, increasing the fixed upper constant if necessary. Restricting the generating function to this size gives

~~~math
         \binom nr\, t^{pr}\mathbb E B_r(A)^{p-1}\le D_p(t),
~~~

where the expectation now uses a uniform $r$-subset. The ratio $\binom nr t^{pr}/(1+t^p)^n$ is at least a constant times $r^{-1/2}$ by Stirling, proving (3).

## Larger subsets

**Corollary.** For the same fixed $`1<p<6/5`$, the conclusions extend to a range of larger sampling sizes. Fix

~~~math
                   \frac{7-2a}{1+2a}<\lambda\le2,\qquad a=1/p .
~~~

In (1)–(3) replace $H^2$ by $H^\lambda$ in the size and activity conditions, and $d$ by a sufficiently small positive number depending on $p,\lambda$. The errors in (1) and (2) become $O(nH^{\lambda+d/2})$, and (3) again has error $O(rH^{d/2}+\ln(2r))$. The lower endpoint for $\lambda$ tends to $5/3$ as $p$ decreases to one.

For the proof write $`\mu=\mathbb E|A|/n`$ under the weighted law. We have $\mu\gg t^p$ before any upper bound is known. Indeed for each $i$ write $`F=F_0+tF_1`$ by splitting off the bit at $i$, so $`F_1`$ is a translate of $`F_0`$. The occupied mass at this bit before normalization is $`t\sum F_1 F^{p-1}\ge t^p\sum F_1^p`$, while $`\sum F^p\le (1+t)^p\sum F_1^p`$ by the triangle inequality.

Use $\mathsf H(Q)\le\mathsf H(A)\le n\mu\ln(\mathrm e/\mu)\ll n\mu L$. As $\mu\gg H^\lambda\ge H^2$, the entropy argument for (6) shows that (6)–(8) hold with $HL$ replaced by $\mu L/H$. Use $R=H^{-\gamma}$ with $\gamma$ slightly below $\lambda a-1$, keeping $\delta=H^d$, $T=\delta^2 R$. Here $`0<\gamma<1`$, so the largest normalized sum of squares is $O(H^{-3+2\gamma})$.

We list the exponents before the factors from $\delta$ and logarithms. All probability costs are summed over the sites and divided by $n\mu$. The first row refers to the bound on the log exponential moment of the sampled terms before taking a tail.

| Quantity | Exponent of $H$ |
| --- | --- |
| Log exponential moment | $\lambda a-3+2\gamma$ |
| Marked pairs and large coefficients in the first word | $\lambda+2a-5+2\gamma$ |
| Early shifts | $\lambda a-1-\gamma$ |
| Three large coefficients of $v$ | $3\lambda a-3-\lambda$ |
| Vanishing triples in the last test | $3\lambda a-2-\lambda$ |
| Remaining triples in the last test | $\lambda(1+a)+2a-6+\gamma$ |

Indeed after division by $\mu$, the factors $(\mu L/H)^{2-2a}/\mu$ decrease with $\mu$. Use $\mu\gg H^\lambda$ there and in the terms with $1/\mu$ alone. For the early shifts the $\mu$ cancels. The bounds in the table have at most the additional factor $O(L^2\delta^{-12})$ from the previous calculation. At $\gamma=\lambda a-1$ the second and last exponents equal $\lambda(1+2a)+2a-7>0$. The first and fourth are positive since at the lower endpoint for $\lambda$ their numerators over $1+2a$ are $(6a-5)(1-a)$ and $(6a-5)(2-a)$ respectively. The fifth exceeds the fourth. Decrease $\gamma$ slightly to make all six exponents positive, then choose $d>0$ small enough that they exceed $20d$. The proof of (2) now gives $O(n\mu H^{d/2})$ including the sampled bits.

Finally use the entropy identity for $`\ln D_p(t)`$ with the binary entropy bound on $\mathsf H(A)$. It gives

~~~math
       0\le\ln D_p(t)
            \le n\mu\left(1+\ln(t^p/\mu)+O(H^{d/2})\right).
~~~

Hence $\mu\ll t^p$, proving the required version of (2). Comparison with the independent law and extraction of the specified size prove the remaining claims.
