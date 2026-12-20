# When all the positions of a return are distinct

A signed word can avoid opposite pairs while repeating the same position many times with the same sign. In the [cancelling-pair criterion](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#an-equivalent-count-of-words-without-a-cancelling-pair) one can restrict attention to words with **all positions distinct**. A saving at one length forces exponentially many fewer returns with no opposite pair at a quarter of that length. We give a finite comparison and an additional bound on the repeated positions.

## One length in the prime cycle

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. In each of $k$ slots independently choose a uniform position in $[0,n)$ and a fair sign. Sum the resulting signed powers of $x$ in $\mathbb F_p$. Use the events

* $R$ that the sum is zero,
* $D$ that the $k$ chosen positions are distinct.

Write $a_k=\Pr(R)$ and $`\rho_k=\Pr(D)=(n)_k/n^k`$, where $`(n)_k`$ is the falling factorial. For even $k$ the return probability is positive. Put $Y$ equal to the number of ordinary binary sums on these $n$ powers.

**Theorem.** Uniform exponential growth of $Y$ is equivalent to the existence of constants $0<\theta<1/2$, $\eta>0$ such that at the **single** even length $k=2\lfloor\theta n/2\rfloor$, for every sufficiently large prime and every eligible multiplier,

~~~math
 \boxed{\displaystyle
             \Pr(D\mid R)\le e^{-\eta k}\rho_k .}                       \tag{1}
~~~

The factor $\rho_k$ charges the full cost of sampling without replacement. In ordinary counts (1) says that the fraction returning among the $2^k\binom nk$ signed subsets of size $k$ is at most $e^{-\eta k}a_k$. Equivalently the signed return polynomial has coefficient at $z^k$ bounded by $e^{-\eta k} a_k 2^k\binom nk$. The signs of the chosen subset are unrestricted.

In fact, if $\ln Y=o(n)$ along a sequence, then **at every** fixed $0<\theta<1/2$ with the same rounding we have

~~~math
              \Pr(D\mid R)\ge \rho_k\exp(-o(k)).                     \tag{2}
~~~

The relative comparison is important when $\theta$ is fixed, since $\rho_k$ itself is exponentially small.

## A lower bound from the unrestricted moment

Take any list of $n$ elements of a finite abelian group, with the same sampling and signs. For even $2\le k\le n$ set $l=k/2$, $s_k=a_k^{2/k}$. Then

~~~math
 \boxed{\displaystyle
       \Pr(D\mid R)\ \ge
                 \ \left(1-\frac{8k}{n s_k}\right)_+^{k/2}.}            \tag{3}
~~~

For the relative comparison at linear lengths we will keep the individual roots in its proof.

For a uniform character $\chi$, let $c_i$ denote the real part of its value at site $i$, and $X=n^{-1}\sum_i c_i$. Thus $a_k=\mathbb E X^k$ by orthogonality. Given the character, choose independent auxiliary signs $\epsilon_i$ with means $c_i$, and set $J=\sum_i\epsilon_i$. These signs are auxiliary even when two of the group elements coincide. Put

~~~math
         P_k(J)=k!\,[z^k]\, (1+z)^{(n+J)/2}(1-z)^{(n-J)/2}.
~~~

Expanding over distinct sites and taking expectations gives

~~~math
          \Pr(D\cap R)=\mathbb E P_k(J)/n^k,\qquad
          \mathbb E(J/n)^k\ge a_k .                                  \tag{4}
~~~

Indeed the first numerator is the sum over ordered distinct choices of positions of the expectation of the product of their cosines. The second inequality is conditional Jensen.

As in the [negative spectrum calculation](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances), $P_k(y)$ is the characteristic polynomial of the symmetric tridiagonal matrix of size $k$ with diagonal zero and adjacent entries $\sqrt{j(n-j+1)}$, $1\le j<k$. The recurrence $P_{j+1}(y)=yP_j(y)-j(n-j+1)P_{j-1}(y)$ follows by differentiating the generating polynomial. The roots occur in opposite pairs by parity. Write $b_1,\ldots,b_l$ for their squares divided by $n^2$, one from each pair. By the maximum row sum,

~~~math
               b_i\le b_*:=\frac4{n^2}\max_{1\le j\lt k} j(n-j+1)
                         \le 4k/n .
~~~

Define a function on the nonnegative half-line by

~~~math
                    G(u)=\prod_{i=1}^l (u^{1/l}-b_i)_+ .
~~~

It is nondecreasing and convex. Where all factors are positive its derivative equals

~~~math
                \frac1l\sum_{i=1}^l
                        \prod_{j\ne i}(1-b_j u^{-1/l}),
~~~

which is nonnegative and nondecreasing. Below that interval the function vanishes. Consequently (4) gives

~~~math
 \begin{aligned}
    \Pr(D\cap R)
       &\ge G(a_k)-b_*^l
       \\ &\ge (s_k-4k/n)_+^{k/2}-(4k/n)^{k/2}.
 \end{aligned}                                                       \tag{5}
~~~

Indeed the product for $P_k(J)/n^k$ equals $G((J/n)^k)$ when all factors are positive. Otherwise each factor has absolute value at most $`b_*`$. Dividing by $a_k$ proves (3), using $(1-u)^l-u^l\ge(1-2u)^l$ for $0\le u\le1/2$ and nonnegativity of the probability otherwise.

## Keeping the cost of sampling without replacement

Fix $0<\theta<1/2$ and take even $k\sim\theta n$. Then $`b_*\to 4\theta(1-\theta)<1`$. For a fixed $\gamma>0$ depending only on $\theta$, eventually $`b_*\le(1-2\gamma)^2`$. In (5) one may replace the subtracted $`b_*^l`$ by $\rho_k e^{-c_\theta k}$ for some $c_\theta>0$.

To see this, when the truncated product differs from the true product we have $|J|\le(1-2\gamma)n$. Fix the auxiliary signs. Each sign occurs at least $\gamma n$ times. The normalized $`P_k(J)/(n)_k`$ is the mean product of signs on a uniform $k$-subset. Generate that subset by taking $k$ disjoint random pairs from a random permutation of the sites and choosing one of each pair independently with equal probabilities. Conditional on the pairs the mean product is zero if any pair has opposite signs. In each of the first $\min(k,\lfloor\gamma n/4\rfloor)$ pairs, given the past, each sign still has at least $\gamma n/2$ remaining sites. Thus each pair has conditional probability at least $\gamma^2/2$ of opposite signs. This proves the exponential error bound, uniformly over the auxiliary signs.

Now $G(1)=\rho_k$ by evaluating at $J=n$. For $s_k\to1$ we obtain

~~~math
 \frac{\Pr(D\mid R)}{\rho_k}
       \ge \prod_{i=1}^l \frac{1-b_i/s_k}{1-b_i}
                          -\frac{e^{-c_\theta k}}{a_k}
       \ge \exp(-O_\theta(k(1-s_k)))-\frac{e^{-c_\theta k}}{a_k}.
                                                                         \tag{6}
~~~

The product estimate uses the fixed separation of $`b_*`$ from one. If $\ln Y=o(n)$, the [cube comparison](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#one-more-step-and-the-size-of-the-cube) gives $s_k\ge(2e^{-(\ln Y)/k}-1)_+^2\to1$. Hence $a_k=e^{-o(k)}$ and (6) proves (2). Failure of uniform growth supplies such a sequence of eligible inputs, excluding (1).

In the other direction, uniform growth gives a fixed $\delta>0$ with $\Pr(D\mid R)\le e^{-\delta k}$ for every sufficiently large even $k\le\delta n$ on all sufficiently large eligible inputs, by the [isolated pair bound (6)](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#an-equivalent-count-of-words-without-a-cancelling-pair). Indeed distinct positions allow no isolated pair. For $k\le n/2$,

~~~math
                   -\ln\rho_k\le\sum_{j\lt k}2j/n\le k^2/n .
~~~

Take any fixed $0<\theta<\min(1/2,\delta/2)$ and $\eta=\delta/2$ to obtain (1).

## From distinct positions to isolated opposite pairs

Here is a direct implication at two lengths for the same input. A cancelling pair uses one position with opposite signs. It is isolated if that position occurs exactly twice. Write $T_k$ for the number of isolated cancelling pairs in a word of length $k$. Fix $\eta>0$ and set

~~~math
    B=\frac{32}{1-e^{-2\eta}},\qquad A=4\mathrm e B^2,\qquad
                     c_\eta=1/(128A).
~~~

Suppose $k$ is even, $128A\le k\le n/4$, and at length $4k$ the conditional probability of distinct positions is at most $e^{-4\eta k}$, even without the extra factor $\rho_{4k}$ in (1). Then at length $k$,

~~~math
 \boxed{\displaystyle
             \Pr(T_k\le c_\eta k\mid R)\le e^{-c_\eta k}.}             \tag{7}
~~~

Indeed (3) gives $s_{4k}\le Bk/n$, so $a_{4k}\le(Bk/n)^{2k}$. The [free pair count and log convexity](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#using-all-translates-of-one-independent-set) give

~~~math
       a_{2k}\ge (k/(4\mathrm e n))^k,\qquad
       \frac{a_{2k+2}}{a_{2k}}
                    \le (a_{4k}/a_{2k})^{1/k}\le Ak/n.
~~~

Each earlier even ratio is at most this last bound. Take $r=\lfloor k/(64 A)\rfloor$. Insert $r$ isolated pairs at fresh distinct positions into a returning word with $T_k\le r$. Choose the new positions, the time slots and a permutation of the $2r$ signed letters. At most $\binom{2r}r$ choices of the pairs to erase from any output can lead back to the input data. Thus, as in the [fresh pair insertion](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#inserting-fresh-pairs),

~~~math
 \begin{aligned}
    \Pr(T_k\le r\mid R)
      &\le (2n)^{2r}\frac{a_{k+2r}}{a_k}
          \frac{k!}{(k+2r)!}\frac{\binom{2r}r}{\binom{n-k}r}
      \\ &\le \left(\frac{16 A r}k\right)^r\le4^{-r}.
 \end{aligned}
~~~

The binomial ratio is at most $(4r/n)^r$ since $n-k-r\ge n/2$. As $r\ge c_\eta k$, this proves (7). In particular the all-distinct estimate at every sufficiently large even length up to a fixed small fraction of $n$ would imply the full [exponential saving for no cancelling pair](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#an-equivalent-count-of-words-without-a-cancelling-pair).

## Suppression of many repeats with just one sign

Finally suppose $p>k$. In a word of length $k$ let $C_k$ count all cancelling pairs and let $J_k$ be $k$ minus the number of distinct positions. For even $2\le k\le n$ and $0\le j<k$,

~~~math
 \boxed{\displaystyle
        \Pr(C_k=0,\ J_k=j\mid R)
            \le \binom kj \left(\frac{k}{2n\sqrt{s_k}}\right)^j
            \le \binom kj \left(\sqrt{\frac{2\mathrm e k}{n}}\right)^j .}
                                                                         \tag{8}
~~~

In particular for any fixed $0<\epsilon<1$, at every eligible prime and multiplier with $k\le\epsilon^2 n/(32\mathrm e^3)$, the probability of no cancelling pair and $J_k\ge\epsilon k$ conditional on return is at most $2\cdot4^{-\epsilon k}$. Indeed $\binom kj\le(\mathrm e k/j)^j$ gives a geometric tail. The restriction $p>k$ holds automatically in this range for the original bit length.

To prove (8), partition the time slots into the $k-j$ nonempty classes of equal positions. Their number of possible partitions is at most $\binom kj k^j$. Choose the $j$ slots which are not the first in their class and for each specify its first slot. This describes each partition uniquely, even if some choices in the bound are invalid.

In a word with no opposite pair, every class has one sign. Fix a partition and let $m_i$ be its class sizes. Drop the requirement that the positions assigned to different classes be distinct. This can add assignments with cancelling pairs and can count the same resulting word under multiple partitions, both harmless for the upper bound. The number of assignments of positions and signs giving zero is then

~~~math
             (2n)^{k-j}\mathbb E_\xi \prod_{i=1}^{k-j} X(m_i\xi).
~~~

Here $\xi$ is a uniform frequency modulo $p$, and $X(\xi)=n^{-1}\sum_{a<n}\cos(2\pi \xi x^a/p)$. Since $1\le m_i\le k<p$, dilating by $m_i$ preserves uniform frequency. Hölder and monotonicity of probability norms give an upper bound $(2n)^{k-j}a_k^{(k-j)/k}$ on this count. Divide the sum over partitions by $(2n)^k a_k$ to obtain (8). The last inequality uses $s_k\ge k/(8\mathrm e n)$ from free pairs.

The missing step is an exponential deficit in (1) for the all-distinct words themselves. The repeat estimate (8) holds without any growth assumption.
