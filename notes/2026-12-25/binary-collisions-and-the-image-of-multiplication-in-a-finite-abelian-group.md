# Binary collisions and the image of multiplication in a finite abelian group

## A bound for one sum

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and $x$ of multiplicative order at least $n$ in the prime field. A word $b$ of $n$ bits gives the sum $\sum_{i<n}b_i x^i$. Let $F$ be **any** nonempty set of words giving the same sum. Put

~~~math
            a(F)=\frac1n\ln\frac{2^n}{|F|}.
~~~

When $F$ is a largest class of equal sums, a lower bound on $a(F)$ is a lower bound on the log number of distinct subset sums per bit.

Choose $b^0\in F$. Form the monic gcd of all nonzero differences $\sum_{i<n}(b_i-b_i^0)T^i$ with $b\in F$. This is independent of the chosen word by subtraction. Keep each distinct irreducible factor just once, omitting $T$ and the cyclotomic factors. Call the product $Q$, with $Q=1$ also for a singleton. Put

~~~math
      r=\deg Q,\qquad C=\mathbb Z[T]/(Q,Q'),\qquad
      N(k)=|kC|\quad(k\ge1).
~~~

Here $Q'$ is the formal derivative and we use the additive group of the quotient. It is finite since $Q$ is monic and squarefree. For $r>0$ the Smith factors $b_1,\ldots,b_r$ of multiplication by $Q'$ modulo $Q$ give

~~~math
                    N(k)=\prod_{i=1}^r\frac{b_i}{\gcd(b_i,k)}.         \tag{1}
~~~

Both ordinary differences and their position-weighted versions vanish in $C$. Indeed for $Q\mid f$ we have $f,Tf'\in (Q,Q')$. Taking this quotient also imposes the relations from **all** polynomial multiples of $Q$.

**Spectral input.** The bounds below use [Jha and Thangadurai, Theorem 1.2](https://arxiv.org/pdf/2612.33963#page=2), which takes [OpenAI, Absolute spectral height inequalities, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf) as a hypothesis. We use that preprint result as an external input. Write $\kappa=0.215788318572119$.

**Theorem.** For every such $F$ with $r>0$, at every prime and for every positive integer $k$,

~~~math
 \boxed{\displaystyle
        a(F)>\frac{1-\exp\big((\ln N(k)-\kappa r)/k\big)}2 .}          \tag{2}
~~~

In particular, fix any $B\ge1$. If

~~~math
             r>0,\qquad
             \exists\,1\le k\le Br\quad N(k)\le \exp(r/10),           \tag{3}
~~~

then $|F|\le2^n\exp(-0.054n/B)$. For $r>0$ this includes any $C$ of exponent at most $Br$, by taking $k$ equal to that exponent. For a largest class the original word therefore has **at least $\exp(0.054n/B)$ distinct sums**. One can use the gcd over all classes together in (2) and (3) as well, since every difference in the largest class is still divisible by the resulting $Q$.

We give a [bound when the gcd gives no factor](#when-the-gcd-gives-no-factor) and a [version valid at every prime](#a-positive-rate-at-every-prime-after-splitting-classes) with a specified way of splitting a class. The latter test requires only one class of equal words and the chosen $B$.

## The arithmetic estimate for the finite group

We prove for **every** monic squarefree $Q$ of positive degree with unit constant term and no cyclotomic factors that

~~~math
          \boxed{\displaystyle
            2k\ln M(Q)+\ln|kC|>\kappa\deg Q.}                       \tag{4}
~~~

Here $M$ denotes Mahler measure. Factor $Q=\prod_i P_i$ over the rationals, take $\alpha_i$ a root of $P_i$, and put $K_i=\mathbb Q(\alpha_i)$ and $d_i=\deg P_i$. For a prime ideal $\mathfrak p$ of $K_i$ let $v_{\mathfrak p}$ take value one on a uniformizer, and put $a_{\mathfrak p}=v_{\mathfrak p}(\mathfrak D_{K_i})$ for the exponent of the different. Write $q_{\mathfrak p}$ for the residue field size and $z_+=\max(z,0)$.

The spectral input applied to $\alpha_i$ and multiplied by $d_i$ reads

~~~math
   2k\ln M(P_i)+\sum_{\mathfrak p}
            (a_{\mathfrak p}-v_{\mathfrak p}(k))_+\ln q_{\mathfrak p}
                    > \kappa d_i .                                  \tag{5}
~~~

Indeed the normalized local weights times the normalized valuations in that theorem become $v_{\mathfrak p}\ln q_{\mathfrak p}$ after multiplication by $d_i$. Each $\alpha_i$ has infinite order.

Embed $O=\mathbb Z[T]/(Q)$ into $R=\prod_i\mathcal O_{K_i}$ by evaluation and use duals under the sum of field traces. We have

~~~math
             O\subseteq R\subseteq R^\vee\subseteq O^\vee
                          =\frac{1}{Q'}O .
~~~

Indeed the trace of $f/Q'$ is the coefficient of $T^{r-1}$ in the remainder of $f$ by Lagrange interpolation at the $r$ distinct roots. Applying this to the products of power basis elements gives a pairing with ones on the antidiagonal and zeros before it. Its matrix is unimodular. This proves the last equality even for reducible $Q$.

Dividing by $Q'$ identifies $C$ with $O^\vee/O$. In a finite abelian group $G$ with subgroup $U$ we have $`|kG|\ge |kU|\,|k(G/U)|`$ by taking the kernel and image of the quotient map on $kG$. In the chain above the two outer quotients are dual by the trace pairing, so they give the same image sizes. Thus

~~~math
        \ln |kC|\ge 2\ln |k(R/O)|+\ln |k(R^\vee/R)|.
~~~

The last term is exactly the sum of all the local terms in (5). Locally the inverse different is the fractional ideal of valuation $-a_{\mathfrak p}$, and adding the local integer ring to its $k$-multiple leaves the valuation $-(a_{\mathfrak p}-v_{\mathfrak p}(k))_+$. Summing (5) therefore proves the stronger form

~~~math
         2k\ln M(Q)+\ln|kC|>\kappa r+2\ln|k(R/O)|.                  \tag{6}
~~~

Consequently one can replace $N(k)$ in (2) and (3) throughout by the smaller quantity

~~~math
                  \frac{|kC|}{|k(R/O)|^2}.
~~~

It also suffices to divide by the square of the image size in the subgroup $(\prod_i\mathbb Z[\alpha_i])/O$, computable by taking the remainders of the power basis at the separate factors. The first correction accounts for the entire index in the ring of integers.

## From a single class to the estimate

The polynomial $Q$ is monic integral with unit constant term since the nonzero differences after removing powers of $T$ have both endpoint coefficients of absolute value one. All words of $F$ give a single remainder modulo $Q$. With $H=\ln M(Q)$ the [variance bound (4)](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#a-bound-for-one-simultaneous-fiber) gives

~~~math
                        a(F)\ge(1-e^{-2H})/2 .                        \tag{7}
~~~

Here is the argument. Choose a word of $F$ uniformly and write $S_j=2b_j-1$. Let $u_j$ be the conditional mean of $S_j$ given the preceding signs, $e_j=S_j-u_j$ and $v_j=\mathbb E e_j^2$. The errors are orthogonal. For $v_j>0$ the polynomial

~~~math
               \sum_{\ell=j}^{n-1}
                  \frac{\mathbb E(e_j S_\ell)}{v_j}T^{\ell-j}
~~~

has constant term one and vanishes at every root of $Q$ by the common remainder. Jensen's formula on the circle and Parseval give a squared coefficient norm at least $e^{2H}$, using the interior roots and the unit constant term. Bessel's inequality on the $S_\ell$ against the normalized errors gives $n\ge e^{2H}\sum_j v_j$. The entropy of a sign of mean $u$ is at most $\ln2-u^2/2$. Summing the conditional entropies and using $\mathbb E u_j^2=1-v_j$ proves (7).

Combining (4) and (7) proves (2). Under (3), concavity gives

~~~math
        a(F)>\frac{1-e^{-(\kappa-0.1)/B}}{2}
               \ge\frac{1-e^{-(\kappa-0.1)}}{2B}>\frac{0.054}B.
~~~

For example take $p=1031$, $x=652$ of order $1030$ and the class of words giving $187$. Of the $2048$ words, six give this sum. Their difference gcd is $T^3-T^2-T-1$, with Smith factors $1,2,22$. Thus $|C|=44$, $N(2)=11$ and $N(22)=1$. The calculation illustrates why we allow taking the gcd on just the chosen class. At this input the gcd taken over all classes is one.

## When the gcd gives no factor

Fix $\eta>0$. For every sufficiently large $n$, outside at most $2^{\eta n}$ primes of bit length $n$, the case $r=0$ implies $a(F)\ge c_\eta>0$ simultaneously for every eligible $x$ and class $F$. Indeed apply [simultaneous recovery (1)–(2)](../2026-12-18/simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md) with width $n$, digit bound one and a fixed threshold $g<\ln2$ so small that $C_0\sqrt{g\ln(1/g)}<\eta\ln 2$ for the absolute constant $C_0$ there. For $a(F)\le g$ the largest class also meets this threshold. Every difference is divisible by the same minimal polynomial of a nontorsion algebraic unit, and $|F|>1$. This forces $r>0$.

At every sufficiently large prime, $r=0$ implies

~~~math
                    a(F)\gg(\ln\ln n/\ln n)^{3/4}.                   \tag{8}
~~~

Indeed write $s$ for the log number of sums per bit. By the [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $s\le96a(F)$. Suppose $s\le c(\ln\ln n/\ln n)^{3/4}$ with $c$ sufficiently small. The [all-prime degree estimate (1)](../2026-12-24/a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#the-slope-of-the-digit-counts) gives a nontorsion unit $\alpha$ reducing to $x$, with $\ln M(\alpha)\le s$ and degree $d\ll ns^{4/3}/\ln(1/s)$. Thus $d\ln n+ns<\ln p$. Every binary difference vanishing modulo $p$ vanishes at $\alpha$ since otherwise its absolute norm would be at least $p$ and at most $n^d e^{ns}$. This forces $r>0$ whenever $|F|>1$. A singleton satisfies (8) directly.

Both results hold as well for the gcd over all classes with $F$ a largest class.

## A positive rate at every prime after splitting classes

Fix $B\ge1$, put $j=20+\lceil\log_2 B\rceil$ and $t=j\ln2$. Generate the integer lattice $L$ by the differences from the chosen $F$ in coefficient coordinates. Among the sublattices $M\subseteq L$ minimize

~~~math
            (n-\mathrm{rank}\,M)t+\ln\det M
~~~

with greatest rank in a tie. The determinant is Euclidean covolume in the span. This is a finite choice since the comparison with the zero lattice bounds the integer squared norms of the exterior products of bases. At a fixed span a minimizer is saturated in $L$. Equivalently minimize the integers $`4^{j(n-\mathrm{rank}\,M)}(\det M)^2`$.

Split $F$ according to the cosets of $M$, so two words stay together exactly when their difference belongs to $M$. Calculate $Q,r,C$ from any largest part $F'$.

**Theorem.** At every sufficiently large prime, if $r=0$ or (3) holds on $F'$, then $a(F)\ge c_1/B$ with an absolute $c_1>0$. In the case (3) alone one can take $0.053$ for $c_1$.

To bound the splitting, project $L$ perpendicularly off the span of $M$, obtaining a lattice $\Gamma$. Its kernel in $L$ is $M$ by saturation. Every positive rank-$`h`$ sublattice of $\Gamma$ has covolume greater than $e^{ht}$ by lifting it and adjoining $M$ in the minimum. Subtract one fixed member of $F$. The projected differences have length at most $\sqrt n$ and distinguish its new classes.

The scaled lattice $e^{-t}\Gamma$ has every subdeterminant at least one. Apply the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with variance $1/(8\pi\mathrm e t)$. The log count of scaled vectors of length at most $\sqrt n e^{-t}$ is at most

~~~math
         4\pi\mathrm e\,nt e^{-2t}-n\ln(1-e^{-2t})\le40nt e^{-2t}.
~~~

Consequently $a(F')\le a(F)+\epsilon$ with $\epsilon=40t e^{-2t}\le 10^{-6}/B$. This and (2) prove the claim in case (3).

Now suppose $a(F)<c_1/B$. In the [exact lattice profile theorem (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) the original parameter $b$ satisfies $b\le48a(F)$ by the largest atom bound. Thus $t\le\ln(1/b)/(256b)$ for sufficiently small absolute $c_1$, uniformly in $B\ge1$. By [nesting of the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M$ lies in the greatest-rank minimizer for the full congruence kernel at $t$. The profile theorem places that minimizer in the kernel of evaluation at a nontorsion algebraic unit. Therefore all the retained differences vanish at this unit. Since $a(F')<\ln2$ there is a nonzero retained difference. It follows that $r>0$, completing the proof.

## What remains

If uniform exponential growth fails, take largest classes with $a(F)\to0$. For each fixed $B$ their largest parts above must eventually have $r>0$ and $|kC|>\exp(r/10)$ simultaneously for all $1\le k\le Br$. The same conclusion holds for the corrected image sizes after (6). An upper bound on one such image for a universal $B$ along every candidate sequence would finish the argument. The spectral estimate alone supplies the opposite inequality under slow growth.
