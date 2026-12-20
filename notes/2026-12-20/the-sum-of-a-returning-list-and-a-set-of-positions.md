# The sum of a returning list and a set of positions

## A covering problem on the cycle of positions

Take an $m$-bit prime $p$ and $x$ of order at least $m$ modulo $p$. Choose uniformly from the pairs of ordered lists $L,R$ of $j$ positions from $[0,m)$, allowing repetitions, that satisfy

~~~math
                    \sum_{s=1}^j x^{L_s}=\sum_{s=1}^j x^{R_s}\pmod p .
~~~

Call this law $\mathbb P_j$ and write $\mathbb E_j$ for its expectation. Discard repetitions on the left to get the set $I(L)$. For a deterministic set $B\subseteq\mathbb Z/m\mathbb Z$ put

~~~math
             \Psi_j(B)=\frac1m\,\mathbb E_j|I(L)+B|.
~~~

The sumset uses the cycle of **positions**, with no condition relating the order of $x$ to addition on that cycle.

**Theorem.** Uniform exponential growth of the ordinary binary subset sums is equivalent to the following assertion.

> There is an absolute $c>0$ such that at every sufficiently large eligible input, for every $1\le j\le m/2$ and every $B$ of size $\lceil m/j\rceil$, we have $\Psi_j(B)\ge c$.

Here growth means that for some absolute $\kappa>0$ there are at least $e^{\kappa m}$ distinct residues $\sum_{i<m}e_i x^i$ with $`e_i\in\{0,1\}`$ at all sufficiently large eligible inputs. The equivalence still holds if only sets $B\subseteq[0,\lfloor m^{2/3}\rfloor]$ are tested. Also, using ordinary addition of representatives in $[0,m)$ changes the size by a factor between one and two, so works equally well.

We prove the following unconditional lower bound. Write

~~~math
        g=\max\left\{\frac m{\mathop{\mathrm{ord}}_p x},
                     \left(\frac{\ln\ln m}{\ln m}\right)^3\right\},
             \qquad T=\ln(e/g),\qquad \rho=j/m .
~~~

For all the inputs and sets of the assertion,

~~~math
       \boxed{\displaystyle
            \Psi_j(B)\gg \max\left\{\rho^{1/3},
                                  \sqrt{g/T}\right\}.}     \tag{1}
~~~

In fact the lower bound is absolute throughout $\rho\le g^2/T^{2/3}$. Below we also compute the limiting minimum over $B$ on sequences coming from units with log measure tending to zero. This part gives the converse in the theorem.

## Two ways to hit a random translate

Let $M_j$ denote the probability of equality before conditioning, with independent uniform slots, and put $M_0=1$, $v_j=M_j/M_{j-1}$ and $v=v_j$. We will prove

~~~math
                 \boxed{\displaystyle
               \Psi_j(B)\gg\max\{\sqrt v,\rho/v\}.}                    \tag{2}
~~~

For a uniform frequency $\xi$ put $z_i=\exp(2\pi\mathrm i\xi x^i/p)$ and $V=m^{-1}\sum_{i<m}z_i$. By orthogonality $M_j=\mathbb E_\xi|V|^{2j}$, so the moments are log convex. Counting all permutations of lists with $j$ distinct entries gives

~~~math
        1\ge v\ge M_j^{1/j}\ge j/(2em) \qquad(1\le j\le m/2).
~~~

The case $j=1$ of (2) follows at once. For $j\ge2$ take $Y$ uniform on the position cycle, independent of the lists, and count the left slots in $Y-B$ with multiplicity, calling their number $N$. With $b=|B|$, the mean is $jb/m\in[1,3/2]$ and the probability of a hit is $\Psi_j(B)$.

For an offset $0\le h<m$ let $W_h=m^{-1}\sum_{i<m}z_i z_{(i+h)\bmod m}$. Then

~~~math
       m\,\mathbb P_j(L_2-L_1=h\bmod m)
           =\frac{\mathbb E_\xi W_h V^{j-2}\bar V^j}{M_j}.             \tag{3}
~~~

Split $W_h$ where the index wraps. On the two pieces the frequency is multiplied by $1+x^h$ and $1+x^{h-m}$. If neither multiplier on a nonempty piece vanishes then $`\|W_h\|_{2j}\le2M_j^{1/(2j)}`$. Indeed each nonzero multiplier preserves the uniform law and deleting terms in the unnormalized sum decreases the count of returns. Hölder gives

~~~math
       \mathbb E_\xi |W_h|^2|V|^{2j-2}\le4 M_j.
~~~

By Cauchy–Schwarz with $|V|^{j-1}$ the right hand side of (3) is then at most $2/\sqrt v$. There are at most two exceptional offsets by the order assumption. For these use $|W_h|\le1$ to bound (3) by $1/v$.

Each ordered pair of points in $B$ contributes one offset, with at most $b$ pairs per offset. Averaging over $Y$ therefore gives

~~~math
           \mathbb E N^2
               \le \mathbb E N+\frac{j(j-1)}{m^2}
                        \left(\frac{2b^2}{\sqrt v}+\frac{2b}{v}\right)
               \ll v^{-1/2}.
~~~

Here $\rho/v$ is bounded. The second moment bound proves the first term in (2).

For the second term we may take $j\le m/4$, since otherwise the first term already gives an absolute bound. Count matched pairs of slots, one on each side, whose common index is in $Y-B$ and appears exactly once on each side. Denote their number by $Z$. Given a prescribed match, deleting it leaves the returning law at length $j-1$, and the removed index is independent uniform. Its chance to avoid all remaining slots is at least $1-2(j-1)/m$. Hence

~~~math
          \mathbb E Z\asymp \frac{j^2 b}{m^2 v}\asymp \frac\rho v .
~~~

Two such pairs necessarily use disjoint slots. Delete both pairs and drop the uniqueness requirements to get

~~~math
       \mathbb E Z(Z-1)\le j^4\left(\frac b{m^2}\right)^2
                \frac{M_{j-2}}{M_j}
              \ll\frac{\rho^2}{v_{j-1}v}\ll\frac\rho v .
~~~

Thus $\Psi_j(B)\ge\Pr(Z>0)\gg\rho/v$, proving (2). Balancing its two terms gives $\Psi_j(B)\gg\rho^{1/3}$.

## Bounds uniform in the prime

Set $`q=\min\{i\ge1:(2i)^{2i}M_i\ge(2i)!\}`$. Since $M_i\ge1/p$, Stirling gives $q\le m/2$ for all sufficiently large inputs. Write $Q=q/m$. We show

~~~math
              \boxed{\displaystyle
                 \Psi_j(B)\gg\sqrt{\frac Q{\ln(e/Q)}} .}              \tag{4}
~~~

Let $Cz$ denote the vector of averages of the phases over $y-B$ for $0\le y<m$, and write $\nu$ for the probability law of density $|V|^{2j-2}/M_{j-1}$ relative to the uniform frequency law. Suppose $j\ge2$. Fourier inversion for the first two slots in $y-B$, followed by the triangle inequality, gives

~~~math
         \mathbb E N(N-1)\le
             \frac{j(j-1)b^2}{m^2v}\,
                        \mathbb E_\nu\frac{\|Cz\|_2^2}{m}.
~~~

Indeed the two slots replace $V^2$ by $(b/m)^2(Cz)_y^2$ in the return integral. We estimate this average of squared norms using the [weighted bound (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset), which gives

~~~math
       \ln\mathbb E_\xi e^{\Re\langle u,z\rangle}
                  \le K^2\|u\|_2^2/2,\qquad K^2\ll1/Q .
~~~

Let $G$ have independent standard real normal coordinates in both real and imaginary parts. Average the estimate in exponential form with $`u=C^*G/(\sqrt2 K)`$. If $\sigma_i$ are the singular values of $C$, Gaussian integration yields

~~~math
   \ln\mathbb E_\xi\exp\left(\frac{\|Cz\|_2^2}{4K^2}\right)
           \le -\sum_i\ln(1-\sigma_i^2/2)
           \le \sum_i\sigma_i^2=m/b .
~~~

Indeed $C$ is an average of permutations and each row has squared norm $1/b$. Put $\alpha=v/\rho\ge1/(2e)$. The relative entropy of $\nu$ against uniform satisfies

~~~math
       D=(j-1)\mathbb E_\nu\ln|V|^2-\ln M_{j-1}
          \le(j-1)\ln v-\ln M_{j-1}
          \le(j-1)\ln(4e\alpha)
~~~

by Jensen and the permutation bound. The entropy inequality now gives $`\mathbb E_\nu\|Cz\|_2^2\le4K^2(D+m/b)`$. Thus the second moment estimate and (2) imply

~~~math
       \Psi_j(B)\gg\max\left\{\frac1\alpha,
                \min\left(1,\frac{Q\alpha}{\ln(4e^2\alpha)}\right)\right\}.
~~~

Split at $\alpha=\sqrt{\ln(e/Q)/Q}$. Above that point the second expression is nondecreasing, and below it use the first expression. This proves (4), which is immediate also for $j=1$.

Under uniform growth $q\gg m$ by the [dissociation comparison (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset). Indeed take the lexicographically first binary representative for each residue. A shattered set of coordinates is dissociated, since replacing a larger word on those coordinates by a smaller word of the same sum would contradict minimality. The shattering bound gives a set of linear size for an exponentially large family. This proves necessity of the covering condition.

Unconditionally $Q\gg g$ by the same comparison and the [local dissociation estimate (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). This proves (1) together with (2).

Finally set $\delta=g/T^{1/3}$. By the [Gaussian tail bound (1)](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#a-tail-bound-with-two-ranges) using the same local estimate,

~~~math
         \Pr(|V|\ge u)\le4\exp(-c m\min(u^2,\delta u))
                                  \qquad(0\lt u\le1).
~~~

Apply the real estimate to the two coordinate directions at $u/\sqrt2$. For $u\ge\delta$ use $\ln(e/u)\ll T$, and for $u\le\delta$ use that $u\ln^{1/3}(e/u)$ is increasing and is $O(g)$ at $\delta$. Integrating the two tails gives $M_l^{1/(2l)}\ll\sqrt{l/m}+l/(m\delta)$. For $\rho\le\delta^2$ use $v\le(M_{2j}/M_j)^{1/j}\ll\rho$ by the lower bound on $M_j$. This proves the absolute bound in that range by (2).

## The minimum over all sets of shifts

For this part allow any width $m$. Suppose $x$ is a root modulo $p$ of the minimal polynomial of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$, and assume

~~~math
       H\to0,\qquad M=mH\to\infty,\qquad
             d\ln(3m)=o(M),\qquad (M-\ln p)_+=o(M).
~~~

Let $j/q\to\theta$ for fixed $0<\theta<1$, and let $b$ be any integers with $bj/m\to a$ for fixed $0<a<\infty$. We have $2q\sim M$ by the [return formula (10)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing).

**Theorem.** In this regime

~~~math
    \boxed{\displaystyle
              \min_{|B|=b} \Psi_j(B)
                      \longrightarrow \theta(1-e^{-a/\theta}).}        \tag{5}
~~~

The same limit holds with $B\subseteq[0,w]$ for any $d/H=o(w)$ and $w=o(m)$. When the only contracting conjugate is real one can take $B$ to be the first $b$ consecutive positions.

### From conditional entropy to the size of the sumset

By the [localization and entropy theorem (2)–(3)](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#localization-and-the-common-sum) there is a random set $A$ selected from a deterministic family $\mathcal A$ of $\exp(o(j))$ sets of size $(\theta+o(1))m$. On average only $o(j)$ slots of the two lists together lie outside $A$, and the entropy of $L$ in nats is $j\ln(\theta m)+o(j)$.

Write $u_A$ for uniform measure on $A$ and put $Q_A=(1-\eta)u_A+\eta u_{[0,m)}$, where $\eta\downarrow0$ so slowly that the expected number of misses times $\ln(1/\eta)$ is $o(j)$. Compare the actual joint law of $(A,L)$ to the law keeping the marginal of $A$ and drawing the $j$ slots independently from $Q_A$ given $A$. The relative entropy is $o(j)$, since the conditional entropy of $L$ given $A$ is at least its entropy minus $\ln|\mathcal A|$, and its cross entropy against the product law is at most $j\ln(\theta m)+o(j)$.

Changing one slot changes the covered proportion by at most $b/m=O(1/j)$. Thus under the independent law given $A$, deviations by any fixed $\epsilon>0$ from its conditional mean have probability at most $2\exp(-2\epsilon^2m^2/(jb^2))$ by bounded differences. By binary relative entropy the probability under the actual law is $o(1)$. All these bounds are independent of the choice of $B$.

For an independent uniform position $Y$ write $U=|A\cap(Y-B)|/b$. The conditional probability of missing $Y-B$ given $A,Y$ under independent sampling is

~~~math
             (1-Q_A(Y-B))^j=e^{-aU/\theta}+o(1)
~~~

uniformly since $jQ_A(Y-B)=aU/\theta+o(1)$. Averaging over $Y,A$ now yields

~~~math
                \Psi_j(B)=\mathbb E(1-e^{-aU/\theta})+o(1)            \tag{6}
~~~

with a uniform error for all deterministic $B$ of size $b$. The concave function on the right lies above its chord on $[0,1]$. Since $\mathbb E U=\theta+o(1)$, this proves the lower bound in (5).

### Finding shifts before seeing either list

We show that the random set $A$ is nearly invariant on average under many deterministic translations. Define for each fixed member of the family

~~~math
            F_A(t)=\ln\mathbb E_\xi
                    \exp\left(tH\sum_{i\in A}\Re z_i\right).
~~~

We have $F_A(1)\le o(M)$ uniformly by the [critical exponential estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count). We claim that, for a subfamily selected with probability $1-o(1)$, for every fixed $t>1$,

~~~math
                     F_A(t)\ge\theta M\ln t-o(M) .                    \tag{7}
~~~

Choose $\epsilon\downarrow0$ sufficiently slowly that the probability of more than $\epsilon j$ misses on the two lists tends to zero. Keep only sets whose probability of selection together with at most $\epsilon j$ misses is at least $\exp(-\sqrt{M(1+\ln|\mathcal A|)})$. The discarded probability tends to zero by the family size.

Add $\epsilon H\sum_{i\notin A}\Re z_i$ inside the exponential. The logarithm changes by at most $\epsilon M$. On expanding into positive and negative phases, every term after averaging is nonnegative. Keep the terms with $j$ slots of each sign and at most $\epsilon j$ misses that return. For each retained $A$, these contribute at least

~~~math
        \frac{(M/2)^{2j}}{(j!)^2} M_j\,
             e^{-o(M)} t^{2j-\epsilon j}\epsilon^{\epsilon j}.
~~~

Indeed there are at least $m^{2j}M_j e^{-o(M)}$ such ordered pairs, by selection. The factor preceding $e^{-o(M)}$ has logarithm $o(M)$ by the [conditioning probability (4)](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#adding-independent-noise-to-the-returning-pair). This proves (7).

For each fixed $\lambda>1$, convexity of $F_A$ gives, for $1<t<\lambda$,

~~~math
        F_A(\lambda)\ge
        \frac{\lambda-1}{t-1}F_A(t)-\frac{\lambda-t}{t-1}F_A(1).
~~~

First take the lower limit after division by $M$, then let $t\downarrow1$. This gives $F_A(\lambda)\ge(\lambda-1)H|A|-o(M)$ uniformly over the retained family. Apply the [missing translate estimate (4)–(5)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#an-explicit-cost-for-missing-translates) at stride one, with all rotations equal to one. In the notation there,

~~~math
       F_A(\lambda)\le(\lambda-1)H|A|
           -\frac14\sum_{l\ge1}b_l^2|A\triangle(A+l)|
                          +\epsilon_1(\lambda)M+o(M).
~~~

These shifts are on the integers. Letting $\lambda\to\infty$ after the limit in the input gives a weighted sum $o(M)$. This holds in expectation too, since the sum is always at most $2m(1-e^{-2H})$.

The weights $\nu(l)=b_l^2/(1-e^{-2H})$, $l\ge0$, form a probability distribution of maximum mass at most $1-e^{-2H}$ and first moment at most $d/(1-e^{-2H})$. Thus by Markov's inequality there is a deterministic set $D$ of positive integers of mass $1-o(1)$ with

~~~math
       \max D=o(w),\qquad |D|\ge(1-o(1))/(2H),\qquad
              \sup_{l\in D}\mathbb E |A\triangle(A+l)|=o(m).
~~~

For any fixed positive integer $k$, the sum of $k$ copies of $D$ has at least $k(|D|-1)+1$ elements by the integer sumset inequality. All its elements retain the discrepancy estimate by the triangle inequality. Since $b\sim2a/(\theta H)$ we can fix $k$ large enough and take any $b$ such elements as $B$. Reduction modulo $m$ can only decrease the discrepancy. When the only contracting conjugate is real, $\nu(l)=(1-e^{-2H})e^{-2Hl}$. Every $h\in[0,b)$ is a difference of two lags with vanishing normalized expected discrepancy, since only $o(1/H)$ lags in $[1,3b]$ need be discarded. This gives the consecutive choice in this case.

For either choice of $B$,

~~~math
      \mathbb E |U-{\bf1}_A(Y)|
            \le\frac1{bm}\sum_{h\in B}\mathbb E |A\triangle(A+h)|=o(1).
~~~

Consequently the chord bound in (6) is attained in the limit, proving (5). In fact the covered proportion itself then converges in probability to the limit in (5), by the same bounded differences argument and the uniform size estimate for $A$.

This also identifies all asymptotic minimizers. The second derivative of $1-e^{-au/\theta}$ is negative with magnitude between two positive constants depending only on $a,\theta$ on $[0,1]$. Hence the excess over the chord is comparable to $u(1-u)$. By (6), a sequence of sets $B$ attains the limiting minimum if and only if, with shifts on the position cycle,

~~~math
      2\mathbb E[U(1-U)]=
           \frac1{mb^2}\sum_{h,k\in B}\mathbb E |A\triangle(A+h-k)|
              \longrightarrow0 .
~~~

Indeed the right side averages the probability that two independent uniform elements of $B$ give different membership answers after subtraction from $Y$.

## Testing only a sparse set of lengths

Let $w(m)$ be **any** function tending to infinity, however slowly. It suffices to test the original covering assertion only at

~~~math
         b=2^s,\qquad j=\lceil m/b\rceil,\qquad
         4\le b\le\min(w(m),m^{1/3}),\qquad
         B\subseteq[0,w(m)]\cap[0,m),\quad |B|=b .                    \tag{8}
~~~

Indeed $\lceil m/j\rceil=b$ here for large $m$. To prove sufficiency suppose growth fails. By the [unit and prime realization](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) we then have nontorsion units of log measures $H\to0$, and for each one we may choose an arbitrarily large prime $p$ at which its minimal polynomial has a root $x$ of order at least the bit length $m$.

Fix any $0<\tau<1$. For each unit choose the smallest power of two $b\ge 2/(\tau H)$. Choose the primes so large in succession that $d\ln(3m)=o(mH)$ and $d/H=o(\min(w(m),m^{1/3}))$. The hypotheses of (5) hold, including $mH=o(\ln p)$. Pass to a subsequence on which $2/(bH)$ converges to some $\theta\in[\tau/2,\tau]$. Then $j/q\to\theta$ and $bj/m\to1$. Formula (5), with the smaller cutoff $\min(w(m),m^{1/3})$, gives a limiting minimum at most $\tau$. As $\tau$ was arbitrary, this contradicts any absolute positive bound in (8). This proves the converse.

In particular one may **fix the set of shifts first**. Equivalently, there must be a single $c>0$ such that for every fixed finite set $B$ of nonnegative integers with $|B|=b$ a power of two at least four,

~~~math
       \liminf_{m\to\infty}\ \inf_{p,x}\Psi_{\lceil m/b\rceil}(B)\ge c, \tag{9}
~~~

where the infimum uses eligible $m$-bit inputs. The threshold for $m$ can depend arbitrarily on $B$. Indeed for each fixed integer $k$ only finitely many such $B$ lie in $[0,k]$. Under (9) take strictly increasing thresholds $m_k\ge k^3$ so that for $m\ge m_k$ the bound $c/2$ holds for all of them. Then (8) holds with $w(m)$ the largest $k$ with $m_k\le m$. The other direction follows from the original covering bound for each fixed $B$.

Thus a uniform positive bound in (8) would settle the problem. The estimates (1) and (4) still allow the covered fraction to tend to zero when the return length is sparse and the order is large.

## The generating function for successive misses

For $1\le j\le m/2$ and $b=\lceil m/j\rceil$ let $P=|I(L)+B|/m$ for the sampled pair. Keep the pair fixed and draw independent uniform translates of $-B$ until the first one meeting $I(L)$. The probability of missing on all of the first $k$ trials, averaged over the list, is $c_k=\mathbb E_j(1-P)^k$. Define

~~~math
      F(z)=\sum_{k\ge0}c_k z^k
           =\mathbb E_j\frac{1}{1-z+zP},
       \qquad 0\le z\le1,\qquad \sigma=\frac Q{\ln(e/Q)} .
~~~

Since $P\ge b/m\ge1/j$, the series converges even at one. We have, with absolute constants,

~~~math
       \boxed{\begin{aligned}
           c_k&\le e^{-c\sigma k} &&(0\le k\le j),
           \\ F(z)&\ll\frac1{1-z+\sigma} &&(0\le z\le1).
       \end{aligned}}                                                  \tag{10}
~~~

In particular the mean waiting time $F(1)$ is bounded uniformly under uniform growth. Conversely, $F(1)\ge1/\Psi_j(B)$ by Jensen, so a uniform bound on these waiting times implies growth. This is stronger at the level of the individual list distribution than just bounding the average covered fraction.

### Avoiding a prescribed set

We first show for every set $E$ of positions,

~~~math
       \mathbb P_j(I(L)\cap E=\varnothing)
                      \le\exp(-c\sigma j|E|/m).                        \tag{11}
~~~

For a set $S$ write $A_l(S)$ for the number of returning pairs of length $l$ using only $S$. For $|S|\ge m/2$,

~~~math
                \frac{A_j(S)}{A_{j-1}(S)}\ll m j/\sigma .
~~~

For $j>m/4$ use the trivial ratio bound $m^2$ by Fourier inversion. For $j\le m/4$, set $D_l=A_l(S)/m^{2l}$. These are log convex by Fourier inversion, $D_j\ge(j/(4em))^j$ by permutations, and $D_l\le M_l\le(C l/q)^l$ by the [full interval tail (2)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#a-stronger-lower-bound-for-the-cost-of-disjointness). With $l=j+\lceil j\ln(e/Q)\rceil$, we obtain

~~~math
        D_j/D_{j-1}\le(D_l/D_j)^{1/(l-j)}
                 \le \frac{Cl}{q}\left(\frac{4eC lm}{qj}\right)^{j/(l-j)}
                 \ll j/(m\sigma).
~~~

Inserting a new site $i$ exactly once on each side gives $`A_j(S\cup\{i\})\ge A_j(S)+j^2 A_{j-1}(S)`$. Thus each deletion that leaves at least half the sites reduces the count by a factor at most $\exp(-c\sigma j/m)$. Delete up to $\lfloor m/2\rfloor$ sites of $E$. Finally, by Cauchy–Schwarz on the counts of individual sums, the probability of avoidance on just the left is at most the square root of the probability of avoidance on both sides. This proves (11).

### Averaging the union of translates

For $k\le j$ let $U_k$ be the cardinality of the union of the first $k$ translates. We have

~~~math
       \mathbb E U_k=m(1-(1-b/m)^k)\ge c_0 k b
~~~

for an absolute $c_0>0$ since $kb/m\le3/2$. Changing one translate changes the size by at most $b$. Hence $\mathbb E e^{-tU_k}\le\exp(-t c_0 k b+t^2 k b^2/8)$ by the bounded differences exponential estimate, obtained by revealing the translates one at a time and using Hoeffding's lemma on the successive increments. Use (11) conditional on the translates, with $t=c\sigma j/m$ and $c$ decreased so $tb\le 4c_0$. This proves the first inequality of (10).

For $k>j$ use $c_k\le c_j(1-1/j)^{k-j}$. The tail at one is at most $j e^{-c\sigma j}\ll1/\sigma$. Summing and also using $F(z)\le1/(1-z)$ for $z<1$ proves (10). In particular $\mathbb P_j(P<c_1\sigma)\le e^{-c_1\sigma j}$ for a sufficiently small absolute $c_1$, by applying the coefficient bound at $k=j$.

### What the Abel limit detects

Under failure of growth take the sets attaining (5) with $a=1$ and $b=\lceil m/j\rceil$ on the full bit length examples. For fixed $0<\theta<1$ we have $P\to p_\theta=\theta(1-e^{-1/\theta})$ in probability. Thus for each fixed $0<z<1$,

~~~math
            F(z)\longrightarrow\frac1{1-z+z p_\theta}.
~~~

This uses bounded convergence away from $z=1$. No interchange of the input limit and the series at one is needed. Sending $\theta$ to zero shows that for **each** such $z$ the upper limit of the maximum of $F(z)$ is exactly $1/(1-z)$. Consequently

~~~math
     \lim_{z\uparrow1}(1-z)\limsup_{m\to\infty}\max_{p,x,j,B} F(z)
          =\begin{cases}
                  0& \text{under uniform exponential growth},
                  \\ 1& \text{if it fails}.
            \end{cases}                                                \tag{12}
~~~

The same result holds with the maximum restricted by (8), using its dyadic selection with $\tau$ arbitrarily small. The order of limits in (12) is essential, since at any fixed width the normalized limit is always zero.

This exhibits the remaining gap in terms of a positive series whose coefficients are finite counts. The absolute bound at one, or any strict saving from one in (12), is still to be proved.

### A finite Tauberian comparison at a moving index

There is also a converse that works with a different input at every index. For any integer $k\ge2$ write

~~~math
          z_k=1-1/k,\qquad A_k=F(z_k)/k,\qquad
                     \Delta_k=1-A_k .
~~~

At every input we have

~~~math
      \boxed{\displaystyle
                \Delta_k\le1-c_k\le 3\Delta_k,\qquad
                \Delta_k\gg\max\{\sqrt\sigma,\min(1,k\sigma)\}.}      \tag{13}
~~~

Indeed $A_k=\mathbb E_j[1/(1+(k-1)P)]$. For $0\le u\le1$,

~~~math
       \frac{(k-1)u}{1+(k-1)u}\le 1-(1-u)^k
           \le\min(1,ku)\le3\frac{(k-1)u}{1+(k-1)u}.
~~~

The first inequality follows from $(1-u)^{-k}\ge1+ku$ for $u<1$. Averaging gives the first comparison in (13). The leftmost expression is at least $u/2$, so (4) gives the square root bound. Also $x/(x+k-1)$ is concave on the positive axis. Apply Jensen to $x=1/P$ to get

~~~math
       A_k\le\frac{F(1)}{F(1)+k-1}
                       \le\frac1{1+c(k-1)\sigma}
~~~

by (10), which proves (13). In particular if $A_k\to1$ along any moving indices, then $kP\to0$ in probability and $k\sigma\to0$. Conversely $kP\to0$ in probability suffices for $A_k\to1$. Thus near saturation at a real argument forces near saturation of the coefficient at the corresponding integer. Proving an absolute lower bound on $\Delta_k$ at some fixed $k\ge2$ would suffice by (12).
