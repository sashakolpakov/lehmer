# How much of one coordinate can zero relations capture?

The [signed linear test](a-signed-linear-test-for-matching-from-zero-relations.md#one-site-and-zero-relations) asked for combinations of relations approximating a coordinate with small error. Here we show that it suffices to capture a fraction **tending to zero** of that coordinate, at a larger sampling rate. The key is that the [entropy estimate for sparse digits](detecting-one-sparse-digit-by-a-low-rank-projection.md) applies at every width. We turn a statement averaged over all sites with earlier digits disclosed into a bound at **every individual site given only the sum**.

## A finite inequality

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$, and $`s=n^{-1}\log_2|\Sigma|`$ for the binary sums of the first $n$ powers. Fix

~~~math
       \kappa=1/48,\qquad
       t=\min(1,Cs^{2-1/49})
~~~

with a positive absolute constant $C$. Let $\mathcal L$ be the real span of the polynomials

~~~math
      \prod_{i=0}^{n-1}(1+z_i)^{A_i}-\prod_{i=0}^{n-1}(1+z_i)^{B_i},
      \qquad \sum_i A_i x^i=\sum_i B_i x^i,\qquad
      |A|,|B|\le 24\lceil nt\rceil .
~~~

The vectors are nonnegative integral and $`|A|=\sum_i A_i`$. For a nonzero polynomial $P$ put

~~~math
   R_i(P,t)=\frac{|[z_i]P|^2}
           {\displaystyle\sum_D D!\, t^{1-|D|}|[z^D]P|^2},
                \qquad D!=\prod_j D_j!.
~~~

**Open sufficient bound.** For some absolute $C,c>0$ and at every sufficiently large input, find one index $i$ and one nonzero $P\in\mathcal L$ such that

~~~math
                 \boxed{\displaystyle R_i(P,t)\ge c\,s^{1/50}.}     \tag{1}
~~~

We prove this is equivalent to uniform exponential growth. It suffices to test orders above $p^{1/3}$. The exponent $1/50$ may be replaced by any fixed positive number less than $1/48$.

## Two independent Poisson layers

Let the weights be arbitrary elements $`a_i`$ of an abelian group. On $w$ sites take independent Poisson counts $`N_i`$ of mean $t$, and set $`Y=\sum_i a_i N_i`$. Write

~~~math
       G_w(t)=\mathsf H(N\mid Y),\qquad
       V_i(t)=\mathbb E\mathop{\mathrm{Var}}(N_i\mid Y).
~~~

In nats, uniformly for $`0<t\le 1`$,

~~~math
          \boxed{\displaystyle
               \sum_{i=1}^w V_i(t)\le 2G_w(2t)+O(wt^2).}            \tag{2}
~~~

For clarity number these sites from one. Add an independent copy $X$ of $N$ and put $M=N+X$, $`Y'=Y+\sum_i a_i X_i`$. Then

~~~math
 \begin{aligned}
      G_w(2t)-G_w(t)
         &=\sum_i \mathsf I(X_i;M_i)-\mathsf I(X;Y'),
      \\ \mathsf I(X;Y')
         &\le\sum_i \mathsf I(X_i;Y+a_i X_i).
 \end{aligned}
~~~

The first identity follows by conditioning on the entire independent copy. For the second expand in increasing order, subtract the disclosed terms, then use data processing for the remaining independent noise. Thus the difference of losses is at least the sum of $`\mathsf I(X_i;M_i\mid Q_i)`$ where $`Q_i=Y+a_iX_i`$, since $`Q_i`$ is $`a_i M_i`$ plus independent noise.

Conditional on $`M_i`$ and $`Q_i`$ the probability that $`X_i=0`$ is $`2^{-M_i}`$. Information about this event alone and the binary divergence bound $D(p\Vert q)\ge2(p-q)^2$ give

~~~math
       \mathsf I(X_i;M_i\mid Q_i)
           \ge 2\mathbb E\mathop{\mathrm{Var}}(2^{-M_i}\mid Q_i).
~~~

For two independent conditional copies of $`M_i`$ taking values zero or one the squared difference in the original counts is exactly four times that of the powers of two. For a pair with maximum at least two the squared count difference is bounded by the sum of the squares of the counts at least two. Thus

~~~math
   V_i(t)\le \mathbb E\mathop{\mathrm{Var}}(M_i\mid Q_i)
          \le 4\mathbb E\mathop{\mathrm{Var}}(2^{-M_i}\mid Q_i)+O(t^2).
~~~

The first comparison discloses $`X_i`$ and the error uses $`\mathbb E[M_i^2\mathbf1_{\{M_i\ge2\}}]\le 2\mathbb E[M_i(M_i-1)]=8t^2`$. Summing proves (2).

## From the mean to every coordinate

Now work at a nontorsion algebraic unit $\alpha$, $H=\ln M(\alpha)\to0$, and take $2t\le H^{2-\kappa}$. Let $Y$ be the sum on any finite interval of powers with independent Poisson counts of mean $t$. For every position $i$ on it we obtain

~~~math
    \boxed{\displaystyle
       \frac{\mathbb E\mathop{\mathrm{Var}}(N_i\mid Y)}{t}
                       \ll H^\kappa\ln^2(1/H).}                     \tag{3}
~~~

Indeed if the original width is $n$, apply (2) to the first $3n$ positions. Each of the middle $n$ positions admits the original interval translated to put $i$ there. Multiplication by a common power preserves the information on that interval. Adding independent noise on the complement can only increase the mean conditional variance. Hence $n$ times the original variance is bounded by the left hand side of (2) on the larger interval. The [sparse digit theorem (1)](detecting-one-sparse-digit-by-a-low-rank-projection.md) bounds $`G_{3n}(2t)`$ by $O(nt H^\kappa\ln^2(1/H))$, proving (3).

For arbitrary weights, in the polynomial norm used in (1) the supremum of $`R_i`$ over a linear subspace is the squared norm of the orthogonal projection of $`z_i`$ onto it. Use zero for the supremum on the zero subspace. Allowing all finite degrees in the relations, the [projection identity (4)](a-signed-linear-test-for-matching-from-zero-relations.md#the-exact-error) gives this supremum as

~~~math
      1-\frac{\mathop{\mathrm{Var}}(\mathbb E[N_i\mid Y])}{t}
          = \frac{\mathbb E\mathop{\mathrm{Var}}(N_i\mid Y)}{t}.
~~~

Thus (3) applies to every finite combination at the unit, including unbalanced relations. The estimate is uniform even if the sites and the number of relations depend on the unit.

## Both implications

Under failure of uniform growth use the [long prime reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with $s\sim H/\ln 2$, $d\ln(20n)=o(nH)$, $d=\deg\alpha$. For any fixed $C$ we have $2t=o(H^{2-\kappa})$ because $`1/49<1/48`$. Every relation in the definition of $\mathcal L$ lifts to the unit. A nonzero difference would have absolute norm at most $`e^{nH}(48n)^d<p`$ for sufficiently large inputs. The polynomials and the norm are unchanged by lifting. Hence along these reductions

~~~math
                 \max_i\sup_{P\in\mathcal L\setminus\{0\}} R_i(P,t)
                        \ll H^\kappa\ln^2(1/H)=o(s^{1/50}).
~~~

This rules out (1).

Conversely suppose $s$ is bounded away from zero. Choose $C$ so $t=1$ throughout. A Poisson digit of mean one has entropy at least one nat, since its largest atom is $1/e$. The field sum has entropy at most $n\ln2$, so

~~~math
           \sum_i\mathsf H(N_i\mid Y)
                    \ge G_n(1)\ge n(1-\ln 2).
~~~

At some index the mean conditional variance is therefore at least an absolute constant. To see this, round the conditional mean to the nearest integer and subtract it from the count to get an integer residual $D$. Then $`\mathbb E|D|\le 4\mathbb E\mathop{\mathrm{Var}}(N_i\mid Y)`$ since $`|D|\le 4|N_i-\mathbb E(N_i\mid Y)|^2`$ whenever the rounded estimate is wrong. For any $b>0$, comparison with probabilities proportional to $`e^{-b|k|}`$ on the integers gives

~~~math
       \mathsf H(N_i\mid Y)\le\mathsf H(D)
          \le b\,\mathbb E|D|+\ln\frac{1+e^{-b}}{1-e^{-b}}.
~~~

Fix $b$ large enough that the last logarithm is below $(1-\ln2)/2$. Now use the [finite degree bound (9)](a-signed-linear-test-for-matching-from-zero-relations.md#why-degree-linear-in-the-sample-size-suffices) with $W=n$. Restriction to the displayed degree loses $O(e^{-n})$ in the supremum. This proves (1) since $s\le1$.

## Returning to a fixed number of draws

There is a direct Tauberian consequence of (2). Use $T=H^{2-\kappa}$ and $L=\ln(1/H)$ at the unit, or at its [long prime reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). Let $N$ be the count vector of $j$ independent uniform draws from the first $n$ positions, $Z$ the sum, and $N'$ an independent copy conditional on $Z$. Put

~~~math
      U_j=\sum_i\mathbb E\mathop{\mathrm{Var}}(N_i\mid Z),
      \qquad R_j^{\rm change}=\frac{\mathbb E\|N-N'\|_1}{2j},
      \qquad D_j=\mathsf I(I_1;N\mid Z)
~~~

where $`I_1`$ is the first sampled position. Then throughout $1\le j\le nT/4$, with $\lambda=4j/(nT)$,

~~~math
 \boxed{\displaystyle
      R_j^{\rm change}\le U_j/j\ll\lambda^{1/4}H^\kappa L^2,
             \qquad D_j\ll\lambda^{1/8}H^\kappa L^3.}               \tag{4}
~~~

To see this, retain the factor $\sqrt{\lambda}$ in the [one-site error (10)](detecting-one-sparse-digit-by-a-low-rank-projection.md#entropy-and-fixed-counts). At digit rate $\lambda T$ this gives

~~~math
              G_n(\lambda T)\ll n\lambda T\cdot
                                     \lambda^{1/4} H^\kappa L^2 .
~~~

Indeed in the binary entropy estimate the extra logarithm is $O(L+\ln(1/\lambda))$ and $\lambda^{1/4}\ln(1/\lambda)$ is bounded. The contribution of larger digits is $O(n(\lambda T)^2\ln(e/(\lambda T)))$, within the same bound.

The sequence $`U_j`$ is nondecreasing. At a larger count, disclosing all extra draws leaves precisely the earlier conditional variances. Take $t=2j/n$ in (2) and disclose the total count $K\sim\mathrm{Pois}(2j)$ in the rate $t$ experiment. We get

~~~math
      \Pr(K\ge j) U_j\le\mathbb E U_K
          \le\sum_i V_i(t)\le 2G_n(\lambda T)+O(nt^2).
~~~

The leading probability is bounded below by a positive constant by the second moment inequality. Integer differences satisfy $`|a|\le a^2`$, proving the first part of (4). Only this fixed-count conclusion needs to pass to a prime, so the norm argument for words with $j$ draws suffices.

For the information bound put $`p_i=\mathbb E[N_i\mid Z]`$. By the first-draw identity,

~~~math
     jD_j=\sum_i\mathbb E(N_i\ln N_i-p_i\ln p_i)
         \le \frac{j(j-1)}n+\sum_i\mathbb E[p_i\ln^+(1/p_i)]
~~~

with zero terms defined by continuity. Use $`N_i\ln N_i\le N_i(N_i-1)`$. If $`1/2\le p_i\le 1`$ the last integrand is at most $`2p_i(1-p_i)\le 2\mathop{\mathrm{Var}}(N_i\mid Z)`$. For $`p_i<1/2`$ the mass $`p_i`$ itself is at most twice that variance. By concavity the total contribution there is at most $`2U_j\ln(en/(2U_j))`$ when $`2U_j\le n`$. Thus the logarithmic cost on inserting the upper bound for $`U_j`$ is $O(L+\ln(1/\lambda))$, proving (4).

Consequently one may weaken the [fixed-count replacement criterion (11)](detecting-one-sparse-digit-by-a-low-rank-projection.md#a-sufficient-inequality-on-the-prime-cycle) to

~~~math
      R_j^{\rm change}\ge c\,s^{1/50},\qquad
      j=\min\{n,\lceil Cn s^{2-1/49}\rceil\} .                        \tag{5}
~~~

Under failure of growth, (4) contradicts (5) along the long reductions. Conversely under uniform growth choose $C$ so $j=n$ and use the bound $`R_n^{\rm change}\ge1/100`$ there for sufficiently large inputs. This test needs only resampling an ordered word uniformly among all ordered words with the same sum. Establishing (5) remains open.

## A positive lower bound for the same experiment

At the longer length $j=\lceil S\ln 2/A\rceil$, where $S=ns$ and $A=\ln(1/s)\to\infty$, we can force a much larger fraction of changes than (5) asks for. This part is purely combinatorial.

Take **any** list of $n$ elements of an abelian group whose binary sums take $2^S$ distinct values. For a uniform ordered word of length $j$ with repetitions allowed and a uniform word resampled with its sum held fixed, put $`r=\|N-N'\|_1/2`$. If $b=\ln(n/j)>2$ then

~~~math
       \boxed{\displaystyle
        \Pr\left(\frac rj\le
            1-\frac{S\ln2}{jb}-\frac8b\right)
                            \le 2e^{-j}.}                           \tag{6}
~~~

The same estimate holds for **any** rule choosing the second word using the sum and independent randomness only, even a rule optimized to keep as many original occurrences as possible.

To prove it put $d=\lfloor 2j/b\rfloor$. The probability that the first word has more than $d$ repeated occurrences beyond the first at each site is at most

~~~math
             \binom j{d+1}(j/n)^{d+1}\le e^{j\ln2-2j}\lt e^{-j},
~~~

since at each designated repetition the conditional probability of drawing an already occupied site is at most $j/n$. With at most $d$ repeats its sum takes at most $2^S\binom{n+d}d$ values, by specifying the binary support sum and the vector of extra copies.

For any proposed second word, the number of possible first count vectors within $q$ changes, $0\le q\le j$, is at most $\binom jq\binom{n+q-1}q$. Keep $j-q$ common occurrences and choose any $q$ new ones, allowing some to be restored. Each first count vector has unconditional probability at most $j!/n^j\le e^{-jb}$. Fixing the independent randomness of the rule first, then summing over all possible good sums, gives

~~~math
       \Pr(r\le q)\le e^{-j}
           +2^S\binom{n+d}d\binom jq\binom{n+q-1}q e^{-jb}.
~~~

For $0\le h\le j$, $\ln\binom{n+h}h\le hb+h\ln(2ej/h)\le hb+2j$, using continuity at zero. Thus the exponent in the second term is at most $S\ln2+(q-j)b+(6+\ln2)j$. This gives (6) by rounding the threshold down, with a negative threshold immediate.

For the powers at a prime, $S/A\to\infty$ along any sequence with $A\to\infty$ by the [all-prime estimate](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). Thus at $j=\lceil S\ln2/A\rceil$ we have $b=A+\ln A-\ln\ln2+o(1)$ and $S\ln2/j\le A$. In particular

~~~math
       \boxed{\displaystyle
             R_j^{\rm change}\ge (1-o(1))\frac{\ln A}{A}.}           \tag{7}
~~~

At $j\sim u S\ln 2/A$ for fixed $u>1$ the lower bound is $1-1/u-o(1)$. The unresolved issue in (5) is the **length**. For fixed $C$, the length in (7) divided by that in (5) grows like $(\ln2/C)e^{48A/49}/A$. At the shorter length $jb=o(S)$, so the entropy of the full count vector is already $o(S)$. The support bound $S\ln2$ in (6) gives no control there.
