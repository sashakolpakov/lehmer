# A two-position chain interpolates coordinate capture

For each possible sum of an ordinary walk there is a reversible chain on the positions. Its step is the law of the second position given the first and the sum. We show exactly how its nonconstant eigenvalues control the transfer of the [coordinate lower bound](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) from the counting threshold down to the much shorter length used in the [signed polynomial test](how-much-of-one-coordinate-can-zero-relations-capture.md#a-finite-inequality).

At length $j$ the critical eigenvalue scale is $1/(j-1)$. A weighted average upper bound of $1/50$ on the **positive parts** after this rescaling would suffice. Failure of uniform growth forces an average at least $49/2304-o(1)$ on the same interval. We also give a finite test with no averaging in the Poisson parameter. On a longer interval we [raise the threshold to a quantity growing linearly in the log of the inverse support rate](#an-unbounded-threshold-on-the-full-list). This also yields a [comparison with half length](#one-word-length-against-every-shorter-one) using only the expected fraction of changed occurrences. The upper estimates needed for growth remain open.

General lists in the prime cycle can lose all their coordinate capture in this interpolation. This can happen even when the ratio of successive weights is a fixed multiplier of order above $`p^{1/3}`$ except at $O(\ln^4 n)$ steps of the $n$-term list.

## The chain for one sum

For now take arbitrary weights $`a_1,\ldots,a_n`$ in an abelian group. Draw $j$ independent uniform indices, let $N$ count their occurrences, $`Z_j`$ be the sum of the weights and $`\mu_j`$ its law. Put

~~~math
     d_j=\frac1j\mathbb E\mathop{\mathrm{tr}}\mathop{\mathrm{Cov}}(N\mid Z_j)
                  \in[0,1].
~~~

The upper bound follows by discarding the conditioning. Fix $`j\ge2`$ and a possible sum $y$. On indices of positive conditional probability use

~~~math
    p_i=\frac{\mu_{j-1}(y-a_i)}{n\mu_j(y)},\qquad
    P_{ik}=\frac{\mu_{j-2}(y-a_i-a_k)}{n\mu_{j-1}(y-a_i)},\qquad
    D=\mathop{\mathrm{diag}}(p).
~~~

Here $p$ is the conditional law of the first draw, and $P$ gives the second given the first. Reversibility follows from symmetry of the pair. Diagonalize $`D^{1/2}P D^{-1/2}`$ on the orthogonal complement of $`\sqrt p`$, discarding **only one** constant eigenvector even when the chain is disconnected. For each orthonormal eigenvector $u$ there, with eigenvalue $`\lambda`$, put

~~~math
        h=(j-1)\lambda,\qquad
        \omega=(1+h)u^\ast D u .
~~~

We have $-1\le h\le j-1$. All sums over the eigenvectors below are basis independent. Write $`\mathbb E_j`$ for expectation over $y$ with law $`\mu_j`$. Then

~~~math
    \boxed{\begin{aligned}
        d_j&=\mathbb E_j\sum_u\omega ,
       \\ d_{j-1}&=\mathbb E_j\sum_u\omega(1-\lambda),
       \\ (j-1)(d_j-d_{j-1})&=\mathbb E_j\sum_u\omega h .
    \end{aligned}}                                                   \tag{1}
~~~

This diagonalizes the [prediction increments](predicting-a-second-draw-at-separated-positions.md#exact-increments). In particular **both values are read from the same chain**. The second value describes the experiment after disclosing the first draw.

To prove this, set $`\Gamma=\mathop{\mathrm{Cov}}(N\mid Z_j=y)`$ and write

~~~math
     K=\frac1j D^{-1/2}\Gamma D^{-1/2}
       = I+(j-1)D^{1/2}P D^{-1/2}
                       -j\sqrt p\,\sqrt p^\ast .
~~~

This follows by counting ordered pairs of distinct slots. The constant direction is null, and on the other directions $K$ has eigenvalues $1+h$, nonnegative by the covariance formula. This gives the first line of (1). Given $N$, the first draw has law $N/j$. Disclosing its value $i$ therefore shifts the conditional mean of $N$ by $`\Gamma e_i/(jp_i)`$. Its mean squared shift at $y$ is $`\mathop{\mathrm{tr}}(D K^2)`$. The residual covariance after disclosure averages over all sums and first draws to the covariance loss at length $j-1$, by independence of the remaining draws. Thus

~~~math
       (j-1)d_{j-1}=j d_j-\mathbb E_j\mathop{\mathrm{tr}}(D K^2)
                   =j d_j-\mathbb E_j\sum_u\omega(1+h),
~~~

as claimed.

There is a generating polynomial interpretation. Define

~~~math
        G_y(v)=\sum_{\substack{|N|=j\\\sum_i a_i N_i=y}}
                          \frac{j!}{N!}\prod_i v_i^{N_i}.
~~~

At the all-ones vector its log Hessian is $\Gamma-jD$, by differentiating once for each of two slots. Hence

~~~math
         (jD)^{-1/2}\nabla^2\ln G_y(\mathbf1)(jD)^{-1/2}=K-I .
~~~

The eigenvalues on the nonconstant directions are exactly $h$. Only curvature at this one point is needed.

The quantity $`d_j`$ is nondecreasing. Here is a proof which also works with any scalar linear functional of the counts in place of the trace. Center the single-draw functional and write $`g_j(Z_j)`$ for the prediction of the sum of the $j$ centered values given $`Z_j`$. Average the $j$ predictions $`g_{j-1}`$ after omitting one slot at a time. Given $`Z_j`$ this average has mean $`(j-1)g_j(Z_j)/j`$ by independence of the omitted slot and the retained block. The variance of the average is at most $(j-1)/j$ times the variance of $`g_{j-1}`$. Indeed decompose in orthogonal components on subsets of slots by expanding each coordinate as averaging plus centering. Each nonconstant component occurs in at most $j-1$ of the $j$ terms, so Cauchy–Schwarz gives the factor. Consequently $`\mathop{\mathrm{Var}}(g_j)/j`$ decreases, whereas the unconditioned variance per slot is constant. This proves the assertion.

## Interpolating by a Poisson average

Put $`J=1+\mathop{\mathrm{Pois}}(q)`$ and define two functions, taking an empty sum at $J=1$ for the second,

~~~math
      F(q)=\mathbb E d_J,\qquad
      B(q)=\mathbb E\left[\mathbb E_J\sum_u\omega h_+\right],
                  \qquad h_+=\max(h,0).
~~~

Then

~~~math
     \boxed{\displaystyle
     0\le qF'(q)=\mathbb E\left[\mathbb E_J\sum_u\omega h\right]
                         \le B(q).}                                 \tag{2}
~~~

Indeed the derivative of the Poisson series multiplied by $q$ gives $`\mathbb E[(J-1)(d_J-d_{J-1})]`$, with zero contribution at one. Termwise differentiation is justified by $`d_j\le1`$. Equation (1) finishes the proof. In particular for $`0<a<b`$ and $`\epsilon>0`$,

~~~math
   \boxed{\displaystyle
     F(a)+\epsilon\ \ge\ (F(b)+\epsilon)
         \exp\left(-\int_a^b \frac{B(q)}{F(q)+\epsilon}
                   \,\frac{dq}{q}\right).}                          \tag{3}
~~~

Using the signed spectral sum in place of its positive part gives equality. This avoids any assumption that growth through a single integer value of $j$ is small.

The offset of one in $J$ is useful. Put independent Poisson digits $`X_i`$ of mean $t=q/n$ on the original sites, and let $Y$ be their sum with the weights $`a_i`$. Then

~~~math
      \frac1{nt}\sum_i
             \mathbb E\mathop{\mathrm{Var}}(X_i\mid Y)
                          \ge F(q).                                  \tag{4}
~~~

Indeed disclose the total $K$ on the left. The numerator becomes $`\mathbb E[K d_K]`$ with zero contribution at zero, which equals $q F(q)$ by shifting the Poisson series. Thus (3) gives an actual lower bound for the mean captured fraction in the [projection formula](how-much-of-one-coordinate-can-zero-relations-capture.md#from-the-mean-to-every-coordinate).

## A necessary spectral average under failure of growth

At an $n$-bit prime $p$ take $`a_i=x^{i-1}`$ with $x$ of order at least $n$. Let $S$ be the log in base two of the number of distinct binary sums of the $`a_i`$. Put

~~~math
 \begin{gathered}
    s=S/n,\qquad A=\ln(1/s),\qquad \kappa=1/48,
    \\ j_0=\lceil ns^{2-1/49}\rceil,\qquad
    j_1=\lceil 4ns/(1+A)\rceil.
 \end{gathered}
~~~

Consider inputs along which $s\to0$. The [all-prime estimate](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $s\gg1/\ln^3 n$. In particular $`j_0`$ grows faster than any fixed power of $\ln n$ and

~~~math
          \ln(j_1/j_0)=(48/49)A-\ln A+O(1).
~~~

If uniform growth fails, there is a sequence with $s\to0$ and order above $`p^{1/3}`$ on which

~~~math
  \boxed{\displaystyle
   \frac1{\ln(j_1/j_0)}
      \int_{j_0}^{j_1}\frac{B(q)}{F(q)+s^\kappa}\frac{dq}q
                         \ \ge\ \frac{49}{2304}-o(1).}              \tag{5}
~~~

Thus an upper bound of $1/50$ here on all sufficiently small $s$ would suffice. One may even restrict the spectrum in $B$ to eigenvalues with $`h>c`$ for any fixed $`0<c<49/2304`$, reducing the right side of (5) by $c$. Indeed all removed positive terms contribute at most $cF(q)$.

For the proof use the [long reductions and variance bound (4)](how-much-of-one-coordinate-can-zero-relations-capture.md#returning-to-a-fixed-number-of-draws). They give $`d_j\ll s^\kappa A^2`$ throughout $`1\le j\le2j_0`$ since $s\sim H/\ln2$ there and $`1/49<\kappa`$. Here $H$ denotes the log Mahler measure of the corresponding unit. Thus $`F(j_0)\ll s^\kappa A^2`$ by the Poisson upper tail. At $`j=\lfloor j_1/2\rfloor`$ the [counting estimate (6)](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) gives

~~~math
                  d_j\ge1-(\ln2)/2-o(1).
~~~

Indeed $`d_j`$ is at least the expected fraction of changes under conditional resampling by the integer inequality $`a^2\ge |a|`$, since the mean squared distance between two conditional draws is twice the trace of their covariance. And $j\ln(n/j)\sim 2S$. Monotonicity and the Poisson lower tail now give $`F(j_1)\ge1-(\ln2)/2-o(1)`$. These Poisson tails are exponentially small in their means by applying Markov's inequality to the exponential moment. Insert both endpoint estimates in (3) with $`\epsilon=s^\kappa`$ to obtain (5), since $`\kappa/(48/49)=49/2304`$.

The lower bound can also be read in the positive direction. If the average on the left is at most $1/50$ then at **that input**

~~~math
      F(j_0)\gg (j_0/j_1)^{1/50}
                     \gg s^{48/2450} A^{1/50}
~~~

for sufficiently small $s$ and large $n$, since $`\kappa>48/2450`$. Only the counting estimate is used at the upper endpoint. At $`t=s^{2-1/49}`$ use $nt$ instead of $`j_0`$ in (4). This changes $F$ by $`O(j_0^{-1/2})`$, negligible here. In fact differentiating the Poisson law gives $`|F'(q)|\le1/\sqrt q`$ by Cauchy–Schwarz against $(J-1-q)/q$. The [finite degree estimate (9)](a-signed-linear-test-for-matching-from-zero-relations.md#why-degree-linear-in-the-sample-size-suffices) loses $`O(e^{-j_0})`$ with $`W=j_0`$. Thus some coordinate has a certificate in the [finite polynomial space](how-much-of-one-coordinate-can-zero-relations-capture.md#a-finite-inequality) with ratio $`\gg s^{1/50}`$.

## A finite sum without a regularizing term

For $`0<c<49/2304`$ put

~~~math
     Q_j=\mathbb E_j\sum_u\omega(h-c)_+,\qquad
     W_j=\prod_{k=j+1}^{j_1}\left(1-\frac c{k-1}\right).
~~~

The last product is one at $`j=j_1`$, and uniformly on the interval $`W_j=(j/j_1)^c(1+O(1/j_0))`$ by summing the logarithms. Then on the same sequence as (5),

~~~math
   \boxed{\displaystyle
        \sum_{j=j_0+1}^{j_1}\frac{Q_j}{(j-1)W_{j-1}}
                       \ge 1-\frac{\ln2}{4}-o(1).}                   \tag{6}
~~~

Indeed (1) implies $`d_{j-1}\ge (1-c/(j-1))d_j-Q_j/(j-1)`$. Divide by $`W_{j-1}`$ and telescope to get

~~~math
       d_{j_0}\ge W_{j_0}
         \left(d_{j_1}-\sum_{j=j_0+1}^{j_1}
                 \frac{Q_j}{(j-1)W_{j-1}}\right).
~~~

Now $`d_{j_1}\ge1-(\ln2)/4-o(1)`$ by the same counting estimate and $`d_{j_0}/W_{j_0}=o(1)`$ by the restriction on $c$. This proves (6).

In particular it would suffice to prove an upper bound of $3/4$ on the left of (6) with $c=1/50$ for all sufficiently small $s$. The only chains contributing are those with a nonconstant eigenvalue above $1/(50(j-1))$. The eigenvalues enter with their weights, so exceptional sums may have very large eigenvalues. No such upper bound is established here.

## Why general rate interpolation does not suffice

Here we drop the requirement of one exact progression. There are arbitrarily large $n$-bit primes and lists of $n$ distinct nonzero residues with the following properties.

* $`s\asymp1/\ln^3 n`$. All but $O(\ln^4 n)$ consecutive ratios are the same integer $B=n^2$ of order above $`p^{1/3}`$.
* There is **no nontrivial equality at all** between two count vectors of lengths at most $`\lfloor j_1/30\rfloor`$. In particular the entire signed polynomial space at degree $`24 j_0`$ is zero.
* The larger endpoint still has $`d_{j_1}\ge1-(\ln2)/4-o(1)`$, and the average on the left of (5) still has the indicated lower bound.

For the prime choice, infinitely many dyadic intervals $`[2^{n-1},2^n)`$ contain at least $`2^{3n/4}`$ primes. Otherwise summing gives $`O(2^{3n/4})`$ primes below $2^n$, contradicting the elementary bound $\gg 2^n/n$ from the central binomial coefficient. Indeed $`\binom{2m}m\ge4^m/(2m+1)`$ and its part at each prime is at most $2m$, since each power of that prime contributes at most one to the valuation by the floor formula. The primes where the order fails divide

~~~math
                     \prod_{k\le2^{n/3}}((n^2)^k-1).
~~~

This integer has log size $`O(2^{2n/3}\ln n)`$, so it excludes fewer than $`2^{3n/4}`$ primes. Choose one of the remaining primes at these widths.

Set

~~~math
      U=n/\ln^3 n,\qquad R=\lceil e^U\rceil,\qquad
      r=\lfloor U/(20\ln n)\rfloor,\qquad
      k=\lfloor U/(10\ln\ln n)\rfloor.
~~~

Partition the sites consecutively into blocks of length $r$, shortening the last as needed. In each block choose a fresh independent uniform integer $V$ from $[1,R]$ and use the weights

~~~math
                      V,\ BV,\ B^2V,\ \ldots .
~~~

The number of blocks is $O(\ln^4 n)$. All sums of at most $n$ terms lie between zero and $`nRB^r<p`$, so reduction preserves equality.

For any two distinct count vectors of lengths at most $n$, equality of their sums gives a nonzero linear equation in the block multipliers. Indeed the digits in base $B$ are smaller than $B$, so at a block with different counts the two integer coefficients differ. The probability of equality is at most $1/R$ by conditioning on all but one multiplier. Thus the probability of any such equality for lengths at most $k$ is bounded by

~~~math
       \binom{n+k}k^2/R
          \le \exp\big((3/5-1+o(1))U\big)=o(1).
~~~

In particular all weights are distinct with probability tending to one. For binary sums, the expected collision probability of two independent fair words is at most $`2^{-n}+1/R`$. With probability tending to one it is at most $n/R$ by Markov's inequality. On this event Cauchy–Schwarz and the bound on the range give

~~~math
        U-o(U)\le S\ln2\le (11/10+o(1))U.
~~~

Fix a realization having both properties. Then $A\sim3\ln\ln n$ and $`j_1\le(4.4/(3\ln2)+o(1))U/\ln\ln n`$, so $`k>j_1/30`$ eventually. The counting estimate at $`j_1`$ is valid for arbitrary lists. Meanwhile $`F(j_0)`$ is exponentially small in $`j_0`$ since $`d_j=0`$ throughout $j\le k$. The argument proving (5) applies unchanged. This finishes the construction.

The example forces the entire change in $`d_j`$ into a bounded ratio of lengths near the upper endpoint. Controlling sharp changes in (3) or (6) for consecutive powers therefore needs more than the support bound, the ambient prime cycle, and agreement of all but a vanishing fraction of the consecutive ratios.

## An unbounded threshold on the full list

The following strengthens (5) and (6) by starting at a shorter length that is still $n^{1-o(1)}$. It uses exactly the original powers and one sum. For large $A$ write

~~~math
      r=\left\lfloor A/32\right\rfloor,\qquad
      k=\lfloor r/2\rfloor,\qquad
      a=\left\lceil n\exp(-\sqrt{\ln n})\right\rceil,\qquad
      \epsilon=(a/n)^k .
~~~

If exponential growth fails there are inputs with $s\to0$ and order above $p^{1/3}$ on which

~~~math
   \boxed{\displaystyle
       \frac1{\ln(j_1/a)}
           \int_a^{j_1}\frac{B(q)}{F(q)+\epsilon}\frac{dq}{q}
                          \ge k-o(1) .}                             \tag{7}
~~~

In the finite test (6) use $c=k-1$ in $`Q_j,W_j`$. On these same inputs

~~~math
   \boxed{\displaystyle
        \sum_{j=a+1}^{j_1}\frac{Q_j}{(j-1)W_{j-1}}
                   \ge 1-\frac{\ln 2}{4}-o(1) .}                   \tag{8}
~~~

Thus an upper bound of $3/4$ in (8) for sufficiently large $A,n$ would suffice for uniform growth. Only eigenvalues with $(j-1)\lambda>k-1$ enter, and this threshold diverges. We may require that there are no relations of cost at most $r$ and that all primitive relations of cost at most $2n$ have successive gaps at most $G=\lceil\ln n\cdot\ln(2n)\rceil$. These are finite restrictions.

### Counting the larger sides

Take the [power and prime reductions](a-single-power-removes-all-short-signed-relations.md#a-growing-exclusion-in-the-prime-cycle) satisfying those two restrictions. In the following count they are the only arithmetic inputs. For $1\le j\le 2a$ let $t=j/n$. Resample given the sum and cancel common occurrences between the two count vectors $N,N'$. We prove with an absolute $C$ that

~~~math
           d_j\le \big(C(G+1)t\big)^k .                             \tag{9}
~~~

Split the signed occurrences in $N-N'$ into primitive zero subsums, extracting a minimal nonempty one each time until exhausted. A piece can have unequal numbers of terms of the two signs. Choose its larger side, breaking ties arbitrarily. If this side has $m$ occurrences then

~~~math
              2m\ge r+1,\qquad m\ge k+1 .
~~~

All these $m$ exponents lie in an interval of length at most $(2m-1)G$. Counting from the least exponent and allowing repetition gives at most

~~~math
      n\binom{(2m-1)G+m-1}{m-1}\le n\big(C_0(G+1)\big)^{m-1}
~~~

possible multisets, with $`C_0`$ absolute. We do not need to count the other side.

For a specified multiset with counts $`b_i`$ and size $m$, the expected number of selections of its occurrences in one word is

~~~math
    \mathbb E\prod_i\binom{N_i}{b_i}
                =\frac{j(j-1)\cdots(j-m+1)}{n^m\prod_i b_i!}
                \le t^m .
~~~

Either word has this same marginal. Even if many pieces have identical larger sides, the corresponding selections within a word are disjoint in occurrences, so the count includes every one of them. The total mass $`\|N-N'\|_1/2`$ is at most the sum of the larger side sizes. Hence

~~~math
       R_j:=\frac{\mathbb E\|N-N'\|_1}{2j}
           \le 2\sum_{m\ge k+1}m\big(C_0(G+1)t\big)^{m-1}
           \le \big(C_1(G+1)t\big)^k .
~~~

Here $(G+1)t=o(1)$ and the linear factor is absorbed in the absolute constant raised to the $`k`$th power.

For nonnegative integers $u,v$,

~~~math
       (u-v)^2\le k|u-v|+u^2\mathbf1_{u>k}+v^2\mathbf1_{v>k}.
~~~

For a single count $`\Pr(N_i=m)\le t^m/m!`$, so $`\mathbb E[N_i^2\mathbf1_{N_i>k}]\le C_2 t^{k+1}`$ for $t\le1$. Summing and dividing by $2j$ gives $`d_j\le k R_j+C_2 t^k`$. This proves (9).

### Transferring the bound

Put $z=\sqrt{\ln n}$. We have $A=O(\ln\ln n)$ by the all-prime estimate, $k\le\ln n$ and $k\ln\ln n=o(z)$. Consequently

~~~math
    \ln(j_1/a)=z-O(\ln\ln n),\qquad
    d_a+F(a)+\epsilon\le
                 \exp\big(-kz+O(k\ln\ln n)\big).
~~~

For $F$ apply (9) up to $2a$ and the exponentially small Poisson upper tail afterwards. The positive lower bound on $`F(j_1)`$ used in (5) holds unchanged. Inserting in (3) gives (7). For (8) the product satisfies

~~~math
         \ln W_a=-(k-1)\ln(j_1/a)+O(k^2/a)
~~~

by summing the logarithms. In particular $`d_a/W_a\le\exp(-z+O(k\ln\ln n))=o(1)`$. The telescoping proof of (6) applies with this $a$ and $c$ since all the factors are positive. This proves (8).

The same argument with just $r=4$ gives a lower bound $2-o(1)$ in (7) on long reductions before taking any additional power. The [cost-four estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) excludes the short relations there, and the gap estimate uses $d/H\le\ln n$ as before. It is the uniform removal of longer relations that lets the threshold tend to infinity. The upper bound on the weighted tail in (8) remains open.

## One word length against every shorter one

There is a consequence using only the expected fraction $`R_j`$ of occurrences remaining after cancellation. It dispenses with the eigenvalues, the integral and the weighted sum. Choose $`D_j`$ to be either $`R_j`$ or $`d_j`$, using the same choice at every length. On the same inputs as (7), put $b=k-1$. For each choice there is **one** $`a<j\le j_1`$ such that

~~~math
     \boxed{\begin{aligned}
       D_j&\ge \tfrac45 (j/j_1)^b,
       \\ D_i&\le (i/j)^b D_j\qquad (1\le i\lt j).
     \end{aligned}}                                                \tag{10}
~~~

Indeed take a maximizer of $`D_j/j^b`$ over $`1\le j\le j_1`$. At the upper endpoint the counting bound gives $`D_{j_1}\ge1-(\ln2)/4-o(1)>4/5`$. At every $i\le a$, since $`R_i\le d_i`$, (9) gives

~~~math
         (j_1/i)^b D_i
             \le \big(C(G+1)\big)^k (i/n)(j_1/n)^b
             \le \exp(-z+O(k\ln\ln n))=o(1).
~~~

This locates the maximizer above $a$, and its defining inequalities give both lines. In particular going down to half length loses a factor at least $2^b$. Even deleting only $\lceil j/b\rceil$ slots reduces $D$ by a factor at least $e$.

Here is a sufficient doubling inequality with a polynomial error. Choose **any fixed** $C\ge1$, $K>0$ and $`\nu>\log_2 C`$. It would suffice to show, for all sufficiently large $n,A$ and $`a<j\le j_1`$,

~~~math
           R_j\le C R_{\lfloor j/2\rfloor}+K(j/n)^\nu .             \tag{11}
~~~

The same applies to $d$ in place of $R$. To verify sufficiency repeat the maximization with the fixed real exponent $b=\nu$ instead of $k-1$. Eventually $\nu\le k-1$, so the bound excluding lengths through $a$ still holds. At this maximizer (11) gives

~~~math
            1\le C\,2^{-\nu}+\tfrac54 K(j_1/n)^\nu ,
~~~

which is impossible as $`j_1/n\to0`$. Thus for example an upper bound of four times the half-length fraction plus any constant times $(j/n)^3$ would settle the growth problem. The comparison (11) remains open.

## Unbounded doubling inside each fixed band

The constants in a doubling bound can depend arbitrarily on the binary support rate, measured to within a factor of $e$. Write

~~~math
        X_j=jR_j=\tfrac12\mathbb E\|N-N'\|_1,\qquad
        m=\lfloor\ln(1/s)\rfloor .
~~~

Thus $`X_j`$ counts the expected number of occurrences changed. We give a criterion with a constant **per integer band**, using the ordinary list of all $n$ powers and all lengths in a short interval of densities.

**Dichotomy.** If uniform exponential growth fails, then for every sufficiently large fixed integer $m$, every $`C<\infty`$ and arbitrarily large $n$, there are inputs in band $m$ of order above $p^{1/3}$ with

~~~math
       \boxed{\displaystyle
          \frac{1+X_j}{1+X_{\lfloor j/2\rfloor}}>C
                \quad\text{at some}\quad
                \frac n{\ln^2 n}\le j\le
                      j_1=\left\lceil\frac{4ns}{1+A}\right\rceil .} \tag{12}
~~~

The same conclusion holds for the normalized variance statistic with $`X_j=j d_j`$. The added one keeps every denominator positive. At the violating lengths one can require $`X_j\ge n^{1-o(1)}`$ for fixed $m,C$.

Consequently it suffices to bound this ratio, with any finite constant $`C_m`$ depending on the band, on **arbitrarily large integer bands** at all sufficiently large widths depending on $m$. Conversely under uniform growth all sufficiently large bands are empty. There is no requirement of uniformity in $m$ in the ratio bound.

To prove the dichotomy, take $m$ large enough that the counting bound at $`j_1`$ gives $`D_{j_1}\ge4/5`$ for all sufficiently large $n$ in the band, where $`D_j=R_j`$ or $`d_j`$. This is uniform because $`\ln(n/j_1)=A+\ln(1+A)-\ln4+o(1)`$ and the loss in the [counting estimate](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) tends to $(\ln2)/4$ as $m\to\infty$.

Choose an integer $b\ge1$ with $2^{b+1}>C$ and then an integer $k>2b$. Apply the [independent cost choice](a-single-power-removes-all-short-signed-relations.md#prescribing-the-support-rate-and-the-cost-independently) in this very band with $r=2k$. For $i\le n/\ln^2 n$ the proof of (9) works with $`G_0=O(\ln n\ln\ln n)`$, since $`(G_0+1)i/n=o(1)`$. Thus, with $`C_0`$ absolute,

~~~math
      (j_1/i)^b D_i\le
                \big(C_0(G_0+1)\big)^k(i/n)^{k-b}
          \ll_k(\ln n)^{2b-k}(\ln\ln n)^k=o(1).
~~~

Maximize $`D_j/j^b`$ through $`j_1`$ as before. The maximizer has $j>n/\ln^2 n$ and

~~~math
         X_j=j D_j\ge(4/5)j(j/j_1)^b
                       \ge (4/5)n/(\ln n)^{2b+2},\qquad
         X_{\lfloor j/2\rfloor}\le 2^{-b-1} X_j .
~~~

This proves (12). In the same proof the fraction $1/2$ can be replaced by any fixed $\theta\in(0,1)$ by choosing $\theta^{-b-1}>C$. The lower length can be raised to $n/(\ln n)^{1+\delta}$ for any fixed $\delta>0$ by taking $k>(1+\delta)b/\delta$.

This leaves an upper bound for the ratio in (12) as the open step. The powers in the progression matter throughout. A general inequality for arbitrary lists would have to address the [lists with breaks](#why-general-rate-interpolation-does-not-suffice).

## An ordinary generating polynomial at one radius

We can also use Abel weights, with no eigenvalues or choice of word length. In either version of (12) set $`X_0=0`$ and use the polynomial and radii

~~~math
     P_n(z)=\sum_{j=0}^{n}(1+X_j)z^j,\qquad
     z(t)=e^{-1/t},\qquad T=\frac{n}{(\ln n)^2}.
~~~

Suppose growth fails. Then for every sufficiently large fixed band $m$ and every $B>0$, at arbitrarily large widths there are inputs in the band satisfying

~~~math
       \boxed{\displaystyle
           \frac{P_n(z(T))}{P_n(z(n))}\le(\ln n)^{-B}.}             \tag{13}
~~~

In fact $`P_n(z(n))\asymp_m n^2`$ for all sufficiently large inputs in the band. Thus a lower bound of $`n^2/(\ln n)^{C_m}`$ at the **single radius** $z(T)$, with any finite $`C_m`$ on arbitrarily large integer bands, would suffice for growth. Here $`P_n`$ has nonnegative rational coefficients. The value in (13) can decay faster than every fixed inverse power of $\ln n$ along one sequence by diagonal selection.

To check the normalization, $`X_j`$ is nondecreasing. This follows for $`j d_j`$ by the variance argument above. For $`j R_j`$, use the identity

~~~math
       \frac12\mathbb E\|N-N'\|_1
           =\sum_i\sum_{u\ge1}\mathbb E\mathop{\mathrm{Var}}
                      (\mathbf1_{\{N_i\ge u\}}\mid Z_j).
~~~

Indeed the absolute difference of two integer counts is the number of thresholds separating them. Conditioning also on the first draw can only decrease the right side. After subtracting that draw it becomes $`X_{j-1}`$, since translating a count by one only inserts a deterministic threshold. Hence every $j\in[n/2,n]$ has $`X_j\ge X_{j_1}\ge(4/5)j_1\gg_m n`$ in sufficiently large bands. This proves the claimed order using $`X_j\le j`$ for the reverse bound.

Take a fixed integer $k>B+1$ and the same inputs as in the proof of (12) with $r=2k$. Through $j\le n/(\ln n)^{3/2}$ we have $`(G_0+1)j/n=o(1)`$, so (9) gives $`X_j\le j(C_0(G_0+1)j/n)^k`$. Beyond this range the Abel weight is at most $e^{-\sqrt{\ln n}}$. Hence

~~~math
 \begin{aligned}
     P_n(z(T))
       &\ll_k T+T^2\left(\frac{(G_0+1)T}{n}\right)^k
                             +n^2 e^{-\sqrt{\ln n}}
       \\ &\ll_k T+\frac{n^2}{(\ln n)^4}
                  \left(\frac{\ln\ln n}{\ln n}\right)^k
                             +n^2 e^{-\sqrt{\ln n}} .
 \end{aligned}
~~~

Here $`\sum_{j\ge1} j^{k+1}e^{-j/T}\ll_k T^{k+2}`$ by grouping into intervals of length $T$. This proves (13).

The equivalent logarithmic derivative has a direct probabilistic meaning. Draw a length $J$ with probability proportional to $`(1+X_j)z(t)^j`$ on $0\le j\le n$. Then

~~~math
       \frac{d\ln P_n(z(t))}{d\ln t}
          =\frac{z(t)P_n'(z(t))}{tP_n(z(t))}
          =\frac{\mathbb E_t J}{t}.
~~~

On the inputs in (13) its average over $[T,n]$ with measure $dt/t$ normalized to mass one is at least $B/2$, since $\ln(n/T)=2\ln\ln n$. A finite upper bound per band for this **average** would suffice. The unconditional bound $`\mathbb E_t J\le n`$ alone allows that average to diverge.
