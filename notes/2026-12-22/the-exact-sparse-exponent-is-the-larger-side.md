# The exact sparse exponent is the larger side

Take a nontorsion algebraic unit $\beta$ with $`0<H=\ln M(\beta)\le1/10`$. Define

~~~math
       k(\beta)=\min_{\substack{0\ne F\in\mathbb Z[T]\\F(\beta)=0}}
            \max\{\|F_+\|_1,\|F_-\|_1\},
              \qquad F=F_+-F_- ,
~~~

using the positive and negative parts coefficientwise. This integer is finite by the minimal polynomial, and at least two by nontorsion. One part may be zero.

On $1,\beta,\ldots,\beta^{n-1}$ draw $j$ independent uniform indices, then draw again independently given the same sum and length. Write $N,N'$ for the counts and

~~~math
       t=j/n,\qquad X_j=\tfrac12\mathbb E\|N-N'\|_1,\qquad
                    Y_j=\tfrac12\mathbb E\|N-N'\|_2^2 .
~~~

Thus $`X_j`$ is the expected number changed after cancellation, $`Y_j`$ is the expected trace of the conditional covariance, and $`X_j\le Y_j\le j`$. The last bound follows by ignoring the sum.

**Theorem.** Put $k=k(\beta)$. If a minimizing polynomial has exponent span at most $n/2$, $n$ is sufficiently large in terms of $k$, $4k\le j\le n$ and $nt^k\ge1$, then

~~~math
         \boxed{\displaystyle
                 c_k nt^k\le X_j\le Y_j\le C_{H,k}nt^k .}          \tag{1}
~~~

The upper bound holds at every width, for $1\le j\le n$, on any set of $n$ distinct powers and with **any** integer $2\le k\le k(\beta)$. It suffices that the list have no nonzero relation with both sides smaller than $k$. Upper constants are uniform when $H$ is bounded below by any prescribed positive number. The lower bound holds directly in a prime cycle given any relation of the indicated span and side sizes. In particular the exponent is determined even by an unbalanced relation, although all resampled words have the original length.

## The upper bound

For a signed integer count vector use $`|c|=\|c\|_1`$. From $N-N'$ extract successively any primitive signed zero subsums of cost less than $2k$ until none remain. Each extracted piece has larger side of size at least $k$. By the [primitive count](a-two-sided-contour-bound-for-integer-relations.md#extracting-large-groups) there are $`O_{H,k}(n)`$ possible signed pieces. For each one, the larger side must occur in one of the two words. For a prescribed multiset with counts $`b_i`$ and size $m$ the expected number of selections in that word is

~~~math
              \mathbb E\prod_i\binom{N_i}{b_i}
                     =\frac{j(j-1)\cdots(j-m+1)}{n^m\prod_i b_i!}
                     \le t^m .
~~~

Both words have uniform marginals. Disjoint occurrences pay for all copies even if the same piece is extracted repeatedly. Thus the expected total cost extracted is $`O_{H,k}(nt^k)`$.

Let $C$ be the remainder for a deterministic extraction order. For any possible value $c$ the positive occurrences must come from $N$ and the negative ones from $N'$. Bounding these two events separately gives

~~~math
          \Pr(C=c)\le t^{\max(|c_+|,|c_-|)}\le t^{|c|/2}.
~~~

Jensen's inequality and [the integer contour bound (1)](a-two-sided-contour-bound-for-integer-relations.md) therefore give

~~~math
        \tfrac12\mathbb E|C|
            \le\ln\mathbb E e^{|C|/2}
            \le\ln W_{2k}(\sqrt{et})\ll_{H,k}nt^k
~~~

for $t$ sufficiently small depending only on $H,k$. This bounds $`X_j`$. For nonnegative integers $u,v$ use

~~~math
              (u-v)^2\le k|u-v|+
                    u^2\mathbf1_{u>k}+v^2\mathbf1_{v>k}.
~~~

The binomial bound $`\Pr(N_i=b)\le t^b/b!`$ makes the sum of the tail terms $O(nt^{k+1})$, giving the upper bound on $`Y_j`$. For larger $t$ use $`Y_j\le j`$.

One uniform version will matter. If no nonempty relation has total cost below $K\ge2$, the whole vector is already a remainder. With absolute constants $`C_0,C_1,c_0`$,

~~~math
       \boxed{\displaystyle
          X_j\le C_1 n\left(\frac{C_0 K^2\sqrt t}{H}\right)^K
              \qquad\left(\frac{C_0 K^2\sqrt t}{H}\le c_0\right).}    \tag{2}
~~~

For (2) we used the weaker $`\ln W_K(u)\ll n(Bu)^K`$ following from the contour bound since $B\ge1$. The same proof gives (2) for $`Y_j`$ after enlarging $`C_0,C_1`$ and reducing $`c_0`$, by truncating at $K$ and absorbing the factor $K\le2^K$ and the tail $O(nt^{K+1})$.

## Swapping two translates preserves the length

For this part the base can be any unit in a commutative ring, including a nonzero prime residue. Suppose the two sides $a,b$ of a relation after cancellation have sizes $k,l$ with $0\le l\le k$ and union of supports of span at most $n/2$. Choose $`L\gg_k n`$ disjoint translates of this union in $[0,n)$ by greedy packing. There are at least $n/2$ initial shifts and each translate forbids at most $(2k)^2$ shifts including itself. Each translated pair still has equal sum by multiplication by a common power.

Call a translate active if the counts there are **exactly** those of $a$ or $b$. Write $U,V$ for the numbers of each kind. Disclose the active translates, $U,V$ and every count off the active translates. This information determines the total sum. Conditional on it, the locations of the $U$ copies of $a$ are uniformly distributed among the $U+V$ active translates. The word length and the product of count factorials are unchanged by any such assignment.

More disclosure can only decrease the expected resampling distance $`X_j`$ by the [threshold variance identity](a-two-position-chain-interpolates-coordinate-capture.md#an-ordinary-generating-polynomial-at-one-radius). Two independent assignments under the disclosure give

~~~math
              X_j\ge(k+l)\mathbb E\frac{UV}{U+V},
~~~

using zero when $U+V=0$. Indeed each active location changes type with probability $2UV/(U+V)^2$ and a change has distance $k+l$.

For two or three distinct prescribed locations, with prescribed types and total mass $`b_0\le3k`$, the probability of that event is comparable to $`t^{b_0}`$ with constants depending only on $k$ when $j\ge4k$ and $n$ is sufficiently large depending on $k$. For specified counts $`a_i`$ on $`s_0\le6k`$ sites it equals

~~~math
        \frac{j(j-1)\cdots(j-b_0+1)}
                   {n^{b_0}\prod_i a_i!}(1-s_0/n)^{j-b_0}.
~~~

Consequently

~~~math
 \mathbb E UV\gg_k n^2 t^{k+l},\qquad
 \mathbb E[UV(U+V)]\ll_k n^2t^{k+l}(1+nt^l).
~~~

Cauchy–Schwarz gives

~~~math
       X_j\gg_k\frac{(\mathbb E UV)^2}{\mathbb E[UV(U+V)]}
                    \gg_k nt^k \frac{nt^l}{1+nt^l}.                 \tag{3}
~~~

This proves the lower bound even under the weaker requirement $nt^l\ge1$. It includes the case where one type is the empty configuration.

## The Abel exponent

For either $`D_j=X_j`$ or $`D_j=Y_j`$ set $`D_0=0`$ and $`P_n(z)=\sum_{j=0}^n(1+D_j)z^j`$. For $`0<r\le1/4`$ with $nr^k\ge1$, under the same span and width conditions as in (1) and with $nr\ge4k$,

~~~math
         \boxed{\displaystyle
                 P_n(e^{-1/(nr)})\asymp_{H,k}n^2r^{k+1}.}           \tag{4}
~~~

For the upper bound sum $`1+C_{H,k}n(j/n)^k`$ against the Abel weights, grouping into intervals of length $nr$. This costs $`O_{H,k}(nr+n^2 r^{k+1})`$. For the lower bound sum (1) over $nr\le j\le2nr$. At $r=(\ln n)^{-2}$ this gives for each fixed $\beta$

~~~math
         \lim_{n\to\infty}
           \frac{\ln(n^2/P_n(\exp(-(\ln n)^2/n)))}{\ln\ln n}
                                =2(k(\beta)+1).
~~~

The same equality holds on sufficiently long reductions at the fixed unit. Every nonzero difference at word lengths through $n$ has absolute norm at most $`e^{nH}(2n)^d<p`$ for large enough $n$ with $p$ of bit length $n$ and $d=\deg\beta$. Thus the conditional distributions agree with those in the prime field.

The constants in (4) are uniform in the degree once the relation fits and $H$ stays above a fixed positive threshold. The [fixed-band problem](a-fixed-band-test-at-linear-word-lengths.md) still allows $k$ to grow without bound.
