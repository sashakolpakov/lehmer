# A disjoint matching at every length above the counting threshold

Let $`a_1,\ldots,a_n`$ be any elements of an abelian group. A matching at length $j$ pairs subsets of size $j$ subject to

~~~math
              U\cap V=\varnothing,\qquad
                   \sum_{i\in U}a_i=\sum_{i\in V}a_i.
~~~

Each subset can occur in at most one pair. Match their ordered versions by using the same permutation on the two increasing lists. Let $`F_j`$ be the largest fraction of **all** $n^j$ words covered in this way. Both endpoints count. In particular every word covered has distinct positions and admits a [disjoint replacement](what-one-sum-determines-at-the-matching-length.md#a-sufficient-count-with-no-probabilities-on-the-alternatives).

## A positive bound at each length

Split the list into two halves of sizes $`N_1=\lfloor n/2\rfloor`$ and $`N_2=\lceil n/2\rceil`$. Let $`Y_i`$ count distinct binary subset sums on the respective halves. For $1\le j\le n/8$ put

~~~math
        b=\sum_{i=1}^2
               \frac{\ln(2Y_i)}{\ln((N_i-j+1)/j)} .
~~~

We prove

~~~math
          \boxed{\displaystyle b\lt j+1
               \quad\Longrightarrow\quad F_j\ge e^{-4j}.}          \tag{1}
~~~

In the range $b=o(j)$ and $j=o(n)$ with $j\to\infty$ the bound strengthens to

~~~math
             \boxed{\displaystyle F_j\ge e^{-o(j)}.}              \tag{2}
~~~

One benefit of using both halves is that the target length can be an arbitrary integer. No prime factor condition is imposed on it.

For the powers $1,x,\ldots,x^{n-1}$ at an $n$-bit prime with order at least $n$ use $`S=\log_2|\Sigma|`$ and $A=\ln(n/S)$, where $\Sigma$ is the full binary support. Along **any** sequence with $A\to\infty$, for every fixed $\eta>0$ we get (1) eventually throughout

~~~math
     \boxed{\displaystyle
             (2+\eta)\frac{S\ln 2}{A}\le j\le n/8.}                 \tag{3}
~~~

On the [long reductions under failure of uniform growth](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) one can replace $2+\eta$ by $1+\eta$. In both cases (2) holds if $S/A=o(j)$ and $j=o(n)$.

Indeed $`Y_i\le 2^S`$. On long reductions $`\ln Y_i\le (1/2+o(1))S\ln 2`$ by the [embedding box bound](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) applied to each half. A shift of the positions is multiplication by a common unit. In detail the bound at width $`N_i`$ is $`N_i H+O(d\ln(6n))`$ with $H$ the log Mahler measure, $d$ the degree and $S\ln 2\sim nH$. Now $`j\ln((N_i-j+1)/j)`$ is strictly concave in $j$ by differentiation, so we need only check the endpoints. At $j=n/8$ it is $(\ln 3+o(1))n/8$, which dominates $S$. At $j=cS\ln 2/A$ it is $(c+o(1))S\ln 2$. This proves the claims on the ranges, including $b=o(j)$ by taking $c$ arbitrarily large.

## Few lengths can lack a matching

Consider one list of size $N$ with $Y$ distinct binary sums. Let $`m_d`$ be the largest fraction of its $d$-subsets covered by a matching. Put $`m_0=1`$, with the empty set left fixed. For any integer $1\le h\le N/2$, fix positive thresholds $`\rho_d`$ and call $d\in[0,h]$ good if $`m_d\ge\rho_d`$. Require

~~~math
                    \sum_{d=0}^h\binom hd\rho_d\le 1/2.
~~~

We claim that the number $l$ of other lengths satisfies

~~~math
        \boxed{\displaystyle
           \binom Nh\le 2Y\binom N{h-l},
       \qquad l\le\frac{\ln(2Y)}{\ln((N-h+1)/h)}.}                  \tag{4}
~~~

For each bad length fix a maximum matching. Its endpoints meet every edge since an edge missed by all endpoints could be added. Delete every $h$-set containing one of these endpoints. A uniform $h$-set contains on average $`\binom hd m_d`$ endpoints at that length. Thus fewer than half of all $h$-sets are deleted, by the definition of a bad length.

Partition the survivors by sum. For distinct $U,V$ in one part their distance $`d=|U\setminus V|`$ is good. Otherwise the two differences $U\setminus V$ and $V\setminus U$ would give an edge at a bad length, and one of the two $h$-sets would have been deleted.

Here is the dimension argument. For each surviving $U$ in that part form the real polynomial

~~~math
               \prod_{\substack{1\le d\le h\\ d\ {\rm good}}}
                       \left(\sum_{i\in U}X_i-h+d\right).
~~~

It vanishes on the indicators of all other members of the part, and is nonzero at the indicator of $U$. Thus the restrictions are linearly independent. Their degree is $g=h-l$. On $h$-sets every monomial of degree at most $g$ is in the span of squarefree monomials of degree exactly $g$. Indeed remove repeated factors, then sum over all extensions of the remaining index set $D$ to size $g$ and divide by $`\binom{h-|D|}{g-|D|}`$. Hence the part has at most $\binom Ng$ members. Counting the survivors gives (4) by taking consecutive binomial ratios.

## Making the length exact

Apply (4) to each half with $h=j$ and $`\rho_d=2^{-j-1}`$. The two bad counts sum to at most $b$. Among the $j+1$ choices of $r\in[0,j]$, some $r$ is good on the first half with $j-r$ good on the second whenever $`b<j+1`$.

Use the matching involutions on the two sets of covered vertices simultaneously, using the identity at size zero. Their product has no fixed point since $j>0$. The two halves have disjoint sites, so the result is a matching. In general if the two good lengths are $r,j-r$ at common parameter $h$ we obtain

~~~math
     F_j\ge \rho_r\rho_{j-r}
                  \frac{j!}{n^j}\binom{N_1}r\binom{N_2}{j-r}.       \tag{5}
~~~

Each falling factorial in this product has every factor at least $3n/8$. Thus with our constant thresholds,

~~~math
           F_j\ge 2^{-2j-2}(3/8)^j\binom jr\ge e^{-4j}.
~~~

For (2) take $h=\lceil (j+b)/2\rceil\le j$ eventually. The bounds in (4) at $h$ are at most those at $j$, so there are only $b$ bad choices at most among the $2h-j+1>b$ possibilities with $r,j-r\in[0,h]$. Use $`\rho_d=1/(2(h+1)\binom hd)`$. For any such choice $r,j-r=j/2+o(j)$ and $h=j/2+o(j)$, so both thresholds are $e^{-o(j)}$ by the binomial estimate. The other factor in (5) has logarithm

~~~math
                 \ln\binom jr-j\ln 2+O(j^2/n+j/n)=o(j).
~~~

This proves (2).

## What is left to prove

In the setting of (3), the preceding result forces $`F_j\ge e^{-4j}`$ by length $O(S/A)$ when $A$ is large. Even one length giving this bound by

~~~math
          j\le C\,\frac{S^2}{n(1+A)^{2/3}\ln(e+A)}
~~~

for all inputs with sufficiently large $A$ would suffice for uniform exponential growth, by the [counting criterion (11)](what-one-sum-determines-at-the-matching-length.md#a-sufficient-count-with-no-probabilities-on-the-alternatives). It would suffice even to count original words with any disjoint replacement, allowing repetitions and reuse of replacements. The ratio of the two length scales grows like $e^A\ln A/A^{1/3}$. The dimension argument spends the entire support logarithm on each half. At the shorter length even $\ln\binom nj=o(S)$, so the bound on each half from the full support gives no information about collisions in this layer.

## Two evaluations of one generating polynomial

For the powers at a prime let $`P_j`$ count the fraction of all ordered words of length $j$ having at least one disjoint replacement, including words with repeated sites. Use $`P_0=1`$ and set

~~~math
      B_n(t)=\sum_{j=0}^{\lfloor n/8\rfloor} P_j\frac{(nt)^j}{j!},
         \qquad \Phi(t)=\frac{\ln B_n(t)}{nt},
         \qquad s=\frac Sn .
~~~

We have $0\le\Phi\le1$. The following finite comparison, for some absolute $D,c>0$ at all sufficiently large inputs, is **equivalent** to uniform exponential growth.

~~~math
 \boxed{\begin{aligned}
      u&=\frac{4e^5s\ln2}{1+A},\qquad
      v=\min\left(u,\frac{D s^2}{1+A}\right),
      \\ \Phi(v)&\ge \frac{c}{(1+A)^{1/3}}\,\Phi(u).
 \end{aligned}}                                                     \tag{6}
~~~

Here is the unconditional part. For $A\to\infty$, $S/A\to\infty$ by the [all-prime lower bound](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). Take $j=\lfloor nu/e^5\rfloor$. Then (3) gives $`P_j\ge F_j\ge e^{-4j}`$, so $`B_n(u)\ge e^j`$ using $j!\le j^j$. Thus $\Phi(u)\ge e^{-5}-o(1)$.

On the long reductions at the other radius we have $`\Phi(v)\ll_D(1+A)^{-1/2}`$. Indeed each replaceable count vector $a$ of size $j$ admits a disjoint alternative $b$ and gives an integer return $a-b$ of norm $2j$. This map is injective on choosing one alternative per vector since the positive part recovers $a$. The coefficient $`P_j n^j/j!`$ counts these vectors with weights $1/a!\le1$. Therefore at the lifting unit with log measure $H\sim s\ln2$,

~~~math
          B_n(v)\le W(\sqrt v),\qquad
          \ln W(\sqrt v)\ll n v^{3/2}/H
~~~

by the [integer series bound (3)](what-one-sum-determines-at-the-matching-length.md#an-integer-series-for-the-possible-changes). All the words lift, and $\sqrt v=o(H/\ln^{1/3}(e/H))$. This contradicts (6). Conversely if $s$ is bounded below choose $D$ so $v=u$ and take $c=1$.

The estimate still needed in (6) is a lower bound at the smaller argument. Nonnegativity of the coefficients alone permits the entire contribution at $u$ to come from lengths comparable to $nu$, which are strongly suppressed at $v$.
