# Amplifying changes at one position by averaging subwords

Fix a list of $w\ge 2$ elements of an abelian group, with repetitions permitted. A word of length $j$ consists of independent uniform draws of positions. Let $N$ be its count vector, $`Z_j`$ its sum and $N'$ the count vector of an independent word conditional on that sum. For a position $i$ put

~~~math
        r_{j,i}=\frac{\mathbb E|N_i-N_i'|}{2j/w}.
~~~

The mean over $i$ is the [fraction changed after cancellation](how-much-of-one-coordinate-can-zero-relations-capture.md#returning-to-a-fixed-number-of-draws). We give a positive lower bound at every larger length from the change at a **single** shorter length. This also gives a [test using just one matching on any set of positions](#a-test-with-one-matching).

## The amplification bound

For any $1\le j\le m$, with an absolute $C$,

~~~math
 \boxed{\displaystyle
       r_{m,i}\ge (1-1/w)^{2(m-j)}
             \frac{r_{j,i}}{j/m+C(r_{j,i}+j/w)} .}                  \tag{1}
~~~

In particular if $m\le w$ then $`r_{m,i}\gg\min(1,(m/j)r_{j,i})`$. If $`r_{m,i}+m/w=o(1)`$ then uniformly in $1\le j\le m$,

~~~math
          r_{j,i}\le\big(1+O(r_{m,i}+m/w)\big)\frac jm r_{m,i}.       \tag{2}
~~~

Both statements follow by rearranging (1). The leading constant in (2) applies even if $j/m$ is arbitrarily small. The proof will use all $j$-subsets of the slots in the longer word.

## The part explained by one draw

Write $t=j/w$. First assume $t\le 1/2$. For any event $E$ symmetric in the $j$ draws, put

~~~math
   h=\mathbf1_E-\Pr(E\mid Z_j),\qquad
   a=\mathbb E h^2/t,\qquad
   L=\sum_{b=1}^j \mathbb E[h\mid I_b],\qquad
   Q=\mathbb E L^2/t ,
~~~

where $`I_b`$ is the position in slot $b$. We claim that

~~~math
                 Q\ll a(a+t).                                       \tag{3}
~~~

Take $a,Q>0$, the other cases being immediate. The summands in $L$ are independent and centered. Each has variance $Q/w$ and magnitude at most $\sqrt Q$ because its argument is uniform on $w$ choices. With $D=\ln(1/t)$ and $u=D/(2\sqrt Q)$, the two exponential moments satisfy

~~~math
            \ln\mathbb E e^{\pm uL}
                 \le \tfrac12 u^2 e^{u\sqrt Q}tQ
                 =D^2\sqrt t/8=O(1)
~~~

by the Taylor remainder for the exponential. Put $B=16\sqrt Q(1+\ln^+(1/a)/D)$. Thus

~~~math
   \mathbb E[L^2\mathbf1_{\{|L|>B\}}]
          \ll u^{-2} e^{-uB/2}
          \ll Q t^4\min(1,a)^4 .
~~~

As $`\mathbb E|h|=2ta`$ by conditioning on $`Z_j`$, and $\mathbb E hL=\mathbb E L^2$ by independence of the slots, Cauchy–Schwarz on this tail gives

~~~math
      tQ\le 2taB+O\big(\sqrt{taQ}\ t^2\min(1,a)^2\big)
            \ll taB .
~~~

It follows that $Q\ll a^2(1+\ln^+(1/a)/D)^2$. For $a\ge t$ the parenthesis is bounded. For $`a<t`$ write $a=tv$ and use boundedness of $v(2+\ln(1/v)/\ln 2)^2$ on $(0,1]$. This proves (3).

## Using all subwords

Apply (3) to $`E_d=\{N_i\ge d\}`$ for $1\le d\le j$, denoting the residuals and quantities above by $`h_d,a_d,Q_d`$. Write $`r=r_{j,i}`$. Integer distance is the number of thresholds crossed, so

~~~math
       \sum_d a_d=r,\qquad \sum_d Q_d\ll r(r+t).                     \tag{4}
~~~

For $t>1/2$ the same bounds hold by $`Q_d\le a_d`$, since $L$ is an orthogonal projection.

For a word of length $m$ let $`F_d`$ be the average of $`h_d`$ on all its $j$-subsets of slots. Each $`h_d`$ is evaluated with the sum of that subword. Then $`\mathbb E[F_d\mid Z_m]=0`$ by first disclosing the complementary slots. With $q=j/m$,

~~~math
                  \sum_d\mathbb E F_d^2
                 \le tq\sum_d Q_d+tq^2\sum_d a_d
                 \le tqr\big(q+C(r+t)\big).                        \tag{5}
~~~

Indeed in the orthogonal decomposition over subsets of independent slots the squared norm at degree $k$ gains the factor $\binom jk/\binom mk\le q^k$ on averaging. To see this, expand by the product of the operators that average each slot plus their complementary projections. A specified $k$-set carries the same centered kernel by symmetry, multiplied after averaging by its probability of inclusion. There are now $\binom mk$ such sets in place of $\binom jk$. The degree-one squared norm before averaging is $`tQ_d`$.

Let $`M_i`$ count uses of $i$ in the longer word. For each subword the number $X$ of additional copies of $i$ outside it is independent. For each fixed $X$,

~~~math
     \mathbb E[h_d\mathbf1_{\{N_i+X\ge d\}}\mid X]
          =\mathbb E\mathop{\mathrm{Cov}}\big(
                   \mathbf1_{\{N_i\ge d\}},\mathbf1_{\{N_i\ge d-X\}}
                                      \mid Z_j\big)\ge0
~~~

by nesting of the events, and the value for $X=0$ is $`ta_d`$. Therefore

~~~math
     (1-1/w)^{m-j}tr\le
          \sum_{d\le j}\mathbb E[F_d\mathbf1_{\{M_i\ge d\}}]
         \le \left(\sum_d\mathbb E F_d^2\right)^{1/2}
                 \left((m/w)r_{m,i}\right)^{1/2}.
~~~

For the last step subtract each conditional mean given $`Z_m`$ and use the threshold identity at length $m$. Substituting (5) gives (1).

## Translations of a small set of positions

Now let the full list consist of powers $x^a$ for $`0\le a<n`$ with $x$ invertible. Restrict to **any** set $J$ of $w\ge2$ positions with $\max J-\min J\le n/2$. Use the superscript $J$ for the experiment sampling only these positions. Let $`R_m`$ denote the mean fraction changed on the full list. For $m\le n$ and $1\le j\le mw/(4n)$,

~~~math
       \boxed{\displaystyle R_m\gg
               \min\left(1,\frac{m/n}{j/w}r^J_{j,i}\right)
                           \qquad(i\in J).}                         \tag{6}
~~~

In fact each translate inside the full interval gives the same $`r^J_{j,i}`$ since the reading is scaled by a unit. Fix such a translate and let $K$ count the slots landing in it, with mean $b=mw/n\ge4$. Disclose which slots land inside and all positions outside. By the threshold variance identity and conditioning, the change at the translated $i$ on the full list is at least

~~~math
                      \mathbb E\big[(K/b)r^J_{K,i}\big]
~~~

with the zero term omitted. With probability bounded below absolutely, $b/2\le K\le 4b$. For instance the second moment inequality gives $\Pr(K\ge b/2)\ge 1/5$, while $\Pr(K>4b)\le \mathbb E K^2/(16b^2)\le 5/64$. In this range $j\le K\le4w$, so (1) gives the claimed order. The translates supply at least half of all possible marked positions, proving (6).

## A proportional bound on arbitrary sets

Take a nontorsion algebraic unit with $H=\ln M(x)\to0$, $L=\ln(1/H)$ and $\kappa=1/48$. For **any** finite set $J$ of $w\ge2$ exponents and any $i\in J$ we have

~~~math
      \boxed{\displaystyle
         r^J_{j,i}\ll \frac jw H^{-2+1/24}L^2
                 \qquad \left(1\le j\le wH^{2-\kappa}/4\right).}     \tag{7}
~~~

The [earlier fixed-count bound (4)](how-much-of-one-coordinate-can-zero-relations-capture.md#returning-to-a-fixed-number-of-draws) had a fourth root of the relative sampling rate for the average over an interval. Here the dependence is linear, at every site separately.

To prove this, take $m=\lfloor wH^{2-\kappa}/4\rfloor\ge j$ and put independent Poisson digits of mean $2m/w$ on $J$. Their sum with the prescribed weights is $Y$. Extending to the entire enclosing interval by independent noise can only increase the mean conditional variance of digit $i$. Thus the [per-site bound (3)](how-much-of-one-coordinate-can-zero-relations-capture.md#from-the-mean-to-every-coordinate) gives

~~~math
              \mathbb E\mathop{\mathrm{Var}}(N_i\mid Y)
                 \ll (m/w)H^\kappa L^2 .
~~~

Disclose the total number of draws, which reaches $m$ with probability bounded below by a positive constant. The fixed-count mean conditional variance cannot decrease as the count increases, by disclosing extra draws. Hence this same upper bound, up to an absolute factor, holds at fixed count $m$. The integer inequality $`|u|\le u^2`$ gives $`r^J_{m,i}\ll H^\kappa L^2`$. Now (2) gives (7), since $m\ge wH^{2-\kappa}/8$.

## A test with one matching

At an $n$-bit prime with $x$ of order at least $n$ put $`s=n^{-1}\log_2|\Sigma|`$ for the binary support of the first $n$ powers and $A=\ln(1/s)$. Uniform exponential growth is equivalent to the following **open lower bound** for some absolute $C,c>0$ and all sufficiently large inputs.

Choose a set $J\subseteq[0,n)$ of $w\ge2$ positions, one $i\in J$, and a positive integer $j$ with $t=j/w\le\min(1,Cs^{2-1/49})$. Among all ordered words of length $j$ on $J$ pair words of equal sum, one containing $i$ and the other missing $i$. Use each word at most once. It suffices to find **one** such choice and matching with

~~~math
     \boxed{\displaystyle
        \frac{\#\text{pairs}}{w^j}
                    \ge c\,t^2 s^{-2+1/24}(1+A)^3 .}                 \tag{8}
~~~

Indeed at fixed $J,i,j$ the maximum fraction in (8) is $`\mathbb E\min(p_1,1-p_1)`$ with $`p_1=\Pr(N_i\ge1\mid Z_j)`$. This lies between $`ta_1`$ and $`2ta_1`$, so it is at most $`2tr^J_{j,i}`$. Under failure of growth choose the [long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with $H\sim s\ln2$ at which all fixed-count fibers of length at most $n$ agree with those of the lifting unit. The same is true on every subset. Since $`1/49<1/48`$, the allowed $t$ is eventually below $H^{2-\kappa}/4$. By (7) the fraction in (8) is at most $O(t^2s^{-2+1/24}(1+A)^2)$, a contradiction.

Conversely if $s$ is bounded below, choose $C$ so all $j\le n$ on the full list are allowed. The next bound gives (8) for a suitable $c$. The unresolved issue is to find the pairs at the required density when $s$ is small.

## A positive count at a fixed sampling rate

For any $n$ weights in an abelian group of size at most $2^n$, with $n$ sufficiently large, at length $j=\lfloor n\ln2\rfloor$ there is a position $i$ for which

~~~math
           \frac{\#\text{pairs}}{n^j}\gg1                            \tag{9}
~~~

in the experiment of (8) on the whole list. This count requires no growth hypothesis.

Use independent Poisson counts $`X_i`$ of mean $u=\ln2$. Denote the sum of the weighted counts by $Y$. Let $`B_i=\mathbf1_{\{X_i>0\}}`$, so $B$ consists of independent fair bits. Let $h$ be the entropy in nats of their weighted sum. The extras $`X_i-B_i`$ have mean $v=u-1/2$. By the geometric entropy bound at this mean,

~~~math
         \mathsf H(Y)\le \min(n\ln2,h+ng),\qquad
         g=(1+v)\ln(1+v)-v\ln v <0.54.
~~~

We also have $\mathsf H(Y\mid B)\ge\rho h$ where $`\rho=2\Pr(X_i=2)=u^2/2`$. Indeed split off a mass $\rho$ at each position, on which the count is equally likely to be one or two. This is possible since $`\Pr(X_i=1)\ge\Pr(X_i=2)`$. Disclose the selected positions and all remaining counts. The indicators $`B_i`$ are determined and the only randomness left is a fair bit at each selected position. The mean entropy of the weighted sum on this random set is at least $\rho h$. To see this, add bits in a fixed order. When a bit is included, its entropy increment is at least the increment with all previous bits included, since the latter adds independent noise in estimating the new bit from the sum. Each bit is included with probability $\rho$.

Consequently

~~~math
      \mathsf H(B\mid Y)
          \ge n\ln2+\rho h-\min(n\ln2,h+ng)
          \ge \rho n(\ln2-g).
~~~

Disclosing $`K=\sum_i X_i`$ costs $O(\ln n)$ by the same geometric bound. At fixed $K=k$ the counts have exactly the ordinary word law. Let $f(k)$ be the conditional entropy of the occupied set given the sum for $k$ draws. Then $\mathbb E f(K)\gg n$.

Adding a draw changes $f$ by at most $\ln n$ in absolute value. In fact, disclosing the last draw costs at most $\ln n$ and recovers the earlier sum. With it disclosed the new occupied set is determined by the earlier one, and conversely one extra bit recovers the earlier set. Hence $f(k)-\ln 2\le f(k+1)\le f(k)+\ln n$. Since $`\mathbb E|K-j|=O(\sqrt n)`$, this proves $f(j)\gg n$. Some bit has conditional entropy bounded below by an absolute positive constant, so by concavity of binary entropy its mean smaller posterior probability is bounded below as well. This proves (9).

At the lower length $j=\lceil ns\ln2/A\rceil$ with $A\to\infty$ on the prime inputs, the [positive count for the whole word](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) already gives a matching at some site of fraction at least $(1-o(1))(j/n)(\ln A)/A$. Indeed choose $i$ with $`r_{j,i}`$ at least the average. The contribution $`\sum_{d\ge2}ta_d`$ is at most $`\mathbb E(N_i-1)_+\le t^2/2`$, and the maximum fraction of pairs is at least $`ta_1`$. This length is still above the range of (8).
