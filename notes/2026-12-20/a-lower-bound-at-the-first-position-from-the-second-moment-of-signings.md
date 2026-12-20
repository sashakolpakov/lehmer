# A lower bound at the first position from the second moment of signings

At twice the first factorial crossing, the second moment controls how far the selected positions can retreat from either end. The same estimate applies to any prescribed group of sites, including a group chosen after seeing the prime and the multiplier.

The proof splits a pair of signings into its agreement and disagreement sets. At least one side has size at least half the total. We compare that side to slightly smaller sizes, keeping the disjointness constraint. A comparison for two elementary symmetric polynomials saves the usual cost of order $k^2/n$ in the logarithm.

## The finite estimate

Take an odd $n$-bit prime $p$, a multiplier $x$ of order at least $n$, and positions $[0,n)$. Let $T(W)$ count all signings $\sigma_i=\pm1$ of a set $W$ satisfying

~~~math
                 \sum_{i\in W}\sigma_i=0,\qquad
                 \sum_{i\in W}\sigma_i x^i=0\bmod p .
~~~

Write $w(W)=2^{-|W|}T(W)$ and $A_t=\mathbb E_t w(W)$, with uniform sampling of $t$-sets. Use $w(\varnothing)=1$. Let $q$ be the first positive integer with $2q\le n$ for which

~~~math
           \frac{\mathbb E_{2q}T(W)}{\binom{2q}q}
                        \ge \frac{(2q)!}{(2q)^{2q}} .
~~~

Suppose $q$ exists and put $k=4q$, $h=k/2$, $a=k/n$. Define

~~~math
       M=A_k,\qquad B=\frac{\mathbb E_k w(W)^2}{M^2},
                     \qquad E=1+\ln B .
~~~

Let $\mathbb P_2$ weight a uniform $k$-set by $w(W)^2$ and normalize. Set $b_2=\mathbb P_2(0\in W)$ and $U=\min W$.

**Theorem.** There are absolute constants $c,C,\delta>0$ such that for every sufficiently large $n$ and every such input with $a\le\delta$, we have $M>0$ and

~~~math
   \boxed{\displaystyle
        \mathbb P_2(|W\cap R|\le c k d)
              \le \exp(CE-c k d^2),\qquad d=|R|/n}                    \tag{1}
~~~

for every $R\subseteq[0,n)$. In particular,

~~~math
   \boxed{\displaystyle
         \mathbb P_2(U\ge m)\le \exp(CE-c k(m/n)^2),\qquad
         \frac{b_2}{a}\ge\frac{c}{\sqrt{k(1+\ln B)}} .}              \tag{2}
~~~

Here $0\le m\le n$ is integral. Constants denoted by $c,C$ can change from line to line. All logarithms are natural.

For (2) apply (1) to $[0,m)$. Translation to the left shows that $\mathbb P_2(U=i)\le b_2$ for every $i$. Take $m$ to be the smaller of $n$ and $\lceil C_0 n\sqrt{E/k}\rceil$ with $C_0$ large enough. Then $\mathbb P_2(U<m)\ge1/2$, giving the lower bound. The same argument works from the right.

Along the [inputs forced by failure of uniform growth](two-signings-at-twice-the-first-factorial-crossing.md#one-finite-statistic), $\ln B=o(k)$ and $B\to\infty$. There (2) gives $n b_2\to\infty$, whereas translation by itself gives $n b_2\ge1$. It also bounds the scale of both escaping end gaps by $O_{\mathbb P}(n\sqrt{E/k})$. A positive constant lower bound for $b_2/a$ on the [restricted inputs of the four-count test](recovering-the-end-gaps-at-a-moving-integer-crossing.md#a-test-with-four-integer-counts) would imply uniform exponential growth. The bound in (2) still allows $b_2/a\to0$.

## Elementary symmetric averages

Sample a uniform frequency $\xi\bmod p$ and an independent uniform angle $\phi\bmod 2\pi$. Given them, sample independent signs $\epsilon_i$ with means $\cos(2\pi\xi x^i/p+\phi)$. Then

~~~math
                   \mathbb E\prod_{i\in W}\epsilon_i=w(W).
~~~

Indeed the angle imposes balance and the frequency imposes the congruence. For a pool $I$ and a list $X$ on it, let $F_t^I(X)$ be the average product of $X_i$ over a uniform $t$-subset. Write $F_{j,l}^I(X,Y)$ for the average of the product of $X_i$ on a $j$-set times the product of $Y_i$ on an $l$-set, using uniform ordered disjoint sets. Omit $I$ for the full pool. Thus $\mathbb E F_t(\epsilon)=A_t$. We write $A_t^I=\mathbb E F_t^I(\epsilon)$.

Fix $\eta=1/100$, then a sufficiently small absolute $\rho>0$, and finally take the upper bound $\delta$ on $a$ sufficiently small. We can take $k$ as large as needed. For fixed $q$, after revealing all but one position in a uniform disjoint pair of $q$-sets, at most one remaining position gives equality of sums. The probability is at most $1/(n-2q+1)$ since the powers are distinct. This excludes all bounded $q$ as $n$ grows.

We record three estimates, including the details needed when the list changes.

* Suppose $|X_i|\le1$ on a pool of size $m\ge n-3k$, and its mean has absolute value at most $3\rho$. Then for $\eta k/4\le t\le k$,

~~~math
                        |F_t^I(X)|\le e^{-100k}.                      \tag{3}
~~~

Indeed on the circle $|z|=t/(\rho m)$, the product of $1+zX_i$ has modulus at most $\exp(3t+t^2/(2\rho^2m))$ by squaring the factors. Divide the Cauchy bound for its coefficient by $\binom mt\ge(m/t)^t$. Choosing $\rho$ small enough and then $\delta$ small proves (3).

* Suppose two real lists in $[-1,1]$ on a pool of size at least $n-k$ have means at least $\rho/2$. On every remaining pool $I$ obtained by deleting $s$ more sites, all the averages $F_{j,l}^I$ with $j+l+s\le 2k$ are positive. The ratios on increasing either index by one within this range are between $\rho/8$ and $2$. This includes one list by taking the other index zero.

To prove it, induct on $j+l$. If $j>0$, average $`X_i F_{j-1,l}^{I\setminus\{i\}}`$ over $i\in I$ to obtain $F_{j,l}^I$. Separating out the possible uses of $i$ in the lower degree gives, with $m=|I|$,

~~~math
 \begin{aligned}
 F_{j-1,l}^I
  &=\left(1-\frac{j-1+l}{m}\right) F_{j-1,l}^{I\setminus\{i\}}
    \\ &\quad+\frac{j-1}{m} X_i F_{j-2,l}^{I\setminus\{i\}}
           +\frac{l}{m} Y_i F_{j-1,l-1}^{I\setminus\{i\}} .
 \end{aligned}
~~~

Omit terms with zero coefficient. By induction this is $1+O_\rho(a)$ times the first average on the right before its prefactor. Hence $F_{j,l}^I/F_{j-1,l}^I$ is the mean of $X$ on $I$ plus $O_\rho(a)$. Deletions have changed the original mean by $O(a)$. Interchanging the lists proves the other ratio and completes the induction. The same separation at degree $j+l$ shows that deleting one site changes the average by a factor $1+O_\rho(a)$ whenever the extra deletion is in range.

* For a sign list of positive mean $v\ge\rho/2$ the consecutive ratios on that pool are at most $v$. Indeed logarithmic differentiation of the product gives

~~~math
                (1-t/m) F_{t+1}^I=v F_t^I-(t/m)F_{t-1}^I .
~~~

The first ratio is $v\le1$, so positivity and induction give the assertion. In particular a deletion accompanied by a degree decrease satisfies

~~~math
                      F_t^I\le F_{t-1}^{I\setminus\{i\}}              \tag{4}
~~~

when the means stay at least $\rho/2$. To see this, separate out $i$. The unused term has average $`F_t^{I\setminus\{i\}}\le F_{t-1}^{I\setminus\{i\}}`$, and the used term has average $`X_i F_{t-1}^{I\setminus\{i\}}`$.

For even degrees orient the entire sign list to have nonnegative mean, preserving all the averages. Call the full list good if that mean is at least $\rho$. Write $u$ for one minus the oriented mean and $W_t$ for $F_t$ on the good event and zero elsewhere. Thus for even $\eta k/4\le t\le k$,

~~~math
              W_t\ge0,\qquad |\mathbb E W_t-A_t|\le e^{-100k}.
~~~

For even $D\ge0$ with both indices in range we have

~~~math
                     W_t\le e^{-Du} W_{t-D}.                         \tag{5}
~~~

## Using the exact first crossing

Stirling's bounds in the factorial test give $A_h\ge c e^{-h}$. Since the preceding test fails, $A_{h-2}\le C e^{-(h-2)}$. Thus (3) and (5) give $A_h\asymp e^{-h}$. Also $M\ge e^{-2k}$ for large $k$. Indeed on the good event the ratio proof above gives each consecutive ratio at least half the oriented mean, by taking $\delta$ small. As $F_h\le(1-u)^h$, we have $W_k\ge 2^{-k} W_h^2$. Use Jensen's inequality and (3).

Whenever $t$ is even, $\eta k/4\le t\le k$ and $I$ omits at most $k-t$ sites,

~~~math
                          A_t^I\ge M-2e^{-100k}\ge M/2 .              \tag{6}
~~~

For a good list, delete each missing site while lowering the degree by one as in (4). The oriented means remain at least $\rho/2$. Lower the degree further if necessary by the ratio bound. The initial and final degrees are even, so this common orientation preserves their values. For a list outside the good event apply (3) before and after deletion. This proves (6) without paying an error of order $k^2/n$ in the logarithm.

Write $Q(j,l)$ for the average $w(J)w(L)$ on uniform ordered disjoint sets of sizes $j,l$. Two fair signings of a common $k$-set agree on $J$ and disagree on $L$. Both are valid precisely when the first is valid on each piece separately, by addition and subtraction since $p$ is odd. Thus the [splitting identity](two-signings-at-twice-the-first-factorial-crossing.md#splitting-a-pair-of-signings) is

~~~math
          B M^2=\sum_{j\ {\rm even}}2^{-k}\binom kj Q(j,k-j).         \tag{7}
~~~

The normalized summands give the split law under $\mathbb P_2$ with two uniformly chosen successful signings. Conditional on the split sizes the ordered sets have density proportional to $w(J)w(L)$.

For every even $\eta k/2\le t\le h$ we claim

~~~math
            A_t\le C B M \exp\big(C(h-t)^2/k\big).                   \tag{8}
~~~

In (7) take the even $j$ in $[t-\sqrt k,t]$. Conditioning on $J$ and applying (6) gives $Q(j,k-j)\ge A_j M/2$. By (3), (5) and (6), $A_j\ge A_t/2$. The binomial mass of this band is at least $c\exp(-C(h-t)^2/k)$. Indeed Stirling's lower bound for each term is $c k^{-1/2}\exp(-C(h-j)^2/k)$ on this fixed interior range, by the quadratic upper bound for the binary entropy loss from its maximum. Summing proves (8).

In particular $M\ge c e^{-h}/B$. The probability that the smaller side of (7) has size less than $\eta k$ is at most

~~~math
                            C B e^{-c k}.                             \tag{9}
~~~

For $j<\eta k$ we have $Q(j,k-j)\le A_{k-j}\le C e^{-h}$ by (5). The binomial mass is at most $\exp(-k(\ln2-\mathcal H(\eta)))$, where $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$. Divide by $B M^2\ge c e^{-k}/B$ and use $\ln2-\mathcal H(\eta)>1/2$. The opposite tail is identical.

## Deviations of one sign list

For even $\eta k\le t\le h$ and $0\le x\le1$,

~~~math
         \mathbb E[W_t {\bf1}_{u\ge x}]
             \le C M\exp\big(CE+C(h-t)^2/k-c k x^2\big).             \tag{10}
~~~

Take $D$ to be the largest nonnegative even integer at most $\alpha k x$ for a sufficiently small fixed $\alpha>0$. By (5) and (8) the left side is at most

~~~math
               C B M \exp\big(C(h-t+D)^2/k-Dx\big).
~~~

Indeed $t-D\ge\eta k/2$. Use $(h-t+D)^2\le2(h-t)^2+2D^2$ and choose $\alpha$ so that $2C\alpha^2<\alpha/2$. This proves (10), including the rounding error.

Two integrated forms will be useful. For some fixed $c_1>0$ small enough and $C_1$ large enough, put $r=h-t$. Then

~~~math
 \begin{aligned}
   \mathbb E W_t e^{c_1 k u^2}
              &\le C M e^{CE+C r^2/k},
     \\ \mathbb E W_t e^{c_1 k (u-C_1 r/k)_+^2}
              &\le C A_t e^{CE}.
 \end{aligned} \tag{11}
~~~

For the first bound integrate (10) against $`2c_1 k x e^{c_1 k x^2}\,dx`$ and add $\mathbb E W_t$. For the second apply (10) at $x+C_1r/k$, taking the tail zero above one. The term $C r^2/k$ is absorbed by the square. Use (6) and $\mathbb E W_t\le A_t+e^{-100k}$.

## Keeping the two sets disjoint

For two sign lists $X,Y$ oriented to have means $1-u,1-v$ at least $\rho$, and $j+l\le k$, we have

~~~math
     \boxed{\displaystyle
         F_{j,l}(X,Y)
           \le F_j(X) F_l(Y)\exp\big(C(jl/n)uv\big).}                \tag{12}
~~~

With the two numbers of negative entries fixed, the left side depends only on the number $b$ of positions negative in both lists. Call its value $f(b)$. If $b>0$ there is also a position positive in both lists. Swap the two $Y$ signs at this pair. In the product of $1+X_i z+Y_i w$ the local pair of factors changes from $1-(z+w)^2$ to $1-(z-w)^2$. Thus for $j,l>0$,

~~~math
        f(b-1)-f(b)=
             \frac{4jl}{n(n-1)} F_{j-1,l-1}^{I}(X,Y),
~~~

where $I$ deletes the two sites. Indeed $F_{j,l}$ is the coefficient of $z^j w^l$ divided by $\binom nj\binom{n-j}l$. The positivity, deletion and consecutive ratio estimates above show that the right side is between zero and $C(jl/n^2) f(b)$. Both means are positive, so one can continue the swaps until $b=0$. It follows that

~~~math
                 f(0)e^{-C(jl/n^2)b}\le f(b)\le f(0).
~~~

Now randomly permute $Y$. The mean of $b$ is $nuv/4$, and the mean of $f(b)$ is exactly $F_j(X)F_l(Y)$ by averaging the $Y$ product first. Jensen's inequality gives (12). If either size is zero it is an equality.

In particular the exponent includes **both** deviations $u,v$. This matters when $k^2/n$ is large.

## Comparing the larger side to a smaller size

Take even $j=h-r\ge\eta k$, $l=h+r$, $r\ge0$. We prove for every even $0\le D\le k/4$ that

~~~math
     \boxed{\displaystyle
              \frac{Q(j,l-D)}{Q(j,l)}
                     \le C\exp\big(CE+C D^2/k\big).}                 \tag{13}
~~~

Use independent copies $X,Y$ of the auxiliary signs to express the numerator as $\mathbb E F_{j,l-D}(X,Y)$. The total contribution when either list is outside its good event is at most $e^{-100k}$ in absolute value. Indeed fix the sites of the other list first. On the remaining pool the absolute mean of the bad list is at most $3\rho$ and its degree at least $\eta k$, so (3) applies.

On the two good events orient the lists separately, which is allowed by evenness. By (12) and (5) the kernel is at most

~~~math
             W_j(X) W_{h-D}(Y)\exp(C a k u v-rv).
~~~

Use $u\le C_1r/k+(u-C_1r/k)_+$ and take $\delta$ sufficiently small. The exponent is at most

~~~math
                   c_1 k (u-C_1r/k)_+^2+c_1 k v^2.
~~~

Thus the second estimate in (11) for $X$ and the first for $Y$ bound the numerator by $C A_j M\exp(CE+C D^2/k)$, absorbing the negligible error by (6). Conditioning on $J$ gives $Q(j,l)\ge A_j M/2$ by (6), proving (13).

## The Fourier weight after conditioning on the smaller side

For the same $j,l$ let $J$ be a uniform $j$-set, $I=[0,n)\setminus J$, and take an independent auxiliary sign list $Y$. Orient its restriction to $I$ to have nonnegative mean $1-v$. The identity

~~~math
                    Q(j,l)=\mathbb E w(J) F_l^I(Y)
~~~

has a nonnegative integrand on $1-v\ge\rho$. For every $0\le x\le1$,

~~~math
     \frac{\mathbb E[w(J) F_l^I(Y)
                     {\bf1}_{1-v\ge\rho,\ v\ge x}]}{Q(j,l)}
                         \le C\exp(CE-c k x^2).                      \tag{14}
~~~

On the indicated event $F_l^I\le e^{-Dx}F_{l-D}^I$ by the ratio bound on that pool. We can include the rest of $1-v\ge\rho$ by positivity for the smaller degree. The remaining absolute error in the resulting expectation is at most $e^{-100k}$ by (3). Use (13), $Q(j,l)\ge M^2/4$ and the largest even $D\le\alpha kx$ with $\alpha>0$ small enough. This proves (14) by the same calculation as (10). In particular the ratio with just the good event in the numerator is at most $1+4e^{-96k}$, directly from (3).

## Counting visits to the prescribed sites

Fix $R$ with $|R|=dn$. Keep the split sizes as above and give $(J,L)$ the law proportional to $w(J)w(L)$ on disjoint sets of those sizes. For a small fixed $b>0$ it suffices to consider $J$ with $|J\cap R|\le bkd$. Write $R_0=R\setminus J$. Then $dn/2\le |R_0|\le dn$ for such $J$. For $0\le t\le\rho/4$ multiply the oriented sign at each site of $R_0$ by $e^{-t}$, obtaining a list $Y(t)$ on $I$. For fixed $J$,

~~~math
        \mathbb E_Y F_l^I(Y(t))
           =\mathbb E_{L\subseteq I,\ |L|=l} w(L)e^{-t|L\cap R|}.
~~~

The right average is uniform. The orientation on $I$ has no effect here since $l$ is even. If $1-v<\rho$, (3) applies to the changed list. Otherwise the changed mean is at least $\rho/2$. The consecutive ratios and deletion estimate for real lists give

~~~math
   -\frac{d}{dt}\ln F_l^I(Y(t))
        =\frac{l}{|I|}\sum_{i\in R_0}
              Y_i(t)\frac{F_{l-1}^{I\setminus\{i\}}(Y(t))}
                              {F_l^I(Y(t))}.
~~~

Each quotient in the sum is between two positive absolute constants. Thus the derivative with its displayed minus sign is at least $-C k d$. It is at least $c_2 k d$ for some $c_2>0$ whenever $v\le c_3 d$ with $c_3>0$ sufficiently small. Indeed there are only $v|I|/2$ negative signs in the whole pool, and the absolute values at the prescribed sites are at least $e^{-\rho/4}$.

Integrate up to $\theta\le\rho/4$, multiply by $w(J)$ and average over the indicated $J$. Applying (14) to the part with $v>c_3d$ gives

~~~math
 \begin{aligned}
   &\mathbb E_{j,l}\left[{\bf1}_{|J\cap R|\le bkd}
                                       e^{-\theta|L\cap R|}\right]
    \\ &\qquad\le 2e^{-c_2\theta k d}
              +C\exp(C\theta k d+CE-c_4 k d^2)+4e^{-96k},
 \end{aligned}
~~~

where $\mathbb E_{j,l}$ denotes the conditional law of the split and $c_4>0$. In using (14) we may drop the restriction on $J$ on the good event by positivity. The last term covers the bad event using (3) and $Q(j,l)\ge M^2/4$.

Multiply by $e^{b\theta k d}$ to bound the probability of $|(J\cup L)\cap R|\le bkd$. Take $b<c_2/2$ and $\theta=c_5 d$ with $c_5>0$ sufficiently small. This proves the bound in (1) for these split sizes. Exchange the pieces when the other one is smaller. Finally include the exceptional split sizes using (9), and absorb constant factors using $E\ge1$. This proves (1).
