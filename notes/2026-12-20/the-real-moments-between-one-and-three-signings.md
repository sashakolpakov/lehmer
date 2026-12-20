# The real moments between one and three signings

For a random set of positions let $T$ count the ways to sign every selected power with zero sum and equally many signs of each kind. We determine the exponential rate of every real moment of $T$ between the first and third. Between one and two there is an interval of sizes on which two different densities of positions occur in the optimizing construction. Between two and three the same formula as for the integer moments holds without this extra interval.

## The rates

Take nontorsion algebraic units $\beta$ of degree $d$, with $H=\ln M(\beta)\to0$, $M=nH$ and $d\ln(6n)=o(M)$. For $V\subset[0,n)\cap\mathbb Z$ let

~~~math
      T(V)=\#\left\{\sigma\in\{-1,1\}^V:
                   \sum_{i\in V}\sigma_i=\sum_{i\in V}\sigma_i\beta^i=0
                                 \right\}.
~~~

All rates also hold in the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half), where ordinary binary equalities are preserved. Take even $k$ with $k/M\to\lambda\in(0,\infty)$. Write $\mathbb E_k$ for uniform sampling of a $k$-set and

~~~math
 Z_r(n,k)=\sum_{|V|=k}T(V)^r,\qquad
 F_r(\lambda)=\lim\frac1M\ln\mathbb E_k(2^{-k}T(V))^r,\qquad
 f(v)=v\ln\min(v,1)-\min(v,1).
~~~

**Theorem.** The limits exist. For $1\le r\le2$ we have

~~~math
 \boxed{\displaystyle
      F_r(\lambda)=(1-r)\lambda\ln2+
        \max_{\substack{x,y\ge0\\ x+y\le1}}
        \{\lambda\ln(x+2^{r-1}y)-x-ry\}.}                            \tag{1}
~~~

For $r\ge2$,

~~~math
 \boxed{\displaystyle F_r(\lambda)= r f(\lambda/r).}               \tag{2}
~~~

The [previous moment theorem](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law) proves the integer endpoints and all $r\ge3$. The [signability theorem](transferring-independent-probes-to-two-coloured-signings.md#statement) supplies $0<r\le1$ for $\lambda>1$. For $\lambda\le1$ we have $\ln Z_r=k\ln(2/H)+o(M)$ throughout $0<r\le2$, by squeezing between the successful set count and $Z_2$.

For $1<r<2$ put $c=2^{r-1}$ and $v=(r-1)/(c-1)$. Then $1<v<1/\ln2$ and $cv>r$. The maximizing densities in (1) are

~~~math
 (x,y)=
 \begin{cases}
   (\min(\lambda,1),0),&\lambda\le v,
   \\ (1-y,y),\quad y=(\lambda/v-1)/(c-1),&v\lt\lambda\lt cv,
   \\ (0,1),&\lambda\ge cv .
 \end{cases}                                                        \tag{3}
~~~

Indeed at fixed $x+cy=z$ the least cost $x+ry$ is $z$ up to one, then $1+v(z-1)$ up to $c$, since $r>c$. Maximize on those intervals. One consequence that we will use is

~~~math
       \lim_{s\downarrow0}\lim\frac1{sM}
                   \ln\frac{Z_{1+s}(n,k)}{Z_1(n,k)}=0
                                  \quad(\lambda\le1/\ln2).           \tag{4}
~~~

For strict inequality this follows from $v\to1/\ln2$. At equality, the right derivative of the maximized expression for $\ln Z_r$ on scale $M$ is the maximum of $(\lambda\ln2-1)y$ over $x+y=1$, hence zero. Indeed evaluate at any maximizer at one for a lower bound. For the upper bound take maximizers at $1+s$ and subtract the value of the objective at the same points at one. Limit points maximize at one and the difference quotients converge there by smoothness away from $x+y=0$.

## Entropy of the ordered signings

It remains to prove (1)–(2) for $m<r<m+1$, $m=1,2$. Write $t=r-m$. Sample $V$ proportionally to $T(V)^r$, order its $k$ positions uniformly, and on $V$ draw $m+1$ independent uniform valid signings. For $j=m,m+1$ let $W^{(j)}$ be the ordered word recording the position and the first $j$ signs. Then

~~~math
       \ln(k! Z_r(n,k))=
          (1-t)\mathsf H(W^{(m)})+t\mathsf H(W^{(m+1)}).             \tag{5}
~~~

Indeed each entropy is that of $V$ plus $\ln(k!)$ plus $`j\,\mathbb E\ln T(V)`$. Write $W=W^{(m+1)}$. Its entropy is at least $k\ln n-O(M)$ by (5), since $Z_r\ge Z_1$, the first moment is known and the entropy increases with $j$.

As in the [exchangeable block construction (6)](counting-signable-sets-between-the-first-two-moment-thresholds.md#the-entropy-of-a-short-sample-with-two-colours), take $A$ to be a prefix of $W$ of length $b$ and $B$ the following block of length $q$. For any fixed small $\kappa>0$ we can arrange that $b+q\le k/2$, $b/q\le\kappa$, $q/M$ is bounded below by a positive constant, and

~~~math
       h_b-h_{b+q}\le\kappa,\qquad
       h_j=\mathsf H(W_{j+1}\mid W_1,\ldots,W_j).
~~~

In detail $h_j$ decreases by exchangeability. It lies between $\ln n-O_\lambda(1)$ and $\ln(8n)$ through $k/2$ by the total entropy bound. Use more adjacent intervals than this bounded variation divided by $\kappa$, with endpoints in a geometric progression of sufficiently large fixed ratio, rounded to integers. The conditional law of the next letter given $A$ is denoted by $P_A$. Given $A$ the suffix is exchangeable.

For $j=m,m+1$ let $P_A^{(j)}$ project to the first $j$ signs with position retained, and let $S_j(B)$ be the vector of the corresponding $j$ signed sums on the block. Since the total vector is zero, this block sum is also determined by $A$ and the projected suffix following the block. Thus

~~~math
     \mathsf H(W^{(j)})\le b\ln(8n)+(k-b)\mathbb E\mathsf H(P_A^{(j)})
                                       -\mathsf H(S_j(B)\mid A).     \tag{6}
~~~

Here the prefix is recorded with all its signs. For the rest, bound the two group entropies by subadditivity and subtract at least the entropy of their common function. Each one-letter entropy on the right, in expectation, is at least $h_b-\ln4$, so replacing the first two terms by $k\mathbb E\mathsf H(P_A^{(j)})$ costs $O_\lambda(b)$.

## What each active direction contributes

Identify a sign vector up to overall sign by choosing its first coordinate positive. For each site $i$ call a direction active when its mass at $i$ under $P_A$ including both orientations is at least $a/n$, where $a>0$ is fixed and small. There are at most four directions per site. Write $s_i$ for their active count and $a_i$ for the number of different projections of the active directions onto the first $m$ coordinates. Set

~~~math
       c_s=
       \begin{cases}
            s,&m=1,
            \\ s-\binom{s}{2}/6,&m=2.
       \end{cases}
~~~

For an arbitrarily small error $\epsilon>0$ we use

~~~math
 \begin{aligned}
       \mathsf H(S_m(B)\mid A)&\ge H\,\mathbb E\sum_i a_i-\epsilon M,
       \\ \mathsf H(S_{m+1}(B)\mid A)&\ge
                           H\,\mathbb E\sum_i c_{s_i}-\epsilon M .
 \end{aligned}                                                       \tag{7}
~~~

We detail how to apply the [independent probe comparison (4)–(10)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available). For each of the two sums use the **full** letters as the input, with value equal to their signed vector projected onto the specified coordinates times $\beta^i$. Estimate (2) there follows by exchangeability and the bound on $h_b-h_{b+q}$. The proof of (4)–(9) there works with any input marginal. The embedding entropy bound for the sum with dummy slots is now at most $3M+o(M)$. For any list of full letters chosen given $A$ with individual mass at least $a/(2n)$, the entropy of independent probes on this list, conditional on $A$ and their Poisson counts, is therefore at most

~~~math
        \mathsf H(S_j(B)\mid A)+
           M\left(\kappa\theta+
                  O\left(\frac{\delta/\theta+L\sqrt\kappa}{a}\right)
                   +o(1)\right),\qquad \theta=q/M.
~~~

Use the [flagged coin theorem](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) with accuracy much smaller than $\epsilon$, obtaining $L$ on a further subsequence. Choose $\kappa$ small, then $\delta$ small relative to the resulting lower bound on $\theta$. The extraction suffices since we can start with any subsequence violating the desired moment upper bound.

For the first line of (7) use one representative full letter per projected direction per site, choosing the heavier orientation of one active lift. The projected directions are independent as vectors since there is only one or there are the two directions $(1,1),(1,-1)$. Their scalar sums can each be read off from the vector sum. The flagged coin theorem supplies their total charge. The same reasoning gives the second line for $m=1$.

For $m=2$ there are four directions $(1,\pm1,\pm1)$. Any three are independent and the unique dependence among all four up to scaling uses coefficients $\pm1$, by the parallelogram identity. Fix two of the four and let them span a plane. Take one letter for each active direction in the plane at each site. At sites with any active direction outside, also take **one** such outside letter. The quotient by the plane sends the two outside directions to the same scalar up to sign after normalization. The projection of the probe sum therefore has the entropy charge for all sites with an outside letter. The remaining conditional entropy is bounded below by conditioning on all outside coins, leaving the two independent directions in the plane. Thus the charge counts all active directions except for a loss of one at sites with both outside directions active. Average over the six choices of plane. At a site with $s$ active directions the loss averages $\binom{s}{2}/6$, proving (7).

## The one-letter estimate

Put $R_i=a_i^{1-t}s_i^t$ for active sites, zero otherwise, and $D_i=(1-t)a_i+t c_{s_i}$. Then

~~~math
  (1-t)\mathsf H(P_A^{(m)})+t\mathsf H(P_A^{(m+1)})
     \le \ln\left(2\sum_i R_i+32na\right)+O(a\ln(1/a)).             \tag{8}
~~~

Indeed the omitted letters have mass $z\le4a$. Expose whether the letter is omitted. Conditional on retention, both marginals have the same position law. At position $i$ their sign entropies are bounded by $\ln(2a_i)$ and $\ln(2s_i)$. Optimizing the position entropy plus the average of $\ln(2R_i)$ gives $\ln(2\sum_i R_i)$. Omitted letters cost at most $\ln(8n)$ each. Use concavity of log with weights $1-z,z$, and add the binary entropy of $z$.

Combining (5)–(8) and $\ln(k!\binom nk)=k\ln n+o(M)$ gives

~~~math
 \limsup\frac{\ln Z_r(n,k)-\ln\binom nk-k\ln2}{M}
   \le\max\left\{\lambda\ln\left(\frac1n\sum_i R_i\right)
                                    -\frac1n\sum_i D_i\right\}.      \tag{9}
~~~

On the right take the maximum over **all** probability distributions on the finitely many site types, using the displayed averages as notation for their means. To see the limit, first keep $16a$ added inside the logarithm and take the maximum before averaging in $A$. Then let all errors decrease to zero, with $a$ fixed before the block parameters. The maximizing mean of $R_i$ stays bounded away from zero by comparison with all sites active.

For $m=1$ let $x,y$ be the fractions of sites with one and two active directions. Then the two means are $x+2^t y$ and $x+(1+t)y$. This proves the upper bound in (1). For $m=2$ we have at every site

~~~math
             R_i\le\frac{2^{1+t}}{2+t}\,D_i .                       \tag{10}
~~~

For $s=4$ there is equality, and for $s=1$ the factor is at least one. For $s=2,3$ use $a_i=2$ except for the additional possibility $s=2,a_i=1$. In the case $a_i=2$ the log ratio of the right side to the left starts at zero at $t=0$ and has derivative

~~~math
        \ln(4/s)+\frac{c_s-2}{2+t(c_s-2)}-\frac1{2+t}.
~~~

This is positive for $s=2$ by $\ln2>1/11+1/2$, and for $s=3$ by $\ln(4/3)>1/4$ and $(c_s-2)/(2+t(c_s-2))=1/(4+t)$. When $s=2,a_i=1$ the derivative is $(5/6)/(1+5t/6)-1/(2+t)>0$. The zero site is immediate.

The mean $d'$ of $D_i$ is at most $2+t=r$. By (10) the right side of (9) is bounded by the maximum of $\lambda\ln(2^{r-1}d'/r)-d'$ over $0<d'\le r$. Take $d'=\min(\lambda,r)$. After subtracting $(r-1)\lambda\ln2$ we obtain (2) as an upper bound.

## Attaining the two bounds

For $r\ge2$ use an initial interval of relative length $w=\min(1,\lambda/r)$, rounded down to whole sites. Its chance of containing $V$ has log $k\ln w+o(M)$. Within it the first moment of $2^{-k}T$ has log $-wM+o(M)$ since $k/(wM)\to\lambda/w\ge1$, using the [first moment formula](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law). Jensen at order $r$ gives the lower bound $k\ln w-rwM+o(M)$, as required.

For $1<r<2$ take the optimal $x,y$ in (3). Put $z=x+cy$. Use two disjoint consecutive intervals of lengths $\lfloor xn\rfloor,\lfloor yn\rfloor$. Omit any zero interval. Allocate the $k$ positions in even counts $k_1,k_2$ proportional to $x,cy$, rounded by a bounded amount. On either nonempty interval the ratio of count to length times $1/H$ has limit at least one by (3). Independent valid signings there combine into a valid signing of the whole set. On the first interval use $T^r\ge T$ and on the second use Jensen at order $r$. With $n_1,n_2$ the two lengths, this gives

~~~math
 \ln Z_r(n,k)\ge
       \ln\left(\binom{n_1}{k_1}\binom{n_2}{k_2}\right)
          +(k_1+rk_2)\ln2-(x+ry)M+o(M).
~~~

The log binomial product minus $\ln\binom nk$, plus $k_2\ln c$, is $k\ln z+o(M)$ by Stirling and the chosen proportions. This proves (1).

The right derivative at order two now determines [the exact threshold for exponential loss among disjoint pairs](the-exact-cost-of-many-pairs-with-the-same-union.md#the-threshold-and-the-rate). The proof of the matching lower bound also uses (4).
