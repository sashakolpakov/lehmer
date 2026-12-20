# Counting the sets of shifts that cover little of the cycle

Small covers are rare among uniform sets of shifts. The same is true among sums of independent sets, with an exponent that can count the choices in **all** factors at once. Nevertheless, to prove a uniform lower bound it suffices to handle sums of arbitrarily many factors, widely separated in scale and with small additive energy even after allowing errors from all preceding scales.

## The two estimates

Use the [covering problem on the cycle of positions](the-sum-of-a-returning-list-and-a-set-of-positions.md#a-covering-problem-on-the-cycle-of-positions). At an $m$-bit prime $p$, take $x$ of order at least $m$ and sample an ordered pair of lists $L,R$ of $j$ indices in $[0,m)$ uniformly subject to
$\sum_{s=1}^j x^{L_s}=\sum_{s=1}^j x^{R_s}\bmod p$.
Write $I$ for the set of indices on the left and use $\mathbb E_j$ for expectation over returning pairs. Let $M_j$ be the probability of a return before conditioning, with $M_0=1$. Put

~~~math
        1\le j\le m/2,\qquad \rho=j/m,\qquad
        b=\lceil m/j\rceil,\qquad v=M_j/M_{j-1},\qquad
        \Psi(B)=\frac1m\mathbb E_j|I+B|.
~~~

All sums of sets are in $\mathbb Z/m\mathbb Z$ unless specified otherwise. For a uniform $b$-subset $B$ and any $0<t\le1$,

~~~math
           \boxed{\displaystyle \Pr_B(\Psi(B)\le t)\le(Ct)^b .}       \tag{1}
~~~

More generally, fix $k\ge1$, take $\prod_{i=1}^k n_i=b$, and sample independent uniform subsets $X_i$ of sizes $n_i$. Write $B=X_1+\cdots+X_k$. The sum is called proper if all $b$ tuples give distinct points. With $n_{\min}=\min_i n_i$ and $N=\sum_i n_i$,

~~~math
 \boxed{\begin{aligned}
     \Pr(\Psi(B)\le t)&\le (C^k t)^{n_{\min}},
     \\ \Pr(\Psi(B)\le t,\ |B|=b)&\le (C^k t)^N
                     &&\text{if } n_{\min}\sqrt v\ge1/10 .
 \end{aligned}}                                                       \tag{2}
~~~

The constants are absolute. The second line bounds a joint probability under the original sampling law. For two factors with size ratio between $1/2$ and $2$, its numerical hypothesis is automatic since $v\ge\rho/(2e)$ and $\rho b\ge1$. The hypothesis also holds on all the examples needed for the reduction below.

## A small set of translates determines where the others can lie

For a fixed nonempty set $A$ and a uniform $n$-subset $X$, assume $n|A|\le 3m/2$. Define $R=|A+X|/(n|A|)$. We claim

~~~math
                \Pr(R\le u)\le(Cu)^n \qquad (0\lt u\le1).               \tag{3}
~~~

On this event scan $X$ in any order, starting with $S$ empty. Admit $h$ to $S$ if $A+h$ adds at least $|A|/2$ new points to $A+S$. At the end $s=|S|\le2un$, and $X$ is contained in

~~~math
           D(S)=\{h:|(A+h)\cap(A+S)|\ge |A|/2\}.
~~~

Indeed this holds both for the admitted translates and for those rejected. Summing the intersection sizes over $h$ gives $|A||A+S|$, so $|D(S)|\le 2|A+S|\le3um$. Reveal a uniform ordered sample without replacement at the $s$ seed locations first. For each of the at most $2^n$ choices of locations, if $|D(S)|\le3um$ then the probability that all remaining points belong to $D(S)$ is at most $(3u)^{n-s}$ since $S\subseteq D(S)$. For $u<1/3$ this gives $2^n(3u)^{(1-2u)n}\le(Cu)^n$ since $u\ln(1/u)$ is bounded. Increasing $C$ covers the rest.

We use the following consequence of the [two-slot calculation (3)](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate). For every fixed set $U$ of size $r\ge1$,

~~~math
     \mathbb E_j|I+U|\gg
         \frac{jr}{1+\rho r/\sqrt v}.                                  \tag{4}
~~~

Indeed the number of slots in a uniform translate of $-U$ has mean $\mu=\rho r$ and second moment at most $\mu+2\mu^2/\sqrt v+2\rho\mu/v$ for $j\ge2$. Use $v\ge\rho/(2e)$ and Cauchy–Schwarz. The case $j=1$ follows immediately. In particular $\mathbb E_j|I|\ge c_0 j$ for an absolute $c_0>0$, so $|I|\ge c_0j/2$ with probability at least $c_0/2$.

Fix any tuple of factors with $\Psi(B)\le t$. By Markov's inequality, with probability at least $c_0/4$ over the lists we have both $|I|\ge c_0j/2$ and $|I+B|\le 4tm/c_0$. Conversely fix any such large $I$ and reveal the independent factors in order. Put $A_0=I$, $A_i=A_{i-1}+X_i$ and $R_i=|A_i|/(n_i|A_{i-1}|)$. At each step $n_i|A_{i-1}|\le jb\le3m/2$. Conditional on preceding factors, (3) applies and $R_i\ge1/n_i$.

For $s=n_{\min}$ the conditional moment of $R_i^{-s}$ is at most $C_1^s$. To see this, integrate the tail of $R_i^{-1}$ from $C$ to $n_i$, using $(C/u)^{n_i}$ there and treating the interval as empty when $n_i\lt C$. If $n_i\ge2s$ the integral of $s u^{s-1}(C/u)^{n_i}$ is at most $C^s$. Otherwise it is at most $s C^s\ln(2s)$, which is also absorbed by $C_1^s$. Now $|I+B|=b|I|\prod_i R_i$. Iterated conditioning and Markov's inequality give the first line of (2) after averaging over the lists and absorbing constants. This includes (1).

## Counting all factors simultaneously

Assume $n_{\min}\sqrt v\ge1/10$ and fix a tuple giving a proper sum with $\Psi(B)\le t$. By the [first term of (2) for the covering problem](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate), $t\gg\sqrt v$. Thus $1/n_i\ll t$.

Put $a=t^{1/(2k)}$ and choose independent uniform subsets $S_i\subseteq X_i$ of sizes $s_i=\lceil a n_i\rceil$. Define

~~~math
       U_i=\sum_{h\ne i} S_h,\qquad J_i=I+U_i,\qquad
                       J=I+\sum_h S_h .
~~~

The empty sum is $\lbrace 0\rbrace$. The sum defining $U_i$ is proper since the full sum is. We have $|U_i|=\prod_{h\ne i}s_h\le b/n_i$, so $\rho|U_i|/\sqrt v\le15$. Formula (4) gives $\mathbb E_j |J_i|\gg j|U_i|$ uniformly in the seeds.

From the seeds alone form the sets

~~~math
          D_i=\{x:\mathbb E_j |(J_i+x)\cap J|
                                  \ge\tfrac12\mathbb E_j|J_i|\}.
~~~

All of $S_i$ belongs to $D_i$. Since $J\subseteq I+B$ and $|J_i|\le j|U_i|$, summing over $x$ gives

~~~math
       |D_i|\le
          \frac{2\mathbb E_j(|J_i||J|)}{\mathbb E_j|J_i|}
                    \ll tm.                                          \tag{5}
~~~

Fix $I$ and the other seeds. For a point $y$, let $r$ count the $x\in X_i$ with $y\in J_i+x$. If $r>0$ then $y\in I+B$, and the probability that $y\notin J$ is at most $(1-r/n_i)^{s_i}\le e^{-ar}$. Thus the expected number of missed incidences at $y$ is at most $1/a$ since $r e^{-ar}\le1/a$. Summing over $y$, averaging over the lists and using the definition of $D_i$ gives

~~~math
      \mathbb E_{S_i}|X_i\setminus D_i|
         \le \frac{2tm}{a\,\mathbb E_j|J_i|}
         \ll \frac{tm}{a j\prod_{h\ne i}s_h}
         \le C_2\sqrt t\,n_i .
~~~

Consequently one choice of all seeds satisfies $`\sum_i |X_i\setminus D_i|\le C_2\sqrt t\,N`$. The total number of seed locations is at most $(a+O(t))N$. We count using ordered samples without replacement in each factor. Specify the seed locations and the exceptional locations in at most $4^N$ ways. Reveal all seeds, keeping only outcomes satisfying (5) with the absolute constant there. Expose all required nonexceptional locations before the exceptions. Since $S_i\subseteq D_i$, the conditional probability of all required hits is at most $(C_3t)^{N(1-C_4a)}$ for $C_3 t<1$, using the trivial bound if the exponent is negative. Finally $a\ln(1/t)\le2k/e$. This proves the second line of (2).

## A sufficient test on widely separated factors

Fix **any** integers $k\ge2$ and $R\ge 5$. Let $w(m)\to\infty$ arbitrarily slowly. In the covering problem it suffices to use only the following sets, where we form the sums initially in the integers.

* Take $n$ a power of two with $n\ge R$, $b=n^k\le\min(w(m),m^{1/3})$ and $j=\lceil m/b\rceil$.
* Take $X_1,\ldots,X_k$ of size $n$ in the nonnegative integers, with $B=\sum_i X_i\subseteq[0,\min(w(m),m^{1/3})]$.
* Write $`D_{i-1}=\sum_{h\lt i}\mathop{\mathrm{diam}}(X_h)`$, with $D_0=0$. Distinct points of $X_i$ are separated by more than $R D_{i-1}$. In addition require

~~~math
   \#\{(x_1,x_2,x_3,x_4)\in X_i^4:
        |x_1+x_2-x_3-x_4|\le 2D_{i-1}\}
                             \le n^3/R .                               \tag{6}
~~~

**Theorem.** Uniform exponential growth of the ordinary binary sums is equivalent to a positive lower bound on $\Psi(B)$ at all sufficiently large eligible inputs of this restricted test. This holds for each choice of $k,R,w$. The lower bound and threshold may depend on that choice.

The separation makes the sum proper by considering the largest coordinate at which two tuples differ. Moreover its additive energy, the number of ordered quadruples in $B$ with equal pair sums, is at most $b^3/R^k$. Indeed at the last coordinate at most $n^3/R$ quadruples can contribute by (6). For each choice the number of completions is at most the energy of the preceding sum, since the correlation of the pair-sum counts at any given shift is at most its value at zero by Cauchy–Schwarz. Induct starting with the singleton $\lbrace 0\rbrace$. The short interval ensures no wraparound for large $m$.

### Choosing factors in a set of available shifts

For fixed $k,R$ and all sufficiently large $n$, any finite set $D$ of nonnegative integers with $|D|\ge C_{k,R} n^k$ contains suitable factors. First choose pools $Y_i\subseteq D$ of size $l=\lceil 4Rn\rceil$ with the required separation, using their own diameters. This takes at most $c_{k,R}l^k$ available points, by the following induction.

For one pool take any $l$ points. For $k>1$ take a shortest closed interval containing $c_{k-1,R}l^{k-1}$ points of $D$, with integer constants and $c_{1,R}=1$. Let its length be $L$. Choose the earlier pools inside this interval by induction. No interval of length $L$ contains more than $c_{k-1,R}l^{k-1}$ points, since dropping the leftmost of any larger collection would contradict minimality. Pick the last pool greedily from left to right with spacing greater than $R(k-1)L$. Each choice removes at most $(R(k-1)+1)c_{k-1,R}l^{k-1}$ candidates, which proves the claim by choosing $c_{k,R}$ accordingly.

Thin each pool to a uniform $n$-subset. Test (6) using the larger diameters of the pools. Given three coordinates of a quadruple, the fourth is unique if it exists by the spacing. Thus at most $l^3$ quadruples are available. Those with four distinct coordinates contribute at most $n^4/l$ in expectation. Those with exactly three distinct coordinates number $O(l^2)$, since after specifying the repeated value and one singleton the last singleton is determined. They contribute $O(n^3/l)$ in expectation. Those using at most two distinct values contribute $O(n^2)$ even after any thinning. For fixed $R$ and sufficiently large $n$ the total expectation is below $n^3/R$. Choose a successful thinning separately in each pool. Earlier diameters can only decrease, proving (6).

### Why the restricted test suffices

The forward implication follows from the [uniform covering bound (4)](the-sum-of-a-returning-list-and-a-set-of-positions.md#bounds-uniform-in-the-prime), since $\lceil m/j\rceil=b$ for the prescribed sizes at large $m$.

For the converse suppose growth fails. Use the [prime realization and selection in the sparse test (8)](the-sum-of-a-returning-list-and-a-set-of-positions.md#testing-only-a-sparse-set-of-lengths). There are nontorsion units of degrees $d$ and log Mahler measures $H\to0$ for which we can realize their reductions at arbitrarily large eligible bit lengths $m$. Put $W=\min(w(m),m^{1/3})$ and choose the primes large enough that $d\ln(3m)=o(mH)$ and $d/H=o(W)$.

Fix $0<\tau<1$. Take the smallest power of two $n$ satisfying $n^k\ge 2/(\tau H)$. Thus $n\to\infty$ and $b=n^k\le W$ eventually. For the first factorial crossing $q=\min\lbrace i\ge1:(2i)^{2i}M_i\ge(2i)!\rbrace$ we have $2q\sim mH$. Passing to a subsequence gives $j/q\to\theta\in[\tau/2^k,\tau]$. In particular $n\sqrt v\to\infty$ since $v\ge M_j^{1/j}\ge M_q^{1/j}\ge e^{-2q/j}$ eventually.

By the [construction of the shifts attaining (5)](the-sum-of-a-returning-list-and-a-set-of-positions.md#finding-shifts-before-seeing-either-list) there is a deterministic set $D'$ of positive shifts of size at least $(1-o(1))/(2H)$ with maximum $o(W)$ such that the random set $A$ there satisfies
$\sup_{h\in D'}\mathbb E|A\triangle(A+h)|=o(m)$.
Take $D$ to be the sum of a sufficiently large fixed number $u$ of copies of $D'$. Its size is at least $u(|D'|-1)+1$, so we can ensure $|D|\ge C_{k,R}b$ by taking $u$ large in terms of $k,R,\tau$. Its maximum is still $o(W)$. Choose the factors from $D$ as above. All points of $B$ are sums of $ku$ original shifts, so all have the same vanishing normalized discrepancy by the triangle inequality. Also $B\subseteq[0,W]$ eventually.

The [formula (6) for the covered fraction](the-sum-of-a-returning-list-and-a-set-of-positions.md#from-conditional-entropy-to-the-size-of-the-sumset) now gives

~~~math
                    \Psi(B)\longrightarrow
                       \theta(1-e^{-1/\theta})\le\tau .
~~~

Since $\tau$ was arbitrary, the restricted test cannot have any positive uniform lower bound if growth fails.

Thus the estimates for random choices leave a specific obstacle. A proof that **every** proper sum satisfying the separation and energy conditions covers an absolute fraction on average would suffice. The counting estimates alone still permit exceptional tuples of that kind.

## What a random choice inside larger pools measures

There is a way to remove the search over the factors inside prescribed pools. Suppose $k\ge2$, $b=n^k=\lceil m/j\rceil$, and $Y_1,\ldots,Y_k$ are any sets of size $Ln$ for an integer $L\ge2$, with proper sum $Y$. Here $L$ denotes the enlargement factor, and $L_s$ continues to denote a left slot. Given a returning list and a uniform independent position $y$, put

~~~math
                   T=|I\cap(y-Y)|,\qquad Z=T/L^k .
~~~

The mean of $Z$ is $b\mathbb E_j|I|/m\asymp1$. Take independent uniform $n$-subsets $X_i\subseteq Y_i$ and write $B=\sum_i X_i$. Then

~~~math
 \boxed{\displaystyle
    \mathbb E_{I,y}\left|
      \Pr_X(y\notin I+B\mid I,y)-e^{-Z}
    \right|\ll
         \frac{k}{\sqrt n}
         +\frac{(1+1/n)^k-1}{\sqrt v}
         +\frac{\rho}{Lv}+L^{-k}.}                                   \tag{7}
~~~

In particular the error tends to zero whenever $k$ is fixed and $n\sqrt v,L\to\infty$. The bound is uniform in the size of the enlarged pools.

### Controlling the dependence of the hits

First retain each point of each pool independently with probability $1/L$, using independent choices across pools. Given $I,y$, there are $T$ tuples $u$ with $y-\sum_i u_i\in I$. Call these witnesses. A witness survives if all its coordinates are retained, an event of probability $p_0=L^{-k}$. Two witnesses are neighbors if they share a coordinate in the same pool. Each event is independent of the whole collection of its nonneighbors other than itself.

The probability of avoiding all events differs from $(1-p_0)^T$ by at most twice the sum of joint survival probabilities of unordered neighboring pairs. To verify this, add the events one at a time. In the step for an event $E$ replace avoidance of all earlier events by avoidance of just its earlier nonneighbors. The latter is independent of $E$. The two errors in the recurrence for avoidance are at most the sum over earlier neighbors $F$ of $\Pr(E\cap F)+p_0^2$, by the union bound. Each joint probability is at least $p_0^2$ and the earlier error propagates with factor $1-p_0$. This proves the comparison.

For two distinct tuples the probability over $I,y$ that both are witnesses is at most $2\rho^2/\sqrt v$, except for at most two nonzero differences of the two sums where it is at most $\rho^2/v$. Indeed, for a given nonzero difference $h$ we may count ordered pairs of distinct slots at offset $h$ and divide by $m$ for the uniform position. Apply the [bounds following the two-slot formula (3)](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate). If $j=1$ the joint probability is zero.

For $1\le s\lt k$ there are at most $\binom ks(L^k b)^2/(Ln)^s$ ordered pairs of tuples sharing exactly $s$ coordinates. Each has joint survival probability $L^{-2k+s}$. Summing gives the second error in (7), since $\rho b\le3/2$. By properness there are at most $2L^k b$ ordered pairs at the exceptional differences, and joint survival for distinct tuples is at most $L^{-k-1}$. This gives the third error. Finally $(1-p_0)^T$ differs from $e^{-p_0 T}$ by $O(p_0)$ uniformly in $T$, by $0\le-\ln(1-p_0)-p_0\le 2p_0^2$ and boundedness of $u e^{-u}$.

To pass to fixed sizes use an independent uniform ordering in each pool. Take the first $n$ entries for the fixed choice and the first $N_i$ for the independent retention law, with independent $N_i$ of distribution $`\mathop{\mathrm{Bin}}(Ln,1/L)`$. For each tuple, switch the pools one at a time. Its survival indicator changes with probability at most
$\sum_i L^{1-k}\mathbb E|N_i-n|/(Ln)\le kL^{-k}/\sqrt n$.
A union bound over the $T$ witnesses and $\mathbb E T\le(3/2)L^k$ give the first error in (7).

### An equivalent lower bound on a proportion of translates

Fix $k,R,w$ as in the separated test. Take $j,b,n$ as there, but impose separation and (6) now on the **pools** $Y_i$ with $Ln$ in place of $n$ in (6). Require $Y\subseteq[0,\min(w(m),m^{1/3})]$. The following assertion is equivalent to uniform growth.

> There exist constants $c>0$ and $K$ such that for every sufficiently large eligible input and all these choices with $n\ge K$ and $L\ge K$,
> $\Pr_{I,y}(T\ge c L^k)\ge c$.

Under uniform growth, the full covering theorem supplies a constant lower bound on $\Psi(B)$ for every choice of the $n$-subsets. Given $I,y$, the expected number of surviving witnesses is $Z$ by the individual inclusion probabilities. Thus $\mathbb E(\min(1,Z))\gg1$ by the union bound. Since $\min(1,Z)\le c+\mathbf1_{Z\ge c}$, the assertion follows.

If growth fails, repeat the selection in the separated test at fixed $\tau$, keeping $\theta\in[\tau/2^k,\tau]$ on the chosen subsequence. We can take $L\to\infty$ sufficiently slowly and choose pools of size $Ln$ satisfying all these conditions, with all shifts in their sum having vanishing normalized expected discrepancy. Indeed for each fixed $L$ the construction needs only $C_{k,R}L^k b$ available shifts. A sufficiently large fixed number of sums of $D'$ supplies these shifts with maximum $o(W)$ and the same discrepancy property. Taking successively larger fixed $L$ along a diagonal subsequence proves the claim.

In fact the count recovers the random set $A$ from the [localization theorem (2)](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#localization-and-the-common-sum). On the selected pools we have

~~~math
  \boxed{\displaystyle
      \mathbb E_{I,y}\big[(Z-\theta^{-1}\mathbf1_A(y))^2\big]\to0,
                  \qquad \mathbb E_{I,y} Z^2\to1/\theta .}             \tag{8}
~~~

Here we choose $A$ by maximizing the number of left entries it contains as in that theorem, and take the expectation over the full returning pair and $y$ if needed.

By the [adjacent ratio limit (11)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing) we have $v\to\theta^2$. The expected number of equal pairs of slots on the left is $O(j^2/(m\sqrt v))=o(j)$ by the zero-offset case of the two-slot estimate. Thus $\mathbb E_j|I|=j-o(j)$. Use all translates by $-h$, $h\in Y$, of all deterministic candidates for $A$ as tests in the localization theorem. Their number is still $\exp(o(j))$ since $\ln m=o(j)$. The discrepancy property gives $\mathbb E_j|A\cap(A-h)|=\theta m+o(m)$ uniformly for $h\in Y$. Consequently $\mathbb E_j|(I+h)\cap A|=j-o(j)$ uniformly, by localization and the estimate on repeated slots. It follows that

~~~math
        \mathbb E_{I,y}[Z\mathbf1_A(y)]
             =\frac1{mL^k}\sum_{h\in Y}\mathbb E_j|(I+h)\cap A|
                           \to1 .
~~~

For the upper bound consider any pool sum $Y\subseteq[0,W]$ with $W\le m^{1/3}$. For $j\ge2$ and $0<h\le W$ the estimate for the pair of slots sharpens to

~~~math
       m\,\Pr_j(L_2-L_1=h\bmod m)
                   \le \frac1{\sqrt v}+\frac{h}{mv}.
~~~

Indeed $1+x^h\ne0$ by the order assumption for large $m$, so the nonwrapping piece in the [two-slot calculation (3)](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate) contributes at most $1/\sqrt v$ by itself. The other piece is a sum of only $h$ phases divided by $m$, which gives the second term by absolute values. Negative offsets have the same bound with $|h|$. Sum over the distinct ordered pairs of shifts in $Y$, and bound the single-site terms by $\mathbb E T\le \rho b L^k$. This gives

~~~math
        \mathbb E Z^2\le \rho b L^{-k}
                +(\rho b)^2\left(\frac1{\sqrt v}
                                    +\frac W{mv}\right).              \tag{9}
~~~

For the selected pools $\rho b\to1$, so the upper limit is at most $1/\theta$. Expanding the square in (8) using $\Pr(y\in A)\to\theta$ proves both claims.

Thus $Z$ converges in distribution to $(1-\theta)\delta_0+\theta\delta_{1/\theta}$. For any proposed $0<c<1$ choosing $\tau\lt c$ gives a limiting probability at most $\tau$ of $T\ge c L^k$. This proves the converse for the proportion of translates.

### A strict saving in one second moment suffices

Keep the preceding pool conditions and let $m,n,L\to\infty$ at fixed $k,R,w$. The upper limit has only two possible values.

~~~math
  \boxed{\displaystyle
         \limsup \sqrt v\,\mathbb E Z^2
          =\begin{cases}
              0 &\text{under uniform exponential growth},
              \\ 1 &\text{if growth fails}.
            \end{cases}}                                             \tag{10}
~~~

Here the upper limit is over all allowed inputs and pools. Indeed (9) gives the upper bound one since $\rho b\to1$ and $W/(m\sqrt v)\to0$ by $v\ge1/(2eb)$ and $b\le m^{1/3}$. Formula (8) gives equality under failure.

For the other direction put $Q=q/m$ and $\alpha=v/\rho$. The [Gaussian estimate in the proof of (4)](the-sum-of-a-returning-list-and-a-set-of-positions.md#bounds-uniform-in-the-prime) gives, for arbitrary proper pools,

~~~math
      \mathbb E Z^2\ll L^{-k}
               +\frac{1+\ln(4e\alpha)}{Q\alpha}
                    \ll 1/Q .                                        \tag{11}
~~~

To check the normalization, replace $T$ by the larger count of slots in $y-Y$ with multiplicity. For $j\ge2$ the second factorial moment divided by $L^{2k}$ is bounded there by $(\rho b)^2/v$ times the tilted expectation of $m^{-1}\sum_y \left\lvert |Y|^{-1}\sum_{i\in y-Y} z_i\right\rvert^2$, where $z_i=\exp(2\pi\mathrm i\xi x^i/p)$. This last expectation is $O((D+m/|Y|)/(mQ))$, where the entropy $D$ is at most $(j-1)\ln(4e\alpha)$. Use $m/|Y|\le j$ and $\alpha\ge1/(2e)$. The single-slot contribution is $O(L^{-k})$.

Under uniform growth $Q\gg1$, and $v\ll\rho$ by the [consecutive moment bound (5)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#consecutive-moments-and-reinsertion). As $n\to\infty$ we have $\rho\to0$, which proves (10). The family is nonempty for arbitrarily large $n,L$ by applying the pool construction to an interval and then taking $m$ sufficiently large. One may take $x=2$, of order at least $m$ since $2^l-1<p$ for $l\lt m$.

Any fixed saving below one in (10) would suffice for growth. The averaging estimates do not yet rule out saturation for these pools.

### The same test without enlarged pools

For $B$ in the original separated test (6), set $T_B=|I\cap(y-B)|$. The upper limit in (10) is unchanged if we use

~~~math
                  \sqrt v\,\mathbb E[T_B(T_B-1)]                     \tag{12}
~~~

and take $m,n\to\infty$ with no enlargement parameter. The diagonal is removed here. Indeed (9) without the single-site term bounds the factorial moment at $L=1$, and (11) still bounds the full second moment there. This gives the upper bound one in general and the limit zero under uniform growth.

Under failure take the pools of (8) and sample uniform $n$-subsets independently inside them. Each ordered pair of distinct tuples survives with probability at least $(1-1/n)^k L^{-2k}$. In a coordinate with two different values this follows from $n(n-1)/(Ln(Ln-1))$, and in a shared coordinate the probability is $1/L$. Hence

~~~math
    \mathbb E_X\mathbb E_{I,y}[T_B(T_B-1)]
         \ge (1-1/n)^k L^{-2k}\mathbb E[T(T-1)]
         \longrightarrow 1/\theta
~~~

by (8) and $\mathbb E T=O(L^k)$. The sampled factors satisfy (6) with probability tending to one. Indeed the thinning calculation with pool size $Ln$ gives an expected count $O(n^3/L+n^2)$ per factor even with the larger diameters. Since the upper bound on the factorial moment is $1/\theta+o(1)$ uniformly over these samples, some admissible choices attain this limit. This proves the assertion for (12).

Thus a fixed saving on the average number of pairs of distinct hits, in the normalization (12), would suffice even when tested only on the separated sums with small additive energy.
