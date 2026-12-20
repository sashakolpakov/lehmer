# Large cubes of representatives from simultaneous recovery

Let $A$ be the binary subset sums of a list of $n$ elements modulo an $n$-bit prime $p$. At each cap $j$ represent every sum in $jA$ by its digit vector in $[0,j]^n$ maximizing the same linear objective $w$ with rationally independent entries. All boxes below contain only integer points. Write $R_j$ for these representatives and put

~~~math
       g_j=\ln\frac{|R_{j+1}|}{|R_j|},\qquad
       D=\frac{\ln p}{\ln m}.
~~~

Take $U$ uniform on $R_m$. We study **simultaneous** replacements of its digits, extending the [one-coordinate result](full-coordinate-lines-through-a-representative-of-a-sum.md#simultaneous-exclusion-of-relations-of-any-support-size).

## Two sizes of cube

Suppose $m\to\infty$, $D/m\to\beta\in(0,\infty)$, and

~~~math
      g_j=(1+o(1))D/j
           \quad\text{uniformly for }c m\le j\le C m                  \tag{1}
~~~

for every fixed $0<c<C$. Fix $0<\epsilon<1/2$, put $h=\lceil\epsilon m\rceil$ and write $`J(u)=\{i:h\le u_i\le m-h\}`$.

* For any fixed integer $k\ge1$, with probability $1-o(1)$ the whole cube obtained by varying every $U_i$ on $J(U)$ independently by any integer from $-k$ to $k$ lies in $R_m$.
* With probability at least $\exp(-o(D))$ one can replace **every** digit on $J(U)$ independently by **any** digit from zero to $m$. At the same time each digit below $h$ may be moved anywhere between zero and its current value, and each above $m-h$ anywhere between its current value and $m$. Every resulting vector belongs to $R_m$.

In either assertion we can also require $|J(U)|\ge(1-2\epsilon-o(1))D$. All bounds are uniform over the choice of $w$, with the objective fixed before taking the random sum. In the second assertion (1) is used only through ratios of counts at fixed multiples of $m$.

Each of the boxes in these assertions maps **injectively** to sums. In the second assertion, moving the outer digits to their nearest endpoints gives a full face of the original digit cube inside $R_m$. By taking $\epsilon$ small, one obtains dimension arbitrarily close to $D$. We give finite estimates for both probabilities.

## Recovering a box

For $M>m$, every $v\in R_M$ gives a whole box in $R_m$,

~~~math
         \prod_i[\max(0,v_i-(M-m)),\min(m,v_i)]\subseteq R_m.        \tag{2}
~~~

Indeed an improvement at $u$ in this box would improve $v$ after adding $v-u$ to the competing vector. In each coordinate keep exactly $m+1$ labels from $0,\ldots,M$. For a representative using only retained labels, replace each digit by its rank starting at zero in that coordinate's list. This maps injectively into $R_m$ by (2), as in the [skipped-label injection (4)](poisson-counts-and-recovering-an-earlier-sum-after-skipping-digits.md#an-injection-after-omitting-a-prescribed-list).

If our rule for choosing random retained lists guarantees a property of every output $u$ for every realization, then

~~~math
   \Pr_U(\text{property})\ge
      \frac{|R_M|}{|R_m|}\,\mathbb E_V
        \Pr(\text{all digits of } V\text{ retained}\mid V),          \tag{3}
~~~

where $V$ is uniform on $R_M$ independently of the lists. This is the expected image size divided by $|R_m|$. We will design the lists so that the entire box (2) around every output has specified widths.

In both constructions take

~~~math
       a=\lfloor M/\ln M\rfloor,\quad I=\{a,\ldots,M-a\},\quad
       s=M+1-2a,\qquad K=\lfloor\ln p/\ln(a+1)\rfloor .
~~~

At most $K$ digits of $v\in R_M$ can lie in $I$. Indeed a collision among sums with digits from zero to $a$ on those positions gives a nonzero relation that could be added to or subtracted from $v$, with one sign increasing the score.

## High probability at fixed radius

Take $M=m+2k$, $\ell=h-a>k$, $h\le m/2$ and $k\ge1$. At each coordinate omit $k$ random labels from $[a,h-1]$ and $k$ from $[M-h+1,M-a]$, independently and uniformly without replacement in each interval. If $u_i\ge h$ then $v_i\ge u_i+k$, since all $k$ low omissions precede $v_i$. If $u_i\le m-h$ then $v_i\le u_i+k$, since all $k$ high omissions follow $v_i$. Thus $v_i=u_i+k$ on $J(u)$ and (2) contains the required centered cube.

Let $T$ count the digits of $V$ in the two omission intervals. Write

~~~math
       E=(K+s+1)\big(1-\exp(g_M-K\ln(1+1/s))\big).
~~~

The [uniform component bound (1)–(2)](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#the-finite-inequality) gives $\mathbb E T\le 2\ell K/s+E$. Indeed in a fixed reading order the uniform components on $I$ contribute at most $2\ell K/s$ in expectation, and all residual digits inside $I$ together have expectation at most $E$. The conditional retention probability in (3) is $(1-k/\ell)^T$. Jensen's inequality yields

~~~math
  \boxed{\displaystyle
   \Pr_U(\text{centered cube of radius }k)
           \ge\exp\left(\sum_{j=m}^{M-1}g_j-
           \left(\frac{2\ell K}s+E\right)\ln\frac{\ell}{\ell-k}\right).} \tag{4}
~~~

For example, suppose $g_j\ge(1-\delta)D/j$ from $m$ through $M$, with $0\le\delta\le1$ and $1\le k\le\epsilon m/4$. Then the probability is at least

~~~math
      \exp\left(-O_{\epsilon,\beta}\left(
          k\left(\delta+\frac{\ln\ln m}{\ln m}+\frac{k}{m}\right)
                               \right)\right) .                        \tag{5}
~~~

Indeed $K/s\le(D/M)(1+O(\ln\ln m/\ln m))$ and $E\ll_\beta D(\delta+\ln\ln m/\ln m)$ by $1-e^{-x}\le x$. Use $\ell\asymp_\epsilon m$, $\ln(\ell/(\ell-k))=k/\ell+O_\epsilon(k^2/m^2)$ and $\sum_{j=m}^{M-1}g_j\ge(1-\delta)2kD/M$. This proves the first assertion and also allows radii tending to infinity sufficiently slowly.

## The entire alphabet on all middle positions

Fix an integer $B>1/\epsilon$ and take $M=B m$, $b=\lceil m/B\rceil$. At every coordinate retain all labels outside $I$. Inside $I$ retain the following numbers of labels, uniformly without replacement, independently between coordinates and intervals.

| Source interval | Number retained |
| --- | --- |
| $[a,m-1]$ | $b-a$ |
| $[m,M-m]$ | $m-2b+1$ |
| $[M-m+1,M-a]$ | $b-a$ |

These choices are feasible for all sufficiently large $m$. Including the two outer intervals of forced labels, exactly $m+1$ labels remain. In particular the ranks $b,\ldots,m-b$ correspond to source digits from $m$ through $M-m$, so the output box (2) contains the full alphabet at every such rank. Lower ranks can all be pushed down to zero and higher ranks up to $m$. Since $b\le h$, this gives the second assertion's replacements, including the indicated one-sided motions.

Put

~~~math
     \rho=\min\left\{\frac{b-a}{m-a},\frac{m-2b+1}{M-2m+1}\right\}.
~~~

Each $v\in R_M$ survives with probability at least $\rho^K$. Thus

~~~math
       \boxed{\displaystyle
       \Pr_U(\text{entire alphabet and outer motions})
                           \ge\frac{|R_M|}{|R_m|}\rho^K .}             \tag{6}
~~~

Here $\rho=1/B+O_B(1/\ln m)$ and $K\le D(1+O_B(\ln\ln m/\ln m))$. If $\ln(|R_M|/|R_m|)\ge (\ln B-\delta)D$, the right side of (6) is at least $\exp(-D(\delta+O_B(\ln\ln m/\ln m)))$. Under (1) it is at least $\exp(-o(D))$.

## Counting the free positions

Write $s_h=m+1-2h$. For any $1\le q<s_h$, independently omit $q$ labels uniformly from $[h,m-h]$ in each coordinate at cap $m$. By the same injection down to $m-q$,

~~~math
   \Pr(|J(U)|\le t)\le
      \frac{|R_{m-q}|}{|R_m|}\left(1-\frac{q}{s_h}\right)^{-t}.      \tag{7}
~~~

Indeed the conditional survival probability is $(1-q/s_h)^{|J(U)|}$. Take $t=(1-2\epsilon-\eta)D$ for fixed $0<\eta<1-2\epsilon$ and $q=\lfloor\theta s_h\rfloor$ with $0<\theta<1$. Under (1) the logarithm of the bound in (7), divided by $D$, tends to

~~~math
    \ln(1-\theta(1-2\epsilon))-
           (1-2\epsilon-\eta)\ln(1-\theta)
                          =-\eta\theta+O(\theta^2).
~~~

Choose $\theta$ small in terms of $\eta$. The exceptional probability is exponentially small in $D$, so subtracting it from either recovery bound preserves the stated asymptotics. A diagonal choice lets $\eta$ tend to zero slowly.

## A simultaneous test on shifted relations

For every output in (6) fix $J=J(u)$ and put $e_i=0$ below $h$ and $e_i=1$ above $m-h$. For every $1\le d\le m$, the face with unrestricted digits on $J$ and fixed digits $d e_i$ elsewhere lies in $R_d$. To see this, start at cap $m$ with the desired free digits and endpoints $m e_i$ and use (2) down to $d$.

Consider now the list $1,x,\ldots,x^{n-1}$, numbered from zero, with $x\ne0$. Prescribe arbitrary signs $\sigma_i$ in advance. Use a generic objective prioritizing earlier digits lexicographically, preferring larger values at plus signs and smaller ones at minus signs. This is possible by choosing $|w_i|>m\sum_{j>i}|w_j|$ with the prescribed signs and rationally independent coefficients.

Take any integer polynomial $P=\sum_{l=0}^r c_l T^l$ with $P(x)=0$ modulo $p$, $c_0>0$, $r<n$ and $|c_l|\le m$. For every shift $0\le j<n-r$ there must exist an index $i=j+l$ outside $J$ with

~~~math
    \begin{cases}
      -\sigma_j c_l> u_i, &u_i\lt h,
       \\ \sigma_j c_l> m-u_i, &u_i>m-h .
    \end{cases}                                                       \tag{8}
~~~

Indeed adding the shifted coefficient vector multiplied by $\sigma_j$ improves the lexicographic score and preserves the sum. On $J$ one can choose initial digits to fit each increment into the box. On a low outer coordinate an initial value anywhere in $[0,u_i]$ is available, and on a high one anywhere in $[u_i,m]$ is available. A failure to fit the increment is exactly (8). This argument applies to **all** shifts, all such polynomials and all their positive integer multiples within the coefficient bound, with the same $u$.

For eligible power lists take $m=\lfloor n/\ln n\rfloor$. Failure of uniform exponential binary growth would provide inputs at every sufficiently large bit length satisfying (1) by the [pointwise consequence of maximal Abel growth](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#consequence-of-a-maximal-abel-average). Consequently it would suffice at infinitely many bit lengths to force, for every eligible input and some choice of objective, a fixed positive failure probability for the first assertion, or a probability at most $\exp(-cD)$ for the second with fixed $c>0$. One may require $|J(U)|\ge(1-2\epsilon-\eta)D$ with any fixed $\eta>0$ in both tests. The recovery bounds do not yet force such a contradiction.
