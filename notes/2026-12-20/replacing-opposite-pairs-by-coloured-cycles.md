# Replacing opposite pairs by coloured cycles

## A lower bound for all primes

Take the [colouring experiment](colouring-returns-of-noncancelling-pairs-in-windows.md#a-comparison-of-two-counts) at an $m$-bit prime $p$ and $x$ of order at least $m$ modulo $p$. Put $4\le b\le m/6$ and $j=6\lfloor m/(6b)\rfloor$. Each of $j$ independent uniform windows of length $b$ on the cycle of $m$ positions supplies two independent uniform positions $a,c$ in order, giving a directed edge of value $x^a-x^c$. Use representatives in $[0,m)$.

Write $N_l$ for the probability that $l$ steps use distinct endpoints within each edge and have total value zero. Write $`N'_l`$ when opposite edges are also forbidden, and put $`N_0=N'_0=1`$. Under the conditional law counted by $N_j$, let $T_k$ count colourings of the slots in $k$ labelled colours such that every colour sums to zero and no colour contains opposite edges. Let

~~~math
                w=\sqrt{N_j/N_{j-2}},\qquad u=bw.
~~~

**Theorem.** Suppose $b\to\infty$, $u\to\infty$, $j\to\infty$ and $k/u\to\lambda$ for a fixed $\lambda>0$. Then

~~~math
       \boxed{\displaystyle
          \ln\mathbb E T_k\ge\ln k+
             \left(\frac{11\lambda}{60}-\frac13-o(1)\right)
                                                   \frac j{u^2}.}     \tag{1}
~~~

Thus $\liminf k/u>20/11$ suffices for $\mathbb E T_k\ge1$, by monotonicity in $k$. At bounded $u$, any $k\to\infty$ suffices. These counting estimates also hold for differences of arbitrary labels in any finite abelian group.

**Consequence for powers in the prime cycle.** Suppose $k\to\infty$ and $b\to\infty$. At all inputs with $\mathbb E T_k<1$,

~~~math
     \boxed{\begin{aligned}
         \frac{11k}{20u}+\frac{3u^2\ln k}{j}&\le 1+o(1),
         &\ln m&\gg k^{1/3}\ln k .
     \end{aligned}}                                                  \tag{2}
~~~

In particular $u\ge(11/20-o(1))k$ and $j\ge (9801/1600-o(1)) k^2\ln k$. If also $k\ge b^\epsilon$ for fixed $\epsilon>0$, then $\mathop{\mathrm{ord}}_p x\gg mk$ and there is a nontorsion algebraic unit reducing to $x$ at this prime, of degree $d$ and log Mahler measure $H$ with $H+d/m\ll1/k$. In this range the [test with a growing number of colours](colouring-returns-of-noncancelling-pairs-in-windows.md#a-prescribed-growing-number-of-colours) holds when either $\ln m\le c k^{1/3}\ln k$ or $\mathop{\mathrm{ord}}_p x\le c mk$ for sufficiently small absolute $c>0$. The gain is the linear dependence on $k$ in the requirement on $u$. Just using disjoint triangles for the entire return would give $u\gg k^{1/3}$.

## Inserting directed cycles

For positions $a,c$ at cyclic distance $0<h<b$ let $W_{ac}=(b-h)/(mb^2)$, the probability of the edge $(a,c)$ before conditioning. Put $W_{ac}=0$ otherwise. Let $\omega_l$ be the sum, over simple directed cycles of length $l$ up to rotation, of the product of the edge probabilities. Then

~~~math
 \begin{aligned}
      \omega_2&=\tfrac12\mathop{\mathrm{tr}}W^2
                                  \sim\frac1{3mb},
      &\omega_3&=\tfrac13\mathop{\mathrm{tr}}W^3
                                  \sim\frac{11}{60m^2 b},
      \\ \omega_l&\asymp\frac1{m^{l-1}b}
                                  \qquad(l=4,5).
 \end{aligned}                                                        \tag{3}
~~~

Indeed $\omega_2$ is the sum of the squared weights over unordered pairs. For the trace of the cube, put the three vertices in cyclic order starting after the unique gap greater than $b$. The remaining two offsets are $0<v<z<b$. Scaling the offsets by $b$, the Riemann sum for $m^2 b\mathop{\mathrm{tr}}W^3$ tends to

~~~math
           6\int_0^1\int_0^t (1-s)(1-t)(1-t+s)\,ds\,dt
                         =11/20 .
~~~

For the other lengths there are $O(mb^{l-1})$ choices and each edge costs at most $1/(mb)$. Taking all vertices in an interval of length $\lfloor b/2\rfloor$ starting at the first gives the reverse bound.

Reserve colour one for a return counted by $`N'_v`$. Fill the remaining slots by $a_l$ cycles of length $l$ for $l=3,4,5$, each cycle monochromatic in one of the other $k-1$ colours. Require the cycles to be vertex disjoint from one another. They may use vertices of the first colour. Whenever $v+\sum_l l a_l=j$, the resulting contribution is at least

~~~math
      \boxed{\displaystyle
      \frac{N_j}{j!}\mathbb E T_k\ \ge
        \ \frac{N'_v}{v!}
        \prod_{l=3}^5\frac{((k-1)\omega_l)^{a_l}}{a_l!}
                     \exp\left(-\frac{C}b\sum_{l=3}^5 a_l\right).}   \tag{4}
~~~

To see this, at each choice at most $j$ vertices are forbidden. By translation invariance a given vertex lies in a fraction $l/m$ of the cycle weight, so the loss is at most $l/b$. Assigning each cycle to its slots has $l!$ possible orders, cancelling the factorial for those slots in the partition count. The remaining factorials account for indistinguishable cycles of each size. Recovery of the cycles uses connected components after removing colour one. Thus there is no overcount, and the contributions for distinct choices of the counts may be added.

Taking only triangles and $v=0$ gives $N_j\mathbb E T_k\ge(c(k-1)^{1/3}/b)^j$ by Stirling and $m/b\asymp j$. Also $N_j^{1/j}\le w$ by log convexity of the even moments. Indeed $N_l$ is the $l$-th moment of the real transform $\sum_{a,c}W_{ac}\chi(x^a-x^c)$ under uniform character. This proves the assertion at bounded $u$.

## The cost of excluding opposite pairs

Write $Y$ for the real transform above and $Z=bY$. Including the loops gives $Y+1/b$, an average of squared absolute values of window means. Thus $Z\ge-1$. Put

~~~math
        d\nu=\frac{Y^j}{N_j}\,d\Pr,\qquad
                     \mathbb E_\nu Z^{-2}=u^{-2}.                     \tag{5}
~~~

At a zero of $Z$ set the integrand to zero. The identity follows from the definition of $u$ and $j>2$. It will allow us to use the exact consecutive ratio even when $Z$ does not concentrate.

For the moment let $j\to\infty$ and suppose $k/u\to\lambda>0$ with $u\to\infty$. Put $V=bN_j^{1/j}$. By the triangle estimate after (4), we may suppose

~~~math
                V\ge c_\lambda u^{1/3-1/j} .
~~~

Indeed if this fails for sufficiently small $c_\lambda>0$, then $\mathbb E T_k\ge k2^j$, stronger than (1).

Set $z_0=u^{1/4}$ and $`G=\{Z\ge z_0\}`$. Since $Z\ge-1$, we have

~~~math
        \nu(G^c)+\int_{G^c} Z^{-2}\,d\nu
                 \le 2(z_0/V)^j\le u^{-j/24}                         \tag{6}
~~~

eventually. At each character write $q_a=\chi(x^a)$ and form

~~~math
       F(t)=\prod_{a\lt c}
          \left(e^{t W_{ac} q_a\bar q_c}
                    +e^{t W_{ac}\bar q_a q_c}-1\right),\qquad
       f_r=r![t^r]F(t).
~~~

At each unordered pair we allow just one orientation with any positive multiplicity, or neither. Thus $`\mathbb E f_r=N'_r`$. The coefficients are real. Uniformly for integers $0\le r\le j$,

~~~math
 \begin{aligned}
      f_r &\ge Y^r\exp\left(-\left(\tfrac13+o(1)\right)j/Z^2\right)
                                                          &&\text{on }G,
      \\ |f_r|&\le e^{Cj}(z_0/b)^r                        &&\text{on }G^c .
 \end{aligned}                                                        \tag{7}
~~~

To prove this, keep the second term in the [coefficient recursion for these edges](colouring-returns-of-noncancelling-pairs-in-windows.md#a-coefficient-bound-uniform-in-the-character). Direct expansion gives

~~~math
        \ln F(t)=Yt-\omega_2 t^2+\sum_{s\ge3} c_s t^s,\qquad
                         |c_s|\le C^s(mb)^{1-s}.
~~~

Indeed the quadratic term for an unordered pair is $-W_{ac}^2$, independently of the phases. The later bound follows by the coefficient estimate for the logarithm in a fixed small disk in $tW_{ac}$, using $\sum_{a<c}W_{ac}\le1$ and $\max W_{ac}\le 1/(mb)$.

On $G$ put $R_i=f_i/(Y f_{i-1})$, starting at $R_1=1$. Logarithmic differentiation gives for $i\ge2$

~~~math
       R_i=1-\frac{2\omega_2(i-1)}{Y^2R_{i-1}}
               +\sum_{s=3}^i\frac{s c_s}{Y^s}
                         \prod_{q=1}^{s-1}\frac{i-q}{R_{i-q}} .
~~~

While all previous ratios are at least $1/2$, the sum has modulus at most $C j^2/((mb)^2Y^3)\le C/(bZ^3)$ by a geometric series, using $j/(mbY)\le1/(bZ)$. The displayed quadratic correction is $O(Z^{-2})$. Induction gives $R_i=1+O(Z^{-2})$ and all ratios remain positive. Hence

~~~math
        \ln(f_r/Y^r)
          =-\frac{\omega_2 r(r-1)}{Y^2}
                   +O\left(j/Z^4+j/(bZ^3)\right).
~~~

Use (3) and $jb/m\to1$ for the lower bound in (7). On $G^c$ use the circle of radius $jb/z_0$. The linear term is bounded by $j$, and all higher terms together have modulus $O(j/z_0^2)$. Cauchy's coefficient bound and $r!\le j^r$ prove (7).

## A tangent inequality for the triangle count

Use (4) with $l=3$ cycles only. Sum over $0\le h\le L$ triangles, where $L=\max(1,\lfloor j/u^{1/8}\rfloor)$. Since $L=o(j)$ the first colour uses more than half the slots. It can thus be chosen in $k$ ways without ambiguity. We obtain

~~~math
      \frac{\mathbb E T_k}{k}
        \ge\frac{1}{N_j}\mathbb E\sum_{h=0}^L
              \frac{j!}{(j-3h)!}\frac{((k-1)\omega_3)^h}{h!}
                           e^{-Ch/b} f_{j-3h}.
~~~

By (7) the absolute contribution of $G^c$ on the right is at most

~~~math
       e^{Cj}(z_0/V)^j\sum_{h=0}^L\frac{(Cjk/z_0^3)^h}{h!}
                  \le e^{C'j}(z_0/V)^j u^{L/4}\le u^{-j/24}.
~~~

Here we used $k/z_0^3=O(u^{1/4})$, $L=o(j)$ and the lower bound on $V$. On $G$, use $j!/(j-3h)!\ge j^{3h}e^{-O(hL/j)}$ and (7). With $K(Z)=11 k j/(60Z^3)$ we get the lower bound for this part

~~~math
       \int_G e^{-(1/3+o(1))j/Z^2}
                      \sum_{h=0}^L\frac{((1-o(1))K(Z))^h}{h!}\,d\nu.
~~~

The tangent to $y^{3/2}$ at one, evaluated at $y=u^2/Z^2$, gives

~~~math
     K(Z)\ge B(Z)=\frac{11kj}{60u^3}
                 \max\left(0,\frac{3u^2}{2Z^2}-\frac12\right).
~~~

Uniformly on $G$, $B(Z)=O(j/u^{1/2})$, so $B(Z)/L=o(1)$. For a nonnegative $t$ we have $\sum_{h=0}^L t^h/h!\ge (1+t/L)^L$. Applying this with $t=(1-o(1))B(Z)$ bounds the truncated sum below by $\exp((1-o(1))B(Z))$.

Finally (5) and (6) give $`\int_G B(Z)\,d\nu\ge (1-o(1))11kj/(60u^3)`$. Jensen with $\nu$ conditioned on $G$ gives

~~~math
       \frac{\mathbb E T_k}{k}
          \ge \nu(G)\exp\left(
             \left(\frac{11\lambda}{60}-\frac13-o(1)\right)
                         \frac{j}{u^2}\right)-u^{-j/24}.
~~~

The discarded errors are negligible at the claimed precision since $u^{-j/24}e^{Cj/u^2}=o(j/u^2)$ for each fixed $C$. This proves (1).

## Consequences at the original prime

Let $D_l(b)$ denote the return probabilities with loops allowed and $w_l(b)=D_l(b)/D_{l-1}(b)$. We claim

~~~math
                        u\ll b\,w_{2j}(b).                            \tag{8}
~~~

Fill all slots with disjoint opposite pairs, using distinct unordered position pairs by excluding all previously used ones. Each exclusion costs at most $1/(mb)^2$ in the sum $\omega_2$, so the fractional loss at each stage is $O(j/(mb))=O(b^{-2})$. The resulting bound $`N_j\ge j!\,\omega_2^{j/2}e^{-O(j/b^2)}/(j/2)!`$ gives $N_j^{1/j}\gg1/b$. The transform for $D_l(b)$ differs from the one for $N_l$ by the constant $1/b$, so Minkowski gives $D_j(b)^{1/j}\le N_j^{1/j}+1/b\ll N_j^{1/j}$. Thus by the two log convexity bounds,

~~~math
                 w^j\le \frac{N_{2j}}{N_j}
                     \le C^j\frac{D_{2j}(b)}{D_j(b)}
                     \le (C w_{2j}(b))^j .
~~~

Here the last ratio uses nonnegativity of the transform with loops, an average of squared window means. This proves (8).

Since $m/b\le 2j\le 2m/b$, the [all-prime estimates (1) and (8)](a-logarithm-free-bound-for-consecutive-returns-at-every-prime.md#a-bound-at-all-radii) give

~~~math
              u\ll\min\left\{
                 (\ln m/\ln\ln m)^3,\ \frac{\ln(e/Q)}Q\right\},
          \qquad Q=\frac1m\min\{i\ge1:(2i)^{2i}D_i(m)\ge(2i)!\}.
~~~

For $\mathbb E T_k<1$ we first have $u\gg k^{1/3}$ by the triangle estimate. Each pair of slots is opposite with probability $2\omega_2/w^2$ conditional on return, by deletion. Thus the union bound and the $k$ monochromatic colourings when there are no opposite slots give

~~~math
              1>\mathbb E T_k\ge k(1-O(j/u^2)).
~~~

Consequently $j\gg u^2$, so $j\to\infty$. Now (1) and monotonicity give $u\ge(11/20-o(1))k$. Indeed if $k/u$ exceeds $20/11$ by a fixed amount along a subsequence, apply (1) with a smaller integer palette whose ratio to $u$ tends to a fixed number strictly between those bounds.

To prove the first inequality in (2), pass to a subsequence on which $k/u$ converges. For a positive limit (1) gives the result directly. At limit zero we need just the $k$ monochromatic choices in the proof of (1). Here $V\gg k^{1/3}\to\infty$ since $\mathbb E T_k<1$. Set $z_0=V^{1/2}$ instead. Bounds (7) still hold, since the coefficient proof uses only $z_0\to\infty$. Then $\nu(G^c)$ and the absolute contribution of $G^c$ to $`N'_j/N_j`$ are at most $\exp(-c j\ln V)$. By Jensen on $G$ using (5),

~~~math
     \frac{\mathbb E T_k}k\ge\frac{N'_j}{N_j}
         \ge\nu(G)\exp\left(-\frac{(1/3+o(1))j}{u^2\nu(G)}\right)
                       -e^{-c j\ln V}.
~~~

Since $j\gg u^2$, this gives $3u^2\ln k/j\le1+o(1)$ as needed. Minimizing $3y^2/(1-11/(20y))$ over $y>11/20$ gives $9801/1600$ at $y=33/40$. Taking $y=u/k$ in (2) gives the claimed lower bound on $j/(k^2\ln k)$, since any bounded subsequential limit of this ratio requires $y$ bounded and bounded away from $11/20$.

The first term of the minimum in the bound for $u$ gives the bit length estimate in (2). The second gives $Q\ll\ln k/k$ by splitting at $Q=1/k$. If $k\ge b^\epsilon$, then $\ln(m/(2j))\le\ln b\le\exp(c/Q)$ eventually for every fixed $c>0$. By the [polynomial estimate (3)](a-logarithm-free-bound-for-consecutive-returns-at-every-prime.md#a-bound-at-all-radii) applied to (8), there is a nontorsion algebraic unit $\beta$ reducing to $x$ at $p$ with $H+d/m\ll1/u\ll1/k$. Writing $R_x$ for the multiplicative order of $x$, the nonzero integer norm of $\beta^{R_x}-1$ is divisible by $p$ and has log absolute value at most $d\ln2+R_x H$. This proves the asserted order bound.

The comparison is still open at inputs where $u$ is large enough relative to the palette. The estimate identifies how far any such violation must extend in bit length and order.
