# Expansion by powers at every small rate

## A necessary condition in a finite cyclic group

Use [the bounded-digit experiment](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle). At width $n$ it selects a prime of bit length $n^2$, a multiplier $x$ of order at least $n^2$, and a symmetric set $T_n$ of residues containing zero. Write

~~~math
 \begin{aligned}
        W(l)&=\{z:x^i z\in T_n\quad (0\le i\le l)\},
        \\ v&=\ln|T_n|/n,\qquad S=\ln|W(n)|,\qquad a=S/(nv),
        \\ X_r A&=\bigcup_{i=0}^r x^i A .
 \end{aligned}
~~~

Thus $B(X_r A)$ allows $B$ summands, each with its own choice of shift and its own element of $A$. All the sets considered here contain zero.

**Theorem.** Suppose uniform positive exponential growth fails for ordinary binary subset sums. Fix $0<\alpha<1/3$ and put $\beta=(1/3-\alpha)/2$. Then for **every** sufficiently small $y>0$ there is a width $n$ with $y<v\le2y$, $S>0$, at which the following bounds hold simultaneously for $1\le B\le\lceil\exp(y^{-\alpha})\rceil$.

~~~math
 \boxed{\displaystyle
        \ln |B(X_r W(n))|\le S+r v(1-a)+O_\alpha(y^\beta S)
                                  \qquad(0\le r\le n).}               \tag{1}
~~~

For each intermediate window there is a two-sided estimate,

~~~math
 \boxed{\displaystyle
     \ln |B(X_r W(l))|=
       S+(n-l+r)v(1-a)+O_\alpha(y^\beta S)
        \quad\begin{gathered}
          0\le r\le\min(l,n-l),
          \\ B\ge2 .
        \end{gathered}}                                               \tag{2}
~~~

In (2) the same answer holds using only $W(l)+x^rW(l)$. Thus at every one of those window lengths, just two prescribed shifts give the log count for the whole interval of shifts up to the stated error. All estimates use the **same** width and multiplier throughout.

In particular take $\alpha=1/6$, $\beta=1/12$. Then for $A=W(n)$,

~~~math
        R=\lfloor y^{-11/12}\ln|A|/2\rfloor,\qquad
        B=\lceil\exp(y^{-1/6})\rceil
~~~

satisfy

~~~math
         \boxed{\displaystyle |B(X_R A)|\le |A|^{1+O(y^{1/12})}.}    \tag{3}
~~~

Here $R<n$ since $\ln|A|\le nv\le2ny$. A sufficient lower bound for a positive gap would be $|B(X_R A)|\ge |A|^{1+y^{1/13}}$ for the sets $A$ with $|A|>1$ at all the selected inputs in $y<v\le2y$, for even a sequence of $y$ tending to zero. The shift length grows faster than $\ln|A|$ by a power of $1/y$.

## Controlling all the window sizes at once

For an integer $B\ge1$ put

~~~math
    W^{(B)}(l)=\{z:x^i z\in BT_n\quad(0\le i\le l)\}.
~~~

Then $B W(l)\subseteq W^{(B)}(l)$. The [upper estimate (7)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#inverting-the-differences-gives-the-upper-bound) applies to $W^{(B)}(l)$ as well. In the inverse to the differences the only requirement on the added residue is membership in $BT_n$ at the times used. In fact it suffices that the shifted readings have representatives with projection norm at most $20000B\sqrt{D_n}$. Here $D_n$ is the degree at the selected fitting minimum $t_n$.

Keep the notation $\lambda_n=\ln(t_n/t_{n+1})$, $R_n=1-t_{n+1}/t_n$ and $V_n$ from the [error estimate (10)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions), taking instead $K=\max(4,\lceil t_n^{-\beta}\rceil)$ in the definition of $V_n$. Put

~~~math
    H_n=\max_{\substack{0\le l\le n\\1\le B\le\lceil\exp(4t_n^{-\alpha})\rceil}}
     \left|\frac{\ln|W^{(B)}(l)|}{\ln|T_n|}
                             -(1-l/n+l\lambda_n)\right| .
~~~

We have

~~~math
                    \sum_{n\ge N}H_n/n\ll_\alpha t_N^\beta.          \tag{4}
~~~

Indeed $\beta\le1/6$ so $K\le n^{1/3}$ eventually. The lower estimate uses $W(l)$, and (10) there bounds $H_n/n$ by a constant times

~~~math
           V_n+R_n/K+\frac{K D_n(t_n^{-\alpha}+\ln K)}{n^2t_n}.
~~~

At $l=0$ the same bound follows directly from (2) and (4) there. The last two terms are $O_\alpha(t_n^\beta R_n)$ by the cube root estimate since $1/3-\beta-\alpha=\beta$. Each $j$ occurs in $V_n$ for $O(jt_j^\beta)$ indices. The same summation by parts in (11) there proves (4). This argument uses the vanishing of $t_n$ under the hypothesis of the theorem.

## Selecting one input and comparing the sums

By the [short interval estimate (2)](the-abel-transform-and-short-intervals-for-consecutive-residues.md#a-pole-with-prescribed-residue-or-an-entire-function),

~~~math
           \sum_{y\lt v_n\le2y}\frac{a_n}{n}=\ln2+O(y^{1/6}),
            \qquad v_n=\ln|T_n|/n,\quad a_n=\ln|W_n(n)|/\ln|T_n|.
~~~

All such widths have $t_n\le3y$ for small $y$ and satisfy $\lceil\exp(y^{-\alpha})\rceil\le\lceil\exp(4t_n^{-\alpha})\rceil$. Hence (4) bounds the sum of $H_n/n$ over this interval by $O_\alpha(y^\beta)$. At the same time the [degree saving (9)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions) gives

~~~math
              \sum_{y\lt v_n\le 2y}
                    \frac{D_n\ln(1/y)}{n^2 t_n}\ll y^{1/3}
~~~

by summing $t_n^{1/3}R_n$ from the first width with $t_n\le3y$. Compare both sums to the positive mass $\sum a_n/n$. By discarding at most one quarter of that mass for each bound, we may choose one index with $a_n>0$ and

~~~math
                H_n\ll_\alpha y^\beta a_n,\qquad
          D_n\ln(1/y)\ll y^{1/3} S .                                 \tag{5}
~~~

In particular $S\gg y^{-1/3}\ln(1/y)$ on the selected examples.

At this width $|n\lambda_n-a|\le H_n$. The linear approximation defining $H_n$ therefore takes the following form uniformly on the desired range,

~~~math
           \ln|W^{(B)}(l)|=S+(n-l)v(1-a)+O_\alpha(y^\beta S).          \tag{6}
~~~

Every shifted sum in $B(X_r W(l))$ belongs to $W^{(B)}(l-r)$ for $r\le l$. This proves (1) and the upper half of (2).

For the lower bound put $C=W(l)$. In the map $(z,w)\mapsto z+x^r w$ on $C^2$, subtract one fixed representation in a fiber from the others and itself. The first differences are distinct and belong to $2C\cap x^r(2C)$. After multiplying by $x^{-r}$ these differences belong to $W^{(2)}(l+r)$, since the two time intervals $[0,l]$ and $[r,r+l]$ cover the full interval. Therefore

~~~math
           |C+x^r C|\ge |C|^2/|W^{(2)}(l+r)|.
~~~

Apply (6) at $l$ and $l+r\le n$. This proves (2). Substitution of $R$ proves (3). What is missing is expansion that exceeds the bound (3) for these prime-cycle sets.
