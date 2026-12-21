# The Abel transform and short intervals for consecutive residues

## A pole with prescribed residue or an entire function

At every sufficiently large integer $n$ use the [single prime cycle and digit set](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) selected there. In particular

~~~math
        W_n=\bigcap_{i=0}^n x^{-i} T_n,\qquad
        v_n=\frac{\ln|T_n|}{n},\qquad
        a_n=\frac{\ln|W_n|}{\ln|T_n|}\in[0,1].
~~~

These counts require no test on which word represents each iterate. Use any choices at ties. With a fixed sufficiently large starting width $n_0$, put

~~~math
               F(s)=\sum_{n\ge n_0}\frac{a_n}{n}v_n^s ,
                   \qquad \mathop{\rm Re}s>0 .
~~~

The exponent uses the real logarithm of $v_n$. For $s>0$ the kernel of $sF(s)$ in the variable $\ln(1/v_n)$ is $s\exp(-s\ln(1/v_n))$.

**Theorem.** The series converges absolutely on the indicated half-plane. There is a number $`\rho\in\{0,1\}`$ such that

~~~math
          \boxed{\displaystyle F(s)=\frac{\rho}{s}+G(s),\qquad
                       G\text{ holomorphic on }
                              \mathop{\rm Re}s>-1/6.}                 \tag{1}
~~~

In the case $\rho=0$, $F$ is entire. This case is equivalent to uniform exponential growth for ordinary binary subset sums at their original prime bit length and order at least that length. In the case $\rho=1$, for every fixed $B>1$ we have

~~~math
       \boxed{\displaystyle
        \sum_{y\lt v_n\le by}\frac{a_n}{n}=\ln b+O_B(y^{1/6})
                         \quad(1\le b\le B,\ y\downarrow0).}         \tag{2}
~~~

When $\rho=0$ the same sum vanishes for sufficiently small $y$. In particular

~~~math
                      \lim_{s\downarrow0}sF(s)=\rho.
~~~

It would suffice to obtain any strict upper bound below one for the liminf of $sF(s)$, or below $\ln b$ for the liminf in (2) at one fixed $b>1$. For shrinking intervals $b=b(y)$ with $\ln b\gg y^\gamma$ for some $0<\gamma<1/6$, any strict bound below one for the liminf of the sum divided by $\ln b$ would likewise suffice.

Both conclusions hold with $|W_n|$ replaced in the numerator by $|B_n W_n|$, where $B_n$ is any positive integer at most $\max(1,v_n^{-C})$ for fixed $C>0$. This range allows simultaneous sums of a growing number of full trajectories.

## Absolute errors and the analytic continuation

Let $t_n$ be the minimum log volume per fitting shift and $\lambda_n=\ln(t_n/t_{n+1})$. We use [the orbit estimate (1) and (4), (8)–(10)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions), which give

~~~math
       \frac{a_n}{n}=\lambda_n+r_n,\qquad
       \sum_n |r_n|<\infty,\qquad
       \lambda_n=O(1/n),\qquad v_n/t_n\longrightarrow1.
~~~

When $t_n\to0$ they also give

~~~math
   \sum_{n\ge N}|r_n|\ll t_N^{1/6},\qquad
          |\ln(v_n/t_n)|\ll t_n^{1/3},\qquad
          t_n\gg n^{-3/4}.                                          \tag{3}
~~~

The estimates apply unchanged to the repeated sums, increasing the fixed exponent in the orbit estimate by one if necessary. In particular those normalized numerators are bounded even in that extension.

When $t_n$ has positive limit, the $\lambda_n$ are summable by telescoping, and $v_n$ is bounded above and away from zero. This proves absolute convergence locally uniformly on the whole plane. Positivity of the limit is [equivalent to ordinary exponential growth](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts).

Suppose $t_n\to0$. For $0<c<1/6$,

~~~math
     \sum_n |r_n|t_n^{-c}<\infty,\qquad
     \sum_n\lambda_n t_n^{1/3-c}<\infty,\qquad
     \sum_n\lambda_n^2 t_n^{-c}<\infty .                             \tag{4}
~~~

The first follows by grouping $t_n$ between successive powers of two and applying (3) at the first width in each group. For the second use $\lambda_n t_n^\eta\ll_\eta t_n^\eta-t_{n+1}^\eta$ for fixed $\eta>0$ since $\lambda_n$ is bounded. The last follows from the polynomial lower bound in (3).

Compare each term with the integral of $v^{s-1}$ over $[t_{n+1},t_n]$. For $s$ in a compact subset of $\mathop{\rm Re}s\ge-c$ the difference is bounded in absolute value by a constant depending on this compact set times

~~~math
                  t_n^{-c}(|r_n|+\lambda_n t_n^{1/3}+\lambda_n^2).
~~~

Indeed the first error replaces $a_n/n$ by $\lambda_n$, the second replaces $v_n$ by $t_n$, and the third replaces $\lambda_n$ by $`\int_0^{\lambda_n}e^{-su}\,du`$ after extracting $t_n^s$. These differences sum to a holomorphic function by (4). On $\mathop{\rm Re}s>0$ the integrals converge absolutely with sum $t_{n_0}^s/s$. Subtracting $1/s$ from this leaves an entire function. This proves (1) with $\rho=1$.

## The sharp cutoff

Still assuming $t_n\to0$, put $z_n=\ln(1/t_n)$, so $z_{n+1}-z_n=\lambda_n$. The $z_n$ increase unboundedly. Put $R=\ln(1/(by))$ and $h=\ln b$. The indices counted in (2) satisfy $\ln(1/v_n)\in[R,R+h)$. For sufficiently small $y$ they have $t_n\le 2By$ by (3). Thus the total error in replacing $a_n/n$ by $\lambda_n$ is $O_B(y^{1/6})$, by (3) at the first width with $t_n\le 2By$.

For all contributing indices $|\ln(1/v_n)-z_n|\ll_B y^{1/3}$, and this bound holds on the entire slightly enlarged $z_n$ interval as well. Thus membership is sandwiched between intervals for $z_n$ obtained by moving each endpoint inward or outward by $O_B(y^{1/3})$. A contracted interval of negative length is taken empty. The mesh at either endpoint, including the step entering the interval, is $O_B(y^{4/3})$ by $\lambda_n=O(1/n)$ and $t_n\gg n^{-3/4}$, since adjacent $t_n$ have bounded ratio. On a consecutive block the sum of $\lambda_n$ telescopes to the interval length up to these mesh errors. This proves (2) uniformly, including short intervals.

The conclusion concerns an ordinary count over **all** widths in the given interval of observed rates. It does not provide a known finite cutoff on those widths. Deciding which value of $\rho$ occurs remains open.
