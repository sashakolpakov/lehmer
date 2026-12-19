# Signs and partial sums of a decreasing rate exponential

Let $0\le w_k\le1$ for $k\ge1$ and suppose $k w_k$ is nondecreasing. For $0\le a\le1/9$ write

~~~math
  F(z)=\exp\left(-a\sum_{k\ge1}\frac{w_k}{k}z^k\right)
         =1-\sum_{n\ge1}p_nz^n,\qquad P_n=1-\sum_{j=1}^n p_j .
~~~

Use $P_0=1$, $V_n=\sum_{k=1}^n w_k/k$ and $\mu_n=n^{-1}\sum_{k=1}^n w_k$.

**Lemma.** At every $n\ge1$,

~~~math
 \boxed{\begin{aligned}
      p_n&\ge \frac{a w_n}{10n}P_{n-1}\ge0,
      \\ (1-a\mu_n^{1-a})e^{-a V_n}
          &\le P_n\le e^{-a V_n}.
 \end{aligned}}                                                       \tag{1}
~~~

Thus $P_n\sim e^{-aV_n}$ whenever $\mu_n\to0$. The absolute sum of coefficients of $F$ equals $2-\exp(-a V_\infty)$, allowing $V_\infty=\infty$ for $a>0$. In particular a zero at one remains possible. For instance $w_k=1$ gives $F(z)=(1-z)^a$.

## The sign

We may assume $a>0$. Put $S_n=\sum_{j=0}^{n-1}P_j$ for $n\ge1$, and $S_0=0$. Logarithmic differentiation of $F(z)/(1-z)$ gives

~~~math
        nP_n=\sum_{k=1}^n(1-a w_k)P_{n-k}.
~~~

Thus $P_n>0$ and $(1-a)S_n\le nP_n\le S_n$. In particular

~~~math
        S_n\le\frac{n}{1-a}P_{n-1},\qquad
        S_k\le(k/n)^{1-a}S_n\quad(1\le k\le n).                       \tag{2}
~~~

For the second inequality use $S_{j+1}/S_j\ge 1+(1-a)/j\ge(1+1/j)^{1-a}$.

Suppose inductively that $p_j\ge0$ for $1\le j<n$. Let $c_i$ denote the coefficients of $F$, so $c_0=1$ and $c_i=-p_i$ for $i\ge1$. Put $w_0=0$ and $\Delta w_k=w_k-w_{k-1}$. By logarithmic differentiation of $F$ and summation by parts,

~~~math
 \frac{np_n}{a}
    =\sum_{k=1}^n w_k c_{n-k}
    =w_nP_{n-1}+\sum_{k=2}^n\Delta w_k(P_{n-k}-P_{n-1}).              \tag{3}
~~~

Only negative differences can cost anything. For $2\le k\le n$,

~~~math
     (-\Delta w_k)_+\le\frac{w_{k-1}}k
                  \le\min\left(\frac1k,\frac{nw_n}{k(k-1)}\right).
~~~

For $k>n/2$ the second bound is at most $9w_n/(2n)$ since $n\le 2k-1$. The total cost there is therefore bounded by

~~~math
     \frac{9w_n}{2n}(S_n-nP_{n-1})
                 \le\frac{9a}{2(1-a)}w_nP_{n-1}.                     \tag{4}
~~~

For $k\le n/2$, set $r=\lceil n/2\rceil$ and use the same coefficient recurrence at $n-k+1\le j\le n-1$. Drop terms with $\ell<r$, which are nonpositive by induction. With $d_r=w_r$ and $d_\ell=\Delta w_\ell$ for $\ell>r$ this gives

~~~math
        \frac{jp_j}{a}
          \le\sum_{\ell=r}^j w_\ell c_{j-\ell}
          =\sum_{\ell=r}^j d_\ell P_{j-\ell}.
~~~

The positive parts of the $d_\ell$ through $n$ sum to at most

~~~math
          w_n+nw_n\sum_{\ell=r+1}^n\frac1{\ell(\ell-1)}
                       =\frac nr w_n\le 2w_n .
~~~

For each $\ell$ the sum of $P_{j-\ell}$ over the contributing $j$ is at most $S_k$, since these are at most $k$ consecutive terms of the nonincreasing list $P_0,\ldots,P_{n-1}$. Using $j\ge n/2$ we get

~~~math
       P_{n-k}-P_{n-1}\le \frac{4a w_n}{n}S_k .
~~~

It follows by (2) that the cost for $k\le n/2$ in (3) is at most

~~~math
    \frac{4a w_nP_{n-1}}{1-a}
       \sum_{k\le n/2}\frac{(k/n)^{1-a}}k
       \le \frac{4a\,2^{a-1}}{(1-a)^2}w_nP_{n-1}.                    \tag{5}
~~~

The coefficients in (4) and (5) sum to less than $9/10$ for $0<a\le1/9$. This proves the first assertion of (1), including the initial step $n=1$ by (3).

## The partial sums

By the sign just proved, for every parameter between zero and $a$,

~~~math
       \frac{\partial}{\partial a}\big(e^{aV_n}P_n\big)
          =e^{aV_n}\sum_{k=1}^n\frac{w_k}{k}(P_n-P_{n-k})\le0 .
~~~

The starting value is one. For the other direction, let $b_j$ be the nonnegative coefficients of $1/F$. Multiplication by $F/(1-z)^2$ gives

~~~math
              n=\sum_{j=0}^{n-1}b_j S_{n-j}
                      \le S_n e^{a V_n},
~~~

where the last bound uses the exponential truncated in its exponent at $n$, evaluated at one. By monotonicity, $\sum_{k=1}^n w_kP_{n-k}$ is at most the sum of the first $n\mu_n$ terms of the list $P_0,\ldots,P_{n-1}$, counting the last fractional term proportionally. By linear interpolation in (2) and concavity of $x^{1-a}$ this is at most $\mu_n^{1-a}S_n$. Insert both estimates into the recurrence for $nP_n$ to finish (1). The absolute sum follows by monotone convergence as $z\uparrow1$.

## Two consequences

For any positive integer $q$ the same statement applies in the variable $u=z^q$ to

~~~math
      \prod_{\zeta^q=1}F(\zeta z)
           =\exp\left(-a\sum_{k\ge1}\frac{w_{qk}}k u^k\right)
~~~

since $k w_{qk}$ is nondecreasing.

For an example of the hypothesis, suppose $E(t)$ is positive and is the infimum of functions $h_i+d_i/t$ for nonnegative $h_i,d_i$, with a constant allowed. Take $w_k=k\ln(E(k)/E(k+1))$. Then $0\le w_k\le k\ln(1+1/k)\le1$ since $E(t)$ decreases weakly and $tE(t)$ increases weakly. The function $x\mapsto\ln E(1/x)$ is concave, being the logarithm of a positive concave function. Its successive secant slopes on $[1/(k+1),1/k]$ are $(k+1)w_k$, which increase weakly with $k$. Thus $k w_k$ also increases weakly. In this case $e^{-a V_n}=(E(n+1)/E(1))^a$.

Even the lower bound $E(t)\gg (\ln t)^{-3}$ allows $F(1)=0$ for every $a>0$. For $t\ge1$ take $E(t)=(5+\ln t)^{-3}$. In the variable $x=1/t$ its second derivative is $3x^{-2}(5-\ln x)^{-5}(4-(5-\ln x))<0$ and each tangent line has positive slope and positive intercept. The infimum of these tangent lines therefore gives the required representation. Here $w_k\to0$ and $P_n\sim (5/(5+\ln(n+1)))^{3a}$ for $0<a\le1/9$.
