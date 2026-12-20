# From the number of splits to higher signing moments

Use the [energy polynomial and the two costs](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-bound-for-all-lists) for any list of $n$ elements of an odd prime cycle or a torsion-free abelian group. Write $S$ for the log number of ordinary subset sums and $B$ for the negative log probability of agreement in size and sum between independent fair binary words. Put $B_0=\min(S,B)$. All logs are natural unless a base is shown.

Let $T(V)$ be the number of signings of a set $V$ of positions using equally many signs of each kind and giving sum zero. Say $V$ is successful if $T(V)>0$. Put

~~~math
       F_q(z)=\sum_V T(V)^q z^{|V|},\qquad
       Z(z)=\sum_l E_l z^{2l},
~~~

where $q>0$ and $E_l$ counts ordered quadruples of successful $l$-sets satisfying $\mathbf 1_A+\mathbf 1_B=\mathbf 1_C+\mathbf 1_D$ in $\mathbb Z^n$. The empty set contributes one to both polynomials.

## A larger range for the doubling inequality

Take $j\to\infty$ and $r=j/n\to0$. Uniformly over the lists,

~~~math
   \boxed{\displaystyle
         \ln Z(r)\ge
            \frac{11}{25}2^{32/11}j-\frac{32}{25}B_0
                    -O(jr+\ln(1+j)).}                               \tag{1}
~~~

In particular, eventually,

~~~math
          \boxed{\displaystyle
          j\ge \frac{519}{1000} B_0
             \quad\Longrightarrow\quad
                            Z(2r)\le 1024^j Z(r).}                   \tag{2}
~~~

This improves the [iterated bound](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-bound-for-all-lists). The [single radius for powers](one-integer-radius-and-bounds-on-both-sides-of-the-doubling-test.md#one-radius-per-input) has $j/S\to 3/(16\ln2)$ when $S\to\infty$. At that radius (2) applies if $\limsup B_0/S<3/(16\cdot0.519\ln2)$. The case $B_0\sim S$ there is still open.

To deduce (2), observe that $Z(t)\le(1+4t+t^2)^n\le e^{4nt}$ for $t\ge0$, by allowing arbitrary sizes and dropping success. A coordinate can be absent, single in one of four ways, or doubled. If $Z(2r)\ge1024^j Z(r)$, convexity of $\ln Z(e^s)$ in $s$ gives

~~~math
           \ln Z(r)+10j\ln(5/2)
                    \le\ln Z((5/2)r)\le10j .
~~~

Thus $\ln Z(r)/j\le10(1-\ln(5/2))<0.838$. Under the size hypothesis in (2), the limiting lower bound in (1) exceeds $0.8387$. The numerical checks follow from $2^{32/11}>7.5114$ by integer powers and $\ln(5/2)>0.9162$ by the positive series for twice the inverse hyperbolic tangent at $3/7$.

## Allowing unequal parts in a split

For each $V$ let $D(V)$ count the choices of $A\subseteq V$ for which $A$ and $V\setminus A$ are successful. There is no size constraint. Write

~~~math
                      W(r)=\sum_V D(V)^2 r^{|V|}.
~~~

We first show

~~~math
             W(r)\le (1+(16j+1)^3)Z(r).                             \tag{3}
~~~

Here $j$ is a positive integer. The contribution of $|V|>16j$ is at most

~~~math
                \sum_{k>16j}\binom nk(4r)^k
                    \le \sum_{k>16j}(e/4)^k\le1 .
~~~

For the other terms, take independent uniform unit complex numbers $u_i$. Write $X_l$ for the sum of the monomials $\prod_{i\in A}u_i$ over successful $l$-sets. Orthogonality gives $`\|X_l\|_4^4=E_l`$. The contribution of the remaining sets $V$ is at most

~~~math
    \left\|\sum_{l\le16j}r^{l/2}X_l\right\|_4^4
       \le\left(\sum_{l\le16j}(r^{2l} E_l)^{1/4}\right)^4
       \le(16j+1)^3 Z(r).
~~~

Indeed any two splits of $V$ give the same sum of indicator vectors, with all four sets of size at most $16j$. All other contributions to the fourth moment are nonnegative. This proves (3) since $Z(r)\ge1$.

## A recursion tending to order three

The [agreement and disagreement identity](the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-finite-identity-and-the-upper-bounds) gives

~~~math
      T(V)^2=\sum_{A\subseteq V}T(A)T(V\setminus A),
                  \qquad T(V)\le D(V).                              \tag{4}
~~~

For the inequality take one fixed valid signing of a successful $V$. The agreement set with any other valid signing determines that signing. Half the sum and half the difference give signings of the two parts. This construction uses injectivity of doubling in the group.

For $q>1$ apply Hölder to the $D(V)$ nonzero terms of (4). Put $U_q(V)=\sum_{A\subseteq V}T(A)^qT(V\setminus A)^q$. Then

~~~math
       T(V)^{2q}\le D(V)^{q-1}U_q(V).
~~~

Raise to $2/(q+1)$, multiply by $r^{|V|}$ and sum. The powers of $D(V)^2$ and $U_q(V)$ add to one. Hölder again and $\sum_V U_q(V)r^{|V|}\le F_q(r)^2$, by dropping disjointness, give

~~~math
     \boxed{\displaystyle
        F_{4q/(q+1)}(r)
                  \le W(r)^{(q-1)/(q+1)}F_q(r)^{4/(q+1)}.}           \tag{5}
~~~

From (4) we start with $F_2(r)\le W(r)$. Two applications of (5) yield

~~~math
               F_{8/3}(r)\le W(r)^{5/3},\qquad
               F_{32/11}(r)\le W(r)^{25/11}.
~~~

For the other direction take $x=2^{q-1}r$. Hölder gives

~~~math
   F_1(x)^q
      \le F_q(r)\left(1+(x^q/r)^{1/(q-1)}\right)^{n(q-1)}
      = F_q(r)(1+2^q r)^{n(q-1)}.
~~~

By the [first moment estimate (6)](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-comparison-of-three-polynomials), $\ln F_1(x)\ge 2^q j-B_0-O_q(jr+\ln(1+j))$. Thus

~~~math
          \ln F_q(r)\ge 2^q j-qB_0-O_q(jr+\ln(1+j)).
~~~

Set $q=32/11$ and apply (3) to obtain (1).

The same recursion controls the endpoint $q=3$. Put $v=\ln W(r)$. For every integer $k\ge0$,

~~~math
               \ln F_3(r)
                   \le\left(\frac32+\frac k2\right)v
                               +24j\,4^{-k}.
~~~

Indeed write $q_0=2$, $w_0=1$ and iterate

~~~math
          (q,w)\mapsto
                \left(\frac{4q}{q+1},\frac{q-1+4w}{q+1}\right).
~~~

Then $\ln F_{q_k}(r)\le w_k v$, with $1/q_k=1/3+4^{-k}/6$. At each step $w/q$ increases by $(q-1)/(4q)\le1/6$, so $w_k\le3/2+k/2$. Hölder between $q_k$ and four gives weight $(3-q_k)/(4-q_k)\le(3/2)4^{-k}$ to order four, where $\ln F_4(r)\le16j$ by $T(V)\le2^{|V|}$. This proves the bound. If $\ln Z(r)=o(j)$, first fixing $k$ and then letting it grow gives $\ln F_3(r)=o(j)$ by (3), hence $\liminf B_0/j\ge8/3$.

## Separate strides at the original prime

For powers of $x$ modulo an odd prime $p$, take disjoint progressions of exponents with starting points $u_I$, strides $v_I$ and lengths $k_I$. Choose a probability distribution $\nu_I$ on the frequency group for each progression. For $i=u_I+a v_I$ in that progression put

~~~math
       b_i=\left|\mathbb E_{\xi\sim\nu_I}
                      e^{2\pi\mathrm i \xi x^{av_I}/p}\right|,
       \qquad L=\sum_I(\ln p-\mathsf H(\nu_I)).
~~~

Here $\mathsf H$ is entropy in nats. Set $b_i=0$ on omitted sites. The starting points disappear by using the law of $x^{-u_I}\xi$ on each block in the [weighted first moment bound (7)](fourier-bias-on-separate-strides-in-the-energy-doubling-test.md#weighted-polynomials-and-a-single-balance-constraint).

For any fixed pair $(q,w)=(q_k,w_k)$ from this recursion,

~~~math
     \boxed{\displaystyle
      \frac{2^q}{n}\sum_i b_i^q
           \le q\frac Lj+w\frac{\ln Z(r)}j
                         +O_q\left(r+\frac{\ln(1+j)}j\right).}        \tag{6}
~~~

Indeed for $t_i=(2b_i)^{q-1}$ the weighted first moment bound gives

~~~math
          \ln\sum_V T(V)\prod_{i\in V}(rt_i)
            \ge r\sum_i(2b_i)^q-L-O_q(jr+\ln(1+j)).
~~~

Hölder bounds $q$ times the left side by $\ln F_q(r)+(q-1)\sum_i\ln(1+r(2b_i)^q)$. Apply (5) and (3) to obtain (6).

For instance, suppose the progressions cover every site and the phases at each site lie in an arc of length $\pi/3$ on the support of its frequency law. Then $b_i\ge\sqrt3/2$. If $L\le1.09j$ the doubling bound (2) holds, without its hypothesis on $B_0$. Otherwise the convexity argument in (2) would give $\ln Z(r)/j<0.838$, contradicting (6) with $(q,w)=(8/3,5/3)$ since $3^{4/3}>(8\cdot1.09+5\cdot0.838)/3$.

At the proposed radius, consider a sequence with $j^{-1}\log_2(Z(2r)/Z(r))\ge32/3-o(1)$. If $n^{-1}\sum_i b_i\to1$, then

~~~math
     \liminf\frac Lj\ge
       \frac{43}{128}\,2^{128/43}
             -\frac{121}{128}\frac{32}3(1-\ln(8/3))>2.45 .
~~~

This uses convexity at $(8/3)r$ and (6) at $(128/43,121/43)$. For the strict numerical inequality use $2^{128/43}>7.872$ by raising to the forty-third power and $\ln(8/3)>0.98082$ by the first ten terms of twice the inverse hyperbolic tangent series at $5/11$. When the normalized doubling tends to $4e$, convexity at $er$ gives $\ln Z(r)/j\to0$. Letting the iteration order tend to infinity after the list limit then gives $8n^{-1}\sum_i b_i^3\le3L/j+o(1)$. These bounds do not construct frequency laws of low enough cost on every input.
