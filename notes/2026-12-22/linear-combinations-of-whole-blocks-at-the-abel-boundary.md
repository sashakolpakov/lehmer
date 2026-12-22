# Linear combinations of whole blocks at the Abel boundary

Take an $n$-bit prime $p$ and $x$ of order at least $n$ in $`\mathbb F_p^\times`$. Let $`Y_m`$ be the set of subset sums of $1,x,\ldots,x^{m-1}$, with $`Y_0=\{0\}`$. Put

~~~math
  Y=Y_n,\quad S=\ln |Y|,\quad P=\ln p,\quad J=\lfloor P/S\rfloor,
  \quad z=x^n,\quad D=1-\frac{\ln|Y_{Jn}|-S}{P}.
~~~

Suppose $D\to0$ along a sequence of inputs. By the [last whole block estimate (1)](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average) this is exactly the case of its finite Abel average tending to $1/e$. We give two consequences. The first estimates the largest fiber of simultaneous linear combinations of the blocks. The second excludes exact relations with a gap and gives a lower bound for the coefficient size of any exception. The finite counting argument behind both works without an algebraic lift.

## A single reading of a matrix

Take $1\le l\le J$ and a matrix $C$ with $l$ rows numbered $0,\ldots,l-1$ and $a$ columns, with no bound on $a$. Its entries are $`C_{ij}=P_{ij}(x)`$ for integer polynomials of degree at most $w$, where zero polynomials are allowed. Put

~~~math
   r=\mathop{\mathrm{rank}}_{\mathbb F_p} C,\qquad
   K=\max_{i}\sum_{j=1}^a\|P_{ij}\|_1,\qquad
   \mathcal T_C(u)=(1,z,\ldots,z^{l-1})Cu ,
~~~

where the norm is the sum of the absolute coefficients. Write $d$ for the degree of the initial polynomial $G$ in [the slope estimate (3)](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block). The assumptions below include $r\ge1$, hence $K\ge1$.

**Theorem.** Fix $\epsilon>0$. Suppose

~~~math
     J-l+r\ge\epsilon J,\qquad w=o(n),\qquad
                                  \ln K=o(S/d).
~~~

On independent uniform inputs from $Y$ the **single** field element $`\mathcal T_C(u)`$ has

~~~math
 \boxed{\displaystyle
   -\ln\max_v\Pr(\mathcal T_C(u)=v)
     \ \sim\ \ln|\mathcal T_C(Y^a)|\ \sim\ r S .}                     \tag{1}
~~~

The precision is uniform, also for growing rank. Thus every Rényi entropy between these two endpoints has the same asymptotic. The bound on $K$ allows every fixed power of $J$.

For instance take two coefficient columns linearly independent over the prime field and $l\le (1-\epsilon)J$. With $`c_1,c_2`$ their evaluations against the row of powers of $z$, we have

~~~math
            \max_v\#\{(u_1,u_2)\in Y^2:c_1u_1+c_2u_2=v\}
                             \le |Y|^{o(1)} .
~~~

In particular this applies to any pair of powers $1,x^{in}$ with $1\le i\le (1-\epsilon)J$, by decreasing the fixed margin slightly. It bounds the overlap with **every translate** at once.

## A finite shift argument

For any nonempty set $`A\subseteq\mathbb F_p`$, any matrix $C$ over $`\mathbb F_p`$ of rank $r\ge1$ as above, and $1\le l\le J$, define

~~~math
    V=C A^a\subseteq\mathbb F_p^l,\qquad A_i=\{v_i:v\in V\}.
~~~

Use $`A_i=\{0\}`$ outside $[0,l)$. If $W$ is a nonempty fiber in $V$ of evaluation at $z$, then

~~~math
 \boxed{\displaystyle
   \left(1+\frac{J-l}{r}\right)\ln |W|
      \le\sum_{i=0}^{J-1}
             \ln\left|Y+\sum_{t=0}^{J-l} A_{i-t}\right|
                               -\ln|Y_{Jn}|.}                         \tag{2}
~~~

The inner sums are sumsets. To prove this take independent uniform copies of $W$, shift them respectively by $0,\ldots,J-l$ positions using zero padding in length $J$, and let $Z$ be their coordinatewise sum. Its evaluation at $z$ is constant. Add to the support of $Z$ one representative in $Y^J$ of each of the $`|Y_{Jn}|`$ evaluations. These translates are disjoint by evaluation and fit inside the product of the displayed sumsets. Thus the right side of (2) bounds $\mathsf H(Z)$ from above.

For one copy $V'$ uniform on $W$ put $`e_j=\mathsf H(V'_j\mid V'_0,\ldots,V'_{j-1})`$, extended by zero outside the $l$ sites. Their sum is $`\ln|W|`$. At most $r$ are nonzero, since each row dependent on previous rows is determined by previous readings. For each $i$ the conditional entropy of $`Z_i`$ given earlier coordinates is at least

~~~math
                            \max_{0\le t\le J-l}e_{i-t}.
~~~

Indeed condition further on all earlier coordinates of the separate copies, then also on all current coordinates except that in one selected copy. Independence gives the corresponding $`e_{i-t}`$. The sum of the moving maxima is at least $`\sum e_j+(J-l)\max e_j`$. To see this, use the original entries up to a maximizing index, repeat its value $J-l$ more times, and use all the remaining entries shifted by $J-l$. This proves (2).

For independent uniform inputs from $A$, a point of $V$ has probability at most $`|A|^{-r}`$ by fixing the inputs outside a set of independent columns. Thus (2) also bounds the loss in negative log peak from $`r\ln|A|`$ after evaluation.

## What increasing the digits costs

Write $`bY_m`$ for the $b$-fold sumset, the support with integer digits from $0$ to $b$. Under $D\to0$, uniformly for $0\le m\le2n$ and $b\ge1$,

~~~math
 \boxed{\displaystyle
     \ln|bY_m|\le (m/n)S+d\ln b+o(S),
       \qquad \ln |Y_m|=(m/n)S+o(S)\quad(0\le m\le n).}             \tag{3}
~~~

Indeed $s=S/n\to0$, $J\asymp1/s$ and $`\ln|Y_{Jn}|=JS-o(JS)`$. The [slope estimate and its conclusion](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block) give a monic $G$ of degree $d$ with $G(x)=0$, log measure $H$, and

~~~math
     X=S-nH=o(S),\qquad
     d\ln(1/s)\ll X,\qquad F_G(n+d)-nH\ll X.
~~~

Here $`F_G(m)`$ is the log determinant of the fitting multiples at width $m$. Thus $d\ln J=o(S)$ and $d\ln(en/d)=o(S)$, using $d=o(S)$ and splitting $\ln(n/d)$ at $S$. By concavity and monotonicity of $`F_G(m)-(m-d)H`$ from zero at $d$, this excess is $O(X)$ through $2n$. For $m\ge d$ the [projected cube count (8)](the-support-cost-in-the-half-mask-bound.md#bounding-the-codimension-without-changing-the-threshold) now bounds $`\ln|bY_m|`$ by

~~~math
          F_G(m)+d\ln(b+1)+\tfrac12\ln\binom md
                \le (m/n)S+d\ln b+o(S).
~~~

For $`m<d`$ use $m\ln(b+1)$. The complementary upper bound at $n-m$ and $`|Y_n|\le|Y_m||Y_{n-m}|`$ give the second assertion.

To prove (1), use (2) with $A=Y$. The coordinate sumsets there are contained up to translation in $`(2JK+1)Y_{n+w}`$. Indeed multiplying a binary word by a row entry gives convolution coefficients bounded in absolute value by the entry's coefficient one-norm. Summing over columns costs at most $K$ in this bound and summing the shifts costs at most $JK$. Hence (3) gives log size at most $S+o(S)$ for each coordinate sumset. The right side of (2) is $o(JS)$, so $`\ln|W|=o(rS)`$. This proves the negative log peak lower bound. For the upper bound on log support, choose $r$ independent rows determining $V$, each of which has at most $\exp(S+o(S))$ values.

## A quantitative obstruction for separated groups of terms

Allow $`0\le w<n`$ and arbitrary coefficient sizes. Suppose

~~~math
                \sum_{i=0}^{l-1} z^i P_i(x)=0,\qquad
             \deg P_i\le w,\qquad K=\max_i\|P_i\|_1,
~~~

with $l\le J$ and at least one $`P_i(x)\ne0`$. Then

~~~math
 \boxed{\displaystyle
       \frac{d\ln K}{S}\ge
                 \left(1-\frac{l-1}{J}\right)
                 \left(1-\frac wn\right)-o(1).}                     \tag{4}
~~~

Use the one-column matrix $`C_i=P_i(x)`$ and take $`A=Y_{n-w}`$. Now $W=V$ has size $`|A|`$, because the column is nonzero but its evaluation is zero. Products fit inside $n$ sites, so the coordinate sumsets in (2) are contained up to translation in $(2JK+1)Y$. Equation (3) gives (4). In particular every relation of the displayed type with both fractions bounded away from one needs some coefficient one-norm exponentially large in $S/d$.

### Just one gap

There is also an exclusion with no restriction on the distribution of terms after the first gap. Suppose

~~~math
      R(T)=F(T)+T^{u+g}B(T),\qquad
      \deg F\lt u,\quad u\ge1,\quad g\ge0,\quad
      R(x)=0,\qquad F(x)\ne0 .
~~~

Let $`K=\|R\|_1`$. Put

~~~math
  q=\min(n,g+1),\quad c=\lceil(u+q-1)/n\rceil,\quad
  t=cn-(u+q-1),\qquad l=\lceil(t+\deg R+q)/n\rceil.
~~~

If $l\le J$, then

~~~math
 \boxed{\displaystyle
    \frac{d\ln K}{S}\ge
       \frac{1+\lfloor(J-l)/c\rfloor}{J}\frac qn-o(1).}             \tag{5}
~~~

For each $`y\in Y_q`$ fix one binary representative $`f_y`$ of degree less than $q$. Cut $`T^t R f_y`$ into $l$ successive blocks of width $n$, each read at $x$ starting at power zero. The evaluation of this block vector at $z$ is zero. Its first $c$ coordinates, evaluated together at $z$, give $x^t F(x)y$, by the choice of $q,t$. In fact $`T^t F f_y`$ has degree below $cn$ and the second part begins at or after $cn$.

Add independent choices of such vectors shifted by $0,c,2c,\ldots$ through $J-l$ blocks. The sum determines every chosen $y$. Its first $c$ coordinates recover the first choice since $x^tF(x)\ne0$, after which its whole contribution can be subtracted, and so on. Thus we have at least $`|Y_q|^{1+\lfloor(J-l)/c\rfloor}`$ vectors at evaluation zero. Each coordinate has digits bounded in absolute value by $JK$. Adjoin representatives of $`Y_{Jn}`$ as in (2) and apply (3) to $(2JK+1)Y$. This proves (5).

In particular for any fixed $\epsilon>0$ and $C>0$, a relation of degree at most $(1-\epsilon)Jn$ with a gap $g\ge\epsilon n$ after $u\le Cn$ positions must split into two separate relations if $\ln K=o(S/d)$. Indeed $`c=O_C(1)`$ and the extra padding costs at most $2n$ positions. This applies to signed words with at most any fixed power of $J$ nonzero terms. Under the additional condition $d\ln n=o(S)$ it applies to **every** signed binary difference of the indicated length, since $\ln J=o(S/d)$ as well. In general the argument charges the coefficient one-norm and does not remove that extra condition for dense words.

## Every decomposition into two dense words

For dense words one can still bound the number of possible intermediate sums at **every** cut, even without a gap or a bound on $d\ln n$. For $u,v\ge1$, $g\ge0$ and a digit bound $b\ge1$, put

~~~math
   N=\max_{\lambda\in\mathbb F_p}
    \#\{(a,a')\in bY_u\times bY_v:a+x^{u+g}a'=\lambda\}.
~~~

Count each ordered pair of readings once, regardless of multiplicity in words. For fixed $\epsilon>0$, uniformly when $u+g+v\le(1-\epsilon)Jn$ and $\ln b=o(S/d)$,

~~~math
                  \ln N=o\big((1+\min(u,v)/n) S\big).                 \tag{6}
~~~

To see this, put $c=\lceil u/n\rceil$ and prepend $cn-u$ zeros so that the cut follows the first $c$ blocks. The whole word fits into $l=c+\lceil(g+v)/n\rceil$ blocks, with $J-l\ge\epsilon J-2$. Take one representative word per pair in a maximizing fiber. The block vectors have constant evaluation at $z$, and their first $c$ coordinates determine the pair. Repeat the shifts in (5), now with these block vectors in place of the products. The first $c$ coordinates recover the whole first vector, and successive subtraction recovers all the others. Counting as there gives

~~~math
  (1+\lfloor(J-l)/c\rfloor)\ln N
        \le J\ln|(Jb+1)Y|-\ln|Y_{Jn}|=o(JS).
~~~

Thus $\ln N=o(cS)$. Alternatively align the cut just before the second word by prepending fewer than $n$ zeros to make $u+g$ a multiple of $n$. The last $\lceil v/n\rceil$ blocks determine the pair, so recover the shifted vectors in reverse order with this new spacing. This gives (6).

These estimates constrain the arithmetic of a multiplier at the Abel boundary. They do not rule out the boundary itself.
