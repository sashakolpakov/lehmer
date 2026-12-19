# The Abel excess with one derivative and the full sequence of crossings

There is an Abel average of four-digit counts that sees a fixed proportion of the loss on doubling the word. One extra reading suffices. The average determines the excess from that reading with relative error tending to zero, even though the loss itself is a vanishing fraction of the log count.

## A test using just the prime field

Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes of bit length $n=2^j$, assuming failure of uniform growth. Write $B_r$ for all vectors of the first $r$ coefficients of $F(y+v)$ as $F$ ranges over binary polynomials of degree below $n$. In particular

~~~math
             B_2=\{(F(y),F'(y)): F\text{ binary of width }n\}.
~~~

Put $S_r=\ln|B_r|$, $S_0=0$, $S=S_1$, $\rho=S/n$, $T=\ln(1/\rho)$ and $Q=2S-\ln |B_1+y^n\cdot B_1|$. A dot is scalar multiplication. Define

~~~math
 \begin{aligned}
 f_r(l)&=\ln|B_r+2^l\cdot B_r|-S_r,\qquad
 m_r=\min\{1\le l\le n:f_r(l)\ge S_r/2\},\qquad N_r=2m_r,
 \\ A_r&=\frac1{N_r}\sum_{l=1}^{N_r-1}(1-1/N_r)^{l-1}
            \left(f_r(l)-\frac{l}{N_r} f_r(N_r)\right).
 \end{aligned}
~~~

The four digits at site $i$ are $0,1,2^l,1+2^l$, each multiplying the same vector of coefficients of $(y+v)^i$. Write $\gamma=1-2/e$.

**Theorem 1.** Both crossings exist for all sufficiently large indices. With $\Delta=Q\rho^{1/15}$,

~~~math
 \boxed{\displaystyle
      0\le A_1\ll\Delta,\qquad
      A_2=\frac{\gamma}{2}(S_2-2S)+O(\Delta).}                           \tag{1}
~~~

In particular

~~~math
            \frac{\gamma}{2}-O(1/T)\le\frac{A_2}{Q}
                                  \le\gamma+O(1/T).                   \tag{2}
~~~

The proof will also recover $S_2-2S$ from **one sharp count** at the endpoint $N_2$. The [general Tauberian inequality](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#one-finite-inequality) gives nonnegativity for all such sets. The scale and the coefficient in (1) use the arithmetic of the readings.

## All the slopes of the four-digit counts

Use $R=\lfloor\rho^{-1/6}/T^7\rfloor$, $1\le r\le R+1$, and let $d$ denote the degree of the unit lifting $y$. Write

~~~math
                  K_i=S_i-S_{i-1},\qquad s=d\ln2 .
~~~

By [the curvature theorem (1)–(3)](each-additional-derivative-costs-more-than-the-previous-one.md), the $K_i$ are strictly increasing with consecutive differences comparable to $Q$ and $K_i=S+O(rQ)$. We have $rQ=o(S)$ and $rd\ll\Delta$.

**Theorem 2.** For coprime integers $a\ge b\ge1$ with $d\ln(2+2a)\le n/4$,

~~~math
 \begin{aligned}
 \ln|b\cdot B_r+a\cdot B_r|-S_r
   &=\min_{0\le i\le r}\{S_i+(r-i)d\ln a\}+O(\Delta)
   \\ &=\sum_{i=1}^r\min(K_i,d\ln a)+O(\Delta).
 \end{aligned} \tag{3}
~~~

The error is uniform, with no factor $r$ multiplying it. Thus the contribution from adding the $r$-th reading saturates at $K_r$ to this accuracy. In particular the distance in $l$ between consecutive breaks of the model for $f_r$ is comparable to $Q/d$ and tends to infinity.

To prove (3), use the [norm test and the chain of ideals (8)](each-additional-derivative-costs-more-than-the-previous-one.md#counting-in-the-chain-of-ideals). View the inputs in $\Lambda=\mathbb Z[Z]/(P^r)$ with its width-$`n`$ Lewis metric, where $P$ is the minimal polynomial of the lifting unit. Two outputs coincide precisely when their lifts coincide, by the condition on $a$. Each input has norm at most $\sqrt g$, with $g=rd$.

In $\Lambda^2$ the solutions of $bu+av=0$ are $(az,-bz)$ for $z\in\Lambda$, since the lattice is free abelian. Their product norm is $`\sqrt{a^2+b^2}\|z\|`$. Thus in a ball of radius $C\sqrt g$ for fixed $C\ge1$ their log count is

~~~math
      L+O_C(\Delta),\qquad
      L=\max_{0\le i\le r}\{S_r-S_i-(r-i)d\ln a\}.
~~~

Here replacing $\sqrt{a^2+b^2}$ by $a$ costs $O(g)$. Each fiber has log size at most $L+O(\Delta)$ by subtracting one member, giving the lower bound $2S_r-L-O(\Delta)$ on log image size. For the other direction choose one input pair per image and add to each all the kernel points in the ball of radius $\sqrt g$. The translates are disjoint and fit in the ball of radius $3\sqrt g$. By (8) at scale one on each factor, this last ball contains at most $\exp(2S_r+O(\Delta))$ lattice points. This gives the upper bound. The increments $K_i$ are increasing, proving the second expression in (3).

## The endpoint and the average

Write $\bar K=S_r/r$ and

~~~math
                 L_r=\sum_{i=1}^r(K_i-\bar K)_+
                      =\frac12\sum_{i=1}^r|K_i-\bar K|.
~~~

In particular $L_1=0$ and $L_r\asymp r^2Q$ for $r\ge2$. For the latter bound, pair each term in the lower half with the corresponding term in reverse order in the upper half and use the consecutive gaps.

All $l$ with $sl\le2S$ are admissible in (3) at $a=2^l,b=1$, since $S=o(n)$. Through $sl\le3S/4$ we have $f_r(l)=rsl+O(\Delta)$, and $\bar K\sim S$ uniformly. In particular the first crossing exists here and

~~~math
            s N_r=\bar K+O(\Delta/r+s),\qquad
            S_r-f_r(N_r)=L_r+O(\Delta).                               \tag{4}
~~~

The first estimate follows by using $m_r$ and $m_r-1$, since $s=o(S)$, and the second by substituting back into (3), using $rs\ll\Delta$. In particular $N_r\asymp S/d\to\infty$. For $r=2$ we get

~~~math
                  2(S_2-f_2(N_2))=S_2-2S+O(\Delta).
~~~

At $N=N_r$ put $C(l)=\sum_i(sl-K_i)_+$. Then $C(N)=L_r+O(\Delta)$ by (4). The deviation from the chord is

~~~math
               f_r(l)-\frac lN f_r(N)
                       =\frac lN L_r-C(l)+O(\Delta).
~~~

The term $C(l)$ vanishes except possibly in the last $O(1+rQ/s)$ positions and is bounded by $O(r^2Q)$ there. Since

~~~math
        \frac1N\sum_{l=1}^{N-1}(1-1/N)^{l-1}\frac lN
                 =\int_0^1 x e^{-x}\,dx+O(1/N)=\gamma+O(1/N),
~~~

we obtain

~~~math
 \boxed{\displaystyle A_r=\gamma L_r+
       O\left(\Delta+r^2Q\left(\frac{rQ}{S}+\frac1{N_r}\right)\right).} \tag{5}
~~~

Now $rQ/S\ll r/j\ll\rho^{1/6}$ and $1/N_r\ll d/S\ll\rho^{1/3}$. Thus the error in (5) is $O(r^2\Delta)$. For $r=2$ this proves (1), and the bounds on $S_2-2S$ prove (2). More generally if $\ln(2r)=o(T)$ the curvature theorem gives

~~~math
 A_r=\frac{\gamma}{2}\left\lfloor\frac{r^2}{4}\right\rfloor
               (S_2-2S)+O\left(r^2 Q\frac{1+\ln r}{T}\right).
~~~

Indeed $K_i=S+(i-1)(S_2-2S)+O(rQ(1+\ln r)/T)$, and the sum of the positive deviations from the mean of $0,\ldots,r-1$ is $\lfloor r^2/4\rfloor/2$.

## The same test inside a single cyclic group

There is no need to enlarge the group, even for growing $r$. Put

~~~math
 \begin{aligned}
        w_i(r)&=y^i\sum_{h=0}^{r-1}\binom{i}{h}y^{3nh},
        \\ C_r&=\left\{\sum_{i=0}^{n-1}\epsilon_i w_i(r):
                                      \epsilon_i\in\{0,1\}\right\}
                        \subseteq\mathbb F_p .
 \end{aligned}
~~~

On the selected sequence, simultaneously for all $1\le r\le R+1$,

~~~math
 \boxed{\displaystyle
 |C_r|=|B_r|,\qquad |C_r+2^l\cdot C_r|=|B_r+2^l\cdot B_r|
                                  \quad(1\le l\le N_r).}               \tag{6}
~~~

The lifted unit supplies the separation here. It suffices to check the kernel on differences of the allowed words. For such a difference $F(Z)=\sum f_i Z^i$, put $F_h(Z)=\sum_i\binom ih f_i Z^i$. Its value at $y$ is the $h$-th Hasse reading times $y^h$. The combined polynomial $\sum_{h<r} Z^{3nh}F_h(Z)$ has width at most $3rn$. Its coefficient sum in absolute value is at most $M=r n^r(1+2^{N_r})$. By (4) and [the degree bounds (3)](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions),

~~~math
 d\ln M\le (1+o(1))S,\qquad 3rnH+d\ln M=o(n).
~~~

Thus vanishing at $y$ implies vanishing at the unit $\beta$, by the norm test. Suppose $h$ is the first index with $F_h(\beta)\ne0$. At each conjugate $z$ with $|z|\le1$, after dividing out $z^{3nh}$ the later terms give $|F_h(z)|\le M|z|^{3n}$. At every other conjugate $|F_h(z)|\le M|z|^n$. Since the product of the contracting moduli is $e^{-H}$, we get

~~~math
             1\le |\mathrm{Norm}(F_h(\beta))|
                         \le M^d e^{-2nH}<1 ,
~~~

a contradiction as $nH\sim S$. So all the $F_h$ vanish at the unit and hence at $y$. The converse is immediate. This proves (6), including preservation of the first crossing because the equalities hold from $l=1$ onwards.

## Two first crossings suffice

For $r=2$ the new positions are simply $y^i(1+i y^{3n})$. Compare their crossing with that of the original geometric progression. Equation (4) gives

~~~math
 \boxed{\displaystyle
        S\left(\frac{m_2}{m_1}-1\right)
           =\frac{S_2-2S}{2}+O(\Delta)
           =\frac{A_2}{\gamma}+O(\Delta).}                             \tag{7}
~~~

In particular the following statement would prove uniform exponential growth. It only involves ordinary subsets of two lists in the same cyclic group.

For $n=2^j$ let $`S_*`$ be the minimum log subset count on $1,y,\ldots,y^{n-1}$ over $n$-bit primes and multipliers of order at least $n$. Ask for fixed $\eta,\delta>0$ so that at all sufficiently large $j$ and for every such pair with

~~~math
  0\le S-S_*\le Q/10,\qquad
       \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}{j},\qquad S\le\eta n ,
~~~

either one of the two crossings for $C_1,C_2$ is absent through $n$, or

~~~math
             \frac{S}{Q}\left(\frac{m_2}{m_1}-1\right)
                         \notin [1/2-\delta,1+\delta].
~~~

Indeed under failure the selected pairs eventually satisfy these hypotheses, both crossings exist by (4) and (6), and (2) and (7) put the expression inside that interval. Establishing the exclusion remains open.
