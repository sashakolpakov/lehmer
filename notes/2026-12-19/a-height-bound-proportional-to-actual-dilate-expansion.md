# A height bound proportional to actual dilate expansion

Small expansion of a binary set in a prime field controls the height of a lift of the dilating scalar. The error is proportional to the expansion cost itself. This matters when that cost stays bounded while the set grows. We spend a fixed fraction of the logarithm of its size on repeated powers of the **same** scalar.

## The estimate

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $1\le m\le n$ and let $y\in\mathbb F_p^\times$ have order at least $m$. Put

~~~math
 \begin{aligned}
 B&=\left\{\sum_{i=0}^{m-1}b_i y^i:b_i\in\{0,1\}\right\},
    & S&=\ln|B|,\qquad \rho=S/m,
 \\ t(a)&=\ln(|B+a\cdot B|/|B|)\quad(a\ne0),
    & Q&=2S-\ln|B+y^m\cdot B|,
 \\ T&=\ln(1/\rho), & E&=\frac{\ln(2+T)}{1+T}.
 \end{aligned}
~~~

Write $a\cdot B$ for scalar multiplication, $h$ for absolute logarithmic Weil height and $H$ for log Mahler measure, so $H(z)=[\mathbb Q(z):\mathbb Q]h(z)$.

**Theorem.** There are absolute constants $C,c>0$ for which the following holds for all sufficiently small $\rho$. Put $\eta=CEQ/S$, so $0\le\eta\le CE$ and we can assume $\eta<1/4$. There is a nontorsion algebraic unit $\beta$ of degree $d$ reducing to $y$, with

~~~math
       mH(\beta)+cdT\le S,\qquad d\ll Q/T.
~~~

Every $a$ with $t(a)\le(1-\eta) S$ lifts at the same prime to $b_a\in\mathbb Q(\beta)^\times$ with

~~~math
             \boxed{\displaystyle d h(b_a)\le(1+\eta)t(a).}          \tag{1}
~~~

In particular, writing $t_0=\min_{a\ne0}t(a)$, the degree of this one field satisfies

~~~math
                  d\ln 2\le 3(1+\eta)t_0 .                            \tag{2}
~~~

All relations $\prod_i a_i^{v_i}=y^j$ among the covered scalars, with arbitrary integer exponents, hold for their lifts when

~~~math
        (1+\eta)\sum_i |v_i|t(a_i)+|j|H(\beta)+d\ln2<\ln p.            \tag{3}
~~~

## Repeated powers

The [affine intersection theorem (1) and (2)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-height-bound) gives the asserted $\beta$. The largest fiber of $(u,v)\mapsto u-av$ on $B^2$ has size at least $|B|e^{-t(a)}$ by central symmetry. Thus the theorem supplies common lifts with

~~~math
               d h(b_a)\le t(a)+C_1 E Q                               \tag{4}
~~~

whenever $S-t(a)>C_1 Q/T$. Here $Q>0$ follows from the degree bound. Choosing $C$ large enough covers all the scalars in (1).

The Ruzsa triangle inequality with intermediate set $a\cdot B$ gives $t(ab)\le t(a)+t(b)$ since $-B$ is a translate of $B$. Also $t(a)>0$ since $1<|B|<p$ and no nonzero translation preserves $B$. Put

~~~math
                     k=\max\{1,\lfloor S/(2t(a))\rfloor\}.
~~~

For $1\le i\le k$, we can apply (4) to $a^i$. Indeed when $k\ge2$ we have $t(a^i)\le i t(a)\le S/2$. Every one of these lifts satisfies $d h(b_{a^i})\le 2S$.

For a nonzero element $z$ of this field integral and zero at the chosen prime, the numerator ideal has norm at least $p$. Thus $\ln p\le d h(z)$ by the product formula. Apply this to the difference $b_{a^i}-b_a b_{a^{i-1}}$ if it is nonzero, for $2\le i\le k$. The height inequality would give $\ln p\le6S+d\ln2$, impossible for sufficiently small $\rho$, as $S\le n\rho$ and $d\ll S/T$. Consequently $b_{a^k}=b_a^k$ and

~~~math
           d h(b_a)\le t(a)+\frac{C_1 E Q}{k}
                    \le (1+4C_1 E Q/S)t(a).
~~~

This proves (1). The same numerator argument applied to $\prod b_{a_i}^{v_i}\beta^{-j}-1$ proves (3), since the lifts are units at the reduction prime.

## Detecting degree with the scalar two

Choose $a$ minimizing $t$. Plünnecke's inequality with base set $a\cdot B$ gives

~~~math
               |B+2\cdot B|\le|B+B+B|\le e^{3t_0}|B|.
~~~

Indeed one can add three copies of $B$ to a nonempty subset of the base with growth at most $e^{3t_0}$, and keep just one translate of $B+B+B$. If $3t_0>S/2$, (2) follows from $d\ll S/T$. Otherwise the lift of the scalar two is the rational integer two, since a nonzero difference would give $\ln p\le d h(b_2)+2d\ln2$. Applying (1) proves (2).

## Simultaneous roots and the smallest expansion

Let $D(v)$ be the least degree of a nontorsion unit with $H<v$, with infinity if none exists. For every $q\ge2$ and $x^q=y$,

~~~math
 \boxed{\displaystyle t(x)\ \ge
     \ (1-2\eta)\min\left\{ S,\frac{\ln p}{q},
                      \frac{\ln 2}{3}D(\rho/q)\right\}.}             \tag{5}
~~~

In fact take **all** pairs $(q,x)$ with $x^q=y$ and

~~~math
               t(x)<(1-2\eta)\min\{S,(\ln p)/q\}.                     \tag{6}
~~~

We have $H(\beta)+d\ln2\ll Q/T<\eta\ln p$ by the degree bound and $d\ge1$, increasing $C$ if needed. Hence (3) gives $b_x^q=\beta$. Let $L$ be the least common multiple of all the resulting $q$, taking $L=1$ for an empty set. The list is finite since $t_0>0$. Choose one lift per $q$ and integers $c_q$ with $\sum c_q L/q=1$. Then $\gamma=\prod b_x^{c_q}$ satisfies $\gamma^L=\beta$, using $\gamma=\beta$ in the empty case. It generates the same field, and it and its inverse are integral by taking powers. Thus

~~~math
          H(\gamma)=H(\beta)/L<\rho/L,\qquad
          D(\rho/L)\le d\le 3(1+\eta)t_0/\ln2.                      \tag{7}
~~~

This proves (5). By the [Dobrowolski bound](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), we also have

~~~math
       L\ll \rho
          \left(\frac{\ln(3+t_0)}{\ln\ln(5+t_0)}\right)^3 .           \tag{8}
~~~

The constants are absolute. Even when $m=n$, this charges each successful root against the cheapest expansion over **all** nonzero scalars. A proof that these costs grow without bound for one fixed stride at a fixed sufficiently small positive cutoff would settle the uniform growth question, by the [bounded expansion construction](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#realizing-bounded-expansion-at-the-original-length).
