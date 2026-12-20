# A lower bound for the first multiplicative moment

At the first factorial crossing the multiplicative spectrum of a fixed-size sum would have to satisfy two different estimates if the ordinary growth exponent could tend to zero. Its first moment would be $o(s)$, where $s$ is that exponent, but its ratio to $s^2$ would tend to infinity at almost all nearby widths. We prove a logarithmic gain over $s^2$ by counting pairs that use **both** ends of an interval.

## The moment and the crossing

Let $p$ be an odd $n$-bit prime, let $x$ have order at least $n$ and write $g_i=x^i$. Set

~~~math
       s=\frac1n\ln\#\left\{\sum_{i\in A}g_i:A\subseteq[0,n)\right\},
                    \qquad S=ns .
~~~

At width $m\le n$ let $D_{m,h}$ denote the probability that two uniform disjoint $h$-sets in $[0,m)$ have equal sums. Take

~~~math
         q_m=\min\{1\le h\le m/2:(2h)^{2h}D_{m,h}\ge (2h)!\}.
~~~

For the moment itself use **independent** sets, allowing intersections. Let $f_{m,h}(a)$ count $h$-sets in $[0,m)$ with sum $a$, and put

~~~math
    B_{m,h}=\sum_{a\in\mathbb F_p} f_{m,h}(a)^2,\qquad
    B^*_{m,h}=B_{m,h}-f_{m,h}(0)^2 .
~~~

For $h=q_m$ and $`B^*_{m,h}>0`$, define the probability on multiplicative characters of $\mathbb F_p^\times$ by

~~~math
    \nu_m(\chi)=
        \frac{\left|\sum_{a\ne0} f_{m,h}(a)\chi(a)\right|^2}
             {(p-1)B^*_{m,h}},\qquad
    v(\chi)=|1-\chi(x)|,\qquad c_j(m)=\mathbb E_{\nu_m}\chi(x)^j .
~~~

By orthogonality $c_j(m)$ is real. For any width $l$ and size $a$ in range write

~~~math
       \gamma_{l,a}=1-\frac{B_{l-1,a}}{B_{l,a}} .
~~~

This is the conditional probability that the union of two independent $a$-sets uses the first position given equality of their sums, **including zero**. Indeed avoiding the first site leaves the count at width $l-1$ by translation. The last site gives the same probability.

## The lower bound

Suppose that ordinary binary sums have no uniform positive growth exponent. On the sequence of the [multiplicative concentration theorem](concentration-of-the-multiplicative-spectrum-of-a-fixed-size-sum.md#the-finite-statistic) we have $s\to0$ and $S\to\infty$. For any fixed $C>0$ take

~~~math
 \begin{aligned}
    M&=\lfloor C/s\rfloor,\qquad \mathcal I=[n-M,n)\cap\mathbb Z,
    \\ \mathcal H&=\{q_m:m\in\mathcal I\},
    \\ \Gamma&=\max\{\gamma_{l,a}:n-2M\le l\le n,
                        \ a\in\mathcal H\cup(\mathcal H-1)\}.
 \end{aligned}
~~~

Here $\mathcal H-1$ is the set of the preceding sizes. All the crossings are finite and all the required denominators are positive eventually. We have $(1+o(1))s^2/4\le\Gamma=o(s)$. Define

~~~math
               R=s/\Gamma,\qquad J=\lfloor R/\ln R\rfloor .
~~~

**Theorem.** Outside $o(M)$ widths $m\in\mathcal I$, at the actual first crossing $h=q_m$,

~~~math
 \boxed{\begin{aligned}
        1-c_j(m)&\ge (1/4-o(1))\,j s^2
                              \qquad (1\le j\le J),
        \\ \mathbb E_{\nu_m} v &\ge
               \left(\frac1{2\pi}-o(1)\right)s^2\ln(s/\Gamma).
 \end{aligned}}                                                       \tag{1}
~~~

The same exceptional set works for all the shifts. In particular $\mathbb E_{\nu_m}v/s^2$ tends to infinity in probability for uniform $m\in\mathcal I$. For $0<a<1$ we also get $\mathbb E_{\nu_m}v^a\ge(1/8-o(1))s^2J^{1-a}$ since $1-\Re(\chi(x)^J)\le 2(Jv)^a$.

The [upper estimate (1)](concentration-of-the-multiplicative-spectrum-of-a-fixed-size-sum.md#the-finite-statistic) gives $\mathbb E_{\nu_m}v=o(s)$ throughout this interval. The factor $\ln(s/\Gamma)$ in (1) tends to infinity, but the argument gives no prescribed rate for that divergence. A uniform lower bound proportional to $s$ would suffice for the growth conjecture and remains open.

## Widths and endpoint counts

We record the uniform estimates needed for the proof. At all widths $l\sim n$ we have $2q_l\sim S$ by the [end-gap theorem and its deletion estimate](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#uniform-control-after-arbitrary-deletions). Whenever $2a/S\to1$, the [independent-pair calculation (7) and (8)](concentration-of-the-multiplicative-spectrum-of-a-fixed-size-sum.md#passing-from-disjoint-to-independent-pairs) gives

~~~math
   B^*_{l,a}\sim B_{l,a},\qquad
   \frac{B_{l-1,a-1}}{B_{l,a}}\sim s^2/4,\qquad
   (1+o(1))s^2/4\le\gamma_{l,a}=o(s).                                 \tag{2}
~~~

The numerator of the middle ratio counts pairs with the first site common to both sets. In the last estimate, including equal sums of zero changes the probability by at most $f_{l,a}(0)^2/B_{l,a}=o(s^2)$. This gives the stated bounds on $\Gamma$, uniformly by taking arbitrary sequences of widths and sizes. Consequently

~~~math
       J\to\infty,\qquad J=o(M),\qquad
       J^2\Gamma\le\frac{s^2}{\Gamma\ln^2 R}=o(1).
~~~

Also $|\mathcal H|=O_C(1)$. Here is the [crossing argument](recovering-the-end-gaps-at-a-moving-integer-crossing.md#the-spacing-of-the-crossings) on this one prime. Write $L_l(a)=\ln D_{l,a}+2a\ln(2a)-\ln((2a)!)$. In the indicated range $l\sim n$, $2a/S\to1$,

~~~math
     L_l(a)-L_{l-1}(a)=-(1+o(1))s,\qquad
     L_l(a+1)-L_l(a)=2+o(1).
~~~

For the first formula the ratio of disjoint probabilities is $(1-2a/l)/(1-e)$ where $e=o(s)$ is the conditional probability of using the first position by the end-gap theorem. The second follows from the [consecutive-size ratio (1)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle) and the factorials. Thus $0\le L_m(q_m)\le 2+o(1)$, since the preceding size fails. At a fixed reference width in $\mathcal I$ every $q_m$ therefore has score bounded in absolute value by $2+C+o(1)$, by summing the first formula. The second formula applies between the smallest and largest such sizes, so there can be only $O_C(1)$ of them.

For any fixed $a\in\mathcal H\cup(\mathcal H-1)$, counts $B_{l,a}$ throughout $n-2M\le l\le n$ are within a factor $1+o(1)$ of $B_{n,a}$ by telescoping the ratios $1-\gamma_{l,a}$, since $M\Gamma=o(1)$. Now let

~~~math
       P_{l,a}=B_{l,a}-2B_{l-1,a}+B_{l-2,a}.
~~~

By inclusion-exclusion this counts equal pairs whose union uses both endpoints. In particular it is nonnegative, and

~~~math
       \sum_{l=n-2M+2}^{n} P_{l,a}
                \le B_{n,a}-B_{n-1,a}\le\Gamma B_{n,a}.               \tag{3}
~~~

## Replacing all shifted intervals by one interval

Discard the last $J$ widths of $\mathcal I$. For the rest take $h=q_m$, $f=f_{m,h}$ and $`B^*=B^*_{m,h}`$. On functions on **all** of $\mathbb F_p$ with counting measure write

~~~math
        Uf(a)=f(x^{-1}a),\qquad \tau_z f(a)=f(a-z).
~~~

For an interval $I$ let $b_I$ be the count function for $(h-1)$-sets on $I$. Splitting off the first and last positions gives

~~~math
 \begin{aligned}
       f-Uf&=(\tau_1-\tau_{g_m})b_{[1,m)},
       \\ f-U^j f&=\sum_{i=0}^{j-1}
                      (\tau_{g_i}-\tau_{g_{m+i}}) b_{[1+i,m+i)} .
 \end{aligned}                                                        \tag{4}
~~~

The first equality cancels the $h$-sets in $[1,m)$, and the second telescopes. Since the difference vanishes at zero,

~~~math
          2B^*(1-c_j(m))=\|f-U^j f\|_2^2 .                            \tag{5}
~~~

For $1\le j\le J$ put $b=b_{[j,m)}$. This common interval lies in all $j$ intervals of (4). The count functions are nonnegative with $b\le b_{[1+i,m+i)}$ pointwise. Consequently

~~~math
 \begin{aligned}
   \|b_{[1+i,m+i)}-b\|_2^2
        &\le B_{m-1,h-1}-B_{m-j,h-1}
                     \le j\Gamma B_{m-1,h-1},
   \\ \|b\|_2^2&=B_{m-j,h-1}\sim(s^2/4)B^* .
 \end{aligned}                                                        \tag{6}
~~~

We used translation invariance of the squared norm, the successive width ratios and (2). Write

~~~math
       L_j=\sum_{i\lt j}\tau_{g_i}b,\qquad
       R_j=\sum_{i\lt j}\tau_{g_{m+i}}b ,
~~~

with indices starting at zero. Replacing the right side of (4) by $L_j-R_j$ costs at most $2j\sqrt{j\Gamma B_{m-1,h-1}}$ in norm. Divided by $`\sqrt{j}\|b\|_2`$ this is $O(J\sqrt\Gamma)=o(1)$. Both squared norms $`\|L_j\|_2^2,\|R_j\|_2^2`$ are at least $`j\|b\|_2^2`$ by nonnegativity. It remains to control the inner product.

## Opposite endpoints

For $0\le i,k<j$, a contribution to $\langle\tau_{g_i}b,\tau_{g_{m+k}}b\rangle$ is a pair of $(h-1)$-sets in $[j,m)$ whose sums become equal on adjoining site $i$ to the first and $m+k$ to the second. These sites are distinct and outside the common interval. They are the two extreme sites of the enlarged pair. Translating by $-i$ therefore injects these contributions into the pairs counted by $P_{m+k-i+1,h}$. Thus

~~~math
     0\le\langle L_j,R_j\rangle\le
           W_j(m)=\sum_{0\le i,k\lt j}P_{m+k-i+1,q_m}.
~~~

All width indices on the right are between $n-2M+2$ and $n$. Let $\mathcal I'$ denote the retained widths. For fixed $i,k$ and a fixed choice $a=q_m$ the indices $m+k-i+1$ are distinct as $m$ varies. By (3), the comparison $`B^*_{m,a}\sim B_{n,a}`$ and the bounded number of choices for $a$,

~~~math
       \frac1M\sum_{m\in\mathcal I'}
            \frac{W_j(m)}{B^*_{m,q_m}}\ll_C j^2\Gamma s .               \tag{7}
~~~

To obtain a simultaneous bound use that $W_j(m)$ increases weakly in $j$. For each $j\le J$ round up to the next power of two or to $J$, whichever is smaller. The distinct rounded values sum to $O(J)$ and the rounding increases $j$ by at most a factor two. Hence

~~~math
       \frac1M\sum_{m\in\mathcal I'}\max_{1\le j\le J}
          \frac{W_j(m)}{j s^2 B^*_{m,q_m}}
                             \ll_C J\Gamma/s=o(1).
~~~

By Markov's inequality, outside $o(M)$ widths the inner product is $`o(j s^2 B^*)`$ uniformly through $J$. At these widths $`\|L_j-R_j\|_2^2\ge(2-o(1))j\|b\|_2^2`$. The norm error in (6) preserves this bound for $f-U^j f$. Equations (5) and (6) prove the first line of (1).

Finally, for real $\theta$,

~~~math
   |1-e^{\mathrm i\theta}|=\frac8\pi\sum_{j\ge1}
                              \frac{1-\cos(j\theta)}{4j^2-1}.
~~~

This is the absolutely convergent cosine series obtained by integrating $2\sin(\theta/2)$ on $[0,\pi]$ against the cosines. Take the expectation, retain the first $J$ nonnegative terms and use $\sum_{j\le J}j/(4j^2-1)=\tfrac14\ln J+O(1)$. Since $\ln J\sim\ln R$, the second line of (1) follows.
