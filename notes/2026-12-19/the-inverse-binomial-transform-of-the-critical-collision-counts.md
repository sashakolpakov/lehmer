# The inverse binomial transform of the critical collision counts

At integer collision order the binomial inverse of the coefficients is a probability law. At the rounded critical order we determine its exponential rate at **every** integer size, even though its defining sum alternates. One prescribed interval of that size already attains the full rate. We use a strict bound on the cost of adding a position outside the occupied range in the prime cycle.

## A random set in the prime cycle

Let $P$ be an odd prime, $n=\lceil\log_2 P\rceil$, $I=[0,n)\cap\mathbb Z$, and $x\in\mathbb F_P^\times$ of order at least $n$. For $J\subseteq I$ let $Y(J)$ be the number of ordinary binary sums on the powers indexed by $J$, and $C(J)$ the probability that two independent fair binary words on $J$ give the same sum. Write

~~~math
      M=\ln Y(I),\qquad h=M/n,\qquad
      A_j(r)=\sum_{|J|=j} C(J)^r,\qquad
      G(r)=\sum_{j=0}^n A_j(r).
~~~

For a positive integer $r$ draw independent uniform frequencies $\xi_1,\ldots,\xi_r$ in $\mathbb F_P$. Given them, include each site $i$ in a random set $\mathcal A$ independently with probability

~~~math
        W_i=\prod_{a=1}^r w_i(\xi_a),\qquad
        w_i(\xi)=\frac{1+\cos(2\pi\xi x^i/P)}2 .
~~~

Write $T=|\mathcal A|$. Fourier inversion gives $C(J)=\mathbb E_\xi\prod_{i\in J}w_i(\xi)$ and therefore

~~~math
 \begin{aligned}
     \Pr(J\subseteq\mathcal A)&=C(J)^r,\qquad
     \mathbb E\binom{T}{j}=A_j(r),\qquad \mathbb E 2^T=G(r),
     \\ \Pr(T=k)&=\sum_{j=k}^n(-1)^{j-k}\binom jk A_j(r).
 \end{aligned}                                                        \tag{1}
~~~

Indeed $\mathbb E u^T=\sum_j A_j(r)(u-1)^j$. Conditional on $J\subseteq\mathcal A$, the frequencies are still independent, each with density $\prod_{j\in J}w_j/C(J)$ relative to uniform. Write $\mu_J$ for this one-frequency law. The remaining sites are still conditionally independent given the frequencies, with their original probabilities.

## The critical order

Suppose uniform exponential growth fails and take the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Use the [lifting unit](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) $\beta$ reducing to $x$ with degree $d$ and log measure $H$ satisfying

~~~math
                  H\sim h\to0,\qquad d\ln n=o(M).
~~~

Take $r=\lceil(\ln2)/h\rceil$. The [critical sum estimate (10)](counting-and-covering-masks-with-small-subset-sums.md#one-generating-function-and-its-coefficients) with $z=1$ and statistic $-\ln C$ gives $\ln G(r)=o(n)$, since rounding up can only decrease the sum. The statistic lies between the negative log largest atom and the log support by the elementary bounds for a sum of squared probabilities.

**Theorem.** Uniformly over every interval $J\subseteq I$, including the empty interval, and $k=|J|$,

~~~math
   \boxed{\displaystyle
       \ln\Pr(\mathcal A=J)=-k\ln2+o(n),\qquad
       \ln\Pr(T=k)=-k\ln2+o(n).}                                    \tag{2}
~~~

In particular the inverse in (1) is positive at every size. There is also a uniform conditional inequality. For **any** $J$ and $i$ strictly to the left or strictly to the right of every member of $J$,

~~~math
  \boxed{\displaystyle
    \Pr(i\in\mathcal A\mid J\subseteq\mathcal A)
       =\left(\frac{C(J\cup\{i\})}{C(J)}\right)^r
       \le \left(\frac{1+e^{-H}}2\right)^r
       \le 2^{-1/2}+o(1).}                                          \tag{3}
~~~

The [limiting insertion ratios](individual-coefficients-and-ratios-at-growing-collision-orders.md#how-much-one-more-bit-costs) permit an insertion cost $o(h)$ at many unused sites below half density. Inequality (3) excludes this at any exterior site. Its proof controls higher harmonics as well, which will let us require **all** exterior sites to be absent in (2).

## A bound for every exterior harmonic

For the same $i,J$, uniformly for integers $1\le k\le n^2$,

~~~math
  0\le \mathbb E_{\mu_J}\cos(2\pi k \xi x^i/P)
       \le\exp\left(-\frac{e^{2H}-1}{2}\,k^2\right)
       \le e^{-H k^2}.                                              \tag{4}
~~~

Let $D_j$ be independent signed digits with probabilities $1/4,1/2,1/4$ at $-1,0,1$. Fourier inversion identifies the cosine mean with

~~~math
      \frac{\Pr(\sum_{j\in J} D_j x^j=kx^i)}{C(J)} .
~~~

Suppose first that $j>i$ for every $j\in J$. Put $\alpha=\beta$ and $a_j=j-i$. On the displayed event $\sum_j D_j\alpha^{a_j}=k$ in characteristic zero. Otherwise a nonzero algebraic integer would reduce to zero with log absolute norm at most $nH+d\ln(n+n^2)=o(\ln P)$. When $j\lt i$ for all $j$, set $\alpha=\beta^{-1}$ and $a_j=i-j$. The identical argument applies since $\beta$ is a unit and its inverse has log measure $H$.

By the [contracting projection formula](all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) at multiplicity one, there is a real additive functional on $\mathbb Z[\alpha]$ with values $v_l$ on $\alpha^l$ satisfying

~~~math
                 v_0=1,\qquad\sum_{l\ge1}v_l^2=(e^{2H}-1)^{-1}.
~~~

In fact these are the coordinates of the projection of $e_0$ onto the contracting modes, divided by its squared norm. Thus the event in the numerator forces $\sum_j D_j v_{a_j}=k$. Multiply its probability by $e^{u k}$ for $u\ge0$ and insert the resulting digit tilt into Fourier inversion. The absolute value of the tilted factor at angle $y$ is

~~~math
    \left|\frac{1+\cos(y-\mathrm i u v_{a_j})}{2}\right|
            =\frac{\cos y+\cosh(u v_{a_j})}{2}.
~~~

Each factor is the old $w_j$ plus $(\cosh(u v_{a_j})-1)/2$. In the expansion, the average omitting a subset $B$ of the old factors is $C(J\setminus B)\le2^{|B|}C(J)$ by requiring those digits to be zero in the original return. Consequently

~~~math
   e^{u k}\Pr\left(\sum_j D_j x^j=kx^i\right)
      \le C(J)\prod_{j\in J}\cosh(u v_{a_j})
      \le C(J)\exp\left(\frac{u^2}{2(e^{2H}-1)}\right).
~~~

Take $u=k(e^{2H}-1)$ to get (4). At $k=1$ this proves (3) by conditional independence of the frequencies.

## The cost of excluding exterior sites

For the next estimates condition on $J\subseteq\mathcal A$ and write $\mathbb E_J$ for this expectation. If $i$ is exterior to $J$, then for integers $1\le l\le n^2$,

~~~math
    \mathbb E_J W_i^l
        =\big(\mathbb E_{\mu_J} w_i^l\big)^r
        \le\left(\mathbb E e^{-H S_l^2}\right)^r,                    \tag{5}
~~~

where $S_l$ is a sum of $l$ independent digits of the law just used. Indeed $w_i^l$ is their characteristic function at $2\pi\xi x^i/P$ and (4) applies to every nonzero value of the sum.

For absolute constants $c,C>0$ the expectation inside the power in (5) is bounded by both

~~~math
             \exp(-c\min(1,Hl)),\qquad C/\sqrt{Hl}.
~~~

The first follows from $\mathbb E S_l^2=l/2$ and $\mathbb E S_l^4=O(l^2)$, which give a constant lower bound on $\Pr(S_l^2\ge l/4)$ by Cauchy–Schwarz. For the second use $S_l\sim\mathrm{Binomial}(2l,1/2)-l$, with largest probability $O(l^{-1/2})$, and sum the Gaussian on the integers. In particular there is an absolute $C_1$ such that for sufficiently late inputs

~~~math
              \mathbb E_J W_i^l\le C_1 l^{-2}
                              \qquad(1\le l\le n^2).                 \tag{6}
~~~

Indeed for $Hl\le1$ use $rH\to\ln2$ in the first bound. Otherwise use the second bound for four factors of the power and the first bound for the remaining $r-4$. The coefficient $C^4 H^{-2}e^{-c(r-4)}$ stays bounded.

Write $E$ for the event that the frequency tuple is not identically zero. On $E$, every $i$ has $1-W_i\gg P^{-2}$ because $x^i$ is nonzero. Hence $-\ln(1-W_i)=O(n)$. For $0\le w<1$, the tail of the series for $-\ln(1-w)$ beyond index $n^2$ is at most $w^{n^2}(-\ln(1-w))$. Using (6) and $\mathbb E_J W_i^l\le\mathbb E_J W_i$ gives

~~~math
 \begin{aligned}
   \mathbb E_J[\mathbf 1_E(-\ln(1-W_i))]
      &\le \sum_{l=1}^{n^2}\frac{\sqrt{C_1\mathbb E_J W_i}}{l^2}
                                           +O(n^{-3})
      \\ &\ll \sqrt{\mathbb E_J W_i}+n^{-3}.
 \end{aligned} \tag{7}
~~~

The integrand is defined to be zero off $E$. Its restriction matters since the all-zero tuple has positive probability. Uniformly for all $J$, $\Pr(E^c\mid J\subseteq\mathcal A)=(P C(J))^{-r}=o(1)$ since $C(J)\ge1/Y(J)\ge e^{-M}$ and $M=o(\ln P)$.

Let $B$ be any set of exterior sites, and put $q=\mathbb E_J|\mathcal A\cap B|=\sum_{i\in B}\mathbb E_J W_i$. Conditional independence, Jensen on $E$, (7) and Cauchy–Schwarz now give

~~~math
    \boxed{\displaystyle
       \Pr(\mathcal A\cap B=\varnothing\mid J\subseteq\mathcal A)
               \ge (1-o(1))\exp(-C_2\sqrt{|B|q}-O(n^{-2})).}          \tag{8}
~~~

In particular $q=o(n)$ suffices to require all these absences at a cost $o(n)$ in negative log probability. The constants in (6)–(8) are independent of the positions of the sites.

## Proof of the exact size estimates

Let $J$ be any interval of size $k$. At the lifting unit the [embedding bound](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) and translation invariance give $\ln Y(J)\le kH+d\ln(6n)$ after reduction. Thus uniformly in the interval

~~~math
        \Pr(J\subseteq\mathcal A)=C(J)^r
                 \ge e^{-r(kH+d\ln(6n))}
                 \ge \exp(-k\ln2-o(n)).
~~~

On the other hand (1) gives the upper bound $2^{-k}G(r)$ for $\Pr(T\ge k)$. Still conditioning on $J\subseteq\mathcal A$, take $B=I\setminus J$. We have

~~~math
       2^q\le\mathbb E_J 2^{|\mathcal A\cap B|}
             \le \frac{G(r)}{2^k\Pr(J\subseteq\mathcal A)}
             =\exp(o(n)).
~~~

This proves $q=o(n)$. Every site in $B$ is exterior, so (8) now proves (2). In particular for every $k$ the single alternating sum

~~~math
              \sum_{U\subseteq I\setminus J}(-1)^{|U|} C(J\cup U)^r
                      =\Pr(\mathcal A=J)
~~~

has the same exponential rate as $C(J)^r$. The assertion about the size alone in (2) follows by sandwiching between this interval probability and $\Pr(T\ge k)$.

## A variance identity across half density

The same random set gives a constraint on the shape of the [coefficient ratios](individual-coefficients-and-ratios-at-growing-collision-orders.md#the-critical-order). At any finite input and positive integer order use the law $\mathbb P_k$ obtained by weighting by $\binom Tk/A_k(r)$. Put $m_k=\mathbb E_k T$. For $0\le k\lt n$,

~~~math
       m_k=k+(k+1)\frac{A_{k+1}(r)}{A_k(r)},\qquad
       m_{k+1}-m_k=\frac{\mathop{\mathrm{Var}}_k T}{m_k-k}.              \tag{9}
~~~

Indeed $(T-k)\binom Tk=(k+1)\binom T{k+1}$, so the next law has density $(T-k)/(m_k-k)$ against the current one. All denominators are positive since $\Pr(T=n)>0$.

After drawing under $\mathbb P_k$, choose $J$ uniformly among the $k$-subsets of $\mathcal A$. Equivalently choose $J$ with weights $C(J)^r/A_k(r)$ and then draw the original variables conditional on $J\subseteq\mathcal A$. This follows by cancellation of the two binomial factors. Define the random sum

~~~math
                   V=\sum_{i\notin J} W_i .
~~~

Under this joint law $\mathbb E_k V=m_k-k$. At the selected critical inputs, for any fixed $0\lt a\lt b<1$,

~~~math
 \boxed{\displaystyle
   \frac1n\sum_{k=\lfloor an\rfloor}^{\lfloor bn\rfloor-1}
       \frac{\mathop{\mathrm{Var}}_k V}{\mathbb E_k V}
                    \longrightarrow\min(2b,1)-\min(2a,1).}          \tag{10}
~~~

In particular on an interval entirely below half density the limiting average of the variance divided by the mean is two. Above half density it is zero. The variance in (10) is over both the mask and the frequency tuple. It omits the randomness of the additional coin tosses used to obtain the set $\mathcal A$.

To prove this, the [ratio limit (1)](individual-coefficients-and-ratios-at-growing-collision-orders.md#the-critical-order) and (9) give $m_k/n\to\min(2\theta,1)$ when $k/n\to\theta\in(0,1)$. In particular $m_k-k\gg_{a,b} n$ uniformly on the indicated range. Given $J$ and the tuple, the remaining indicators are independent Bernoulli variables. Therefore

~~~math
    0\le\mathop{\mathrm{Var}}_k T-\mathop{\mathrm{Var}}_k V
      =\mathbb E_k\sum_{i\notin J} W_i(1-W_i)
      \le\mathbb E_k\sum_{i\notin J} p_i(J)(1-p_i(J)),
       \qquad p_i(J)=\left(\frac{C(J\cup\{i\})}{C(J)}\right)^r .
~~~

The last expression is $o(n)$ by the [two limiting insertion costs (4)](individual-coefficients-and-ratios-at-growing-collision-orders.md#how-much-one-more-bit-costs). Indeed for a uniform unused site $p_i(J)$ concentrates near zero and one, so the bounded product has expectation tending to zero. This is uniform in the indicated range by subsequence compactness. Substitution into (9) followed by telescoping gives (10).

The identity isolates a possible strict inequality to investigate. A uniform average strictly below two on an interior density interval below one half would contradict the critical ratio law under failure of growth. Neither the exterior estimate (3) nor (10) proves such a strict loss. Also the inverse count (2) only determines the rate on the scale $n$ and does not provide a positive lower bound on $\ln G(r)/n$.
