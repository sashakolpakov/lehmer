# Recovering the end gaps at a moving integer crossing

The first index where the factorial test succeeds moves by single steps. Near that index we can compute the spacing of the steps. This lets us sum a one-sided bound for one endpoint and recover the matching bound at almost every width, even when we recompute the crossing at each width.

## One signing and two signings

Use the [prime experiment and the signing count](two-signings-at-twice-the-first-factorial-crossing.md#one-finite-statistic). For clarity, at an $n$-bit prime we take powers $1,x,\ldots,x^{n-1}$ with $x$ of order at least $n$. For an even $k$, $T$ counts balanced zero signings on a uniform $k$-set of those positions. Each signing uses every selected site. We take $q$ to be the least positive $h$ such that
$(2h)^{2h}\mathbb E_{2h}T\ge(2h)!\binom{2h}h$. Write $\mathbb P_j$ for the law of the set with density $T^j/\mathbb E_k T^j$ for $j=1,2$, and $\mathbb P_0$ for uniform sampling. Let $U,V$ count the unused initial and final positions.

**Theorem.** If uniform exponential growth of ordinary subset sums fails, there are eligible inputs with $q\to\infty$, $a=2q/n\to0$ such that at the exact integer $k=4q$, for each $b,c\ge0$,

~~~math
 \boxed{\displaystyle
       \mathbb P_j(aU\ge b,\ aV\ge c)\longrightarrow
                        \exp(-(2-j)(b+c))\qquad (j=0,1,2).}          \tag{1}
~~~

Thus under the single-signing law the two gaps tend after scaling to independent exponentials of rate one. Under the double-signing law both escape every bounded interval.

In particular a uniform successful signing on $4q$ positions sees far fewer signings of its own set than the mean under this same sampling rule. Put

~~~math
                  M_*=\frac{\sum_{|W|=4q} T(W)^2}
                                {\sum_{|W|=4q} T(W)} .
~~~

Then on these inputs, for **every** $\epsilon>0$,

~~~math
     \boxed{\displaystyle
        \mathbb P_1(T\ge\epsilon M_*)\to0,\qquad
        \frac{\mathbb E_{4q}T^{3/2}}
             {\sqrt{\mathbb E_{4q}T\ \mathbb E_{4q}T^2}}\to0 .}        \tag{2}
~~~

It would therefore suffice to prove the following finite inequality for some fixed $\epsilon,\delta>0$ with $\delta<1/4$. At every sufficiently large eligible input with $q\le\delta n$ and at least one successful signing of size $4q$, require

~~~math
      \sum_{\substack{|W|=4q\\T(W)\ge\epsilon M_*}} T(W)
                         \ \ge\ \epsilon\sum_{|W|=4q}T(W).           \tag{3}
~~~

This permits an unbounded ratio of the second moment to the square of the first. Even a [subexponential bound for that ratio](two-signings-at-twice-the-first-factorial-crossing.md#one-finite-statistic) does not settle (3).

To get (2) from (1), fix $C>0$ and use $`E_C=\{a\min(U,V)\le C\}`$. Then $\mathbb P_1(E_C^c)\to e^{-2C}$ and $\mathbb P_2(E_C)\to0$. On the support of $\mathbb P_1$ the ratio of the two probability masses is $`T/M_*`$. Hence the first probability in (2) is at most $\mathbb P_1(E_C^c)+\mathbb P_2(E_C)/\epsilon$. The second expression is the sum of the geometric means of the two masses. By Cauchy–Schwarz on the two parts it is at most $\sqrt{\mathbb P_1(E_C^c)}+\sqrt{\mathbb P_2(E_C)}$. Send $C$ to infinity. In fact the total variation distance tends to one. A bound $\mathbb E_{4q} T^2\le B(\mathbb E_{4q} T)^2$ would imply (3) with $\epsilon=1/(2B)$, since the contribution of the smaller values to the mean is at most $`\epsilon M_*`$.

## Varying the width

Take nontorsion units $\beta$ with log measure $H\to0$, as provided by the [lift from small binary support](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement). For each one choose a sufficiently large $N$ and work with **all** widths $N/3\le m\le N$. We take $N$ large enough that $d\ln(6N)=o(NH)$ where $d$ is the degree. Counts can be made at $\beta$ or at suitable scalar reductions at each width. Indeed for a fixed unit there is a scalar reduction at an $m$-bit prime for every sufficiently large $m$, by the [degree-one prime count used in (6)](the-boundary-derivatives-and-the-worst-ordinary-prime-at-the-same-width.md#passing-to-every-bit-length). We need only the fixed-field case. Every nonzero algebraic sum of at most $3m$ signed terms with indices below $3m$ has absolute norm at most $(3m)^d e^{3mH}$, smaller than any $m$-bit prime eventually. This also ensures order at least $m$, since $\beta$ has infinite order. In particular counts agree across widths on the common positions, and translation of an interval preserves the counts.

Write $S_m$ for the log number of ordinary sums. We have $S_m\sim mH$ by the [support bounds for a long reduction](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment). The [transform estimate through three times the width](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition) holds at all these reductions by the same norm bound and exponential series tail. Thus the consecutive-size and endpoint estimates apply at every sequence of the indicated widths. All uses of uniformity below follow by taking such sequences.

For each $m$ use $D_{m,h}$ for the disjoint probability at size $2h$ and $q_m$ for the first crossing. Define

~~~math
    w(W)=2^{-|W|}T(W),\qquad
    A_j(m,k)=\mathbb E_{m,k} w(W)^j,\qquad
    e_j(m,k)=\mathbb P_{j,m,k}(0\in W),
~~~

where the experiment uses width $m$ and size $k$. Avoiding the first site leaves exactly the experiment at width $m-1$. Consequently, for $j=1,2$,

~~~math
 \ln A_j(m,k)-\ln A_j(m-1,k)
        =\ln(1-k/m)-\ln(1-e_j(m,k)).                               \tag{4}
~~~

For $j=1$ the same difference holds for $\ln D_{m,k/2}$ since the extra factor depends only on $k$.

If $k/(mH)\to\lambda\ge j$, we have

~~~math
 \begin{aligned}
     \ln A_j(m,k)&=-jmH+o(NH),
        &\ln A_j(m,k+2)-\ln A_j(m,k)&=o(1),
     \\ e_j(m,k)&\le(\lambda-j+o(1))H .
 \end{aligned}                                                       \tag{5}
~~~

For one signing use [the consecutive-size estimate (1)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle) and [the endpoint estimate (14)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#from-the-comparison-to-empty-ends). For two signings these are [the split estimates (5) and (7)](two-signings-at-twice-the-first-factorial-crossing.md#splitting-a-pair-of-signings).

## The spacing of the crossings

We know $2q_m\sim mH$ by the [location of the factorial crossing](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#locating-the-integer). Let

~~~math
           L_m(h)=\ln D_{m,h}+2h\ln(2h)-\ln((2h)!).
~~~

Uniformly for $2h/(mH)\to1$, equations (4)–(5) and the factorial ratio give

~~~math
       L_m(h)-L_{m-1}(h)=-(1+o(1))H,\qquad
       L_m(h+1)-L_m(h)=2+o(1).                                    \tag{6}
~~~

The first estimate at $h=q_{m-1}-1$ makes the score there negative at width $m$. If $q_m<q_{m-1}$, the second estimate from $q_m$ through $q_{m-1}-1$ contradicts this. At $h=q_{m-1}$ the new score is at least $-(1+o(1))H$. Therefore $q_m-q_{m-1}$ equals zero or one.

At a jump the old index first has score between $-(1+o(1))H$ and zero, and the new index has score $2+o(1)$. Immediately before the next jump the score at this same new index is between zero and $(1+o(1))H$. Summing (6), the distance between successive jumps is

~~~math
                          (2+o(1))/H .                              \tag{7}
~~~

This applies to every pair of successive jumps inside the width range. In particular over any $C/H$ consecutive widths the number of jumps is $O_C(1)$, even when the interval cuts through the first or last constant part.

## From the average to the specified integer size

Fix $j=1,2$ and any real $\lambda\ge j$. Set

~~~math
        k_m=2\lfloor\lambda q_m\rfloor,\qquad
        F_m=\ln A_j(m,k_m),\qquad
        d_m=F_{m-1}-F_m-jH.
~~~

We show that for all but $o(N)$ of the integers $N/2\le m\le N$, uniformly for $l,r\ge0$ integral with $H(l+r)\le C$ for any fixed $C$,

~~~math
   \boxed{\displaystyle
     \mathbb P_{j,m,k_m}(U\ge l,\ V\ge r)
           =\exp(-(\lambda-j)H(l+r))+o(1).}                         \tag{8}
~~~

One can use the same exceptional set for any fixed finite list of parameters. The important case $\lambda=2$ gives $k_m=4q_m$ exactly.

Write $m_0=\lceil N/3\rceil$. By (4)–(5), the change from width $m-1$ to $m$ **at fixed size** $k_m$ satisfies

~~~math
          \ln A_j(m,k_m)-\ln A_j(m-1,k_m)\le -jH+o(H).
~~~

Replacing $k_m$ by $k_{m-1}$ at the earlier width costs $o(1)$ by (5) each time the index jumps, and zero otherwise. There are $O(NH)$ jumps in total. Thus $\sum_{m_0<m\le N}(-d_m)_+=o(NH)$. The signed sum is also $o(NH)$ because $F_m=-jmH+o(NH)$ at both ends. Hence

~~~math
                         \sum_{m_0\lt m\le N}|d_m|=o(NH).              \tag{9}
~~~

Each term occurs in at most $1+2C/H$ of the windows of radius $\lfloor C/H\rfloor$ centered in $[N/2,N]$, truncated at $N$. By (9) the mean of the sum of absolute values in such a window is $o(1)$. Discarding $o(N)$ final widths, the window sums are uniformly $o(1)$ by Markov's inequality with a slowly decreasing threshold. Discard the last $1+\lfloor C/H\rfloor=o(N)$ widths as well. For every integer $|t|\le C/H$ at a retained width,

~~~math
          F_{m-t}-F_m=jtH+o(1).
~~~

By (7) the sizes $k_{m-t},k_m$ differ by only $O_{\lambda,C}(1)$. The consecutive-size part of (5) gives the same formula for the difference at the **same size** $k_m$ in both terms.

For $t=l+r$, the exact probability of avoiding those sites is

~~~math
          \frac{\binom{m-t}{k_m}}{\binom m{k_m}}\,
                    \frac{A_j(m-t,k_m)}{A_j(m,k_m)} .
~~~

The first log is $-\lambda Ht+o(1)$ uniformly, by summing $\ln(1-k_m/(m-i))$ over $0\le i<t$. The second log is $jtH+o(1)$ as just proved. This establishes (8). The case of uniform sampling follows from the first factor alone.

Take $\lambda=2$ and both signing laws, letting $C$ tend to infinity sufficiently slowly. Choose a retained $m$ and set $n=m$ at its scalar reduction. Since $2q_m/m\sim H$, (8) gives (1) with integer rounding of the thresholds. The argument uses the existence of suitable widths. It does not give the matching end-gap law for every width above the critical size, nor a proof of (3).

## A Tauberian step to one prescribed position

The limiting tail in (8) also gives a **local** result. For $j=1,2$ and $\lambda\ge j$, outside $o(N)$ widths and uniformly over integers $l,r\ge0$ with $H(l+r)\le C$,

~~~math
      \boxed{\displaystyle
   \frac{\mathbb P_{j,m,k_m}(U=l,\ V\ge r)}{H}
         =(\lambda-j)e^{-(\lambda-j)H(l+r)}+o(1).}                  \tag{10}
~~~

Simply subtracting two estimates with error $o(1)$ in (8) would lose the factor $H$ in (10). The extra input is monotonicity of the **unnormalized** counts at a fixed first position.

Indeed fix $k=k_m$ throughout the window and define

~~~math
          Z_j(b)=\sum_{W\subset[0,b),\, |W|=k} T(W)^j
                        =2^{jk}\binom bk A_j(b,k).
~~~

Use the two-sided windows above with radius increased from $C$ to $C+2$ in units of $1/H$. The proof of (8), including the binomial comparison in either direction, gives

~~~math
       \frac{Z_j(m+t)}{Z_j(m)}
            =e^{(\lambda-j)Ht}+o(1)
                    \qquad (|t|\le(C+1)/H).                        \tag{11}
~~~

The difference $Z_j(b)-Z_j(b-1)$ counts weighted sets containing zero in $[0,b)$, by translation. This is nondecreasing in $b$ because the same sets with their same signings persist. At $b=m-l-r$, this difference divided by $Z_j(m)$ equals the probability in (10), by shifting the first selected position back to zero. Sandwich the difference between the backward and forward secants of length $d=\lfloor\eta/H\rfloor$, for fixed $0<\eta<1$. By (11) the two secants divided by $HZ_j(m)$ are, writing $v=\lambda-j$,

~~~math
        e^{-vH(l+r)}\frac{1-e^{-v\eta}}\eta+o(1)
               \quad\text{and}\quad
        e^{-vH(l+r)}\frac{e^{v\eta}-1}\eta+o(1).
~~~

Let $\eta$ decrease to zero. This proves (10) also at $v=0$.

For $\lambda\ge2$ define $`M_*(m,k)=Z_2(m)/Z_1(m)`$ with $k=k_m$. Take the ratio of (10) for two signings and one signing. Since the single-signing limit after division by $H$ is bounded away from zero throughout the window, the conditional mean satisfies

~~~math
      \boxed{\displaystyle
      \frac{\mathbb E_{\mathbb P_{1,m,k_m}}[T\mid U=l,\ V\ge r]}
           {M_*(m,k_m)}
          =\frac{\lambda-2}{\lambda-1}e^{H(l+r)}+o(1).}             \tag{12}
~~~

At $\lambda=2$, $l=r=0$, this says that **requiring the very first position** reduces the mean number of signings to a vanishing fraction of its original value. Its inclusion probability under the single-signing law is asymptotic to $2q_m/m$. Thus the conditioning event has positive probability eventually.

## A test with four integer counts

At the original prime input take $k=4q$ and write

~~~math
       N_j=\sum_{|W|=k}T(W)^j,\qquad
       L_j=\sum_{|W|=k,\ 0\in W}T(W)^j\qquad (j=1,2).
~~~

The special case of (12) just proved gives $L_2N_1/(L_1N_2)\to0$ on the selected inputs. It suffices for a uniform positive growth exponent to prove, for any fixed $c>0$ and $0<\delta<1/4$ of one's choice, that

~~~math
                    \boxed{L_2 N_1\ \ge\ c L_1 N_2}                 \tag{13}
~~~

at every sufficiently large eligible input satisfying

~~~math
     q\le\delta n,\qquad N_1>0,\qquad
                   q N_1\le n L_1\le 3q N_1 .
~~~

The last restriction follows on the selected sequence from (10). Here the four counts use just one size and two consecutive widths, since $N_j-L_j$ is the count at width $n-1$ with $k$ held fixed. A proof of (13) in this range remains open.
