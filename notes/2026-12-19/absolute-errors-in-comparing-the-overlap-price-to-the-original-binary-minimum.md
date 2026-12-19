# Absolute errors in comparing the overlap price to the original binary minimum

A moving choice of the maximum overlap gives a comparison with **summable absolute error**. The comparison uses the actual minima over primes at their original bit lengths. There is a deterministic version with just two constrained minima at each width and a version measuring the price of a factor two. The latter works outside a set of parameters of Hausdorff dimension zero.

## Two constrained minima per width

For $k\ge16$ put $n=2^k$, $m_k=\lfloor\sqrt k\rfloor$. At primes of $n$ bits and multipliers $y$ of order at least $n$, put

~~~math
 \begin{aligned}
   B_n(y)&=\left\{\sum_{i=0}^{n-1} b_i y^i:b_i\in\{0,1\}\right\},
       &S_n(y)&=\ln |B_n(y)|,
   \\ M_n(y)&=\ln\max_z\#\{(a,b)\in B_n(y)^2:a+y^n b=z\}.
 \end{aligned}
~~~

Let $R_k$ be the unrestricted minimum of $S_n(y)/n$ over these pairs, also defined for $k\ge3$. Fix a sufficiently small absolute cap $\tau>0$. At integer $x$ write

~~~math
 \begin{aligned}
    r_k&=\ln\frac{\tau}{\min\{\tau,R_k\}},
    \\ W_k(x)&=\min\left(\{\tau\}\cup
           \{S_n(y)/n:M_n(y)\le 2^x\}\right),&
    L_k(x)&=\ln\frac{\tau}{W_k(x)}.
 \end{aligned}
~~~

Here $x$ is the base-two logarithm of the actual allowance for $M_n$. With $m=m_k$ form the nonnegative price and the mean of the earlier unrestricted log ratios

~~~math
 \boxed{\displaystyle
     p_k=\frac1m\ln\frac{W_k(k-2m+1)}{W_k(k-m+1)},\qquad
     A_k=\frac1m\sum_{j=m}^{2m-1}r_{k-j}.}                            \tag{1}
~~~

**Theorem 1.** Unconditionally,

~~~math
        \sum_{k\ge N}\big|p_k-(A_{k+1}-A_k)\big|
                        \ll\frac{(\ln N)^2}{\sqrt N}.                 \tag{2}
~~~

In particular there is a constant $C_\tau$ such that at **every** cutoff

~~~math
      \sum_{k=16}^N p_k
          = A_{N+1}+C_\tau+O\left(\frac{(\ln N)^2}{\sqrt N}\right).    \tag{3}
~~~

Thus uniform exponential growth at all sufficiently large prime bit lengths is equivalent to $\sum p_k<\infty$. In the failure case $A_k\to\infty$. There is no hypothesis on how regularly $R_k$ changes.

The same constant occurs at the Abel boundary. For real $z\uparrow1$,

~~~math
 \boxed{\displaystyle
     \sum_{k\ge16}p_k z^k
       =(1-z)\sum_{k\ge16}r_k z^{k-1}
          +C_\tau+O\left(\sqrt{1-z}\,\ln^2\!\frac{2}{1-z}\right).}     \tag{4}
~~~

The right side uses the original unrestricted $r_k$ with no moving average. The remaining task is to prove a uniform bound on these partial sums. The [joint power estimates](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md) allow the search in (1) to be restricted by simultaneous growth conditions at every power in an exponential interval.

## The price of just one halving

Fix $1\le a<2$. At each $k$ use the single integer offset $j_k=\lfloor a m_k\rfloor$ and put

~~~math
       Y_k(a)=L_k(k-j_k),\qquad
       D_k(a)=L_k(k+1-j_k)-L_k(k-j_k).
~~~

Thus $D_k$ prices a factor two in the allowed log overlap, at the same prime size. The average over $a$ equals $p_k$ exactly. This changes the allowance in the [fixed parameter experiment](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#two-tests-at-the-original-prime-size) from a divisor polynomial in $k$ to a divisor of size $2^{\Theta(\sqrt k)}$.

**Theorem 2.** For $0\le c<1/2$, the set of parameters for which

~~~math
       \sum_{k\ge16} k^c
           \left|D_k(a)-\big(Y_{k+1}(a)-Y_k(a)\big)\right|=\infty      \tag{5}
~~~

has Hausdorff dimension at most $2c$. In particular outside a set of dimension zero,

~~~math
                    \sum_{k=16}^N D_k(a)=Y_{N+1}(a)+C_a+o(1).        \tag{6}
~~~

For almost every $a$ the remainder in (6) is $o_a(N^{-1/2+\epsilon})$ for every $\epsilon>0$. Each parameter for which the unweighted absolute error is summable gives the equivalence between $\sum D_k(a)<\infty$ and uniform growth. We give a way of choosing integer offsets by finite minima at the end.


## A common comparison by degree

Let $h_i$ be the least positive log Mahler measure of a unit through degree $2^i$, and write $G_i=\ln(\tau/\min(\tau,h_i))$. This sequence is nondecreasing and $G_i\ll 1+\ln i$ by the [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). Its boundedness is equivalent to uniform growth by the [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths).

For all sufficiently large $k$, some fixed integer $b$ and $l_k=\lceil 9\log_2 k\rceil$, throughout $k-3\sqrt k\le x\le k-\sqrt k/2$,

~~~math
     G_{x-l_k}-O(k^{-4})\le r_x,\ L_k(x)\le G_{x+b}.                 \tag{7}
~~~

Both bounds apply to each quantity separately. To see the upper bound for $r_x$, use the [all-prime inequality (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) with $\tau<10^{-14}/144$. For $L_k(x)$ take a winner below the cap. It has $2S_n-S_{2n}\le M_n\le 2^x\le 2^k/k^4$ eventually. The [transport theorem (1)–(2)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap) gives a nontorsion unit of log measure at most the winning rate and degree at most $C M_n\le 2^{x+b}$. The fixed tolerance version there applies by choosing $\tau$ sufficiently small. This proves the upper bound.

For the lower bounds take a unit attaining $h_{x-l_k}$ if it is below the cap. It has degree $d\le 2^x/k^9$. For both widths $w=2^x,2^k$ reduce it at a $w$-bit prime preserving the partition through $2w$ with order at least $w$. The [trial and injection in (3)](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#how-low-the-constrained-minima-can-go) give

~~~math
     S_w/w\le h_{x-l_k}+d\ln(2w)/w,\qquad M_w\le 2d\ln(4w).
~~~

Here one uses the unit itself for the trial. The square root in the cited proof was used to impose an extra condition at the square. The same norm estimate works since $d\ln(2w)=o(w)$ at both widths. Thus the constraint at $k$ is met and the rate error is $O(k^{-8})$. Taking logs costs $O(k^{-5})$ by $h_{x-l_k}\gg k^{-3}$. This proves (7). The same bounds for $r_x$ alone hold when $x=k$, since their proof used just the trial at the smaller width and the all-prime inequality.

For use below fix a large integer $N$ and work on $N\le k\le 2N+1$. All indices in (7) now lie in $[N/2,3N]$ for large $N$. If $x=x(k)$ takes each integer only a bounded number of times, (7) gives

~~~math
      \sum_{k=N}^{2N}|L_k(x(k))-r_{x(k)}|\ll(\ln N)^2.              \tag{8}
~~~

Indeed each increase of $G$ occurs $O(\ln N)$ times in the sum of the bounding differences. Also, for

~~~math
       \overline Y_k=\int_1^2 Y_k(a)\,da
                   =\frac1{m_k}\sum_{j=m_k}^{2m_k-1}L_k(k-j),
~~~

the same counting within this one interval gives

~~~math
                |\overline Y_k-A_k|\ll(\ln k)^2/\sqrt k.             \tag{9}
~~~

These comparisons allow arbitrary jumps of $G$.


## The average price and its Abel sum

Keep $N\le k\le2N$, $m=m_k$. At fixed $m$ the increase of the moving mean of $r$ is

~~~math
                 q_k=\frac{r_{k-m+1}-r_{k-2m+1}}{m}.
~~~

The indices $k-c m_k+1$ for $c=1,2$ take any one value at most a bounded number of times. Indeed two occurrences at distance $h$ force $h\le2+2h/\sqrt N$. Thus (8) at both endpoints gives

~~~math
           \sum_{k=N}^{2N}|p_k-q_k|\ll(\ln N)^2/\sqrt N.
~~~

We have $q_k=A_{k+1}-A_k$ except where $k+1=(m+1)^2$. At those indices the new mean uses offsets $m+1,\ldots,2m+1$ in place of $m,\ldots,2m-1$. The difference from the fixed-length mean is at most $C/m$ times the oscillation of the $r_i$ over $[k-2m,k+1-m]$. By (7) applied to the unrestricted values the oscillation is bounded by

~~~math
       G_{k+1-m+b}-G_{k-2m-l_{2N+1}}+O(N^{-4}).
~~~

These intervals of increase have bounded overlap because their lengths are $O(\sqrt N)$ and successive squares have spacing at least $\sqrt N$. Thus the sum of the oscillations is $O(\ln N)$. This proves (2) on the block, and summation over dyadic blocks proves the tail bound. With

~~~math
       C_\tau=-A_{16}+\sum_{k\ge16}\big(p_k-A_{k+1}+A_k\big)
~~~

we obtain (3) and the convergence assertion by (7).

For (4), first observe that

~~~math
              \sum_{N\le k\le2N}|A_{k+1}-r_{k+1}|\ll\sqrt N\ln N .
~~~

Indeed (7) bounds each difference by the variation of $G$ in a window of length $O(\sqrt N)$ about $k$, plus $O(N^{-4})$. Multiply (3) by $(1-z)z^N$ and sum over $N\ge16$. The preceding estimate allows the replacement of $A_{N+1}$ by $r_{N+1}$ at cost $O(\sqrt{1-z}\ln(2/(1-z)))$. The remainder of (3) costs $O(\sqrt{1-z}\ln^2(2/(1-z)))$. For both assertions split into dyadic blocks starting at $B$ and use $z^B\le e^{-B(1-z)}$, summing a geometric bound up to $B=(1-z)^{-1}$ and an exponentially decreasing bound thereafter. The constant term contributes $z^{16}C_\tau$ and inserting $r_{16}$ costs $O(1-z)$. This proves (4).

## Controlling each halving separately

Write

~~~math
       H_k(a)=D_k(a)-Y_{k+1}(a)+Y_k(a)
             =L_k(k+1-j_k)-L_{k+1}(k+1-j_{k+1}).
~~~

We will use a one-sided estimate valid at every individual parameter,

~~~math
                        H_k(a)\ge -e_k,\qquad e_k=C k^3 2^{-m_k}.     \tag{10}
~~~

Indeed the later budget is no larger than $2^{k+1-j_k}$ since $j_{k+1}\ge j_k$. For a winner below the cap at width $2n$ transfer its partition to $n$ bits by the [transport theorem](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap). The maximum log overlap cannot increase upon shortening. The rate rises by at most $M_n/(2n)\le2^{-m_k}$. The all-prime lower bound on the rate is $\gg k^{-3}$, which gives (10). If the later minimum is capped the bound holds directly.

Integrating in $a$, summing and using (2), (9), (10) gives

~~~math
 \begin{aligned}
     \sum_{k=N}^{2N}\int_1^2 |H_k(a)|\,da
       &\le \sum_{k=N}^{2N} p_k-\overline Y_{2N+1}+\overline Y_N
                                  +2\sum_{k=N}^{2N} e_k
       \\ &\ll(\ln N)^2/\sqrt N.
 \end{aligned} \tag{11}
~~~


In particular the sum in (5) is finite almost everywhere whenever $c<1/2$. We next bound the exceptional dimension, taking care of the changes of grid at squares.

At $k+1=(m+1)^2$, for $m=m_k$ and $j=j_k$, replace $j_{k+1}$ by $j+2$ in the formula for $H_k$. Call the result $H_k^+$, using $H_k^+=H_k$ off these indices. This gives an upper bound since $1\le j_{k+1}-j\le2$ at the changes. The increase in the integral is at most

~~~math
       \frac1m\sum_{j=m}^{2m-1}
          \big(L_{k+1}(k-j)-L_{k+1}(k-1-j)\big)
             =\frac{L_{k+1}(k-m)-L_{k+1}(k-2m)}m .
~~~

By (7) the same bounded overlap at squares as before gives total increase over the block $O(\ln N/\sqrt N)$. Therefore the nonnegative step functions $F_k=H_k^++2e_k$ satisfy $F_k\ge |H_k|$ for large $k$, their integrals still satisfy (11), and each is constant on the half-open cells of length $1/m_k$.

Partition $[1,2)$ into equal intervals of length $1/\lceil 3\sqrt N\rceil$. Replacing $F_k$ on each interval by its supremum there at most triples its integral. Indeed extend each original cell by one small mesh interval at each end, at most tripling its length. Thus for $c<\theta<1/2$ at most $O(N^\theta(\ln N)^2)$ of the mesh intervals can contain any parameter with

~~~math
                    \sum_{k=N}^{2N}|H_k(a)|>N^{-\theta}.
~~~

For $N$ dyadic, the sum of the $s$-th powers of the lengths of these covering intervals is finite for every $s>2\theta$. Outside the set covered infinitely often, summing $O(N^{c-\theta})$ over the dyadic blocks proves convergence of the series in (5). Let $\theta$ decrease to $c$. This proves the dimension claim. At $c=0$ summation of the signed differences gives (6), with $C_a=-Y_{16}(a)+\sum_{k\ge16}H_k(a)$. Taking a countable sequence $c\uparrow1/2$ proves the assertion about the remainder. The comparisons (7) give the equivalence with uniform growth.


## Choosing a single parameter by finite comparisons

For a rational cap as above one can specify one $a$ for which the series of absolute errors weighted by $k^{1/4}$ converges. This is a selection argument. The finite experiments can be extremely large.

Write $f(a)=\sum_{k\ge16}k^{1/4}|H_k(a)|$, and use $f_B$ for its truncation through $B$. Equation (11) and dyadic summation give

~~~math
              \int_1^2 (f-f_B)\ll B^{-1/4}(\ln B)^2.
~~~

Start with $[1,2]$ and enumerate the rationals of this interval in order of increasing denominator, breaking ties by value. At stage $d\ge1$ divide the current closed interval into $2^{d+4}$ equal closed children with disjoint interiors. Discard the two end children and any child containing the $d$-th rational. In each remaining child approximate the mean of $f_B$ within $2^{-d}$ with $B=2^{16(d+5)^2}$. Keep one child of least estimated mean, using the leftmost at ties.

All comparisons can use rational approximations with certified errors. The breakpoints of the floor functions are rational and the finite counts are integers. To decide budget membership compare an integer to $\exp(2^x)$, which is never an integer by the transcendence of $\mathrm e$. To fix the approximation rule one may use interval arithmetic at successively doubled precision until the intervals have length at most $2^{-d}$ and take the midpoints. Minima and absolute values require no exact real equality tests.

Each child before deletion has length $2^{-d(d+1)/2-4d}$. The tail bound divided by this length is $O(2^{-d})$. At most a fraction $4/2^{d+4}$ of the parent was discarded. Hence the mean of $f$ on the selected child is at most

~~~math
        (1-4/2^{d+4})^{-1}\ \text{times its mean on the parent}
            +O(2^{-d}).
~~~

It stays bounded since these multiplicative factors have finite product. The unique point of the nested intervals is irrational, so each fixed truncation is eventually constant on the selected intervals. Its value there is bounded by the same bound on the means. Thus $f(a)<\infty$, and every offset $\lfloor a m_k\rfloor$ is determined at a finite stage.

If only a sufficient criterion for uniform growth is wanted, one may take $\tau=1$ in this selection procedure. In the failure case the degree trials show that the relevant minima approach zero uniformly, so the proof of (7) and (10) applies eventually at that cap as well. Convergence of the selected prices would contradict (6) in that case. This observation dispenses with choosing a numerical smallness threshold for the selection.
