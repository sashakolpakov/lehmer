# The escape of disjoint equal sums at the first and last positions

If ordinary binary growth has no uniform positive exponent, both end gaps in a disjoint pair of equal sums must tend to infinity in probability when measured in units of the mean spacing. The size of the pair is a single integer at each prime. The proof compares its Fourier coefficient with an exponential weight using a tridiagonal matrix and an estimate on two short arcs.

## One finite test

Take an odd $n$-bit prime $p$ and $x$ of order at least $n$. Write $g_i=x^i$ and

~~~math
        S=\ln\left|\left\{\sum_{i\in A}g_i:A\subseteq[0,n)\right\}\right|,
                       \qquad s=S/n .
~~~

Choose an ordered pair of disjoint $h$-sets $A,B\subset[0,n)$ uniformly. Write $D_h(y)$ for the probability of $\sum_{i\in A}g_i-\sum_{i\in B}g_i=y$ and $D_h=D_h(0)$. Let

~~~math
        q=\min\{1\le h\le n/2:(2h)^{2h}D_h\ge (2h)!\}
~~~

with $q=\infty$ if the set is empty. At a finite crossing take $h=q$ and **condition on equal sums**. Write $U=\min(A\cup B)$ and $V=n-1-\max(A\cup B)$.

**Theorem.** If there is no uniform exponential lower bound on the ordinary subset count, then there is a sequence with $S\to\infty$, $s\to0$, $2q\sim S$ and

~~~math
 \boxed{\displaystyle
     \Pr(\min(U,V)\le C n/(2q)\mid\text{equal sums})\to0
                                  \qquad\text{for every fixed }C>0.}   \tag{1}
~~~

Without conditioning, the limit is $1-e^{-2C}$ by the ratio of binomial coefficients. Each endpoint separately has conditional inclusion probability $o(q/n)$. These conclusions hold also at every $h$ with $h/q\to1$, still with the scale in (1).

Consequently it suffices to prove that for some absolute $c,\delta,C>0$, at all sufficiently large eligible inputs with $q\le\delta n$, at least a fraction $c$ of the disjoint equal pairs at size $q$ meet the first or last $1+\lfloor C n/(2q)\rfloor$ sites. The proof below gives no such lower bound.

## Locating the integer

Use the sequence in the [Tauberian estimate (1)–(3)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle). We use its conclusions also on a subinterval of width $m\sim n$, translating it to start at zero by multiplication by a power of $x$. Write $D_{m,h}$ for the probabilities there. If $2h/S\to\lambda>0$, $u=\min(\lambda,1)$, the estimate gives

~~~math
 \frac{\ln D_{m,h}}S\longrightarrow\lambda\ln u-u,
                 \qquad D_{m,h+1}/D_{m,h}\to u^2 .                   \tag{2}
~~~

The threshold in the definition of $q$ has log $-2h+O(\ln(2h))$. Thus every fixed ratio $\lambda>1$ eventually crosses and every fixed ratio $0<\lambda<1$ falls short.

To exclude a first crossing with $h=o(S)$ let $M_j$ be the return probability of two independent ordered lists of size $j$ with replacement at width $n$. Then $M_j^{1/(2j)}$ is nondecreasing by the Fourier moment formula. At $J=\lfloor S/4\rfloor$ the [comparison by paying for disjointness](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#paying-for-disjointness-at-the-same-size) and (2) give $M_J^{1/(2J)}\to 1/(2\mathrm e)$. For $h=o(S)$ the chance of distinct indices in the ordinary experiment is $\exp(-O(h^2/n))$. Hence $D_h^{1/(2h)}\le(1+o(1))M_J^{1/(2J)}$, strictly below the threshold root, which is at least $1/\mathrm e$. This proves $2q\sim S$.

## Comparing an exact coefficient with an exponential weight

Use Haar probability on $G=C_p\times(\mathbb R/2\pi\mathbb Z)$. For $a=(\xi,\phi)$ put
$\theta_i(a)=2\pi\xi g_i/p+\phi$ and $c_i(a)=\cos\theta_i(a)$.
Use a width $m\le n$ with $m/n\to1$. Write

~~~math
 \begin{aligned}
     Z(t)&=\mathbb E\exp\left(t\sum_{i\lt m}c_i\right),
       &Z_C(t)&=\mathbb E C\exp\left(t\sum_{i\lt m}c_i\right),

     \\ P(z)&=\mathbb E\prod_{i\lt m}(1+zc_i),
       &P_C(z)&=\mathbb E C\prod_{i\lt m}(1+zc_i)
 \end{aligned}
~~~

for $C(a)=\cos(2\pi \xi y/p)$ with arbitrary $y\in C_p$. Integration over $\phi$ imposes balance. For $k=2h$ we have

~~~math
    [z^k]P(z)=\binom mk2^{-k}\binom kh D_{m,h},\qquad
    \frac{[z^k]P_C(z)}{[z^k]P(z)}=\frac{D_{m,h}(y)}{D_{m,h}} .          \tag{3}
~~~

Use the same sequence as in the [balanced exponential integral (3)](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral), selected using the transform estimate through $3n$ in the common Fourier transition proof. For each fixed real $v$ that argument gives

~~~math
                   \ln Z(vs)=(|v|-1)_+ S+o(S).                        \tag{4}
~~~

For $|v|\le1$ use the upper bound at $s$ and Jensen. The estimate is uniform on compact intervals by the Lipschitz bound $ms\le S$ for the logarithm as a function of $v$.

**Comparison.** If $k/S\to\lambda\ge1$ and $\sigma>\lambda$ is fixed, then for some $c>0$ depending only on the two limiting parameters, uniformly in $y$,

~~~math
 \boxed{\displaystyle
          \frac{D_{m,h}(y)}{D_{m,h}}
               \le \frac{Z_C(\sigma s)}{Z(\sigma s)}+e^{-cS}.}        \tag{5}
~~~

The endpoint $\lambda=1$ is included. This is a one-sided estimate. The disjointness condition means that the local generating factor is linear, so a comparison for two powers of the average cosine does not directly apply.

### Four positive kernels

Put $t=\sigma s$. For two angles $u,v$ write

~~~math
        F=e^{t\cos(u-v)},\qquad K_z=F(1+z\cos(u+v)).
~~~

We use positive semidefinite kernels in $u,v$. Write $I_j=I_{-j}$ for the coefficient of $e^{\mathrm i j(u-v)}$ in $F$. For $j\ge0$,

~~~math
        I_j=\sum_{a\ge0}\frac{(t/2)^{j+2a}}{a!(j+a)!}
             =\frac{(t/2)^j}{j!}(1+O(t^2))
~~~

uniformly in $j$. Define

~~~math
 \begin{aligned}
    P_+&=2(1-\sqrt s) I_1\cos u\cos v,
       &P_-&=2(1-\sqrt s) I_1\sin u\sin v,

    \\ R&=F-P_+-P_-,
       &D&=(F-I_0)\cos(u+v),

    \\ L&=\frac{I_0}{2(1-\sqrt s)I_1},
       &J&=4s^{-1/4}, \qquad R_\pm=(R\pm D/J)/2 .
 \end{aligned}
~~~

Then $Ls\to1/\sigma$, and

~~~math
     K_z=(1+Lz)P_++(1-Lz)P_-+(1+Jz)R_++(1-Jz)R_- .                   \tag{6}
~~~

All four kernels are positive semidefinite for small $s$. Only $R_\pm$ need checking. In the basis $e^{\mathrm i j u}e^{-\mathrm i l v}$, $R$ is diagonal with entries $I_j$ except for $\sqrt s I_1$ at $j=\pm1$. The matrix of $D$ has entries $I_{j-1}/2$ at $(j,j-2)$ and their transposes, except that the edge $(1,-1)$ is absent. After dividing by the geometric mean of the two diagonal entries of $R$, every such entry has modulus at most $2s^{-1/4}$ since

~~~math
          I_{j-1}/\sqrt{I_j I_{j-2}}
                   =(1+O(t^2))\sqrt{j/(j-1)}\qquad(j\ge2)
~~~

and the other half follows by reflection. At most one endpoint uses the reduced diagonal. Thus the normalized matrix has absolute row sums at most $J$. This proves positivity on finite sections and then for the kernels by absolute convergence.

Let $Y,W$ be independent Haar points of $G$, and $\psi$ the angle of $C$. The pair $Y-W,Y+W$ is again independent Haar since doubling is onto. Hence

~~~math
 \begin{aligned}
 A(z)&=\mathbb E\sin\psi(Y)\sin\psi(W)
                    \prod_{i\lt m}K_z(\theta_i(Y),\theta_i(W))

     \\ &=\tfrac12\big(Z_C(t)P(z)-Z(t)P_C(z)\big).
 \end{aligned} \tag{7}
~~~

This polynomial is even by the shift $\phi\mapsto\phi+\pi$ in $P,P_C$. Expand the first line by (6). Each choice of one kernel per position contributes

~~~math
   w\,(1+Lz)^a(1-Lz)^b(1+Jz)^d(1-Jz)^e,\qquad w\ge0,                 \tag{8}
~~~

where $a,b,d,e$ are the respective counts. In fact the product kernel is positive semidefinite, since pointwise products preserve that property. Its quadratic form on the real function $\sin\psi$ is $w$. The coefficients of the polynomial multiplying $w$ can have either sign.

### Selecting the terms near the positive axis

Choose $\tau=\lambda+\epsilon$ for a sufficiently small fixed $\epsilon>0$ and put $r=\tau s$. In particular $1<\tau<\sigma$. At $z=r$ all four linear factors are positive. Denote each summand (8) at $r$ by $w_r$ and set $A_0=\sigma+\tau-2$.

For a small fixed $\eta>0$, call a term good if

~~~math
    |a-(\sigma+\tau)S|\le\eta S,\qquad b\le\eta S,
                       \qquad |rJ(d-e)|\le\eta S .                   \tag{9}
~~~

The key bounds, with $\eta$ chosen first and $\epsilon$ sufficiently small depending on it, are

~~~math
    \sum w_r\le e^{A_0 S+o(S)},\qquad
    \sum_{\rm bad} w_r\le e^{(A_0-c_\eta\epsilon)S+o(S)}              \tag{10}
~~~

for some $c_\eta>0$ independent of sufficiently small $\epsilon$.

To verify them, multiply $w_r$ by $\exp(ua+vb+w rJ(d-e))$ for bounded real parameters $u,v,w$. In the first line of (7) this multiplies the four terms of the local kernel by $e^u,e^v,e^{wrJ},e^{-wrJ}$, respectively. The resulting local kernel at angles $u',v'$ equals, uniformly,

~~~math
    1+s\big((\sigma+\tau)e^u\cos u'\cos v'
            +(\sigma-\tau)e^v\sin u'\sin v'\big)+o(s).
~~~

Indeed $R=1+O(s^{3/2})$, $D=O(s)$, and $(rJ)^2=o(s)$. The part linear in $wrJ$ from the last two kernels is $O(r|D|+(rJ)^2)=o(s)$.

The local kernel is positive pointwise for small $s$. Drop the sine tests after taking absolute values, use $1+x\le e^x$, and change to $Y-W,Y+W$. Formula (4) gives an upper bound on the log of the weighted sum of

~~~math
   S\big((|a_1|-1)_++(|a_2|-1)_+\big)+o(S),\qquad
        a_{1,2}=\tfrac12\big((\sigma+\tau)e^u
                                      \pm(\sigma-\tau)e^v\big).
~~~

At zero parameters this proves the first bound of (10). With $|u|,|v|\le c_0\epsilon$ for a sufficiently small constant $c_0>0$, both $a_1,a_2$ exceed one since $\tau\ge1+\epsilon$. The bound becomes $S((\sigma+\tau)e^u-2)+o(S)$. Use $u=\pm c_0\epsilon$ separately for the two deviations of $a$, $v=c_0\epsilon$ for $b$, and $w=\pm1$ for the remaining deviations. The exponential Markov bounds give (10) because the quadratic cost $O(\epsilon^2)$ is smaller than $c_0\eta\epsilon/2$ for sufficiently small $\epsilon$.

### A positive coefficient on the good terms

We check that each good term has nonnegative coefficient at $z^k$ for all sufficiently large inputs, uniformly for sufficiently small fixed $\eta,\epsilon$. Write its polynomial at $rz$ without $w$ as $Q(z)=\prod_j(1+t_jz)$, with multipliers $rL,-rL,rJ,-rJ$. All $|t_j|$ are bounded away from one on the low side since $rL\to\tau/\sigma<1$ and $rJ\to0$. In a fixed neighborhood of $x=1$ put

~~~math
    M(x)=\sum_j\frac{x t_j}{1+x t_j},\qquad
    V(x)=xM'(x)=\sum_j\frac{x t_j}{(1+x t_j)^2}.
~~~

Take this neighborhood small enough that all $|xt_j|\le1-c_1$ for some fixed $c_1>0$. In both sums the contribution from the $R$ factors is $O(\eta S)+o(S)$ by (9) and $m(rJ)^2=o(S)$. The terms from $P_-$ cost $O(\eta S)$. Hence $M(1)=(\tau+O(\eta)+o(1))S$ and $V(x)\asymp S$ there with positive lower bound, from the $P_+$ terms. Choose $\eta$ small enough and then $\epsilon$ small enough that $M(x)=k$ has a solution there, since $k/S\to\lambda$.

At this $x$,

~~~math
          |Q(x e^{\mathrm i\theta})|/Q(x)
                 \le \exp(-V(x)(1-\cos\theta)).                      \tag{11}
~~~

Indeed each squared ratio is $1-2xt_j(1-\cos\theta)/(1+xt_j)^2$. Apply $1+y\le e^y$ and multiply. For $|\theta|\le S^{-2/5}$ the logarithm of the ratio without absolute values is

~~~math
                    \mathrm i k\theta-\tfrac12 V(x)\theta^2
                                      +O(S|\theta|^3).
~~~

To bound the third derivatives, the $P$ terms number $O(S)$. In the $R$ terms the linear parts in $t_j$ sum to $O(\eta S)$ and the remaining parts are $O(\sum_R t_j^2)=o(S)$ by the log series. Cauchy integration on this arc gives
$[z^k]Q(z)=(1+o(1))x^{-k}Q(x)/\sqrt{2\pi V(x)}$ since (11) makes the rest negligible. This proves the sign claim. At $x=1$ we still have $V(1)\ge c_2 S$ for a fixed $c_2>0$, so (11) also controls the tail on the original circle.

### The two arcs at the critical size

We need a lower bound on $r^k[z^k]A(z)$. The scale of comparison in (7) is, by (2), (3), (4) and Stirling,

~~~math
 \begin{aligned}
    \ln\big(Z(t)r^k[z^k]P(z)\big)
        &= S\big(\sigma-1+\lambda(1+\ln(\tau/\lambda))-1\big)+o(S)

        \\ &= S(A_0-\Delta)+o(S),\qquad
        \Delta=\tau-\lambda-\lambda\ln(\tau/\lambda)=O(\epsilon^2).
 \end{aligned}                                                       \tag{12}
~~~

Take angular radius $\omega=\epsilon^{3/4}$. On $|\theta|\le\omega$ the absolute value of each bad term at $z=r e^{\mathrm i\theta}$ is at most

~~~math
                 w_r\exp\big(C\theta^2(a+b+|rJ(d-e)|+m(rJ)^2)\big).
~~~

Use the squared ratio identity in (11), bounding the absolute value of the signed sum in $V(1)$ for the $R$ terms by expansion at zero. There is no a priori bound $O(S)$ on $a+b$ for bad terms. To sum the displayed estimate use Cauchy–Schwarz with (10) on one side. On the other side use the weighted estimate preceding (11) with $u=v=2C\omega^2$ and $w=\pm 2C\omega^2$, summing both signs to bound the absolute value. The total cost of the bad terms on this arc is at most

~~~math
              \exp\big(S(A_0-c_\eta\epsilon/2+O(\omega^2))+o(S)\big).
~~~

For the good terms, replacing the arc integral by their full circle integral costs at most $\exp(S(A_0-c_3\omega^2)+o(S))$ by (10) and (11), with a fixed $c_3>0$. Their full coefficient is nonnegative. The opposite arc gives the same integral for $A$ since $A$ and $k$ are even.

On the remainder of the circle use (7) directly, keeping the cancellations in the sum of (8). As $|1+r e^{\mathrm i\theta}c_i|\le\exp(r c_i\cos\theta+O(r^2))$, (4) bounds the absolute value of $A$ by

~~~math
      \exp\left(S\left(\sigma-1+(\tau|\cos\theta|-1)_+\right)+o(S)\right).
~~~

The saving from $A_0$ is at least $\min(\tau-1,\tau(1-\cos\omega))\gg\omega^2$. All three exponential savings exceed $\Delta$ for sufficiently small fixed $\epsilon$, since $\epsilon^2\ll\omega^2=o(\epsilon)$ and $\Delta/\omega^2\to0$. This is why a slightly enlarged radius is used even for $\lambda=1$. Dividing the lower bound for the coefficient of (7) by (12) proves (5), reducing $c$ to absorb fixed factors.

## From the comparison to empty ends

Let $i$ be either endpoint of the interval of width $m$, and $j$ be at least $\delta n$ places from both ends for fixed $0<\delta<1/2$. Apply (5) with $y=g_i-g_j$. The [exponential endpoint estimates (4)–(5)](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights) show that the right side tends to $1-1/\sigma$. Letting $\sigma\downarrow\lambda$ gives

~~~math
           \limsup \frac{D_{m,h}(g_i-g_j)}{D_{m,h}}\le 1-1/\lambda
                         \qquad(2h/S\to\lambda\ge1).                 \tag{13}
~~~

For other $j$ the upper bound is $1+o(1)$ by (5). In particular the ratios in (13) tend to zero at $\lambda=1$, uniformly in interior $j$. This also holds with $h-1$ in place of $h$.

To bound the probability that $i\in A$, order the two sets randomly, place $i$ in the first positive slot, and sum over the first negative slot $j$. There are $h$ possible positive slots for $i$. After these choices, dropping the exclusion of $i,j$ can only increase the number of completions. With $(m)_k=m(m-1)\cdots(m-k+1)$ and $k=2h$ this gives

~~~math
      \Pr(i\in A\mid\text{equal sums})
      \le h\frac{(m)_{k-2}}{(m)_k}
                      \sum_{j\ne i}\frac{D_{m,h-1}(g_j-g_i)}{D_{m,h}} .
~~~

By (2) the ratio of the two zero probabilities tends to one. Use (13) for the interior and then let $\delta$ decrease to zero. Including both signs yields

~~~math
       \limsup\frac1s\Pr(i\in A\cup B\mid\text{equal sums})
                                                    \le\lambda-1 .     \tag{14}
~~~

This holds for every sequence of widths $m\sim n$. By translation the estimate is uniform over the locations of the shortened interval.

At $\lambda=1$ delete the first and last $1+\lfloor Cn/(2q)\rfloor$ positions in succession. Given that none deleted so far has been used, the experiment is uniform on equal pairs in the remaining interval, still of width asymptotic to $n$. These counts are positive by (2). The conditional chance of using the next deleted endpoint is $o(s)$ uniformly by (14), and there are $O_C(1/s)$ deletions. This proves (1).

More generally, for $2h/S\to\lambda\ge1$ and nonnegative $L,R$ with $s(L+R)\to z<\infty$, the same argument gives

~~~math
      \liminf\Pr(U\ge L,\ V\ge R\mid\text{equal sums})
                                          \ge e^{-(\lambda-1)z}.
~~~

For $\lambda>1$ this only bounds the end gaps on one side. At the critical size it determines the limit entirely.

## Uniform control after arbitrary deletions

Let $I\subset[0,n)$ omit $o(n)$ arbitrary sites. At each $h$ with $2h/S\to1$ we have the following stronger conclusion. Fix $C>0$, and let $E_I$ consist of the first and last $\lfloor C/s\rfloor$ **retained** sites of $I$. Then

~~~math
 \boxed{\displaystyle
     \max_{i\in E_I}\Pr(i\in A\cup B\mid\text{equal sums on }I)=o(s).}  \tag{15}
~~~

Here the experiment chooses both disjoint sets uniformly on $I$ before conditioning. Consequently even the expected number of visits to $E_I$ tends to zero. Also the first factorial crossing $q_I$ defined on $I$ satisfies $q_I/q\to1$.

Indeed (2) is given for every such $I$ in the cited Tauberian estimate. In the small-size exclusion the with-replacement moment on $I$ is at most $(n/|I|)^{2J}M_J$ at $J=\lfloor S/4\rfloor$ by counting lists, which gives the same threshold root bound. This proves the claim about $q_I$. With $m=|I|$ and all products over $I$, (3)–(5) continue to hold. In (4) deleting the missing sites changes the logarithm by $o(S)$, and the other estimates used only (2), (4) and $m\sim n$.

For $i$ among the first $\lfloor C/s\rfloor$ retained positions, let $T=[i,n)$ be the complete interval starting at $i$ and let $J=I\cap[0,i)$. In particular $i=o(n)$. Use the exponential weight at $t=\sigma s$ for any fixed $1<\sigma\le2$. For every character cosine the tilted mean on $I$ is at most that on $T\cup J$ by the [two-copy cosine correlation inequality](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights). We compare this enlarged experiment to the one on $T$ alone.

Starting with $T$, add $J$ in decreasing order. The log partition increment at each insertion is bounded above by the increment for attaching the same position to the **complete** interval to its right. To see this, integrate its cosine mean as its coupling increases from zero to $t$, and use the same correlation inequality to fill the missing positions on the right. Every such complete interval has width asymptotic to $n$. Thus the increment is at most $(\sigma-1+o(1))s$ by the [exponential increment formula (4)](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights).

Write $\mathbb E_T$ for expectation with the normalized tilt on $T$ and $F=t\sum_{j\in J}c_j$. We have $|F|\le2C$ and

~~~math
      1+\tfrac12\mathbb E_T F^2
             \le\mathbb E_T e^F\le\exp(C(\sigma-1)+o(1)).
~~~

The lower bound follows since all moments of $F$ are nonnegative by expansion into characters. For any test of modulus at most one, the difference between its means on $T$ and $T\cup J$ is bounded above in magnitude by

~~~math
      2\mathbb E_T|e^F-1|
          \le 2e^{2C}\sqrt{2(\exp(C(\sigma-1)+o(1))-1)} .
~~~

Apply (5) on $I$ with displacement $g_i-g_j$ for $j$ at distance at least $\delta n$ from the original ends. At $T$ the site $i$ is an endpoint and $j$ is still in the interior. The upper limit of the displacement ratio is thus at most

~~~math
                 1-1/\sigma
                    +2e^{2C}\sqrt{2(\exp(C(\sigma-1))-1)} .
~~~

Let $\sigma\downarrow1$. The last retained positions work identically by attaching the missing part in the other direction, using $T=[0,i+1)$. The slot bound proving (14) now yields (15) on $I$. All these arguments apply to arbitrary sequences of masks with $n-|I|=o(n)$ and to arbitrary choices of sites within the stated ranges. Thus the maxima in (15) may be taken after seeing the masks.
