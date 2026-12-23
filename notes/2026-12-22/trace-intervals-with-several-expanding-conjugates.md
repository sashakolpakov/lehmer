# Trace intervals with several expanding conjugates

## A logarithmic obstruction to cyclotomic corrections

Let $P$ be monic and integral with constant coefficient $\pm1$. Write $`z_i`$ for its roots with multiplicities and $H=\ln M(P)>0$. Fix $\eta>0$ and suppose

~~~math
                   U=\max_i\ln|z_i|\ge\eta H .
~~~

Take any quotient $Q$ of cyclotomic products. Use the circle of turns with normalized Lebesgue measure. Let $G$ be either the centered discrepancy in counts of the arguments of the zeros minus poles of $P/Q$, or $`\ln|(P/Q)(e^{2\pi\mathrm i x})|-H`$, as in [the Salem case](longer-trace-intervals-for-salem-numbers.md#the-bounds-after-arbitrary-cyclotomic-corrections).

**Theorem.** For sufficiently small $H$ depending on $\eta$, put $L=\ln(1/H)$. Every decomposition $G=B+C$ satisfies

~~~math
              \boxed{\|B\|_1+ H\|C\|_2^2\gg_\eta L.}                \tag{1}
~~~

Consequently, uniformly over $Q$,

~~~math
 \begin{aligned}
       \|G\|_1&\gg_\eta L,  &\|G\|_2^2&\gg_\eta L/H,
 \\    \|G\|_{p,\infty}&\gg_{p,\eta}L^{1/p} H^{1/p-1}
                                           &&(1\lt p\lt2).
 \end{aligned}                                                     \tag{2}
~~~

Here the weak norm is $`\sup_{u>0}u|\{|G|>u\}|^{1/p}`$. Indeed with $`B=G\mathbf1_{H|G|>1}`$ we have $`\int\min\{H|G|,(H|G|)^2\}\gg_\eta HL`$. Integrating the derivative of the minimum against the distribution function bounds the integral above by $`(2/(2-p)+1/(p-1))(H\|G\|_{p,\infty})^p`$.

There is no restriction on the arguments or the multiplicity at maximum modulus. The theorem also permits arbitrarily many smaller expanding roots. For the special case of a Salem polynomial the [longer intervals](longer-trace-intervals-for-salem-numbers.md#the-bounds-after-arbitrary-cyclotomic-corrections) give stronger estimates for $p$ near two.

For every cyclotomic product $D$, writing $\ell(PD)$ for the sum of absolute coefficients, the theorem implies

~~~math
                  \ln\ell(PD)\gg_\eta\ln(1/H).                     \tag{3}
~~~

Take $Q=1/D$ and use $`\|G\|_1=2\int G_+\le2\ln\ell(PD)`$ for the logarithm. In particular a sequence with $H\to0$ admitting such multiples with $\ell(PD)=H^{-o(1)}$ must have $U/H\to0$. We do not have a construction of these small multiples for all small units.

## The phase and the stride

We prove (1) by contradiction along a sequence with $H\to0$ and

~~~math
             \|B\|_1=o(L),\qquad \|C\|_2=o(\sqrt{L/H}).
~~~

We will pass to subsequences. All fixed constants on such a subsequence may depend on it. Write $e(x)=\exp(2\pi\mathrm i x)$, $`\theta_i=\arg(z_i)/(2\pi)`$ and $`u_i=\ln|z_i|`$, using signed logarithms here. Let $`y_n(D)=\gamma\int_0^1 D(x)e(nx)\,dx`$, with $\gamma=-2\pi\mathrm i$ for the count and $\gamma=-2$ for the logarithm. By [the integer Euler factorization and the Fourier identities](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences),

~~~math
         \sum_{a\mid n}\frac{\mu(a)}a(y_{n/a}(G)+R_{n/a})
                                                  \in\mathbb Z,     \tag{4}
~~~

where for the two choices the error $`R_n`$ is respectively

~~~math
 \frac1n\sum_i(e^{nu_i}-1)e(n\theta_i),
       \qquad \frac1n\sum_{u_i>0}(e^{nu_i}-e^{-nu_i})e(n\theta_i).
~~~

The cyclotomic factors contribute zero to these errors, and the Euler exponents subtract for quotients. Both errors are real, and $`|R_n|\le 2H e^{nU}`$ since $`\sum_i|u_i|=2H`$.

There are at most $`m_0=\lceil2/\eta\rceil`$ roots with $`u_i\ge U/2`$. Put

~~~math
     \kappa=1/(16m_0),\qquad X=L/U,\qquad
     I_0=(1+\kappa/4,1+\kappa/2).
~~~

For all $`n\in X I_0`$, the proper divisor terms of the error sum in (4) cost at most $2H e^{nU/2}(1+\ln n)=o(1)$. Also

~~~math
           R_n=\sum_{u_i\ge U/2} \frac{e^{nu_i}}n e(n\theta_i)+o(1)
                                                                    \tag{5}
~~~

uniformly in this range. Indeed the other terms contribute at most $2H e^{nU/2}$, and the omitted terms at the displayed roots cost at most $`m_0/n`$.

Take $A=\lfloor\delta L\rfloor$ for a small absolute $\delta>0$ and $`M=\mathop{\mathrm{lcm}}(1,\ldots,A)\le H^{-1/8}`$ as in [the Salem proof](longer-trace-intervals-for-salem-numbers.md#congruences-of-the-trace-errors). Choose a positive integer $q$ divisible by $M$ such that

~~~math
          q\le H^{-1/4},\qquad
          \|q\theta_i\|_{\mathbb R/\mathbb Z}\le H^\kappa
                                           \qquad(u_i\ge U/2).
~~~

For this, partition each coordinate into $\lceil H^{-\kappa}\rceil$ equal intervals. Among the vectors of multiples of $`(M\theta_i)_i`$ from index zero through $`\lceil H^{-\kappa}\rceil^{m_0}`$ two lie in the same box. Multiply the difference of their indices by $M$.

After extraction, order the displayed roots in (5) so their number is constant and $`u_i/U\to v_i`$ for each. Choose an open subinterval of $`I_0`$ with closure avoiding every solution of $`s v_i=1`$. Retain those indices with $`s v_i>1`$ there, denoting their set by $J$. This includes at least one maximal root. On this interval there is a fixed $\lambda>0$ such that, with

~~~math
                  a_i(s)=\frac{\exp(s X u_i)}{s X},
~~~

we have $`H^{-\lambda}\le a_i(s)\le H^{-\kappa/2}`$ for $i\in J$ and $`a_i(s)\le H^\lambda`$ for every discarded index in (5). This uses $`\ln X=L+O_\eta(\ln L)`$. Thus only $J$ is needed in (5) up to $o(1)$. It is closed under complex conjugation.

## Preventing cancellation of the second derivative

For $i\in J$ set

~~~math
    w_i=q u_i+2\pi\mathrm i\,(q\theta_i-\mathop{\mathrm{nint}}(q\theta_i)),
    \qquad S=\max_{i\in J}|w_i|,\qquad b_i(s)=a_i(s)|w_i|^2 ,
~~~

where $`\mathop{\mathrm{nint}}`$ denotes the nearest integer. We have $`qU/2\le|w_i|\le S\ll H^\kappa`$. We claim that on some fixed closed interval $I$ of positive length inside the chosen open subinterval, at least $c X$ integers $n\in X I$ satisfy, with $s=n/X$,

~~~math
         \left|\sum_{i\in J}a_i(s)e(n\theta_i)w_i^2\right|
                                     \ge c \max_{i\in J} b_i(s)    \tag{6}
~~~

for some $c>0$ after further extraction.

To see this, consider the affine functions

~~~math
         \ln\frac{b_i(s)}{b_j(s)}
           = X(u_i-u_j)s+2\ln\frac{|w_i|}{|w_j|}.
~~~

For each pair, the coefficients may be assumed convergent or to have norm tending to infinity and convergent normalized direction. In the latter case remove the possible zero of the limiting normalized affine function. Choosing $I$ away from these finitely many points makes each divergent difference tend uniformly to $+\infty$ or $-\infty$ on $I$. Thus we can choose a reference index $`i_*`$ such that every $`b_i/b_{i_*}`$ converges uniformly on $I$ either to zero or to the exponential of a real affine function. The surviving indices have bounded differences $`X(u_i-u_j)`$ from each other. Extract further so each $`w_i^2/|w_i|^2`$ has a limit.

Group the surviving indices by boundedness of $`X\|\theta_i-\theta_j\|_{\mathbb R/\mathbb Z}`$, passing to a subsequence so each pair's scaled distance stays bounded or tends to infinity. Within a group with representative $j$, the signed scaled differences from $j$ modulo one converge to real numbers $`\beta_i`$ after extraction. Also

~~~math
                       |w_i-w_j|=O(q/X)=o(qU).
~~~

Indeed $q/X=o(1)$, and the small representatives of $`q\theta_i`$ and $`q\theta_j`$ therefore differ by $q$ times their small signed angular difference. It follows that the limits of $`w_i^2/|w_i|^2`$ in a group coincide.

Divide the sum in (6) by $`b_{i_*}(s)`$. Up to a uniform $o(1)$ on $X I$ it is a sum over groups of functions $`e(n\theta_j)P_j(n/X)`$, where

~~~math
                   P_j(s)=\omega_j\sum_{i\text{ in group }j}
                                      \exp(c_i+d_i s)e(\beta_i s).
~~~

Here $`|\omega_j|=1`$ and $`c_i,d_i`$ are real. Each $`P_j`$ is nonzero at zero, so its squared modulus has strictly positive integral over $I$. The cross terms between different groups vanish after summation and division by $X$, by summation by parts and the geometric sum bound $`O(1/\|\theta_j-\theta_{j'}\|_{\mathbb R/\mathbb Z})=o(X)`$. The diagonal terms converge after the same normalization to these positive integrals. The normalized sum is uniformly bounded, and $`\max b_i/b_{i_*}`$ is bounded as well. This proves (6).

## Cancellation on a short progression

For a starting point $n$ satisfying (6), define the smooth real phase

~~~math
               g_n(t)=\frac{n}{n+qt}
                     \sum_{i\in J} a_i(n/X)e(n\theta_i)e^{w_i t}.
~~~

It is real by conjugation and by the choice of small representatives, including for real roots. For $0\le t\le1/S$ we have $qt\le2/U=o(X)$, so the entire progression stays in the open interval of (5) after rescaling by $X$. For integral $t$ there, $`R_{n+qt}=g_n(t)+o(1)`$ uniformly.

Write $`D_n=\max_i b_i(n/X)`$ over $J$. Since $q/n\ll qU/L$, differentiation gives

~~~math
      g_n''(0)=\sum_{i\in J}a_i(n/X)e(n\theta_i) w_i^2+O(D_n/L),
           \qquad \sup_{0\le t\le1/S}|g_n'''(t)|\ll S D_n.
~~~

Indeed $`q/n\ll |w_i|/L`$ for every $i$ and $`|e^{w_i t}|\le e`$ on this interval. By (6) take a fixed small $c'>0$ such that $`|g_n''(t)|\asymp D_n`$ on $[0,c'/S]$ for every selected $n$. Put $m=\lfloor c'/S\rfloor$. We have

~~~math
                 H^{-\lambda} S^2\le D_n\ll H^{3\kappa/2}.
~~~

Consequently for some fixed $\rho>0$ we have, uniformly in these starts,

~~~math
    \sup_{\xi\in\mathbb R}\frac1m
       \left|\sum_{0\le t\lt m}e(g_n(t)+\xi t)\right|
            \ll \sqrt{D_n}+\frac1{m\sqrt{D_n}}\ll H^\rho .           \tag{7}
~~~

For the second derivative estimate here, the twisted derivative is monotone with range of length $`O(mD_n)`$. Remove where it is within $`\sqrt{D_n}`$ of an integer, at a cost of $`O((1+mD_n)/\sqrt{D_n})`$ integer points by the lower derivative bound. On each remaining component the consecutive increments lie monotonically between two adjacent integers at distance at least $`\sqrt{D_n}`$ from both. Summation by parts using $1/(e(x)-1)$ on the increments bounds each component sum by $`O(1/\sqrt{D_n})`$, since this function has supremum and total variation of that order there. The $`O(1+mD_n)`$ components give (7).

## The congruence on one of these progressions

For $`r\in X I_0`$ put

~~~math
        E_r=\sum_{a\mid r,\ a>A}\frac{|y_{r/a}(B)|}a
                    +\sum_{a\mid r}\frac{|y_{r/a}(C)|}a,
        \qquad V_r=\sum_{a\mid r,\ a\le A}\frac1a .
~~~

The sum of $`E_r`$ over integers in $`X I_0`$ is $`O(X\|B\|_1/A+\sqrt X\|C\|_2)=o(X)`$. This follows by counting at most $2X/a$ multiples, with Cauchy–Schwarz and Bessel's inequality for the terms involving $C$, as in [the bound after (8)](longer-trace-intervals-for-salem-numbers.md#exponentiating-the-low-divisor-terms). Also $`\sum_r V_r=O(X)`$ in this range. When averaging $`E_{n+qt}`$ over $`0\le t<m`$ and summing over the selected starts $n$, the total is still $o(X)$ because each fixed shift is injective. Thus one selected start has $`V_n=O(1)`$ and progression average of $`E_{n+qt}`$ tending to zero.

The divisors $a\le A$ of $n+qt$ are exactly those of $n$ in this range. By (4), (5), and the small proper divisor error, the distance to the nearest integer of

~~~math
                   g_n(t)+\Re Z(t),\qquad
           Z(t)=\sum_{a\mid n,\ a\le A}\frac{\mu(a)}a y_{(n+qt)/a}(B)
~~~

has mean $o(1)$ on $`0\le t<m`$. Hence $`e(g_n(t))e(\Re Z(t))`$ has mean $1+o(1)$. On the other hand $\Re Z(t)$ is of the form $`\int e(t\xi)\,d\nu(\xi)`$ with total variation at most $`|\gamma| V_n\|B\|_1=o(L)`$. For each $a$ push $`\gamma B(x)e(nx/a)\,dx`$ forward by $x\mapsto qx/a$ on the circle, sum with the displayed weights, and average the measure with its reflected conjugate. Exponentiating by the convolution series as in [the Salem proof](longer-trace-intervals-for-salem-numbers.md#exponentiating-the-low-divisor-terms) gives the same representation for $e(\Re Z(t))$ with total variation at most $\exp(o(L))$. By (7) the absolute value of the claimed mean is at most $O(H^\rho)\exp(o(L))=o(1)$. This contradiction proves (1).
