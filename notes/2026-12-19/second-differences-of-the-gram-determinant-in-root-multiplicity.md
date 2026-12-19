# Second differences of the Gram determinant in root multiplicity

For a monic polynomial $P$ of degree $d\ge1$ with nonzero constant term put $H=\ln M(P)$. Let $D_n(P)$ denote the log Euclidean volume of the coefficient vectors of all $n-d$ shifts of $P$ in degrees below $n$. Use the excess at a prescribed number of shifts,

~~~math
                    E_P(k)=D_{k+d}(P)-kH .
~~~

At fixed word length $n$ set $F_r=D_n(P^r)-(n-rd)rH$ for $rd<n$, with $F_0=0$. Unlike a comparison between two values at widely separated multiplicities, the estimate below resolves changes in the **individual increments**. In particular, its main error does not include a factor $r^2$ times the excess of a single copy.

## The estimate

For an integer $r\ge1$ with $n\ge 16rd$ put $k=\lfloor n/r\rfloor-d$. Then

~~~math
 \boxed{\displaystyle
        F_{r+1}-2F_r+F_{r-1}
          =2E_P(k)+O\left(rd+\frac{E_P(k)}{\ln(n/(rd))}\right).}      \tag{1}
~~~

The constants are absolute. For $D_n(P^r)$ itself subtract $2dH$ on the right. We use (1) to estimate [successive Hasse readings of one binary word](each-additional-derivative-costs-more-than-the-previous-one.md).

## The capped density at fixed word length

Use the [circle potential (3)–(5)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) and [the variational formula](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Take the same smoothing on the folded roots for every copy of $P$. Thus $\mu$ is the sum of their Poisson densities for one copy and has mass $d$. The estimates at first refer to the smoothed log modulus $`H-V*\mu`$. Use normalized measure on the circle of length one with $V(x)=-\ln|1-e^{2\pi i x}|$, pairing $`\langle f,g\rangle=\int f(V*g)`$ and seminorm $`\|f\|^2=\langle f,f\rangle`$. The operator $|D|$ is the Fourier multiplier $|l|$ at frequency $l$.

For every integer $0\le s\le 2r$ use the optimizing density $\nu_s$ of mass $sd$, with the **same cap** $n$. There is a continuous nonnegative potential $h_s$ with mean $b_s$ such that

~~~math
 \begin{gathered}
        2|D|h_s=s\mu-\nu_s,\qquad V*(s\mu-\nu_s)=h_s-b_s,
        \\ 0\le\nu_s\le n,\qquad h_s(n-\nu_s)=0 .
 \end{gathered}                                                       \tag{2}
~~~

At zero take both functions zero. Write

~~~math
 \begin{aligned}
 L_s&=\max_{0\le u\le n,\ \int u=sd}
                  \left(\langle s\mu,u\rangle-\tfrac12\|u\|^2\right)
        =\tfrac12\|\nu_s\|^2+(n-sd)b_s,
                 \\ &\hspace{30mm} F_s\le L_s\le F_s+sd/2 .
 \end{aligned}                                                       \tag{3}
~~~

We need the following two facts.

First, if $g\ge0$ has mean $b$ and $2|D|g=s\mu-v$ with $\int v=sd$, then

~~~math
                     L_s\le\tfrac12\|v\|^2+(n-sd)b .                 \tag{4}
~~~

Indeed for any competitor $u$, complete the square in $`\langle v,u\rangle-\|u\|^2/2`$ and use $\int u(g-b)\le(n-sd)b$. There is no cap constraint on $v$ here.

Second, the potentials $h_s$ are nondecreasing and convex in the integer index, pointwise. In fact $h_s$ is the least nonnegative supersolution of

~~~math
                         2|D|g\ge s\mu-n
~~~

among the functions under comparison. For a nonnegative supersolution $g$ in $H^1$ use $`(h_s-g)_+`$ as a test function. On its positive set the equation for $h_s$ has right side $s\mu-n$, so the integral of the test against $|D|(h_s-g)$ is nonpositive. It dominates the integral of the test against $|D|$ applied to itself by symmetrization with the positive Poisson kernels, as in the [factor comparison (8)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width). Thus the test is constant. It vanishes somewhere since $sd<n$ and $h_s$ vanishes on a set of positive measure. Apply this comparison to $g=h_{s+1}$ and to $g=(h_{s-1}+h_{s+1})/2$. It follows that

~~~math
            0\le h_{r+1}-h_{r-1}\le 2h_{2r}/r .                       \tag{5}
~~~

Indeed each of the two increments on the left is at most the average of the increments from $r$ to $2r$.

## Comparing adjacent multiplicities

Apply (4) at $r\pm1$ with $g=(1\pm1/r)h_r$ and $v=(1\pm1/r)\nu_r$. Adding gives

~~~math
             L_{r+1}+L_{r-1}-2L_r
                  \le \|\nu_r\|^2/r^2-2d b_r/r .                      \tag{6}
~~~

In the other direction take the averages of the two outside potentials and densities in (4) at $s=r$. Put $w=\nu_{r+1}-\nu_{r-1}$ and $\delta=b_{r+1}-b_{r-1}$. Then

~~~math
             L_{r+1}+L_{r-1}-2L_r
                          \ge \tfrac14\|w\|^2-d\delta .               \tag{7}
~~~

To bound this difference from below, pair it with the density at the central index. From (2) and (5),

~~~math
 \begin{aligned}
   \langle \nu_r,w\rangle
    &=2\langle \nu_r,\mu\rangle
                    -\int\nu_r(h_{r+1}-h_{r-1}-\delta)
    \\ &\ge 2\|\nu_r\|^2/r-2n b_{2r}/r .
 \end{aligned}
~~~

Here $`\langle\nu_r,r\mu\rangle=\|\nu_r\|^2+(n-rd)b_r`$. Hence $`\|w/2-\nu_r/r\|^2\ge0`$ gives

~~~math
             \tfrac14\|w\|^2\ge \|\nu_r\|^2/r^2-2n b_{2r}/r^2 .
~~~

Since $0\le\delta\le 2b_{2r}/r$ and $b_r\le b_{2r}$, equations (3), (6) and (7) prove

~~~math
           L_{r+1}+L_{r-1}-2L_r
                    =2L_r/r^2+O(n b_{2r}/r^2).                       \tag{8}
~~~

## Estimating the change of the cap

For a single copy write $\mathcal L(x)$ for the variational maximum at cap $x+d$. Dividing the density by $s$ gives exactly $L_s=s^2\mathcal L(n/s-d)$ for $s\ge1$. In particular $L_{2r}/(2r)^2\le L_r/r^2$ by monotonicity. For $P^{2r}$ with $n-2rd$ shifts, the [endpoint and energy estimates (5)–(6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) give

~~~math
             n b_{2r}\ll \frac{L_{2r}}{\ln(n/(rd))}
                      \ll\frac{L_r}{\ln(n/(rd))}.
~~~

For clarity, sum the endpoint estimate over the open components of the positive set of $h_{2r}$. This gives $n b_{2r}\ll n^2\sum_I|I|^2$, to which the stated energy bound applies with degree $2rd$. The ratio $n/(rd)\ge16$ permits the indicated logarithm.

By monotonicity $\mathcal L(n/r-d)$ lies between $\mathcal L(k)$ and $\mathcal L(k+1)$. The increment of the latter two is at most the mean potential at $k$ shifts by [the supporting line bound (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). The same endpoint argument bounds this mean by $O(\mathcal L(k)/(k\ln(k/d)))$. Since $\mathcal L(k)=E_P(k)+O(d)$, substituting into (8) and using (3) proves (1). Let the common smoothing tend to zero, using convergence of the finite Gram determinants. All error bounds were uniform in the smoothing.
