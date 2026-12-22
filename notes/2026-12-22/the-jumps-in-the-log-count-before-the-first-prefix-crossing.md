# The jumps in the log count before the first prefix crossing

For a prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$, write

~~~math
     Y_m=\left\{\sum_{i=0}^{m-1} b_i x^i\bmod p:b_i\in\{0,1\}\right\},
     \quad F_m=\ln|Y_m|,\quad s=F_n/n,
     \quad w=\min\{m\ge1:2n F_m\le 3m F_n\},\quad U=ws .
~~~

Let $`\mathcal H_m`$ be the entropy in nats of the sum for independent fair bits and $`A_m`$ the negative log of its largest point probability.

## A restriction on five prefix counts

At $n=2^j$ minimize $`F_n`$ over the eligible pairs and keep that pair throughout. If uniform exponential growth fails then, outside a set of indices $j$ of natural density zero, $w\to\infty$ and for $b=\lfloor w/16\rfloor$ we have

~~~math
 \boxed{\displaystyle
   \min_{r\in\{5,7\}}\frac{|Y_{rb}|^2}{|Y_{(r-1)b}|\ |Y_{(r+1)b}|}
        = |Y_w|^{o(1)}.}                                                \tag{1}
~~~

Thus it would suffice to bound **both** ratios below by a fixed positive power of $`|Y_w|`$ on a set of indices of positive upper density, for a choice of minimizer at each such index. For at least one of the two lengths $(r+1)b$ the first and last blocks of $b$ bits have conditional mutual information $`o(\ln|Y_w|)`$ given the total under failure. The choice of length can vary with the index.

## All limiting profiles

Let $`h_n`$ be the least positive log Mahler measure of a unit of degree at most $n$. More generally take any sequence of eligible pairs with $`s\sim h_n\to0`$. This includes the minimizers just described under failure, by the [regular indices argument](../2026-12-21/the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices).

Every subsequence has a further subsequence on which $`F_{\lfloor aw\rfloor}/U`$, $`\mathcal H_{\lfloor aw\rfloor}/U`$ and $`A_{\lfloor aw\rfloor}/U`$ converge locally uniformly on $`0<a<\infty`$ to the same function. Every such limit has the form

~~~math
 \boxed{\begin{aligned}
     f(a)&=a+c+\sum_i u_i\min(a,t_i),
     \\ &c\ge0,\qquad u_i\ge1,\qquad
       0\lt t_i\le1/2,\qquad c+\sum_i u_i t_i=1/2 .
 \end{aligned}}                                                         \tag{2}
~~~

The $`t_i`$ are distinct. In decreasing order $`t_i\le1/(2i)`$. The list can be empty. We assert a necessary condition only. The slopes need not be assumed integral. The conclusion is that **any two distinct slopes differ by at least one**.

To deduce (1), at most one $`t_i`$ lies strictly between $1/4$ and $1/2$. Thus $f$ is affine on at least one of $[4/16,6/16]$ and $[6/16,8/16]$. Both midpoint differences are nonnegative and one vanishes. Since $`F_w/U\to3/2`$, taking subsequences proves (1). For independent end blocks $`B_1,B_2`$ and total $Z$, the chain rule gives exactly

~~~math
 I(B_1;B_2\mid Z)
   =\mathcal H(Z\mid B_1)+\mathcal H(Z\mid B_2)-\mathcal H(Z)
        -\mathcal H(Z\mid B_1,B_2)
   =2\mathcal H_{rb}-\mathcal H_{(r-1)b}-\mathcal H_{(r+1)b}.
~~~

Conditioning on an end block just translates the remaining sum and possibly multiplies it by a nonzero scalar. This proves the information assertion.

## Comparing all the shorter prefixes at a common threshold

Use [the first crossing calculation (3)–(9)](../2026-12-21/the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-same-lattice-cost-on-the-whole-interval). We have $w=o(n)$, $U\to\infty$ and a unit $\alpha$ reducing to $x$ with minimal polynomial $P$, degree $`d<n`$ and $H=\ln M(P)\sim s$. At $\lambda=\sqrt H$ put

~~~math
    C(m)=\min_{M\subseteq\Lambda_m(\alpha)}
         \{\ln\det M+\lambda(m-\mathop{\mathrm{rank}}M)\},
    \qquad k_m=m-\mathop{\mathrm{rank}} M_m ,
~~~

where $`\Lambda_m(\alpha)`$ consists of the integer coefficient vectors of length $m$ vanishing at $\alpha$, and $`M_m`$ is a greatest-rank minimizer. Use Euclidean covolumes in the spans with $\det 0=1$. The costs at $\alpha$ and $x$ agree through $n$ and $`A_m\ge(1-o(1))C(m)\ge(1-o(1))mH`$. The earlier proof already gives the common limit $a+1/2$ for $a\ge1/2$.

Fix $`0<A<B<\infty`$. For $Aw\le m\le Bw$ the native log support $`F_m(\alpha)`$ is $O(U)$. Indeed it dominates the modular count, and the projected cube estimate in the proof of (5) there applies directly at $\alpha$. At $w$ it gives

~~~math
             F_w(\alpha)\le wH+E_P(w)+o(U)=O(U)
~~~

by (8) there, where $`E_Q(v)`$ is the log volume of the first $v$ shifts of $Q$ minus $v\ln M(Q)$. Use subadditivity for $m>w$. Consequently $`F_m(\alpha)/m\asymp s`$. Apply the [native cost comparison (1)](../2026-12-21/the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-comparison-at-the-original-width) at $m$ with $t=\lfloor s^{-1/6}\rfloor$. It is allowed since $`h_m\ge h_n\sim s`$ and $\lambda$ eventually exceeds $`10^4 F_m(\alpha)/m`$. Its excess $X$ is at most $`F_m(\alpha)`$ and $`X\ln(F_m(\alpha)/X)\le F_m(\alpha)`$. Uniformly on this interval we obtain

~~~math
 \begin{aligned}
       k_m&\ll_{A,B} Us^{1/12}/\ln(1/s),
       \\ C(m)-o(U)&\le A_m\le\mathcal H_m\le F_m\le F_m(\alpha)
                           \le C(m)+o(U).
 \end{aligned}                                                         \tag{3}
~~~

The cost is concave in $m$. In length $m+1$ take $`M_m`$ and its shift. Their intersection fits length $m-1$ after removing the initial zero and their sum fits length $m+1$. The product of the two new covolumes is at most the old product, by projecting orthogonally away from the intersection and bounding the volume of the joined bases by the product. The two codimension penalties add to the old total. This proves $C(m-1)+C(m+1)\le2C(m)$. The nondecreasing concave linear interpolants of $C(m)/U$ at $m/w$ thus admit locally uniformly convergent subsequences by (3) on slightly enlarged intervals. Their limits are common to all three counts.

## Nested divisors separate the slopes

Call a step $m$ regular if $`k_m=k_{m+1}`$ and $`M_m\ne0`$. By (3) the minimizers have positive rank throughout our interval. The [consecutive widths lemma](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) gives $`M_m+T M_m\subseteq M_{m+1}`$ with inclusion allowing equality. Thus the codimension is nonincreasing, so there are $o(w)$ irregular steps on this interval. At a regular step both lattices are **all** fitting multiples of the same primitive positive-leading integral $`Q_m`$ of degree $`D=k_m`$. Indeed the lemma gives this at the upper width and the smaller lattice has full rank in the fitting multiples there restricted to the smaller width, with saturation. We have $`P\mid Q_m`$. For regular $`m<l`$, nesting gives $`Q_l\mid Q_m`$.

For $`Q=Q_m`$, $`H_Q=\ln M(Q)`$ and $v=m-D$,

~~~math
         C(m+1)-C(m)=H_Q+E_Q(v+1)-E_Q(v)=H_Q+o(s).                    \tag{4}
~~~

Here are the uniform error details. The increments of $`E_Q`$ are nonnegative by Jensen and nonincreasing since each previous approximation by earlier shifts can itself be shifted one place. In particular $`H_Q\le C(m)/m=O(s)`$ by concavity of $C$. Thus $Q$ is monic with unit constant coefficient. By (3), $D=o(U)$ and $`E_Q(v)\le C(m)=O(U)`$. The [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at $\lfloor v/2\rfloor$ and $v$ gives

~~~math
 E_Q(v)-E_Q(\lfloor v/2\rfloor)
        \ll D+\frac{E_Q(v)+D}{\ln(v/D)}=o(U).
~~~

The next increment is at most this difference divided by $v-\lfloor v/2\rfloor\asymp w$. This proves (4).

At every differentiability point $a$ of a limit $f$, choose regular steps with $m/w\to a$, possible by the exceptional step count. Their rescaled slopes tend to $f'(a)$ by the upper and lower secant bounds for concave functions. For two such points in increasing order, the difference of the rescaled slopes is

~~~math
           \frac{\ln M(Q_m/Q_l)}s+o(1)\qquad (m\lt l).
~~~

The quotient is an integral unit polynomial of degree less than $n$. Its log measure is either zero or at least $`h_n`$, and $`h_n/s\to1`$. Hence distinct derivative values differ by at least one. On a compact interval in the open half-line the derivative at its points of existence is bounded and nonincreasing, so it takes only finitely many values. Integrating shows that the limit is piecewise affine there.

The final slope is one on $(1/2,\infty)$. List all the downward jumps $`u_i`$ at positions $`t_i`$ and let $c=f(0+)\ge0$. Integrating the slopes from zero by monotone convergence gives the representation in (2). Evaluating at one gives the mass identity and completes the proof.

## Abel averages and their converse

Here is an equivalent way to detect the jumps using a positive measure. For each finite word set $`D_m=\mathcal H_m-\mathcal H_{m-1}`$ and put

~~~math
       \mu_w=\frac1U\sum_{m=1}^w m(D_m-D_{m+1})\delta_{m/w}.
~~~

The increments decrease because they are information about the first bit in a sum to which independent summands are added. This also follows from the block identity above with block length one. Summation by parts gives

~~~math
 \mu_w([0,1])=\frac{\mathcal H_w-wD_{w+1}}U,\qquad
 \int\min(1,a/t)\,d\mu_w(t)
      =\frac{\mathcal H_{aw}-awD_{w+1}}U
           \quad (aw\in\{1,\ldots,w\}).
~~~

Use value one at $t=0$ and linear interpolation for intermediate $a>0$. On any subsequence with limit (2), concavity gives $`D_{w+1}/s\to1`$ by secants at one. The mass tends to $1/2$, and

~~~math
        \mu_w\ \Longrightarrow\ c\delta_0+\sum_i u_i t_i\delta_{t_i}.
                                                                         \tag{5}
~~~

Indeed the integrals tend to $f(a)-a$ for $`0<a\le1`$. They determine a measure on $[0,1]$, since the right derivative in $a$ is the tail integral of $1/t$ over $(a,1]$ and the total then determines the mass at zero. This proves (5) by compactness. Conversely weak convergence determines the entropy profile up to the final slope, by the same identity.

There is also a version using **only the ordinary support polynomial**. For real $y>0$ put

~~~math
       B_w(y)=\frac{y^2}{wU}\sum_{m=1}^n F_m e^{-ym/w}-1 .
~~~

Along the subsequence in (2),

~~~math
       B_w(y)\longrightarrow yc+\sum_i u_i(1-e^{-yt_i}).
                                                                         \tag{6}
~~~

Indeed $`F_m\le\lceil m/w\rceil F_w`$ bounds both tails of the Riemann sum, and $n/w\to\infty$. Integrate each summand of (2) on the positive half-line with weight $y^2 e^{-ya}$. The derivative of the limiting right hand side is the Laplace transform of the measure in (5). In particular, knowing the limits in (6) on any open interval of positive $y$ recovers the entire profile. Equality of the derivatives gives equality of all moments of the measures weighted by $`e^{-y_0t}`$ at any interior $`y_0`$ by differentiation, hence equality by polynomial approximation on $[0,1]$. As every subsequence has a convergent further subsequence, uniqueness suffices for convergence. This is the Tauberian direction here. The arithmetic in (4) supplies the lower bound on jump sizes that concavity alone would miss.

## How far the final line extends

Retain the preceding subsequence and pass further so that

~~~math
  \theta=\lim \frac{c_* d H^{-1/3}\ln(1/H)}{U},
              \qquad c_*=\frac1{2\cdot12^{1/3}},
~~~

exists. The numerator is $O(U)$ by the first crossing calculation (8). First suppose $P$ has no form $`P_0(T^b)`$ for $b>1$, as holds [at an actual minimum](the-log-count-on-a-repeated-pattern-at-prime-periods.md#no-substitution-at-an-actual-minimum). Here one can use the lift at threshold $\ln\sqrt2$ in the first crossing calculation. It is the sole noncyclotomic factor of the gcd there, since this gcd has log measure at most $s$ and $`s<2h_n`$ eventually.

Then $0\le\theta\le1/2$. At every differentiability point $a$ with slope $r$,

~~~math
                  f(a)-ar\ge\theta r^{-1/3}.
                                                                         \tag{7}
~~~

Indeed for the selected steps in (4) we have $`H_Q/s\to r\ge1`$ and

~~~math
      C(m)=m H_Q+(\lambda-H_Q)D+E_Q(m-D).
~~~

When $\theta>0$, the number $m-D$ is comparable to $`d H_Q^{-4/3}\ln(1/H_Q)`$ at this point. The [fourth root estimate (4) for a multiple](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) with $`h=H_Q`$ proves (7). For $\theta=0$ use nonnegativity. Applying (7) at one gives the upper bound on $\theta$.

If $r>1$, then $r\ge2$. Since $f(a)\le a+1/2$, we get

~~~math
        a\le\frac{1/2-\theta r^{-1/3}}{r-1}
                         \le 1/2-\theta\,2^{-1/3}.
~~~

The middle expression is nonincreasing for $r>1$ because its numerator is nonnegative at one and concave. Consequently

~~~math
       \boxed{\displaystyle f(a)=a+1/2\quad
                    \text{for all }a\ge1/2-\theta\,2^{-1/3}.}           \tag{8}
~~~

To remove the restriction on $P$, write $`P=P_0(T^b)`$ with $b$ maximal. At a regular step $m=b l+j$ with $`0\le j<b`$, orthogonal decomposition by residues as in the proof of (5) of the first crossing calculation gives

~~~math
      k_m=(b-j)k_l^0+j k_{l+1}^0,
      \qquad k_{m+1}-k_m=k_{l+1}^0-k_l^0,
~~~

with superscript zero denoting the same threshold at $`P_0`$. Thus the two component codimensions agree and are $D/b$. The component ranks are positive since $D=o(m)$ and $b\le d\le D$. The common fitting polynomial in these two component widths is $R$ of degree $D/b$, so $`Q_m=R(T^b)`$ by reassembling all fitting shifts. It has $`H_R=H_Q`$. The excess $`E_Q(m-D)`$ is the sum of $b-j$ copies of $`E_R(l-D/b)`$ and $j$ copies with one more shift. For $\theta>0$ each component width in shifts is asymptotic to $(m-D)/b$, comparable to $`(d/b) H_Q^{-4/3}\ln(1/H_Q)`$. Apply the same fourth root estimate to $`P_0\mid R`$ and sum, proving (7) and (8) in general.

For example, if $\theta=1/2$, the line extends down to $(1-2^{-1/3})/2$. Nothing in this proof forces $\theta$ away from zero or forces a violation of (1).
