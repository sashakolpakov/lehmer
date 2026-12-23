# The loss after removing the largest singular directions

The loss from imposing a trinomial relation can be detected in a block of rows of an inverse matrix. We can delete a growing number of directions from this block, even those with the largest singular values. The test uses the **signed** sum of the remaining logarithms.

## The matrix and the compression bound

At length $n$, take a minimal polynomial $P$ of a nontorsion algebraic unit minimizing the number of distinct binary remainders. Write $S=ns$ for the logarithm of this minimum. Use large $n$ and sufficiently small $s$. In the lattice of integral multiples of $P$ of degree below $n$, take the greatest-rank sublattice minimizing

~~~math
       \ln\det M+(n-\mathrm{rank}\,M)\ln\sqrt2 .
~~~

Let $G$ be the primitive gcd of its rows with positive leading coefficient. Put $D=\deg G$, $H=\ln M(G)$ for its log Mahler measure and $X=S-nH$. Write $f(v)$ for the log covolume of the first $v$ shifts of $G$ and $E(v)=f(v)-vH$.

Choose a trinomial $B=1+T^m+T^N$ maximizing $`|\mathrm{Res}(G,B)|`$ over

~~~math
     n-4096D\le N\le n,\qquad n/4\le m\le n/3,\qquad
                 N\equiv m\equiv 1\pmod3 .
~~~

In the power basis of the quotient by $B$, let $U$ be multiplication by $T$, $A=G(U)$ and $Y$ the last $D$ rows of $A^{-1}$. For any real matrix $R$ with $D-r$ orthonormal rows in dimension $D$, define

~~~math
   T_R=\tfrac12\ln\det(RYY^{\mathsf T}R^{\mathsf T}),\qquad
   T_I=\tfrac12\ln\det(YY^{\mathsf T}).
~~~

The empty determinant is one. With singular values in decreasing order, the minimum of $`T_R`$ at fixed $r$ is $`\sum_{j=r+1}^D\ln\sigma_j(Y)`$ by interlacing.

**Theorem.** Uniformly over the choices,

~~~math
\begin{gathered}
       T_I=E(n)+O(D)\asymp X ,
      \\ \boxed{\displaystyle
       |T_R-E(n)|\ll D+
          r\sqrt X\left(\sqrt{\ln(en/r)}+
                         \ln(1+\sqrt X/r)\right).}
\end{gathered}                                                        \tag{1}
~~~

The term with $r$ vanishes at zero. In particular, for absolute positive constants,

~~~math
       c_1 X-C r^2\ln n\le T_R\le C(X+r^2\ln n).                    \tag{2}
~~~

Thus even the minimum compressed sum is comparable to $X$ when $r\le c\sqrt{X/\ln n}$ with sufficiently small $c$. At $`n_i=2^i`$, the [signed series below](#the-signed-series) allows a predetermined budget of

~~~math
             \left\lfloor c\frac{\sqrt{n_i}(\ln i)^{3/2}}{i^{5/2}}
                         \right\rfloor
~~~

directions at each width, capped at $D$. A second budget gives an absolutely summable error.

## The uncompressed determinant

The [ordinary minimum estimates (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) give $P\mid G$, $G$ monic with unit constant term, $`0<H<s`$ and

~~~math
        1\le D\ll s^\rho X,\qquad E(n)\asymp X                     \tag{3}
~~~

for some $`\rho>0`$, where the second estimate uses two volume bounds. The [full shift estimate](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) gives $E(n)\ll X$ by the [binary bound](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence). Conversely the [zonotope estimate](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) applied modulo $G$ gives $S\le nH+O(E(n)+D)$, which suffices since $D\ll s^\rho X$.

The [trinomial averaging argument](a-trinomial-at-comparable-length.md#averaging-two-exponents-close-to-the-desired-width) and its [resultant bound](a-trinomial-at-comparable-length.md#short-returns-and-shared-roots) give

~~~math
       \ln|\det A|=NH+O(D),\qquad
       \sum_{G(\alpha)=0}\ln^+\frac{\max(1,|\alpha|)^N}{|B(\alpha)|}
          \ll D .                                                   \tag{4}
~~~

Indeed $`|\det A|=|\mathrm{Res}(G,B)|`$, the maximum is at least $\exp(nH-O(D))$, and each normalized factor $`|B(\alpha)|/\max(1,|\alpha|)^N`$ is at most three. Roots are counted with multiplicities. For this same pair the log count of length-$`n`$ binary words modulo $(G,B)$ is $nH+O(D+s^{1/20}X)$ by [the finite quotient estimate (4)](a-trinomial-at-comparable-length.md#the-logarithmic-cost-of-the-finite-quotient). Its loss from $S$ is therefore comparable to $X$.

The first $N-D$ columns of $A$ are ordinary coefficient shifts of $G$. Apply the complementary principal minor identity to $A^{\mathsf T}A$ and its inverse. This gives

~~~math
       T_I=f(N-D)-\ln|\det A|=E(n)+O(D).
~~~

Here $f$ is increasing and concave from zero by orthogonalization of successive shifts and Jensen's inequality. Thus $f(n)-f(N-D)\ll D f(n)/n\ll sD$ by (3).

## Sampling at the roots of the trinomial

Write $`\beta_j`$ for the roots of $B$, with arguments $`\theta_j`$ in turns. They satisfy

~~~math
  |\ln|\beta_j||\ll 1/n,\qquad |B'(\beta_j)|\gg n,\qquad
               |\beta_j-\beta_k|\gg 1/n\quad(j\ne k).
~~~

Inside the unit disk use $`2|\beta|^m\ge1`$ and $\beta B'(\beta)=-N-(N-m)\beta^m$. Outside use $`|\beta|^{N-m}\le2`$ and $\beta B'(\beta)=-m+(N-m)\beta^N$. Here $N-2m\ge n/12$. The last assertion follows by Taylor expansion since $B''=O(n^2)$ on the disk of radius $1+C/n$ for any fixed $C$. In particular any angular interval of length $1/n$ contains $O(1)$ sample points.

The evaluation matrix $`V=(\beta_j^a)_{j,\,0\le a<N}`$ satisfies

~~~math
                     \|V\|\ll\sqrt n,\qquad \|V^{-1}\|\ll n^{-1/2}.
~~~

Indeed apply the disk mean-value inequality for the squared modulus of a polynomial to disjoint disks of radius $c/n$ at the roots. The integral over the surrounding annulus is at most $C/n$ times the squared coefficient norm by Parseval. For the inverse use the coefficient columns of $`B(z)/((z-\beta_j)B'(\beta_j))`$. Before division by the derivative these come from the two differences $`(z^a-\beta_j^a)/(z-\beta_j)`$ for $a=N,m$. Each coefficient matrix is a row restriction and reversal of $V^{\mathsf T}$ padded with zeros, proving the estimate.

By $`VAV^{-1}=\mathrm{diag}(G(\beta_j))`$, each singular value of $A$ or $A^{-1}$ is bounded by an absolute constant times the corresponding ordered singular value of the diagonal matrix or its inverse. Interlacing on the last $D$ coordinates of $(A^{\mathsf T}A)^{-1}$ bounds the sum of the largest $r$ positive log parts of $Y$ by that of $A^{-1}$, and the largest $r$ negative log parts in magnitude by the largest $r$ positive parts of $A$. Interlacing once more for $R$ gives

~~~math
   |T_R-T_I|\ll r+\max_{|J|=r}\sum_{j\in J}\big|\ln|G(\beta_j)|\big|. \tag{5}
~~~

## Moving the samples to one circle

Use $`K(x)=-\ln|1-e^{2\pi i x}|`$ on the circle in turns, and the Poisson kernel $`\Pi_t`$ with Fourier coefficients $`e^{-|l|/t}`$. For each root $\alpha$ of $G$, set $`a_\alpha=\alpha/\max(1,|\alpha|)^2`$. Let $\mu$ be the sum of the Poisson probability measures of the $`a_\alpha`$, using point masses on the boundary. We claim

~~~math
     \sum_j\left|\ln|G(\beta_j)|-H+
                    (K*\Pi_n*\mu)(\theta_j)\right|\ll D .           \tag{6}
~~~

Fix a root $\alpha$, and abbreviate $`w=a_\alpha e^{-2\pi i\theta_j}`$ and $b=e^{-1/n}$. The smoothed log distance is $`\ln|1-bw|`$. The actual distance $`|\beta_j-\alpha|/\max(1,|\alpha|)`$ equals $`|1-\tau w|`$ with $`\tau=|\beta_j|`$ for an exterior root. For an interior or boundary root take $`\tau=|\beta_j|^{-1}`$ and multiply the distance by $`|\beta_j|`$, costing $O(1/n)$ in the logarithm.

If $`v=|1-w|\ge C_0/n`$ for a sufficiently large fixed $`C_0`$, both distances are comparable to $v$. Subtract their squares using $`|1-\tau w|^2=(1-\tau |w|)^2+2\tau(|w|-\Re w)`$. The log difference is bounded by

~~~math
          O\left(\frac1n+\frac{1-|w|+1/n}{nv^2}\right).
~~~

This sums to $O(1)$ for the fixed root. For $`|w|\le1/2`$ this is immediate. Otherwise write $`u=1-|w|+1/n`$ and let $d$ be the angular distance to $`a_\alpha`$. In this range $v^2\gg u^2+d^2$. The sample bound per interval gives a sum dominated by $`1+\sum_{k\ge0}nu/((nu)^2+k^2)=O(1)`$.

When $`v<C_0/n`$ there are $O(1)$ samples, the smoothed distance is comparable to $1/n$ and the actual one is $O(1/n)$. Also $`|\alpha|=1+O(1/n)`$, so the derivative bound on the segment from $`\beta_j`$ to $\alpha$ gives

~~~math
       \frac{|\beta_j-\alpha|}{\max(1,|\alpha|)}
           \gg\frac{|B(\alpha)|}{n\max(1,|\alpha|)^N}.
~~~

The resulting extra log cost sums to $O(D)$ by (4), proving (6).

## An exponential moment for the positive potential

Apply the [circle potential estimate](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-threshold-for-each-root) at shift width $n$ and total width $n+D$. There are a density $0\le\nu\le n+D$ of mass $D$ and a nonnegative integrable $h$ with

~~~math
    K*(\mu-\nu)=h-\Delta,\qquad
    \Delta=\int h,\qquad
    n\Delta+\sum_{l\ge1}|\widehat\nu(l)|^2/l\ll X .                  \tag{7}
~~~

The estimate allows boundary atoms. Put $a=\sqrt X$ and $L=a/n$. We prove, for an absolute $`c>0`$,

~~~math
                    \int(e^{ch/a}-1)\ll a/n .                       \tag{8}
~~~

Let $`\Pi=\Pi_{1/L}`$. Since $`\widehat K(l)=1/(2|l|)`$ off zero, (7) gives

~~~math
     \|\Pi*\mu\|_\infty
           \le n+D+O\left(\Delta\sum_{l\ge1}l e^{-Ll}\right)\ll n.
~~~

Hence $\mu$ has mass $O(a)$ on any interval of length $L$, by the lower bound for $\Pi$ there when centered at the midpoint. The kernel

~~~math
      W(x)=K(x)-(\Pi*K)(x)+L/2
        =\tfrac12\ln\left(1+\frac{\sinh^2(L/2)}{\sin^2(\pi x)}\right)
~~~

is nonnegative with integral $L/2$. Thus $`\|W*\nu\|_\infty\ll a`$ and $`\|\Pi*h\|_\infty\ll\Delta/L\ll a`$. Subtract the smoothed identity in (7) from the original one to obtain

~~~math
                       h=W*\mu+O(a) \quad\text{almost everywhere}.   \tag{9}
~~~

Take maximal dyadic intervals $I$ on which the average of $h$ exceeds $`C_1a`$, with $`C_1`$ a large absolute constant. Their total length is at most $`\Delta/(C_1a)\le L`$, and on each the average is at most $`2C_1a`$ by maximality. Outside their union $`h\le C_1a`$ almost everywhere, giving a contribution $O(\Delta/a)$ to (8).

On one such $I$ of length $b$, let $I'$ be the concentric interval of length $5b$. For $y$ outside $I'$ the values $W(x-y)$ for $x\in I$ are comparable because the circle distances are comparable. Thus this part of $`W*\mu`$ is $O(a)$ by its average and (9). For $y\in I'$ and $x,t\in I$, the formula for $W$ gives

~~~math
      W(x-y)\le W(t-y)+C+\ln^+(b/\|x-y\|),
~~~

where the double bars mean distance modulo one. Average in $t$ and use $\mu(I')\ll a$ and (9) to get

~~~math
          h(x)\le C_2a+\int_{I'}\ln^+(b/\|x-y\|)\,d\mu(y).
~~~

For $c$ small enough, $c\mu(I')/a\le1/2$. Jensen applied to the normalized restriction of $\mu$ gives $`\int_I e^{ch/a}\ll b`$ since $`\int_I\max(1,b/\|x-y\|)^{1/2}\,dx\ll b`$ uniformly in $y$. The zero-mass case is immediate. Summing the lengths proves (8).

## Logarithms on any set of samples

The angular sample bound gives $`\sum_j\Pi_n(\theta_j-x)\ll n`$ uniformly in $x$, by summing the Poisson kernel in strips of width $1/n$. Jensen and (8) now give

~~~math
    \sum_j\left(\exp\left(\frac c a(\Pi_n*h)(\theta_j)\right)-1\right)
        \ll a,
    \qquad
    \sum_{j\in J}(\Pi_n*h)(\theta_j)\ll ar\ln(1+a/r)                 \tag{10}
~~~

for any $r$ samples $J$ with $r\ge1$. For the density in (7) we have

~~~math
       \sum_{j\in J}|(K*\Pi_n*\nu)(\theta_j)|
                  \ll r\sqrt{X\ln(en/r)} .                          \tag{11}
~~~

Indeed take signs $`\epsilon_j`$ realizing the absolute values. Fourier expansion and Cauchy–Schwarz bound the square of the sum by a constant times

~~~math
       X\sum_{l\ge1}\frac{e^{-2l/n}}l
                     \left|\sum_{j\in J}\epsilon_j e^{2\pi il\theta_j}\right|^2.
~~~

On expansion the real kernel is $`-\ln|1-e^{-2/n+2\pi i x}|`$, bounded in modulus by $`\ln(C/(1/n+\|x\|))`$. For fixed $j$ the $`k`$th closest sample in $J$, counting $j$ itself, has $`1/n+\|\theta_j-\theta_{j'}\|\gg k/n`$. Hence the absolute row sum is $`O(\sum_{k=1}^r\ln(Cn/k))=O(r\ln(en/r))`$. This proves (11).

Combine (5)–(7) and (10)–(11), using $H+\Delta\ll1$ and $X\gg1$, to get (1). For any fixed $`\epsilon>0`$ the terms involving $r$ are bounded by $`\epsilon X+O_\epsilon(r^2\ln n)`$, using $\ln(1+t)\ll\sqrt t$ and Young's inequality. This gives (2) by (3) at sufficiently small $s$.

## The signed series

Take $`n_i=2^i`$ with subscripts for the other data. Omit finitely many initial indices and put $`X_i,E_i(n_i),T_{R_i}`$ equal to zero outside the small-rate range. Then $`s_i/2\le s_{i+1}\le s_i`$ by monotonicity of the counts and concatenation. On the small-rate range the [two-block estimate](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) and [previous-width comparison](a-summable-error-for-signed-cycles.md#the-series) give

~~~math
     s_{i-1}-s_i\ll X_i/n_i\ll s_i-s_{i+1}.                         \tag{12}
~~~

For any deletion budgets satisfying

~~~math
        \sum_{i\ge J}\frac{i r_i^2}{n_i}\le c_0 s_J                  \tag{13}
~~~

for all sufficiently large $J$ and a sufficiently small absolute $`c_0>0`$, uniform exponential growth is equivalent to boundedness as $z\uparrow1$ of

~~~math
                         \sum_i\frac{T_{R_i}}{S_i}z^i .              \tag{14}
~~~

This holds for **every** choice of compressions within the budget. The predetermined budget in the theorem satisfies (13) since $`\sum_{i\ge J}(\ln i)^3/i^4\ll(\ln J/J)^3\ll s_J`$ by the [minimum rate bound (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units).

Indeed if the rates have a positive limit then (2), (12) and (13) imply absolute summability. Otherwise $`s_i\downarrow0`$ and the small-rate range persists. By (12),

~~~math
              \sum_{i\le I}X_i/S_i\gg\ln(1/s_I)-O(1).
~~~

By summation by parts against $`1/s_i`$, using the tails in (13),

~~~math
     \sum_{i\le I}\frac{i r_i^2}{S_i}
        \le O(1)+c_0\sum_{i\le I}s_i(1/s_i-1/s_{i-1})
        \le O(1)+c_0\ln(1/s_I).
~~~

Thus the signed partial sums of (14) at $z=1$ tend to positive infinity by (2) with $`c_0`$ small enough. The coefficients are bounded by (2) and (13), so the Abel sums tend to positive infinity by averaging the partial sums with weights $(1-z)z^I$.

## An absolutely summable compression error

For the alternative budget

~~~math
          r_i\le\frac{\sqrt{S_i}}{i\ln i\,(\ln\ln i)^2}
~~~

we have the stronger conclusion

~~~math
               \sum_i\frac{|T_{R_i}-E_i(n_i)|}{S_i}<\infty .        \tag{15}
~~~

This budget allows at least $`\lfloor\sqrt{n_i}/i^{5/2}\rfloor`$ directions eventually, subject to the dimension cap, by the same lower bound for $`s_i`$. Put $`x_i=X_i/S_i`$. By (12), $`\sum_{i\le I}x_i\ll 1+\ln(1/s_{I+1})\ll\ln I`$. The $`D_i`$ term of (1) is summable after normalization by (3) and $`\sum_i s_i^\rho x_i<\infty`$, integrating $t^{\rho-1}$ on the intervals of decrease with $\rho$ decreased to at most one.

For the first term involving $`r_i`$, the normalized bound from (1) is

~~~math
                O\left(\frac{\sqrt{x_i}}{\sqrt i\ln i\,(\ln\ln i)^2}\right).
~~~

Put $`y_j=\sum_{2^j\le i<2^{j+1}}x_i`$. By Cauchy–Schwarz the sum over this block is $`O(\sqrt{y_j}/(j(\ln j)^2))`$. Since $`\sum_{j\le J}y_j\ll J`$, also $`\sum_{j\le J}\sqrt{y_j}\ll J`$. Summation by parts proves convergence. For the last term of (1), use $\ln(1+t)\ll\sqrt t$ to bound the normalized contribution by $`O(x_i^{3/4}/\sqrt i)`$. Its sum on the same block is $`O(2^{-j/4} y_j^{3/4})`$ by Hölder, also summable. This proves (15).

The estimates localize any divergence to the surviving singular directions. They leave the boundedness of (14) open.
