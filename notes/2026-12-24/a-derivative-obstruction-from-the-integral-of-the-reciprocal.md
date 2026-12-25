# Paired roots, derivatives and the inverse Gram matrix

## The product of the radial gaps

Let $P$ be a monic irreducible reciprocal polynomial in $\mathbb Z[T]$ of degree $d\ge2$ with $`0<H=\ln M(P)\le1`$. Write $`z_i=e^{-g_i+\mathrm i\theta_i}`$ for its $s$ roots inside the circle. The paired roots are $`1/\overline{z_i}`$, so $`\sum_i g_i=H`$. Allow any number of roots on the circle. Put $`D_z=|P'(z)|/\max(1,|z|)^{d-2}`$. Then

~~~math
 \begin{aligned}
 |\mathop{\mathrm{disc}}P|^{1/2}
   &\le d^{d/2} e^{(d-1)H}\prod_{i=1}^s
          \min\big(1,\sqrt{(d^2-1)/3}\,g_i\big),
 \\ \left(\prod_{P(z)=0}D_z\right)^{1/d}
   &\le d e^H\left(\frac{dH}{\sqrt3\,s}\right)^{2s/d}.
 \end{aligned} \tag{1}
~~~

Indeed normalize the Vandermonde row at $z$ by dividing by $`\sqrt d\max(1,|z|)^{d-1}`$. Each row has norm at most one. The paired rows have entries $`e^{\mathrm i j\theta_i}/\sqrt d`$ times $`e^{-jg_i}`$ and $`e^{-(d-1-j)g_i}`$ for $`0\le j<d`$. Their difference has norm at most $`g_i`$ times the root mean square of $d-1-2j$. Subtract whenever this helps and use Hadamard's inequality. The second line follows from $`\prod_zD_z=e^{-(d-2)H}|\mathop{\mathrm{disc}}P|`$ and arithmetic-geometric means.

## An inverse Gram bound

Let $`G_k`$ be the Gram matrix of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$. With normalized circle measure $dt$, we have

~~~math
 \boxed{\displaystyle
 \lim_{k\to\infty}(G_{2k+1}^{-1})_{k,k}
        =\int |P|^{-2}\,dt\ \gg\ H^{-3}.}                          \tag{2}
~~~

Indices start at zero. The limit uses the variational formula for the diagonal of an inverse, after centering the exponents. It is the supremum over Laurent polynomials $f$ of $`|\int f\,dt|^2/\int |fP|^2\,dt`$. Cauchy–Schwarz bounds it by the integral in (2). Approximate $`(|P|^2+\epsilon)^{-1}`$ uniformly by Laurent polynomials to get the reverse inequality on letting $\epsilon\downarrow0$. A circle root makes the integral infinite. We now assume $d=2s$.

More generally, for $F\in\mathbb Z[T]$ of degree $m$ with $P\nmid F$,

~~~math
   \int |F/P|^2\,dt\ \gg\ H^{-3}
                 |\mathop{\mathrm{Res}}(P,F)|^{1/s} e^{-mH/s}.        \tag{3}
~~~

The absolute resultant is at least one. Thus a numerator giving an integral at most $C/H$ would have to satisfy $`m\ge(d/H)(\ln(1/H)-O_C(1))`$. The [quarter-period test](quarter-period-checks-on-a-returning-list.md#the-cost-of-a-nonzero-polynomial-remainder) supplies a qualitative obstruction uniform in the degree.

## Crowded arcs and Poisson averages

Split the circle into $s$ equal arcs. For $s$ points $`y_i`$ on it let $`n_J`$ count those in arc $J$. With absolute constants $c,C>0$,

~~~math
  \sum_{i\ne j}\ln |y_i-y_j|
       \le s\ln s+Cs-c\sum_J n_J^2 .                                \tag{4}
~~~

To see this, normalize the Vandermonde rows to unit norm and expand each row in powers of angular displacement from its arc center. The order $l$ term has norm at most $(2\pi)^l/l!$. Within an arc, equal orders give proportional rows, so only distinct orders contribute to the determinant. In an arc with $N$ points at least $N/2$ orders are at least $\lfloor N/2\rfloor$. By multilinearity and Hadamard, this arc therefore contributes at most the following factor to an upper bound for the normalized determinant, multiplying over arcs,

~~~math
    2^N e^{2\pi N}\left(\sum_{l\ge\lfloor N/2\rfloor}
                             (2\pi)^l/l!\right)^{\lceil N/2\rceil}
                          \le \exp(CN-cN^2).
~~~

The last inequality follows from the factorial tail. Squaring and restoring the normalization gives (4).

Write $`\mu_i`$ for Poisson measure at $`z_i`$ and $`\mu=s^{-1}\sum_i\mu_i`$. Take independent $`y_i`$ with laws $`\mu_i`$. The Poisson formula gives $`\mathbb E\ln|y_i-y_j|=\ln|1-\overline{z_i}z_j|`$ for $i\ne j$, by integrating successively. One may first replace the boundary logarithm by $`\ln|1-r\overline{y_i}y_j|`$ and take $r\uparrow1$ by integrability of the logarithmic singularity. Put $`Q=s\sum_J\mu(J)^2`$. Taking expectations in (4) and using $`\mathbb E n_J^2\ge s^2\mu(J)^2`$ gives

~~~math
  s^{-1}\sum_{i\ne j}\ln|1-\overline{z_i}z_j|
                        \le \ln s+C-cQ .                            \tag{5}
~~~

Relative entropy satisfies

~~~math
  D(\mu\Vert dt)\le \ln Q+C+
                   s^{-1}\sum_i\ln^+\frac1{s g_i}.                  \tag{6}
~~~

Indeed the entropy cost of selecting the arc is at most $\ln Q$ by Jensen. Within each arc use convexity for the conditional mixture of Poisson measures. The logarithmic angular derivative of the Poisson density at $`z_i`$ is bounded by $`C/g_i`$, directly from $`(1-|z_i|^2)/|e^{\mathrm i t}-z_i|^2`$. Thus on a subinterval of length at least $`c\min(g_i,1/s)`$ adjacent to its maximum on the arc the density is within a constant factor of that maximum. Its maximum divided by its arc average is at most $`C\max(1,1/(s g_i))`$. This bounds each conditional divergence by the logarithm of that ratio and proves (6).

On the circle $`|P(T)|=e^H\prod_i|1-\overline{z_i}T|^2`$. Jensen under $\mu$, followed by Poisson integration, gives

~~~math
 \ln\int |P|^{-2}\,dt
  \ge -2H-\frac4s\sum_{i,j}\ln|1-\overline{z_i}z_j|-D(\mu\Vert dt).
~~~

Use (5) off the diagonal, $`1-|z_i|^2\le2g_i`$ on it, and (6). Since $4cQ-\ln Q$ is bounded below, the result is at least

~~~math
   \frac1s\sum_i\left(4\ln\frac1{s g_i}-\ln^+\frac1{s g_i}\right)-O(1)
    \ \ge\ 3\ln\frac1H-O(1).
~~~

The last step uses the mean $`s^{-1}\sum_i s g_i=H`$ with Jensen and $\ln^+ u\le u$. This proves (2).

For (3) the same Jensen estimate acquires the extra term $`2\int\ln|F|\,d\mu`$. Apply the subharmonic mean inequality to $F$ and $T^m F(1/T)$, which have equal modulus on the circle. The inside roots form a conjugation-invariant set, so

~~~math
     2s\int\ln|F|\,d\mu
       \ge\sum_i \ln|F(z_i)z_i^m F(1/z_i)|
       =\ln|\mathop{\mathrm{Res}}(P,F)|-mH .
~~~

If $P$ has a circle root, $P\nmid F$ and irreducibility make the left side of (3) infinite.
