# An all-prime upper bound for the Fricke threshold from ordinary subset counts

Let $`Y_n(z)`$ count the distinct sums of subsets of $`1,z,\ldots,z^{n-1}`$. Let $`b_n`$ be its minimum over nontorsion algebraic units, and put $`u_n=(\ln b_n)/n`$. Equivalently, minimize in prime fields over $`p>n^{n-1}`$ and $`\mathrm{ord}_p(z)>2n^2`$. This prime can differ from the prime denominator below. [Exact finite cyclic minimum](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md)

For a monic minimal polynomial $`P`$ of a nontorsion unit, write $`P^{[m]}`$ for the monic polynomial with its roots raised to the power $`m`$, retaining multiplicities. Put $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, using the sum of absolute coefficients. For $`0\le t\le\ln2`$, retain the odd positive $`m`$ with $`G_m\ge e^{tm}`$. Define

~~~math
 w=\frac{2\pi}{\sqrt2},\qquad
 V_t(q)=q^{-1}\prod_{m\ {\rm retained}}(1-q^m)^{24},\qquad
 A_r(t)=\frac1{r-1}\sum_{a=1}^{r-1}\ln|V_t(e^{(2\pi i a-w)/r})|
~~~

at each odd prime $`r`$. The exact modular value is $`A_r(0)=6\ln2`$. For fixed $`0<\eta<6\ln2`$ let $`t_{r,\eta}=\sup\{t\in[0,\ln2]:A_r(t)\ge\eta\}`$. The usual half-value threshold takes $`\eta=3\ln2`$. [Fricke identity and same-width threshold](the-fricke-threshold-from-ordinary-subset-counts-at-the-same-width.md)

**Theorem.** For each such $`\eta`$ there are $`c_\eta,C_\eta>0`$ such that at every sufficiently large odd prime,

~~~math
                  t_{r,\eta}\le u_r+C_\eta e^{-c_\eta/u_r}.             \tag{1}
~~~

In particular the positive part of $`t_{r,3\ln2}-u_r`$ is exponentially small whenever the ordinary rates tend to zero, including on exceptional dyadic scales of the earlier two-sided comparison. The uniform positive lower bound needed for a gap remains open.

## A cutoff in the product

There is a fixed $`0<\epsilon<1`$, depending only on $`\eta`$, such that if every retained part is below $`\epsilon r`$, then $`A_r(t)<\eta`$ at every sufficiently large $`r`$. Indeed each such part is prime to $`r`$. Multiplying its $`r-1`$ twists gives the positive log contribution, before the factor 24,

~~~math
 \ln\frac{1-e^{-wm}}{1-e^{-wm/r}}
 \le -\ln(1-e^{-wm/r})\le\ln(1+r/(wm)).
~~~

The last bound uses $`e^y\ge1+y`$. The pole contributes $`w/r`$ to the average. The decreasing integrand bounds the right-endpoint sum even when every positive index below $`\epsilon r`$ is counted. Therefore

~~~math
 A_r(t)\le\frac wr+\frac{24r}{r-1}\int_0^\epsilon
                         \ln\!\left(1+\frac1{wy}\right)\,dy .
~~~

The integral tends to zero with $`\epsilon`$. Choosing it small enough proves the cutoff. Thus $`A_r(t)\ge\eta`$ implies that some odd $`m\ge\epsilon r`$ satisfies $`tm\le\ln G_m`$. This implication holds separately for every threshold.

## The ordinary count at one width

Fix a minimizing unit $`\alpha`$ for $`b_r`$, write $`d=\deg\alpha`$, $`H=\ln M(\alpha)>0`$, and abbreviate $`u=u_r`$. At small $`u`$ we have $`d\ln2\le ru`$ by independence of the first $`\min(r,d)`$ powers. The finite-word atom bound gives $`u\ge(1-e^{-2H})/2`$, hence $`H\le-\frac12\ln(1-2u)\le 2u`$ for $`0<u\le1/4`$. [Finite-word atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For every integer $`U\ge1`$ with $`Ud\le r`$ and $`UH\le t_0`$, the ordinary power-row bound gives

~~~math
 u\ge H-C H e^{-c/(UH)}+
      \frac d r\left(\ln((U+1)/2)-t_0\right),                         \tag{2}
~~~

where $`C,c,t_0>0`$ are absolute. To recall the degree and rounding terms, take a stride $`g=Ue`$ with $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]`$, and put $`s=\lfloor r/g\rfloor`$. Such a stride is obtained by iterating $`g\mapsto U[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]`$ starting at $`U`$. The successive strides divide one another and are bounded by $`Ud`$. The powered unit has log measure $`UH`$, and $`s\ge d/e`$. The packet count gives $`Y_r(\alpha)\ge Y_s(\alpha^g)^e((U+1)/2)^d`$. The native pressure estimate bounds $`\ln Y_s(\alpha^g)`$ below by $`sUH(1-Ce^{-c/(UH)})`$. Rounding $`es`$ down costs at most $`eUH\le dt_0`$ in the unnormalized log count. [Packet inequality (3) and power-row estimate (4)](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#paying-for-the-pressure-error)

Set $`B=2\ln2/\epsilon`$ and choose a fixed integer $`U`$ so that $`\ln((U+1)/2)-t_0\ge B+1`$. Both hypotheses in (2) now hold whenever $`u`$ is sufficiently small in terms of $`\eta`$, by the bounds on $`d/r`$ and $`H`$. At any threshold with $`A_r(t)\ge\eta`$, test the polynomial of this same $`\alpha`$ at the retained $`m\ge\epsilon r`$. Multiplying the coefficient norms of the linear factors gives $`G_m\le 4^d e^{mH}`$. Consequently

~~~math
            t\le H+\frac{2d\ln2}{m}\le H+B\,\frac d r
                 \le u+C H e^{-c/(UH)}-\frac d r .                    \tag{3}
~~~

Taking the supremum and using $`H\le 2u`$ proves (1) for small $`u`$. For larger $`u`$ increase $`C_\eta`$, since $`t_{r,\eta}\le\ln2`$. This argument permits nonmonotone $`A_r(t)`$.

## When the upper threshold can exceed the ordinary rate

If $`t_{r,\eta}>u_r`$ with $`u_r`$ sufficiently small, then every optimizer for $`b_r`$ satisfies

~~~math
 \frac{r}{d}\gg_\eta \frac1H e^{c'_\eta/H},\qquad
 22s_+\ln2\ge\ln(1/u_r)-O_\eta(1),                                   \tag{4}
~~~

where $`s_+`$ counts its expanding conjugates, with both members of a nonreal pair counted. The first inequality follows immediately from (3). For the second, choose $`t>u_r`$ with $`A_r(t)\ge\eta`$. The same retained index gives $`r u_r<rH+Bd`$. The native expanding-dimension bound with ceiling $`\ln Y_r(\alpha)\le rH+Bd`$ yields $`22s_+\ln2\ge\ln(1/H)-O_B(1)`$ when $`r/d`$ is sufficiently large in terms of $`B`$. This holds by $`d/r\le u_r/\ln2`$, and $`H\le2u_r`$ finishes (4). [Expanding-dimension threshold under the ordinary count ceiling](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#a-quantitative-threshold-for-a-growing-number-of-expanding-conjugates)

In particular, if one optimizer has at most a fixed number of expanding conjugates, then $`t_{r,\eta}\le u_r`$ exactly at all sufficiently small $`u_r`$, with the onset depending on that number and $`\eta`$. This includes an ordinary minimum attained by a Salem number.
