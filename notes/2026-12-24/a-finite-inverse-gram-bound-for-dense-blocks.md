# A finite inverse Gram bound for dense blocks

## A polynomial test of bounded width

Let $P$ be monic, irreducible and reciprocal in $\mathbb Z[T]$, of degree $d\ge2$, with $`0<H=\ln M(P)\le1`$. Let $\eta$ be the fraction of roots on the unit circle. Use normalized angular measure $dm=dt/(2\pi)$ and write $`\|\cdot\|_2`$ for the coefficient norm, equivalently the circle norm. Put

~~~math
 B_N=(H+d/N)^{-3(1-\eta)}(N/d)^\eta .
~~~

**Theorem.** There are absolute constants $`C_0,c>0`$ with the following property. For every integer $`N\ge C_0d`$ there is a single complex polynomial $Q$ of degree at most $N-d$ with $`\|PQ\|_\infty\le1`$ on the circle such that

~~~math
 \boxed{\displaystyle
     \|AQ\|_2^2\ \ge\ c B_N e^{-2aH/d}
                      |\mathop{\mathrm{Res}}(P,A)|^{2/d}}             \tag{1}
~~~

for every integer polynomial $A$ with $P\nmid A$ and $`a=\deg A\le N/C_0`$.

At $N\asymp d/H$ this gives $`B_N\asymp H^{-3+2\eta}`$. At $N\asymp d/H^3$ it gives $`B_N\asymp H^{-3}`$ for **every** signature. The [infinite integral](a-derivative-obstruction-from-the-integral-of-the-reciprocal.md#an-inverse-gram-bound) is infinite as soon as one root lies on the circle. Here all tests use finite vectors.

## What one isolated block costs

Suppose $`F=P*b`$ on an integer interval $I$, with $b$ given on $I+[-d,0]$. The convention is $`(P*b)_k=\sum_{i=0}^d P_i b_{k-i}`$. Select disjoint intervals $`[l_j,r_j]`$ with integer coefficients of $F$ on them and nonzero endpoints. Require $N-1$ consecutive zero entries of $F$ immediately to both sides of each interval, all in $I$. Set

~~~math
 A_j(T)=\sum_{i=l_j}^{r_j} F_i T^{i-l_j},\qquad a_j=r_j-l_j .
~~~

Keep the intervals with $`P\nmid A_j`$ and $`a_j\le N/C_0`$. Then

~~~math
 \sum_i |b_i|^2\ \ge\ c B_N \sum_j
       e^{-2a_j H/d}|\mathop{\mathrm{Res}}(P,A_j)|^{2/d}.           \tag{2}
~~~

Indeed extend $b$ by zero. Convolution with $PQ$ is a contraction. On the disjoint rows $`[l_j,r_j+N-d]`$ its output consists of all coefficients of $`A_j Q`$ translated by $`l_j`$. Only rows of $F$ between $`l_j-N+d`$ and $`r_j+N-d`$ are used. This proves (2), with no restriction on the rest of $F$.

For finite $I$ the least squared norm on the left equals $`F^*G^{-1}F`$, where $G$ is the Gram matrix of the $`|I|`$ consecutive coefficient shifts of $P$. Indeed the convolution rows are independent, with Gram matrix $G$, and the least norm solution belongs to the row space. In particular the central diagonal entry of $G^{-1}$ for $`|I|=2N-1`$ is at least $`cB_N`$ by testing a single one.

For $`N=\lceil C_0 d/H^3\rceil`$ and $`\sum |b_i|^2\le K/H`$, each isolated block not divisible by $P$ must have

~~~math
             a_j\ \ge\ \frac dH\left(\ln\frac1H-O_K(1)\right).       \tag{3}
~~~

This follows from the integer resultant, and is automatic above the degree cutoff. If $H\to0$ then $N=o(d^2)$ by the [degree estimate](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Thus the test fits inside the [finite remainder problem](quarter-period-checks-on-a-returning-list.md#the-cost-of-a-nonzero-polynomial-remainder) at half-width $d^2$.

## Choosing radii with a bounded Poisson sum

Use one node $`z_i`$ of weight $`w_i=2`$ for each inside root and its outside partner $`1/\overline{z_i}`$, and one node of weight one for each circle root. Write $`g_i=-\ln|z_i|`$. Then

~~~math
 \sum_i w_i=d,\quad \sum_i w_i g_i=2H,\quad
 \ln|P(e^{it})|=H+\sum_i w_i\ln|1-\overline{z_i}e^{it}|.
~~~

Take a large absolute $L$, put $h=L/N$, and choose $`C_0`$ sufficiently large in terms of $L$. For $`g_i+h\le r_i\le2`$ put

~~~math
 u_i=e^{g_i-r_i}z_i,\quad m_k=\sum_i w_i u_i^k,\quad
 \mathcal E=\sum_{k\ge1}|m_k|^2/k,\quad
 \mathcal P(v)=\frac{1-|v|^2}{|1-v|^2},\quad
 \rho_i=\sum_j w_j\mathcal P(u_i\overline{u_j}).
~~~

Minimize $`\mathcal E+(N/16-d)\sum_i w_i r_i`$ on this box. Its derivative in $`r_i`$ is $`w_i(N/16-\rho_i)`$ by the absolutely convergent Fourier expansion of $\mathcal P$. At $`r_i=2`$ we have $`\rho_i\le d(1+e^{-2})/(1-e^{-2})`$, so no minimum occurs there. Hence $`\rho_i\le N/16`$ with equality on $`J=\{i:r_i>g_i+h\}`$.

Let $`p(t)=\sum_j w_j\mathcal P(e^{-it}u_j)`$. Then $p(t)\le N/4$. In fact choose $i$ minimizing $`|e^{it}-u_i|`$. We have $`|1-u_i\overline{u_j}|\le2|e^{it}-u_j|`$ and $`1-|u_i\overline{u_j}|^2\ge1-|u_j|^2`$. Thus $`p(t)\le4\rho_i`$.

## The cost of moving the nodes

Set $q=e^{-2/d}$, $`v_{ij}=u_i\overline{u_j}`$ and put

~~~math
 \begin{aligned}
 E_0&=\sum_{k\ge1} q^k |m_k|^2/k,\qquad
 b(v)=\ln\frac{|1-qv|}{|1-v|}+1/d,
 \\ R&=\sum_{i\ne j}w_iw_j b(v_{ij}),\qquad Z=(E_0+R)/d,\qquad
 \ell_i=\ln^+\frac1{d r_i}.
 \end{aligned}
~~~

Here $\ln^+ x=\max(0,\ln x)$. For $`0<q\le1`$ and $`|v|\le1`$ use

~~~math
     |1-qv|^2=q|1-v|^2+(1-q)(1-q|v|^2).                            \tag{4}
~~~

In particular $b(v)\ge0$ and $b(v)\gg1$ if $`|1-v|\le1/d`$ for our choice of $q$. Expanding the logarithm gives

~~~math
            \mathcal E\ge d Z+\sum_i w_i^2\ell_i-O(d).              \tag{5}
~~~

Indeed $`\mathcal E-E_0`$ sums the logarithmic ratios defining $b$ with weights $`w_iw_j`$. The off-diagonal corrections total at most $d$. On the diagonal the ratio $`(1-qe^{-2r_i})/(1-e^{-2r_i})`$ is at least $`\max(1,c/(d r_i))`$.

The key control is

~~~math
               U=\sum_i w_i(r_i-g_i)\ll (d/N)(1+Z).                \tag{6}
~~~

Write $`A_*=\sum_{i\in J}w_i r_i`$ and $`S=\sum_{i\in J}w_i r_i\rho_i=(N/16)A_*`$. Define $`S_0`$ by replacing $`\mathcal P(v_{ij})`$ in $S$ by $`\mathcal P(qv_{ij})`$. For $`|1-v|>1/d`$ we have $\mathcal P(v)\le9\mathcal P(qv)$. For closer pairs $`r_i\mathcal P(v_{ij})\ll1`$ because $`|v_{ij}|\le e^{-r_i}`$. Charge the latter off-diagonal terms to $R$. This gives

~~~math
                S\ll S_0+R+\sum_{i\in J}w_i .
~~~

For $`n_k=\sum_{i\in J} w_i r_i u_i^k`$, Fourier expansion and Cauchy–Schwarz give

~~~math
 S_0\le d A_*+2\sqrt{E_0}\left(\sum_{k\ge1} k|n_k|^2\right)^{1/2},
 \qquad \sum_{k\ge1} k|n_k|^2\ll S .
~~~

For the last inequality expand the square and sum $`k v_{ij}^k`$ to get $`v_{ij}/(1-v_{ij})^2`$. Use $`r_j\ll1-|v_{ij}|^2`$ since $`r_j\le2`$, and extend the nonnegative upper bound to all $j$. Now $`d A_*=16d S/N`$ and $`\sum_{i\in J}w_i\le16 S/L`$. Choose $L$ and then $`C_0`$ large enough to absorb both terms. Consequently $`S\ll E_0+R`$ and $U\le dh+16S/N$, as claimed.

## Entropy at the two types of roots

Use the probability measure $`d\mu=(p/d)\,dm`$ and let $`D=\int\ln(p/d)\,d\mu`$. We have

~~~math
           D\le \sum_i(w_i/d)\ell_i+\ln(1+Z)+O(1).                 \tag{7}
~~~

Partition the circle into $d$ equal arcs $`I_j`$. The entropy relative to uniform of this arc choice is at most $`\ln(d\sum_j\mu(I_j)^2)`$ by Jensen. Smooth $\mu$ with the Poisson kernel of radius $q$. The resulting density on $`I_j`$ is at least $`cd\mu(I_j)`$ there. Its squared norm is

~~~math
        1+\frac2{d^2}\sum_{k\ge1}q^{2k}|m_k|^2\le1+C E_0/d,
~~~

since $kq^k\ll d$. This bounds the cost of choosing the arc. On each arc the conditional distribution is a mixture of the conditioned Poisson kernels. The logarithmic derivative of component $i$ has modulus $`O(1/r_i)`$, so its density stays within a constant factor of its arc maximum on a segment of length $`\gg\min(1/d,r_i)`$. The ratio of the maximum to its arc mean is therefore $`O(\max(1,1/(dr_i)))`$. Taking logarithms bounds its conditional divergence. Average by convexity and sum over arcs to get (7).

By (5) and (7),

~~~math
 \frac{2\mathcal E}d-D\ge
     2Z-\ln(1+Z)-O(1)+\sum_i\frac{w_i}d(2w_i-1)\ell_i .
~~~

The total weighted radius for the inside nodes is at most $2H+U$ and for the circle nodes at most $U$. Jensen applied separately to the two groups and (6) now give

~~~math
 \frac{2\mathcal E}d-D\ge
     \ln B_N+2Z-4\ln(1+Z)-O(1).                                    \tag{8}
~~~

Indeed a group of weight fraction $x$ and total weighted radius $Y$ contributes at least $x\ln(x/Y)$ to $`\sum(w_i/d)\ell_i`$. The factors $`2w_i-1`$ are three and one respectively. The terms $x\ln x$ are bounded, with empty groups omitted.

## Converting the potential into a polynomial

Write $`\mathcal L(t)=\sum_i w_i\ln|1-\overline{u_i}e^{it}|`$. Poisson integration gives $`\int\mathcal L\,d\mu=-\mathcal E/d`$. The positive measure $`d\nu=(N-p)\,dm`$ has integer mass $N-d$ and density between $3N/4$ and $N$. It satisfies

~~~math
      \int\ln|e^{it}-e^{is}|\,d\nu(s)=-\mathcal L(t)
~~~

because the uniform mean vanishes and integrating against each Poisson kernel evaluates its harmonic extension. These identities also follow by first taking the logarithmic kernel at radius less than one and passing to the integrable boundary limit.

Split the circle into $N-d$ arcs of $\nu$-mass one, and take the angular barycenter $`\theta_j`$ on a continuous lift of each arc. Define

~~~math
 V(T)=\prod_j(1-e^{-\mathrm i\theta_j}T),\qquad
 e(t)=\ln|V(e^{it})|+\mathcal L(t).
~~~

We claim $e(t)\le C$ everywhere and $`\int |e|\,d\mu\le C`$, with the value $-\infty$ permitted at zeros. Each arc has length comparable to $1/N$. On arcs at angular distance $\delta\ge1/N$ from $t$ the error is $O(1/(N\delta)^2)$ by Taylor expansion with the linear term canceled by the barycenter. The sum of these bounds is $O(1)$. There are $O(1)$ closer arcs. Their individual integrals equal $-\ln N+O(1)$ by scaling and the density bound. The corresponding point values are at most $-\ln N+O(1)$. Thus the absolute error is at most a constant plus the sum over nearby arcs of

~~~math
                  \ln^+\frac1{N\,\mathop{\mathrm{dist}}(t,\theta_j)} .
~~~

Each such spike has integral $O(1/N)$. On an arc of length $b\ge1/N$ at most $O(Nb)$ spikes contribute. Hence the average of $`|e|`$ on every such arc is $O(1)$. This also holds under each Poisson kernel at $`u_i`$. Indeed the kernel is $`O(r_i/(r_i^2+\delta^2))`$ at distance $\delta$ from its center and $`r_i\ge1/N`$. Integrate first up to $`r_i`$ and then on successive doubled arcs, whose contributions decay geometrically. This proves both claims.

By (4), $`\ln|P(e^{it})|\le H+\mathcal L(t)+U/2`$. Consequently

~~~math
 Q=e^{-C-H-U/2} V,\qquad
 \|PQ\|_\infty\le1,\qquad
 \int\ln|Q|\,d\mu\ge\mathcal E/d-C'-U/2 .                          \tag{9}
~~~

## The numerator and the resultant

Use first the Poisson average at the original nodes $`z_i`$, with point evaluation for circle roots. At each inside root, apply the subharmonic mean inequality to $A(T)$ and $T^a A(1/T)$, which have identical boundary modulus. This gives the logarithms of $`|A|`$ at both members of its pair, less $`a g_i`$, using real coefficients. At a circle root $A$ is nonzero by irreducibility. Summing gives the log absolute resultant less $aH$ as a lower bound before division by $d$.

For a linear factor of $A$ its boundary log modulus has the form $`b+\ln|1-v e^{it}|`$ with $`|v|\le1`$. Its Poisson integral at $z$ is $`b+\ln|1-vz|`$. By (4), moving from $`z_i`$ to $`u_i`$ decreases this integral by at most $`(r_i-g_i)/2`$. Thus

~~~math
       d\int\ln|A|\,d\mu\ge\ln|\mathop{\mathrm{Res}}(P,A)|-aH-aU/2 .
~~~

Apply Jensen under $\mu$ to $`|AQ|^2/(p/d)`$. By (8) and (9),

~~~math
 \begin{aligned}
 \ln\|AQ\|_2^2\ \ge\ &
 \frac2d\ln|\mathop{\mathrm{Res}}(P,A)|-\frac{2aH}d+\ln B_N
 \\ &+2Z-4\ln(1+Z)-(1+a/d)U-O(1).
 \end{aligned}
~~~

By (6), increasing $`C_0`$ makes $(1+a/d)U\le1+Z$ for $`d,a\le N/C_0`$. The remaining function of $Z\ge0$ is bounded below. This proves (1).

## Using every width on the same finite remainder

Let $F$ be an integer polynomial with $k$ nonzero terms, $P\nmid F$, and at least $`N_*=\lceil C_0d/H^3\rceil`$ zero rows on each side of its support in the complete convolution interval. Let $\lambda(x)=\ln\max(1,x)$, with $\lambda^{\circ 0}$ the identity. With absolute constants we have

~~~math
                 \boxed{\displaystyle
       1+H\sum_i |b_i|^2\gg\lambda^{\circ(k-1)}(H^{-2}).}           \tag{10}
~~~

This is uniform in the gaps, coefficient sizes and fraction of circle roots. For a binomial the lower bound grows as $\ln(1/H)$, for a trinomial as $\ln\ln(1/H)$. The [sparse numerator estimate](the-inverse-integral-with-a-sparse-integer-numerator.md#a-bound-independent-of-the-exponent-span) is stronger for the infinite integral.

List the $k-1$ gaps between consecutive nonzero positions in **increasing order of size**, $`G_1\le\cdots\le G_{k-1}`$. Truncate each at $`N_*`$ and set $`G_k=N_*`$. Put $`x_j=HG_j/d`$ and $`s_j=\sum_{i\le j} x_i`$, starting at $`s_0=0`$. With $`K=1+H\sum_i |b_i|^2`$ we claim

~~~math
                         x_j\le C K e^{2s_{j-1}} .                   \tag{11}
~~~

Indeed we need only consider $`x_j\ge C_0`$. At width $`N=G_j`$, join consecutive nonzero positions if their distance is strictly less than $N$. At least one resulting block is not divisible by $P$, and every block has span $`a\le(d/H)s_{j-1}`$ since all joined gaps precede index $j$. If $`a>N/C_0`$ for the chosen block, (11) follows from $`x_j<C_0 s_{j-1}`$. Otherwise use (2) with $`B_N\gg x_j/H`$, which holds uniformly because $`1\le x_j\ll H^{-2}`$. This proves (11).

For a large absolute $D$, put $`t_j=2s_j+\ln(DK)`$. Then $`t_1\ll K`$ and $`t_j\le\exp(t_{j-1})`$ for $j\ge2$. Indeed $2s+2CKe^{2s}+\ln(DK)\le DKe^{2s}$ for $s\ge0$ and $K\ge1$. Since $`t_k\ge x_k\ge H^{-2}`$, iterating $\lambda$ proves (10). In particular a bounded $K$ would require at least $`\log^*(1/H)-O_K(1)`$ terms, where $`\log^*`$ counts logarithms until the argument is at most one. These necessary conditions do not construct a remainder of bounded $K$. The uniform gap remains open.
