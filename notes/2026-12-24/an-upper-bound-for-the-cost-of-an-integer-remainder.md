# An upper bound for the cost of an integer remainder

## Three costs

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$, with $H=\ln M(P)\to0$. Write

~~~math
 \Delta=|\mathop{\mathrm{disc}}P|,\quad
 g_z=|\ln|z||\quad(P(z)=0),\qquad
 u=\#\{z:g_z=0\},\qquad
 \kappa=\ln^+(d/\Delta^{1/d}).
~~~

Here $\ln^+ x=\max(0,\ln x)$. For finite windows take $d\ln(6n)=o(nH)$ and put

~~~math
 A_n=\frac12\left(\sum_{P(z)=0}\ln\min(2n,1+1/g_z)-\ln\Delta\right),
~~~

using $2n$ at neutral roots. We give the following upper bounds.

* For the [integer remainder on a finite window](quarter-period-checks-on-a-returning-list.md#the-cost-of-a-nonzero-polynomial-remainder) there are $F\in\mathbb Z[T]$ of degree at most $\lfloor n/4\rfloor$, $P\nmid F$, and real $b$ on $[-n,n)$ with $`P*b=F`$ on the complete windows and

~~~math
     \sum_{i=-n}^{n-1}b_i^2
       \ll \frac dH\left(1+\left(\frac{A_n}d
                         -\frac12\ln\frac1H\right)_+\right).
                                                                         \tag{1}
~~~

* If $P$ is reciprocal with no neutral roots, there is an integer numerator of unrestricted degree with

~~~math
 \boxed{\displaystyle
    \inf_{P\nmid F,\ F\in\mathbb Z[T]}
       \int_0^1\left|\frac{F(e^{2\pi\mathrm i t})}
                            {P(e^{2\pi\mathrm i t})}\right|^2dt
     \ll\frac dH\left(1+\left(\kappa-\frac12\ln\frac1H\right)_+\right).}
                                                                         \tag{2}
~~~

* For the [integer at the first future position](a-real-past-and-a-future-modulo-one.md#a-test-with-rational-numbers-only) take $n=d^2$. If $`\min_z g_z=O((\ln d)/d^2)`$, including every case with a neutral root, then the **scaled** cost satisfies

~~~math
                              L(P)\ll d\ln d .                         \tag{3}
~~~

In particular (2) costs $`O_C((d/H)\ln(1/H))`$ when $\Delta^{1/d}\ge dH^C$ for a fixed $C$. For reciprocal $P$ the [paired root estimate (1)](a-derivative-obstruction-from-the-integral-of-the-reciprocal.md#the-product-of-the-radial-gaps) gives

~~~math
                    A_n\le d\kappa+\frac u2\ln(2n/d)+O(d).           \tag{4}
~~~

Indeed at either member of a pair the factor $`1+1/g_z`$ is at most $`2d/\min(1,dg_z)`$ for $H\le1$. The product of $`\min(1,dg_z)`$ over the inside roots is at least $`\sqrt\Delta\,d^{-d/2}e^{-(d-1)H}`$. This proves (4). Thus (1) also costs $`O_C((d/H)\ln(1/H))`$ under the same discriminant hypothesis if $u\ln(2n/d)\le Cd\ln(1/H)$. The discriminant hypothesis controls the geometric mean of the derivatives, since $`\prod_z |P'(z)|=\Delta`$.

## Splitting an integral trace

Use the lattice of $\nu\in\mathbb Q(\alpha)$ satisfying $`\mathop{\mathrm{Tr}}(\nu\mathbb Z[\alpha])\subseteq\mathbb Z`$. Write $`\nu_z`$ for the embedding taking $\alpha$ to $z$, applied to $\nu$. On the real space of conjugation-compatible vectors use squared norm $`\sum_z|\nu_z|^2`$. The lattice has covolume $1/\sqrt\Delta$. Indeed the embedding matrix of the power basis is Vandermonde with absolute determinant $\sqrt\Delta$, and conjugating the coordinates changes the trace pairing into the Euclidean pairing. The real volume here uses both members of each conjugate pair, equivalently real and imaginary parts scaled by $\sqrt2$.

For $i\in\mathbb Z$ put

~~~math
    t_i=\mathop{\mathrm{Tr}}(\nu\alpha^{-i})\in\mathbb Z,\qquad
    h_i=\sum_{|z|\le1}\nu_z z^{-i}.
~~~

Both sequences are real and satisfy $`\sum_{k=0}^d p_k y_{i-k}=0`$ for $`P=\sum p_k T^k`$. For an integer $m\ge0$ consider the two tails

~~~math
          (h_i)_{-n\le i<0},\qquad (t_i-h_i)_{m\le i<2n}.            \tag{5}
~~~

We take $m=o(n)$ in finite windows. Each block is injective on its own coordinates by Vandermonde independence. The covolume in the image, with the squared norm equal to the sum of squares of these tails, is at most

~~~math
                              \exp(A_n-mH).                           \tag{6}
~~~

Indeed the columns at $`|z|\le1`$ have squared norms at most $`\min(2n,1+1/g_z)`$ by a geometric sum. At the other roots there is the additional factor $`e^{-2mg_z}`$ and their $`g_z`$ sum to $H$. Apply Hadamard to the column Gram matrix and include the original covolume. The complex column calculation gives the real volume factor because passage from conjugate columns to real orthonormal coordinates is unitary.

For any rank $d$ Euclidean lattice of covolume $V$ there is a nonzero vector of squared norm $\le 4d V^{2/d}$, by taking two congruent points in a cube of side $2V^{1/d}$ in its span. Hence for some $\nu\ne0$ the squared tail cost is at most $`4d\exp(2(A_n-mH)/d)`$.

Take $`q_i=0`$ before zero, a nearest integer to $`h_i`$ for $`0\le i<m`$, and $`t_i`$ thereafter. Put $`b_i=q_i-h_i`$. Then $`F=P*q`$ is integral, supported in $[0,m+d)$, and $`P*b=F`$. If $P\mid F$, the Taylor series $q$ of $F/P$ terminates. This is impossible since the trace sequence for $\nu\ne0$ has no $d$ consecutive zeros, by the integral basis of consecutive powers. Thus

~~~math
             \sum_{-n\le i<2n} b_i^2
                  \le m/4+4d\exp(2(A_n-mH)/d).                     \tag{7}
~~~

Taking $`m=\lceil(A_n+(d/2)\ln H)_+/H\rceil`$ proves (1). This is $o(n)$ by $\Delta\ge1$ and the width hypothesis, so the required degree bound holds eventually.

## Exact covolume for infinite tails

Assume $P$ reciprocal without neutral roots. Use (5) with both tails infinite. Let $`z_1,\ldots,z_s`$ be the inside roots, $s=d/2$, so the other roots are $`1/z_i`$. Write

~~~math
        V_0=\prod_{i\lt j}|z_i-z_j|,\qquad
        D=\prod_{i,j}|1-z_i\overline{z_j}|,\qquad
        E=-\ln D=\sum_{k\ge1}\frac{|\sum_i z_i^k|^2}{k}.
~~~

The two Gram blocks are obtained from $`\Gamma_{ij}=1/(1-z_i\overline{z_j})`$ by multiplying row $i$ and conjugate column $i$ by $`z_i`$ and $`\bar z_i`$ for the first block, or by $`z_i^m`$ and $`\bar z_i^m`$ for the second. The Cauchy determinant gives $`\det\Gamma=V_0^2/D`$. In the full Vandermonde product the outside differences contribute $`V_0 e^{(s-1)H}`$ and the cross differences contribute $D e^{sH}$, using conjugation invariance. Therefore

~~~math
 \sqrt\Delta=e^{(d-1)H}V_0^2D,\qquad
 \boxed{\displaystyle
     \mathop{\mathrm{covol}}=
        \frac{e^{-(m+1)H} V_0^2}{\sqrt\Delta\,D}
                         =e^{-(m+d)H+2E}.}                           \tag{8}
~~~

The same construction gives a square summable $b$ with $`P*b=F`$, hence the circle integral by Parseval is at most

~~~math
                 m/4+4d\exp\big((4E-2(m+d)H)/d\big).
~~~

Use $`V_0^2\le s^s`$ by Hadamard in (8), so $2E\le d\ln s+2(d-1)H-\ln\Delta$. Choose $`m=\lceil(2E-dH+(d/2)\ln H)_+/H\rceil`$. This proves (2).

## Correcting to an exact integer

For (3) use $n=d^2$, where the [width condition](a-real-past-and-a-future-modulo-one.md#a-test-with-rational-numbers-only) holds. Fix $z$ attaining $`\mu=\min g_z`$. Take an integer $k\ge4$ with $`k\ge\sqrt n\,e^{n\mu}`$ and $\ln k=O(\ln d)$. In (7) take

~~~math
                m=\left\lceil(A_n+d\ln k+(d/2)\ln H)_+/H
                                                \right\rceil .
~~~

Thus $m=O(d\ln d/H)=o(n)$ and the two tails in (5) have total squared norm at most $4d/(H k^2)$.

There is a first $j\in[0,n)$ with $`|h_j|\ge2/k`$. Indeed otherwise on $[m,n)$ we have $`|t_i|\le2|t_i-h_i|`$ by integrality. The sum of the $`t_i^2`$ there is then at most $16d/(Hk^2)=o(1)$ since $k^2\ge d^2$ and $dH\to\infty$. This contradicts the nonvanishing of the trace on every $d$ consecutive sites.

Choose $1\le l\le k$ and an integer $a$ with $`|l h_j-a|\le1/k`$ by pigeonholing fractional parts. Necessarily $a\ne0$. The solution $`y_i=l h_{i+j}`$ on $[-n,n)$ has [mixed cost](a-real-past-and-a-future-modulo-one.md#a-one-sided-estimate-for-every-real-recurrence)

~~~math
             D_n(y)=\sum_{-n\le i<0} y_i^2+\sum_{0\le i\lt n}\|y_i\|^2
                       \ll d/H+m .
~~~

For indices $`i+j<0`$ use the first tail. For $`0\le i+j<m`$ use $`|y_i|\le2`$ on the past by first crossing and the distance bound $1/2$ on the future. If $`m\le i+j<j`$ then $`|h_{i+j}|<2/k\le1/2`$, so its distance to zero is at most its distance to the integer $`t_{i+j}`$. For $i+j\ge\max(j,m)$ use the integer $`l t_{i+j}`$ in the future. Thus the last two ranges together cost at most $k^2$ times the second tail energy.

Finally add $`(a-l h_j)\Re(z^{-i})`$ to $`y_i`$. This is a homogeneous solution with squared norm at most $2n e^{2n\mu}/k^2\le2$, and the corrected central value is $a$. The mixed cost is at most twice the old cost plus four by the triangle inequality. Multiplication by the [normalizing factor](a-real-past-and-a-future-modulo-one.md#the-cost-of-the-past) $`r_n\sim2H`$ proves (3). None of these estimates bounds $L(P)$ independently of degree.
