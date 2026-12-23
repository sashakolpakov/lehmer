# A uniform lower bound for every dilate of ordinary binary sums

A single collision recovers a ratio in the field of the original multiplier. We estimate the growth for that ratio with the full contribution of its denominator ideal, even if it lies in a proper subfield. The error is uniform in the ratio, field and prime. The main term is the one in the fixed algebraic dilate theorem of [Conlon and Lim](https://arxiv.org/abs/2508.18586). Here the argument uses the size and location of the input, with no fixed degree assumption.

## In one prime cycle

Let $p$ be an $n$-bit prime and $x$ of order at least $n$. Write

~~~math
    A=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad
    g(y)=\ln\frac{|A+y A|}{|A|},\quad \kappa=g(1).
~~~

Suppose $n$ is sufficiently large, $S\le10^{-5}n$ and $\kappa\ln(8n)\le c S$ for a sufficiently small absolute $c>0$. There is a nontorsion algebraic unit $\theta$ reducing to $x$ with $d=[F:\mathbb Q]\ll\kappa$ for $F=\mathbb Q(\theta)$, and $H=\ln M(\theta)\le S/n$. Set $D=d\ln(8n)$ and $u=D/S$.

For **every** $y\ne0$ either $g(y)=S$ or all collisions give the same nonzero ratio $\beta\in F$ by evaluating the two differences at $\theta$. Factor $\beta O=\mathfrak a\mathfrak b^{-1}$ in the ring of integers $O$ with relatively prime integral ideals. Using all $d$ embeddings of $F$, put

~~~math
    h=\ln N\mathfrak b+\sum_\sigma\ln^+|\sigma\beta|,
       \qquad P=\ln N\mathfrak b+\sum_\sigma\ln(1+|\sigma\beta|).
~~~

In the collision case we have

~~~math
 \boxed{\displaystyle
   g(y)\ge \min(S,P)-C u\big(h+d\ln(e/u)\big)
             \ \ge\ (1-C' u\ln(e/u))\min(S,P).}                       \tag{1}
~~~

The [Gaussian refinement](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#in-the-prime-cycle) removes the factor $\ln(e/u)$ from both errors. In particular the relative error tends to zero if $\kappa\ln n=o(S)$. Unlike the [local volume bound](a-local-volume-bound-for-dilates-in-a-prime-cycle.md), this requires neither a bound on the matrix of the dilate nor a list of dilates in advance. The main term includes $d\ln2$ even for a rational ratio. For example a ratio $a/b$ of relatively prime nonzero integers has $`P=d\ln(|a|+|b|)`$.

For powers, uniformly throughout $0\le i$ with $(n+i)H\le n/4$,

~~~math
  g(x^i)\ge \min\left(S,\sum_\sigma\ln(1+|\sigma\theta|^i)\right)
                  -C u\big(iH+d\ln(e/u)\big).                        \tag{2}
~~~

In the [earlier window bound](../2026-12-19/a-radial-lower-bound-for-the-ordinary-sumset-triangle.md#a-finite-inequality-for-one-unit) the error includes a term of order $dS/n$ at small shifts. In (2) the error at a fixed shift tends to zero already for $d^2\ln^2 n=o(S)$, including at a fixed small positive rate.

## A bound in the number field

Use a unit $\theta$ of degree $d\le n$ and $H\le1$, $L=\mathbb Z[\theta]$ and $O,F$ as above. Work in the archimedean embedding space, one real line per real place and one real plane per conjugate pair. Let $A'$ be the binary sums at $\theta$ of length $n$. More generally they can be replaced by any finite subset of $L$ in the box $`|\sigma z|\le n\max(1,|\sigma\theta|)^n`$.

Let $X$ have any probability law supported on this set. Use natural logarithms and put

~~~math
 s=-\ln\max_z\Pr(X=z),\qquad
 \Delta=nH+D-s,\qquad
 \mathcal R=\max\left\{\ln N\mathfrak b,\,
   \mathsf H(X\bmod\beta^{-1}L),\,
   \mathsf H(X\bmod\beta L)-\ln|N_{F/\mathbb Q}\beta|\right\}.
~~~

Here $\mathsf H$ denotes Shannon entropy and residues are cosets in $F$. For integers $J\ge1$ and $R\ge2$ satisfying

~~~math
                  J(h+d\ln R)+4D\le nH,                             \tag{3}
~~~

we claim

~~~math
 \boxed{\displaystyle
    \ln|A'+\beta A'|\ge s+\sum_\sigma\ln(1+|\sigma\beta|)
                +\mathcal R-\frac{3\Delta}J-d\ln(1+1/R).}            \tag{4}
~~~

The two residue terms matter even for a unit $\beta$ if it does not preserve $L$. We use them for [two adjacent rows](the-residue-contribution-to-two-adjacent-rows.md).

### A sequence of lattices

Use product Lebesgue measure normalized so $O$ has covolume one. Write $`B_\sigma=\max(1,|\sigma\theta|)^n`$. The box $`|\sigma z|\le2nB_\sigma`$ has log volume at most $nH+D$. Indeed the ordinary covolume is $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}F|}`$, where $`r_2`$ is the number of conjugate pairs. Also

~~~math
       \ln|\mathop{\mathrm{disc}} L|\le d\ln d+2(d-1)H
~~~

by Hadamard on the Vandermonde matrix. If $f$ is the minimal polynomial of $\theta$, then $f'(\theta)O\subset L$. For example, interpolate the conjugate values of $z\in O$ using $f(T)/(T-\sigma\theta)$ and sum with coefficients $\sigma z$. The polynomial thus obtained has integral coefficients by invariance and integrality, and its value at $\theta$ is $f'(\theta)z$.

Choose $0\ne w\in f'(\theta)\mathfrak b^J$ satisfying at every embedding

~~~math
    |\sigma w|\le
    \frac{n B_\sigma}
    {d\,\max(1,|\sigma\theta|)^d R^J\max(1,|\sigma\beta|)^J}.
~~~

Indeed the log product of these radii is $d\ln(n/d)+(n-d)H-J(d\ln R+h-\ln N\mathfrak b)$. The ordinary covolume of the ideal has log at most $`\tfrac32\ln|\mathop{\mathrm{disc}} L|+J\ln N\mathfrak b`$. Thus (3) suffices by Minkowski's convex body theorem, using disks at complex places.

For $0\le j\le J$ form

~~~math
       M_j=w\beta^j L\subset L,\qquad
       V_j=w\beta^j R^j\sum_{k=0}^{d-1}[0,1)\theta^k .
~~~

Inclusion follows from the choice of ideal for $w$. In particular $`M_j\subset\mathfrak a^j`$. The sets $`V_j`$ lie in $`|\sigma z|\le nB_\sigma`$, tile by $R^{jd}$ fundamental cells of $`M_j`$, and satisfy $`\beta V_{j-1}=V_j/R`$.

### Entropy of the labels and the real coordinates

Write $`C_j=X\bmod M_j`$, $`l_j=\mathsf H(C_j)`$ and $`m_j=\ln[O:M_j]`$. Given $X$, add independent uniform noise on $`V_j`$ and call the resulting real vector $`Y_j`$. Use the same product measure as above, splitting the normalizing constant among the real blocks once and for all. Let $`q_{j,a}`$ be the conditional differential entropy of the first $a$ blocks of $`Y_j`$ given $`C_j`$, in order of increasing $`|\sigma\beta|`$, with $`q_{j,0}=0`$. Denote the last block index by $b$. Write $`p_a`$ for the log volume of the corresponding projection of the box of radii $`2nB_\sigma`$.

For each $j$,

~~~math
 \begin{aligned}
        &l_j+q_{j,b}\ge s+m_j,\qquad
          0\le m_j-l_j\le\Delta,
        \\ &p_a-\Delta\le q_{j,a}\le p_a.
 \end{aligned} \tag{5}
~~~

For the first bound, the joint density of the label and real vector is at most $`e^{-s-m_j}`$. At any given label and real point the translated box contains at most $R^{jd}$ lattice points of that coset. Divide by the box volume $`R^{jd}e^{m_j}`$. Now $`l_j\le m_j`$ and the real support lies in the enlarged box. Thus $`s\le q_{j,b}\le p_b\le nH+D`$. The entropy remaining after projection is at most $`p_b-p_a`$ by the product support, giving (5).

### Coupling two neighbors

For each $1\le j\le J$ draw labels $`C_j,C'_{j-1}`$ independently with the given laws. Form the output label

~~~math
                 W_j=C_j+\beta C'_{j-1}\pmod{M_j}.
~~~

Given the two labels, couple $`Y_j`$ and $`\beta Y'_{j-1}`$ by successive conditional quantiles. Write $`Z_j=Y_j+\beta Y'_{j-1}`$. In block $a$ put $`r_a=|\sigma\beta|`$, $`\omega_a=r_a/(1+r_a)`$ and let $`d_a`$ be its real dimension. Write $`t_{j,a}=q_{j,a}-q_{j,a-1}`$. The coupling gives

~~~math
 \mathsf h(Z_j\mid W_j)\ge
     \sum_a\left(d_a\ln(1+r_a)+(1-\omega_a)t_{j,a}
                                        +\omega_a t_{j-1,a}\right). \tag{6}
~~~

Here $\mathsf h$ denotes differential entropy. Indeed, first condition on both labels, which can only lower the left side. Apply the orthogonal part of multiplication by the dilate to the second real vector within each block before the positive dilations, preserving all its block prefix entropies. In each scalar coordinate use one fresh uniform parameter for the two conditional quantiles given the respective preceding coordinates. The preceding sums determine the preceding parameters almost surely, successively, by strict increase of each sum of quantiles. For slopes $v,w$ of these quantiles before the positive dilation the log derivative of the sum is

~~~math
        \ln(v+r_a w)\ge\ln(1+r_a)+(1-\omega_a)\ln v+\omega_a\ln w .
~~~

The entropy of a conditional coordinate equals the integral of the log quantile derivative. In this application all densities are finite mixtures of uniform measures on parallelepipeds. On almost every slice the scalar densities are piecewise polynomial on finitely many intervals, by triangulating the slices or integrating successive linear inequalities. Change of variables on the positive intervals proves the formula also for the sum of the two increasing quantiles, ignoring their finitely many jumps. All marginal entropies are finite by bounded density and support. Adding the scalar inequalities and averaging proves (6). This is the conditional version of the [projected volume calculation](../2026-12-19/a-radial-lower-bound-for-the-ordinary-sumset-triangle.md#volume-growth-and-the-projected-entropies).

Let $`f_j`$ be the joint density of $`C_j,Y_j`$. On each output label form $`G_j`$ by summing the uniform densities on translates of $`(1+1/R)V_j`$ translated by each **distinct** member of $A'+\beta A'$ of that label. Its total integral over all labels is $`|A'+\beta A'|`$. Almost surely,

~~~math
 G_j(W_j,Z_j)\ge e^s(1+1/R)^{-d}f_j(C_j,Y_j).
~~~

Indeed choose a single second summand compatible with the second label and real vector. Every first summand contributing to $`f_j`$ now gives a different output in the claimed box, since $`V_j+\beta V_{j-1}=(1+1/R)V_j`$. Each input atom has mass at most $e^{-s}$. Nonnegativity of relative entropy of the output against normalized $`G_j`$ yields

~~~math
 \begin{aligned}
 \ln|A'+\beta A'| \ge{}&
      s-d\ln(1+1/R)+\sum_a d_a\ln(1+r_a)
       \\ &+\mathsf H(W_j)-l_j+\sum_a\omega_a(t_{j-1,a}-t_{j,a}).
 \end{aligned}                                                       \tag{7}
~~~

Summing the last term over $j$ leaves $`\sum_a\omega_a(t_{0,a}-t_{J,a})`$. By summation by parts and (5) this is at least $-2\Delta$ since the $`\omega_a`$ increase in $[0,1]$.

### The denominator and the two residue entropies

The label $`W_j`$ determines $`C'_{j-1}\bmod\beta^{-1}L`$ after dividing by $\beta$. Conditioning further on $`C'_{j-1}`$ leaves entropy $`l_j`$ by independence. Exchanging the labels gives a second inequality,

~~~math
   \mathsf H(W_j)\ge\max\{l_j+\mathsf H(X\bmod\beta^{-1}L),
                            \ l_{j-1}+\mathsf H(X\bmod\beta L)\}.
~~~

Since $`m_J-m_0=J\ln|N_{F/\mathbb Q}\beta|`$, the endpoint error in summing the second bound is at most $\Delta$ by (5).

For the ideal norm contribution let $`D_j`$ be the additive subgroup of $F$ given by the conditions $`v_{\mathfrak p}(z)\ge jv_{\mathfrak p}(\mathfrak a)`$ at the prime ideals dividing $\mathfrak a$, with no conditions elsewhere. Then $`\beta D_{j-1}=D_j`$, $`M_j\subset D_j`$ and $`D_j\cap O=\mathfrak a^j`$. Put $`z_j=\mathsf H(X\bmod D_j)`$. Project $`W_j`$ first modulo $`D_j`$. Independence gives entropy at least $`z_j`$ there. Within a projected fiber, additionally reveal $`C_j`$. This leaves entropy $`l_{j-1}-z_{j-1}`$ on average, since multiplication by $\beta$ identifies the two successive fine quotients and the two successive coarse quotients. Hence

~~~math
        \mathsf H(W_j)-l_j\ge z_j-z_{j-1}+l_{j-1}-l_j .
~~~

Here $`z_0=0`$ and $`l_J-z_J\le m_J-J\ln N\mathfrak a`$ by counting the fine labels in each coarse fiber. Consequently the sum over $j$ is at least

~~~math
       J\ln N\mathfrak a+l_0-m_J\ge J\ln N\mathfrak b-\Delta .
~~~

Taking the largest of the three summed estimates in (7) proves (4).

## Choosing the length and returning to the prime

First take the uniform law on $A'$ with $`s=\ln|A'|`$, and assume $s\ge 100D$ and $nH\le s$. Then $0\le\Delta\le D$. For the lower inequality here one can add the fundamental cell of $L$ to $A'$ inside the enlarged box. If $h\le s/8$ use

~~~math
          R=\lceil s/D\rceil,\qquad
          J=\left\lfloor\frac{s}{2(h+d\ln R)}\right\rfloor .
~~~

For ordinary binary sums $s\le n\ln2$, so $d\ln R\le D$ and (3) holds by $nH\ge s-D$. Thus (4) gives the first estimate in (1), with $S=s$.

For larger $h$, in a fiber of the addition map the differences $v$ of second inputs satisfy $\beta v\in O$, so $v\in\mathfrak b$. Their absolute embedding values are at most $`2nB_\sigma/\max(1,|\sigma\beta|)`$. A nonzero $v$ has absolute norm at least $N\mathfrak b$. In particular a collision implies $h\le nH+d\ln(2n)$. After dividing by the displayed radii, the points of the fiber have diameter at most one in the maximum of the real and complex moduli, and separation at least

~~~math
               \exp((h-nH-d\ln(2n))/d).
~~~

Packing balls of half this separation gives log fiber size at most $`(nH+D-h)_+`$. Thus the log gain is at least $\min(s,h)-D$. Since $0\le P-h\le d\ln2$ this gives the first inequality of (1) also in this case. The second follows from $P\ge\max(h,d\ln2)$ by $1+r\ge2\sqrt r$ and the norm formula, using $h\le s+D$ in the collision case.

Finally the [ordinary doubling lift](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations) with $\eta=1/2$ gives $d\ll\kappa$ and the exact binary partition for $c$ sufficiently small. The [degree and measure argument](expansion-of-ordinary-binary-sums-against-an-arbitrary-addend.md#the-degree-and-the-range) gives a nontorsion unit and $H\le S/n$. Indeed $d\ln(8n)\ll cS$ excludes a cyclotomic order at least $n$, and the argument bounding $H$ there uses only the lifted count. In particular $S=s\ge100D$.

A collision at $y$ gives $y=g(x)/f(x)$ with two nonzero signed differences of length $n$, so $\beta=g(\theta)/f(\theta)$ is defined and nonzero. For any other pair of differences, cross multiplication gives a polynomial whose value at $\theta$, if nonzero, has log absolute norm at most

~~~math
                   d\ln(2n^2)+2nH<\ln p .
~~~

Vanishing modulo $p$ would make that norm divisible by $p$. Conversely a zero at $\theta$ reduces to zero at $x$. Thus **the entire partition of pairs** agrees at the two dilates, proving (1). In particular all ratios arising from collisions reduce to their designated $y$ at the same prime ideal $\mathfrak p$ of $O$ above the kernel of evaluation $`L\to\mathbb F_p`$.

More generally take any $\beta$ integral at $\mathfrak p$ with nonzero reduction $`y\in\mathbb F_p`$ and $`h+nH+d\ln(2n)<\ln p`$. A nonzero sum $v+\beta v'$ of two signed differences would give an integral ideal $\mathfrak b(v+\beta v')$ with log norm at most $h+nH+d\ln(2n)$. If the sum vanished on reduction, this ideal would be divisible by $\mathfrak p$, of norm at least $p$. Thus the full partition again agrees. This proves (2) with $\beta=\theta^i$. An injective sum has $g(x^i)=S$ and needs no comparison.

## A restriction on sums of small dilates

There is an absolute $\delta>0$ such that, on decreasing the absolute $c$ in the prime-cycle hypothesis, the following holds. Put

~~~math
       Y=\{y\ne0:g(y)\le(\ln2+\delta)d\}.
~~~

Every nonzero element of the prime cycle has **at most one unordered representation** as $y+z$ with $y,z\in Y$, allowing repeats. Every zero sum of three members of $Y$ is a scalar multiple of the three cube roots of unity. In particular, since $Y=-Y$, if $`k=|Y|>0`$ then $`|Y+Y|=1+k^2/2`$. This concerns the whole set of small dilates at one input, with arbitrary multipliers.

Indeed $u\ll c$, so each of these dilates has a collision and (1) gives $P/d\le\ln2+10^{-5}$ for small enough $\delta,c$. For the lifted ratio write $`v_\sigma=\ln|\sigma\beta|`$. The identity

~~~math
     P-d\ln2=\tfrac12\ln(N\mathfrak a\,N\mathfrak b)
                     +\sum_\sigma\ln\cosh(v_\sigma/2)
~~~

and convexity give $`\ln(N\mathfrak a\,N\mathfrak b)\le2\cdot10^{-5}d`$ and $`\sum_\sigma |v_\sigma|\le d/100`$, using $\ln\cosh(1/200)>10^{-5}$.

A vanishing sum of $l=3$ or $4$ members lifts to a vanishing sum of their ratios $`\beta_i`$. Indeed multiplying the ideal of the sum by all denominator ideals gives, if nonzero, an integral ideal of log norm at most $`d\ln l+\sum_i h_i<\ln p`$, impossible at the common reduction prime. We claim $`\sum_i 1/\beta_i=0`$ as well. At each embedding set $`b_\sigma=\sum_i|\ln|\sigma\beta_i||`$. Subtracting the complex conjugate of the first sum gives

~~~math
       \left|\sum_i 1/(\sigma\beta_i)\right|\le 2 b_\sigma e^{b_\sigma}.
~~~

If the inverse sum were nonzero, multiplying its ideal by the original numerator ideals and using the arithmetic-geometric mean would bound its absolute norm by

~~~math
      \left( 2(l/100)\exp(l/100+2l\cdot10^{-5})\right)^d<1 ,
~~~

a contradiction. Thus in the polynomial with these $l$ roots, the coefficients of degrees $l-1$ and $1$ vanish. For $l=3$ the roots form a scaled triple of cube roots, and for $l=4$ the polynomial is even and the roots pair into opposites. Reduce again, applying the four-term assertion to $y,z,-y',-z'$ for two pairs with the same nonzero sum. The number of zero-sum unordered pairs is $k/2$, giving the count claimed.
