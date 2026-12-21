# The leading term of band energy at a Salem unit

## The quadratic term

Suppose $\theta$ is a nontorsion algebraic unit, $H=\ln M(\theta)>0$, with a real conjugate of absolute value $e^H$. This includes Salem numbers. Let $p$ run through primes at which $\theta$ reduces to $x$, put $n=\lceil\log_2 p\rceil$, fix $0<s<\beta_0<1$ and set

~~~math
         A=\left\{u\bmod p: sn\le
                     \left|\sum_{i=0}^{n-1} e^{2\pi\mathrm i ux^i/p}\right|
                               \le \beta_0 n\right\}.
~~~

Take $H$ sufficiently small for the fixed band and the fixed pattern under consideration. Let $N_m(A)$ count ordered $m$-tuples in $A$ with sum zero. In particular $N_4(A)=\mathcal E(A)$ by symmetry. For every fixed integer $m\ge3$ and $0<\epsilon<1/4$ we obtain

~~~math
  \boxed{\displaystyle
     \lim_{p\to\infty}\frac1n\ln\frac{|A|^{m-1}}{N_m(A)}
       =\frac{m-1}{4m}(1-s)H^2+O_{m,s,\epsilon}(H^{3-\epsilon}).}      \tag{1}
~~~

The error estimate is for sufficiently small $H$ with constants independent of degree. The prime limit is taken at the fixed unit. For the band $[1/4,1/3]$ the coefficient for additive energy is $9/64$.

Existence of units of this kind with $H\to0$ is open. If such a sequence exists, **every fixed number of summands** gives only a quadratic saving on it. Proving a uniform linear saving would have to exclude that sequence.

## Linear patterns in the band

Let $V=(v_1,\ldots,v_m)$ be a fixed list of nonzero integer vectors spanning $\mathbb R^d$, $2\le d<m$. Assume no two lie on the same line. Put $\rho=d/m$. Assume every nonempty selection of $j$ vectors of rank $q<d$ satisfies $j\rho<q$. Write

~~~math
          N_V(A)=\#\{u\in\mathbb F_p^d:
                         v_i\cdot u\in A\text{ for all }i\}.
~~~

Then

~~~math
 \boxed{\displaystyle
     \lim_{p\to\infty}\frac1n\ln\frac{|A|^d}{N_V(A)}
        =\frac{d(m-d)}{4m}(1-s)H^2+O_{V,s,\epsilon}(H^{3-\epsilon}).}  \tag{1a}
~~~

For (1) take the standard basis followed by the negative all-ones vector in dimension $m-1$. Any proper selection is independent. Two other examples are

* All arithmetic progressions of fixed length $m\ge3$, counted with start and step. Use $(1,j)$ for $0\le j<m$. The coefficient multiplying $(1-s)H^2$ is $(m-2)/(2m)$.
* All affine cubes of fixed dimension $l\ge2$, counted with base and increments. Use $(1,\sigma)$ for $`\sigma\in\{0,1\}^l`$. A rank-$`q`$ selection contains at most $2^{q-1}$ vectors by projecting the affine span of the selected vertices injectively to $q-1$ coordinates. For $1\le q\le l$ one has $2^{q-1}/q<2^l/(l+1)$, as required.

## The joint exponential integral

Put $B(z)=\ln I_0(z)$ with $I_0(z)$ the mean of $e^{z\cos u}$ on the circle. Take a vector $Y$ of $d$ independent Haar characters of $\mathbb Z[\theta]$, in radians, and write $y_a=v_a\cdot Y$. For $z\ge0$ let

~~~math
       Q_N(mz)=\mathbb E\exp\left(z\sum_{i\lt N}\sum_{a=1}^m
                                             \cos y_a(\theta^i)\right).
~~~

In fact if $\theta$ has **any** real conjugate of modulus $e^g>1$ with $g$ small, we prove the finite estimate

~~~math
 \boxed{\displaystyle
      \frac1N\ln Q_N(mz)
          \le\max\{m B(z),mz-dg\}+O_{V,\epsilon}(g^{3-\epsilon})}       \tag{2}
~~~

for every $N$ and $z\ge0$. At $g=H$ both terms are lower bounds in the limit by the constant coefficients and by imposing a small box on each of the $d$ independent characters. For one unconstrained character the corresponding bound with branches $B(z),z-g$ is the [scalar transition estimate](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates).

It suffices to prove (2) at the positive solution of $z-B(z)=\rho g$, where $z=\rho g+O_V(g^2)$. Below this point the normalized integral $Q_N(mz)e^{-NmB(z)}$ is nondecreasing by expansion into normalized [Bessel coefficients](one-disjoint-coefficient-at-the-bessel-transition.md). Above it $Q_N(mz)e^{-Nmz}$ is nonincreasing by pointwise comparison.

Truncate the Fourier series of $e^{z\cos u-B(z)}$ at orders $0,\pm1,\pm2$, calling the result $w(u)$. The uniform error is $O_V(g^3)$, and $w\ge1/2$. Normalize the product on $\mathbb R^d$ by its constant coefficient $c_0$,

~~~math
       W(r)=c_0^{-1}\prod_{i=1}^m w(r\cdot v_i)
               =\sum_{a} w_a e^{\mathrm i r\cdot a}.
~~~

Any nontrivial relation between the directions has total absolute coefficient at least three by noncollinearity. Hence $1\le c_0=1+O_V(g^3)$. We have $w_0=1$, $w_a\ge0$, $W>0$ and $W(0)\le e^{dg}$. Nonzero digits $a$ belong to a bounded finite set of integer vectors. The digits $\pm v_i$ have weight $O_V(g)$ and all other nonzero digits have weight $O_V(g^2)$.

By orthogonality it remains to bound the mass at zero of words with digits $a$ and these product weights, read at $\theta$. Every return is a return at the real conjugate. For a negative conjugate reverse the digit signs in odd positions. Write $\beta=e^g$. We will show that the mass returning at $\beta$ is at most $\exp(Ng^{3-\epsilon})$. Restoring the discarded coefficients and $c_0$ then costs $O_V(Ng^3)$ in the logarithm.

## Comparing two small boxes

Start at zero and at each step replace the state $x\in\mathbb R^d$ by $\beta x+a$ with weight $w_a$. Denote the measure at step $l$ by $\mu_l$. For an arbitrary truncation $N$ put

~~~math
 \omega=g^{3-\epsilon},\qquad
 U=\sum_{l=0}^N e^{-\omega l}\mu_l,\qquad
 M(r)=\int e^{\mathrm i r\cdot x}\,dU(x),\qquad
 I(R)=\int_{\|r\|_\infty\le R} M(r)\,dr,\qquad
 E_b=U([-g^b,g^b]^d).
~~~

All estimates are independent of $N$. Here and in (2) constants may depend on $V,\epsilon$ and fixed cutoffs. The symbol $O_g(1)$ allows dependence also on $g$.

The function $M$ is nonnegative as a sum of products of positive factors. For any $R>0$ we have

~~~math
       U([-1/R,1/R]^d)\asymp_d R^{-d} I(R).
~~~

Use the product of the [squared sinc and triangular kernels](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-positive-fourier-sum-compares-the-masses-of-two-small-intervals) in the respective directions of comparison. Also every translate of the frequency cube of radius $R$ has integral at most $C_d I(R)$. Indeed majorize the translated indicator by a constant times the translated product of squared sinc functions of width $R$. Removing the translation phases bounds that integral by a constant times $R^d U([-1/R,1/R]^d)$, using a kernel with Fourier support in this last cube.

We claim that for any fixed $A>4$,

~~~math
 \boxed{\displaystyle
       E_4\ll_A E_A+O_g(1),\qquad
       I(1)\ll_A g^{-3-4(d-1)}E_4+O_g(1).}                       \tag{3}
~~~

The issue is that a large frequency vector can have several small projections.

Write $R=g^{-4}$. Truncation gives $M(r)\le1+e^{-\omega}W(r) M(\beta r)$. For $l\ge0$ with $\beta^l\le g^{-C}$ for any fixed $C$, iteration gives, when $`1\le\|r\|_\infty\le R`$,

~~~math
     M(r)\le O_g(1)+C_{V,C}(\beta^l)^{j\rho} M(\beta^l r),           \tag{4}
~~~

where $j$ is the number of directions with $|v_i\cdot r|<\kappa$, for a sufficiently small fixed $0<\kappa<1$ depending on $V$. Indeed each such factor costs at most $w(0)^l\le\beta^{l\rho}$. For the remaining ones the product over all scales is bounded by the [finite geometric sum estimate (4)](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-finite-geometric-sum-estimate), taking an upper cutoff exponent larger than $C+5$. The initial scales from $\kappa$ to one cost only a bounded factor by $w(0)\le e^{\rho g}$. The additive terms after iteration cost $O_g(1)$ since the number of steps is bounded at fixed $g$.

The small forms have rank $q\le d-1$. Indeed if $d$ independent forms were small, inverting one of finitely many basis matrices would give $`\|r\|_\infty<1`$ for our choice of $\kappa$. When $j\ge1$ the hypothesis gives $j\rho<q$.

* When $j=0$ take $\beta^l\in[\beta^{-1}g^{4-A},g^{4-A}]$. Integrating (4) over this region and multiplying by $R^{-d}$ gives $O_A(E_A)+O_g(1)$ by change of variables.
* For each fixed set of $j\ge1$ small forms take $\beta^l\in[R/\beta,R]$. In coordinates consisting of a basis of the small forms completed to a basis of all forms, the dilated region fits in a box with $q$ side lengths $O_V(R)$ and the others $O_V(R^2)$. It can be covered by $O_V(R^{d-q})$ ordinary cubes of radius $R$, by invertibility and fixed dimension. Thus its contribution after the same normalization is at most

~~~math
        C_V R^{-d}R^{j\rho}R^{-d}R^{d-q} I(R)+O_g(1)
                      \ll_V R^{j\rho-q}E_4+O_g(1).
~~~

Finally integrate the one-step inequality over the unit cube. Since $W(0)\le\beta^d$ and $W(r)\le W(0)$, this gives

~~~math
     (1-e^{-\omega}) I(1)
             \le 2^d+\int_{1\le\|r\|_\infty\le\beta}M(r)\,dr .
~~~

Use (4) on this shell with $\beta^l\in[R/\beta,R]$. Its image is covered by a bounded number of cubes of radius $R$, so the last integral is $O_V(R^{d-1}E_4)+O_g(1)$ after the Jacobian. This proves the second estimate in (3). In $R^{-d}I(R)$ the inner cube therefore costs at most $O_V(g^{4d-4(d-1)-3})E_4+O_g(1)$. The exponent is $1>0$. Absorb this term and all the terms with $j\ge1$ by the comparison of $E_4$ with $R^{-d}I(R)$. This proves (3).

## Counting suffixes in the vector walk

Let $V_b$ be the contribution to $E_b$ from paths whose final digit is nonzero. Fix an integer $`B_*>10+4d`$. For each $b\ge4$ and some sufficiently large fixed $a>b$ we claim

~~~math
     V_a\ll g^{3-\epsilon/2}E_b+g^{1-\epsilon/8}V_b+g^{B_*}I(1).     \tag{5}
~~~

We give the details of the extension of the [scalar suffix argument](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#counting-the-last-nonzero-digits). Take $L=\lceil(b+2)\ln(1/g)/g\rceil$. Read backwards until retaining $J$ nonzero digits, meeting a gap greater than $L$ between successive nonzero digits, or reaching the start. Here $J$ will be fixed large after $a$. Denote the retained digits in forward order by $a_1,\ldots,a_j$ at positions $1=s_1<\cdots<s_j$ relative to the state $x$ just before the first retained digit. Then $s_{i+1}-s_i\le L$ and

~~~math
          \left\|x+\sum_{i=1}^j a_i\beta^{-s_i}\right\|_\infty
                               \le g^a\beta^{-s_j}.                  \tag{6}
~~~

In particular $`\|x\|_\infty\le C_{J,V}`$. Discard suffix discounts for an upper bound.

**Fewer than $J$ digits with $`\|x\|_\infty\le g^b`$.** One digit cannot work. For two digits both from $`\{\pm v_i\}`$, two different directions have a fixed positive separation from cancellation with the first term of modulus $\beta^{-1}$ in its direction. On the same line the minimum difference of the lengths is at least $\beta^{-1}(1-\beta^{-1})$. If either digit is outside this list the weight is $O_V(g^3)$, and at most one final gap is possible by comparing any nonzero component of the final digit at two different gaps in (6).

For $3\le j<J$ fix the digits and the first $j-3$ gaps. When the last two digits belong to $`\{\pm v_i\}`$ choose a linear functional taking each of them to $1$ or $-1$. This is possible with bounded norm since two distinct lines are independent and the list is finite. After multiplying by $\beta^{s_{j-2}}$, apply the [two-power estimate (5)](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#two-nearly-cancelling-powers) with $\eta=\epsilon/4$ to that projection. For sufficiently large fixed $a$ it gives $O(g^{-\epsilon/4})$ choices of the last two gaps. Increase $a$ by one to absorb the norm of the projection. If either digit is outside the list, allow all $L$ possibilities for the penultimate gap and use uniqueness for the last one. The total weight for fixed $j$ is at most

~~~math
             O_{J,V}\big(L^{j-3}(g^{j-\epsilon/4}+Lg^{j+1})\big)
                           \ll g^{3-\epsilon/2}.
~~~

This gives the $E_b$ term.

**Fewer than $J$ digits with $`\|x\|_\infty>g^b`$.** A previous nonzero digit was followed by $h\ge L$ zeros. Its output $y$ satisfies $x=\beta^h y$ and $`\|y\|_\infty\le g^b`$ for small $g$. At fixed $y$, suffix digits and internal gaps there is at most one $h$ by the separation $(\beta-1)g^b>2g^a$. The total weight is $O_{J,V}(\sum_{j<J,\ j\ge1}g^j L^{j-1})\ll g^{1-\epsilon/8}$. Summing against the states just after the previous nonzero digit gives the $V_b$ term.

**A full suffix of $J$ digits.** Fix a linear functional taking nonzero integer values on every nonzero digit. For instance use successive powers of a sufficiently large integer as its coefficients. The projected digits lie in a fixed finite set of nonzero integers. We will use the following scalar estimate for those integers, for sufficiently large fixed $K$ and $a$, uniformly in $y$,

~~~math
      g^K\#\left\{(l_1,\ldots,l_K)\in[1,L]^K\cap\mathbb Z^K:
           \left|y+\sum_{i=1}^K c_i\beta^{-l_i}\right|\le C_V g^a\right\}
                      \ll g^{B_*+2}.                                \tag{7}
~~~

To check it, a squared sinc majorant bounds the left side by a constant times

~~~math
       g^a\int_0^{g^{-a}}\prod_{i=1}^K
          \left|g\sum_{l=1}^L\exp(\mathrm i r c_i\beta^{-l})\right|\,dr .
~~~

Take $`a>b+B_*+10`$ as well as satisfying the earlier restrictions. Up to $g^{-b-4}$ use the bound $gL$ for each factor. Above this value reverse each sum and split it into blocks of length at most $1/g$. The starting frequencies in absolute value are between $g^{-1/16}$ and $g^{-a-1}$ for small $g$. The [finite geometric sum estimate (3)](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-finite-geometric-sum-estimate) gives $O_{a,b,V}(g^{\delta_{a+1}}\ln(1/g))$ per factor with $\delta_{a+1}>0$. Choose $K$ sufficiently large to get (7).

Take $`J=3(B_*+3)K+2`$. Divide $[1,JL]$ into $J$ intervals of length $L$, assigning the $J-1$ variable positions to intervals. If one contains at least $K$ of them, fix the rest, project (6) and rescale by $\beta$ to the power of the interval's left offset. The tolerance is at most $C_V g^a$. Apply (7), paying at most fixed powers of $\ln(1/g)$ for the other positions after weights. Otherwise we can select $`B_*+2`$ pairwise nonadjacent occupied intervals and one position in each. Fix the others. There is at most one assignment to the selected positions. In the projected equation the first differing term, with larger power $D$, changes by at least $(1-\beta^{-1})D$. The later changes are $O_{J,V}(\beta^{-L}D)$ and the two errors are $O_V(g^a D)$. This is impossible. Each selected position thus contributes a weight factor $O_V(g)$ with no multiplicity loss.

In both cases the suffix weight is $`O(g^{B_*})`$, including the bounded choices of digits and interval assignments. The bounded box of earlier states has mass $O_{J,V}(I(1))$ by the kernels, proving (5).

## Closing the estimate

Take $a_0=4$ and choose $a_1,a_2,a_3$ consecutively in (5), each time with $b=a_{i-1}$. Put $A=a_3$ in (3). We have $E_{a_i}\le E_4\ll E_A+O_g(1)$ and $`g^{B_*}I(1)\ll g^6 E_A+O_g(1)`$. Starting with $V_4\le E_4$, three iterations of (5) give

~~~math
                         V_A\ll g^{3-\epsilon/2} E_A+O_g(1).
~~~

A final zero digit has weight one and expands the preceding state. The starting state contributes one. Thus

~~~math
            (1-e^{-\omega})E_A\le1+V_A .
~~~

Since $\omega=g^{3-\epsilon}$ we obtain $E_A=O_g(1)$ uniformly in $N$. Consequently $`\mu_N(\{0\})\ll_g e^{N\omega}`$. Concatenate any number of words returning separately to zero, then take roots to remove the constant. This proves (2).

## From joint moments to simultaneous bands

We justify the conversion for the general system $V$, which need not have any permutation symmetry. For $w\in[0,\infty)^m$ let $P_V(w)$ be the limiting normalized log integral with coefficient $w_i$ in row $i$. Let $I_V(r)$ be the limiting negative log probability per site of the simultaneous real-part tails at the vector of thresholds $r\in(-\infty,1)^m$. Then

~~~math
               I_V(r)=\sup_{w\ge0}\{w\cdot r-P_V(w)\}.                \tag{8}
~~~

Here are details of existence and duality. First use Haar probability and define the cost by a lower limit. It is finite throughout the indicated region by small boxes on the $d$ free points. The [joining construction for independent orbit segments](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#joining-independent-orbit-segments) works on their product torus. The fixed forms are uniformly continuous in the phases. Thus for any threshold vectors $r_1,r_2$ the upper limit at every vector strictly below $\lambda r_1+(1-\lambda)r_2$ coordinatewise is bounded by the same convex combination of the lower limits. Indeed choose two long lengths approaching the lower limits and join independent segments in these proportions with gaps and errors smaller than the strict margins. Taking $r_1=r$, $r_2$ strictly above $r$ and $\lambda\uparrow1$ gives convergence at $r$. The same comparison just above $r$ gives continuity from above. Increase both threshold vectors slightly and then pass to the limit to obtain convexity. Hence the finite convex cost is continuous throughout the open region.

Lower bounding the integral on each simultaneous tail, and in the other direction dividing $[-1,1]^m$ into small boxes and using their lower corners for tail estimates, gives existence of $P_V$ and $P_V(w)=\sup_r(w\cdot r-I_V(r))$ for $w\ge0$. At any interior $r$ the cost has a supporting slope, necessarily nonnegative coordinatewise by monotonicity. This proves (8). The [prime grid coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#uniform-coupling-to-the-prime-grid) transfers these limits by rounding the $d$ free variables separately. In each form the phase errors are $O_{\theta,V}(1/n)$.

For simultaneous modulus tails the cost at $s\mathbf1$ is also $I_V(s\mathbf1)$. Real tails supply the lower probability bound. For the upper bound take a finite mesh of phases in every coordinate, remove the rotations in the exponential moment by Fourier positivity, and apply (8) before taking the mesh error to zero.

Now let $g=H$. For any $w\ge0$, writing $\bar w$ for its mean, we have

~~~math
          P_V(w)\ge\max\left\{\sum_i B(w_i),\ \sum_i w_i-dH\right\}
                      \ge\max\{m B(\bar w),m\bar w-dH\}.
~~~

The first inequality uses the constant terms and the small boxes, the second convexity. For equal coefficients the reverse bound up to $O_{V,\epsilon}(H^{3-\epsilon})$ follows from (2). Thus in (8) at $s\mathbf1$ it suffices to optimize against the last maximum with that error. The optimizer is $`z_*`$ solving $`z_*-B(z_*)=\rho H`$, since $`B'(z_*)<s`$ for small $H$. We obtain

~~~math
 \begin{aligned}
           I_V(s\mathbf1)
           &=m s z_*-m B(z_*)+O_{V,\epsilon}(H^{3-\epsilon})
           \\ &=d s H-(1-s)\frac{d^2}{4m}H^2
                                +O_{V,\epsilon}(H^{3-\epsilon}).
 \end{aligned}                                                       \tag{9}
~~~

The implied constant works for fixed $s$ and $H$ sufficiently small depending on $s$. Imposing the upper cutoff $\beta_0$ on each modulus preserves this limit. Indeed if one modulus reaches $\beta_0$ while the others reach $s$, using $`z_*`$ on all rows in the rotated moment adds at least $`(\beta_0-s)z_*`$ to the cost lower bound at $s\mathbf1$ furnished by that moment. This exceeds its $O_{V,\epsilon}(H^{3-\epsilon})$ error for small enough $H$. A finite union does not affect exponential rates.

The scalar calculation gives $I_1(s)=sH-(1-s)H^2/4+O_{s,\epsilon}(H^{3-\epsilon})$ by the same optimization with the scalar transition estimate. The normalized logarithm in (1a) tends to $I_V(s\mathbf1)-dI_1(s)$. Subtracting proves (1a) and (1).
