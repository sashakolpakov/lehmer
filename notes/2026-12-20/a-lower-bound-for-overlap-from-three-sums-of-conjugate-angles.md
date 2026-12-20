# A lower bound for overlap from three sums of conjugate angles

## A condition on the angles

Let $\beta$ be a nontorsion algebraic unit, $H=\ln M(\beta)$ sufficiently small and $T=\ln(e/H)$. All angles of conjugates below are in turns. Fix $0<a<1/2$ and constants $c_0>0$, $C_0\ge1$. Suppose there are three lists $B_1,B_2,B_3$ of $q$ points each in $\mathbb R/\mathbb Z$. In **each** list the circular separation is at least $c_0/q$. Suppose $c_0 H\le g\le C_0 H$ and, for every triple from the lists, some conjugate has the form

~~~math
 z=\exp\left(2\pi\mathrm i(\theta_1+\theta_2+\theta_3)
                   +(g/q)(-1+d)\right),
 \qquad \theta_i\in B_i,\qquad |d|\le C_0 T^{-1-a}.                 \tag{1}
~~~

Here $d$ may be complex and may depend on the triple. A conjugate can be used more than once. There is no restriction on $q$. The same hypothesis can instead be imposed on the inverses of the conjugates.

**Theorem.** Choose any $m$ distinct nonnegative integer exponents. Draw two independent ordered lists of $h$ exponents uniformly with replacement. Condition on the sums of the corresponding powers of $\beta$ being equal. If $L$ is the number of distinct exponents common to the lists, then for $0<\rho\le1$,

~~~math
 \boxed{\displaystyle
 \Pr(L\le(1-\rho)h\mid\text{equal sums})
    \le \left[C\left(\frac{h}{mH^2}\right)^{\rho/3}\right]^h
                    \qquad(1\le h\le m).}                           \tag{2}
~~~

In particular the negative log of the conditional probability of disjointness is at least

~~~math
                      \frac h3\ln\frac{mH^2}{h}-O(h).
~~~

This gives exponential suppression up to $h=c mH^2$ for a fixed $c>0$. The constants can depend on $c_0,C_0,a$. The same bound holds at a prime reduction whenever equality at that prime lifts for these lists.

For example, (1) allows just a fixed positive fraction of **consecutive** cells of a rotating grid, with the indicated perturbations. In a grid of size $Q$ take $q$ proportional to $Q$ so that three intervals of $q$ cells sum to a subinterval of the occupied interval. Rescale $g$ by $q/Q$. The lists need not come from a common grid. For instance one can use three intervals in an arithmetic progression of step $\omega$ whenever $j\omega$ has distance at least $c_0/q$ from the integers for $1\le j<q$.

The proof uses all Fourier translates of the angular weights at once. A site then has a known size even when it is nearly invisible to the particular translate used to estimate a character mean. This allows many nonnegligible Fourier coefficients. A version below also allows a diffuse error in the angular distribution, for instance after deleting a positive fraction of the consecutive cells.

## The weighted statement

Index the available conjugates by a finite list, with repetitions allowed, and write

~~~math
     z_b=\exp(2\pi\mathrm i\theta_b+(g/q)(-1+d_b)),
     \qquad |d_b|\le C_0T^{-1-a}.
~~~

Take probability weights $w_b$ on this list, and put $\nu=1/(1+a)$ and $c_j=\sum_b w_b e^{2\pi\mathrm i j\theta_b}$. It suffices to have the following two conditions with fixed constants.

* Every circular interval of length $1/q$ has weight $O(1/q)$.
* There is a splitting $c_j=b_j+e_j$ for all integers $j$ with

~~~math
 \sup_j |e_j|\ll T^{-2-2a},
 \qquad
 \sup_{l\in\mathbb Z}\sum_{j=l}^{l+q-1}
                  (|b_j|^\nu+|e_j|^2)\ll1 .                          \tag{3}
~~~

For Haar characters of the additive group $\mathbb Z[\beta]$, write $y_\xi$ for the angle in radians at a label $\xi$. With $I$ any finite set of nonnegative exponents put

~~~math
  F_I(t)=\mathbb E\exp\left(t\sum_{j\in I}\cos y_{\beta^j}\right),
   \qquad \mathcal P(t)=\lim_{N\to\infty}N^{-1}\ln F_{[0,N)}(t).
~~~

Under the two conditions we prove that for some fixed $c>0$,

~~~math
 \boxed{\displaystyle
  \mathcal P(t)\ll t^2,\qquad
  \ln F_I(t)\le |I|\big(t^2/4+O(t^3/H)\big)
                         \qquad(0\lt t\le cH).}                         \tag{4}
~~~

Reversing the exponents about $\max I$ handles the hypothesis on inverses, since multiplying all labels by a common unit preserves the law.

### Three lists supply the weights

We first record that the interval condition implies, for arbitrary coefficients $|a_b|\le1$,

~~~math
  \sup_{l\in\mathbb Z}
    \sum_{j=l}^{l+q-1}
       \left|\sum_b w_b a_b e^{2\pi\mathrm i j\theta_b}\right|^2\ll1. \tag{5}
~~~

Indeed majorize the block by twice the triangular weights centered at $l$ of radius $2q$. On expanding the squares, the absolute kernel for each difference $x$ of angles is at most $`Cq/(1+q^2\|x\|^2)`$ by the squared geometric sum, using distance to the nearest integer. Its weighted sum in the second angle is bounded by summing intervals of length $1/q$ away from the first angle. This proves (5).

Under (1) give each triple mass $q^{-3}$. Each list with the uniform measure satisfies the interval condition by separation, hence so does their convolution. Its Fourier coefficient $c_j$ is the product of the three corresponding coefficients $c_{i,j}$. Since $3\nu>2$ and $|c_{i,j}|\le1$, Hölder and (5) give

~~~math
      \sum_{j=l}^{l+q-1}|c_j|^\nu
        \le \prod_{i=1}^3
              \left(\sum_{j=l}^{l+q-1}|c_{i,j}|^2\right)^{1/3}
        \ll1 .
~~~

Thus (3) holds with $e_j=0$.

## Measuring labels with all translates

Take the compact closure $\mathcal C$ of the tuples $(e^{-2\pi\mathrm i s\theta_b})_b$ for integers $s$. For $\psi\in\mathcal C$ use the complex additive map and seminorm

~~~math
     U_\psi(\xi)=\sum_b w_b\psi_b\,\xi(z_b),\qquad
     R(\xi)=\max_{\psi\in\mathcal C}|U_\psi(\xi)|.
~~~

Here $\xi(z_b)$ is the corresponding algebraic embedding. We have $R(1)=1$. Put $u_j=gj/q$. Since multiplying the tuples by $(e^{2\pi\mathrm i j\theta_b})_b$ preserves $\mathcal C$,

~~~math
   R(\beta^j)=r(u_j),\qquad
   r(u)=e^{-u}\max_{\psi\in\mathcal C}
                       \left|\sum_b w_b\psi_b e^{u d_b}\right| .      \tag{6}
~~~

For $0\le u\le 10\ln T$, $r(u)\asymp e^{-u}$, and for $0\le u<v\le10\ln T$,

~~~math
             (v-u)/2\le\ln(r(u)/r(v))\le2(v-u).
~~~

Indeed with $\eta=C_0 T^{-1-a}$ the maximum after removing $e^{-u}$ lies between $2-e^{u\eta}$ and $e^{u\eta}$ by testing the all-ones tuple. It is Lipschitz with constant $\eta e^{10\eta\ln T}=o(1)$ by the same bound for each tuple. For all $u\ge0$ use $r(u)\le e^{-(1-\eta)u}\le1$.

Fix any one $\psi$. Write

~~~math
  U_\psi(\beta^j)= e^{-u_j}(B_j+E_j)+L_j,\qquad
  L_j=e^{-u_j}\sum_b w_b\psi_b e^{2\pi\mathrm i j\theta_b}
                                                (e^{u_j d_b}-1).
~~~

The sequence $B_j+E_j$ consists of the Fourier coefficients of the weights $w_b\psi_b$ at the integers. It inherits (3) by taking a pointwise convergent subsequence of the integer translates of both parts, using the bounded entries and a diagonal choice. Moreover

~~~math
                   H\sum_{j\ge0}|L_j|^2\ll\eta^2 .                   \tag{7}
~~~

In fact on $kq\le j<(k+1)q$ expand $e^{u_j d_b}-1$ in positive powers. The triangle inequality for the block Euclidean norm and (5) with coefficients $\psi_b(d_b/\eta)^l$ bound that norm by

~~~math
            C e^{-kg}(e^{(k+1)g\eta}-1)
               \ll (k+1)g\eta e^{-kg/2}.
~~~

Square and sum using $g\asymp H$ to get (7). In particular $H\sum_{j\ge0}|U_\psi(\beta^j)|^2\ll1$ by (3). All estimates are uniform over the chosen translate.

## The estimate for a single label

For a finite set $A$ of positive integers use the probability density proportional to the integrand in $F_A(t)$ and write $Q(\xi)$ for its mean of $\cos y_\xi$. Write

~~~math
       p(\lambda)=\mathcal P(\lambda H)/H,\qquad
       M(\lambda)=p'_+(\lambda),\qquad t=\lambda H .
~~~

We use the [character estimates (2)–(3)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). In particular $p$ is convex, $0\le M\le1$, $0\le Q(\xi)\le M(\lambda)$ for $\xi\ne0$ and

~~~math
           p(\lambda)\le\lambda\sup_A Q(1)+H\lambda^2/2.             \tag{8}
~~~

Fix $S_0\le S\le2T$, with $S_0$ sufficiently large, and suppose

~~~math
 M(\lambda_*)\le S^{-10},\qquad
 0<\lambda\le\mu=\lambda_*/\cosh(C_1 S^{-a}),\quad
 \lambda_*\le\lambda_0,
~~~

where $C_1$ is sufficiently large and $\lambda_0>0$ sufficiently small. Put $D=S^{-1-a}$, $\sigma=(1+\nu)/2$ and

~~~math
 f(y)=\min(1,(D/y)^\sigma),\qquad f(0)=1.
~~~

We claim

~~~math
                 Q(1)\ll \lambda(M(\lambda)/S+H)+e^{-2S}.           \tag{9}
~~~

Set $W$ to the maximum of $M(\lambda)$, $H D^{-\sigma}$, $e^{-2S}$ and $\sup_{\xi\ne0}Q(\xi)/f(R(\xi))$. This is finite. For $y=R(\xi)>0$ choose a maximizing $\psi$ and let $\ell$ be the real part of $U_\psi$ after rotation, so $\ell(\xi)=y$. With $v_j=\ell(\beta^j)$ the [finite translation bound (6)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-capped-inequality) gives $Q(\xi)\ll_A t/y^2$ since $|v_j|\le1$.

Assume $y>D$. Partition $A$ according to which of $e^{-u_j}|B_j|,e^{-u_j}|E_j|,|L_j|$ is largest, breaking ties arbitrarily. For $u_j>10\ln T$ put the site in the last part regardless. Call these parts $J,E,L$ respectively. Then

~~~math
   |v_j|\le 3 e^{-u_j}|B_j|\ (j\in J),\qquad
   \sup_{j\in E}|v_j|\ll S^{-2-2a},\qquad
                  H\sum_{j\in L}v_j^2\ll D^2.                       \tag{10}
~~~

The last bound uses (7) and the block estimates (3) beyond $10\ln T$.

Apply [partial translation (1)](translating-only-some-sites-in-the-sparse-pressure.md#a-translation-and-a-tail-bound-at-any-character) with the translated sites $J\cup L$ and the unshifted part $E$, taking $s=8S/D$. The maximum of $s|v_j|$ on $E$ is at most $C_1 S^{-a}$. Thus $M(\lambda\cosh(s\sup_E|v_j|))\le S^{-10}$, with empty supremum taken as zero. The positive correction to the tail exponent is $O(\lambda s^2 S^{-10})=o(1)$ by the total squared norm bound. As $sy/2=4Sy/D$, this gives

~~~math
 Q(\xi)\ll e^{-2S}f(y)+t\sum_{j\in J\cup L}\min(1,v_j^2/y^2)
   \left[Q(\beta^j)+\sum_{\pm} Q(\xi\pm\beta^j)\right].              \tag{11}
~~~

A zero neighbor can occur for at most one sign and one site by nontorsion. It costs $O(\lambda H)$ and requires $y\le1$, so is absorbed by $O(\lambda W f(y))$. The other $L$ terms cost $O(\lambda M(\lambda)D^2/y^2)$ by (10). This too is $O(\lambda W f(y))$.

### Sites on a different radial scale

For $j\in J$ write $r_j=r(u_j)$. The reverse triangle inequality bounds every nonzero neighbor mean by $W f(|y-r_j|)$, and we have $Q(\beta^j)\le W f(r_j)$. If $r_j<y/2$ or $r_j>2y$ the entire bracket thus costs $O(W f(r_j))$. In the latter case the cap is essential. On a block $kq\le j<(k+1)q$ meeting $J$ set $z=e^{-kg}$. We have $r_j\asymp z$ there and, using (3) and (10),

~~~math
 \sum_{j\in J\cap[kq,(k+1)q)}\min(1,v_j^2/y^2)
           \ll \min\big((z/y)^2,(z/y)^\nu\big).
~~~

Here the bound with exponent two follows from that with $\nu$ on the block coefficients since each $|B_j|$ is bounded. As $f(r_j)\ll f(y)(y/z)^\sigma$, the cost relative to $W f(y)$ after multiplication by $H$ and summation over blocks is at most a constant times

~~~math
          H\sum_{k\ge0}\min\big((z/y)^{2-\sigma},
                                          (z/y)^{\nu-\sigma}\big)
                  \ll1 .
~~~

This uses $\nu<\sigma<1$, $g\asymp H$ and the geometric spacing of $z$. The known radial size $r_j$ in (6) is important here. A small value of $|B_j|$ lowers the cap without increasing the bound for $Q(\beta^j)$.

### Sites at comparable radius

In $y/2\le r_j\le2y$ the cap is $O(|B_j|^2)$ with bounded sum per block. The total number of intersected blocks is $O(1/g)$ by monotonicity in (6). It remains to treat $|r_j-y|\le y/2$ in the neighbor term. For $0<u\le1/2$, the allowed range $|r_j-y|\le uy$ has length $O(u)$ in $u_j$, so

~~~math
       H\sum_{\substack{j\in J\\ |r_j-y|\le uy}}
                    \min(1,v_j^2/y^2)\ll u+H.
~~~

Integrate the superlevel sets of $f(|r_j-y|)$ on this range. Through level $2^\sigma f(y)$ the cost is $O(f(y))$. Above that level, up to one, use $u=(D/y)v^{-1/\sigma}$ at level $v$. Since $\sigma<1$, the integral costs at most

~~~math
        C\left(H+\frac D y\int_{2^\sigma f(y)}^1
                           v^{-1/\sigma}\,dv\right)\ll H+f(y)
~~~

when the interval is nonempty. The middle range requires $y\le2$, and hence $H\ll f(y)$ since $S\le2T$. This proves that the $J$ contribution to (11) is $O(\lambda W f(y))$.

Consequently $Q(\xi)/f(y)\ll\lambda W+e^{-2S}$ for $y>D$. For $y\le D$ and $\xi\ne0$ use $M(\lambda)$. Choosing $\lambda_0$ small enough to absorb the term proportional to $W$ gives $W\ll M(\lambda)+H D^{-\sigma}+e^{-2S}$. Applying (11) at $y=1$ now proves (9), since $D^\sigma\le D^\nu=1/S$.

## From one scale to the list bound

For completeness, (8) and (9) give

~~~math
    p(\lambda)\le K\lambda^2\big(M(\lambda)/S+H\big)
                                  +K\lambda e^{-2S}
                           \qquad(0<\lambda\le\mu).                  \tag{12}
~~~

This is the [scale estimate (5)](translating-only-some-sites-in-the-sparse-pressure.md#one-scale) with exponent $10>5+2a$. Start at $S_0$ and take a sufficiently small fixed $`\lambda_*=\lambda_0`$ that $M(\lambda_0)\le S_0^{-10}$ for small $H$ by convexity and the [inverse cube bound (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound). While $S<T$, replace $`\lambda_*`$ by $\mu/(1+S^{-1/2})$ and double $S$. Indeed the derivative at that new argument is at most

~~~math
  \frac{p(\mu)}{\mu-\mu/(1+S^{-1/2})}
        \ll S^{1/2}(S^{-11}+H+e^{-2S})\le(2S)^{-10}
~~~

for sufficiently large $S_0$ because $H=e^{1-T}\le e^{1-S}$. The accumulated decrease in $`\ln\lambda_*`$ is bounded by the sum of $O(S^{-1/2}+S^{-2a})$ over the doubling sequence. Thus when $T\le S<2T$, (12) holds on a fixed interval $(0,u]$. Decrease $u$ so $Ku\le1$. For a sufficiently large fixed $K_2$, the function $R=p-K_2 H$ satisfies $R\le K\lambda^2 R'/S$ almost everywhere on $[u/2,u]$. The integrating factor $e^{S/(K\lambda)}$ gives

~~~math
        p(u/2)\le K_2H+p(u)e^{-S/(Ku)}\ll H.
~~~

Convexity gives $M(\lambda)\ll H$ for $0<\lambda\le u/4$. Use the full finite translation bound at $1$ with the maximizing functional from (6). All neighbors are nonzero, and $H\sum v_j^2\ll1$. Therefore $Q(1)\ll\lambda M(\lambda)$. By (8) we get $p(\lambda)\ll H\lambda^2$, proving the pressure estimate in (4).

On a shorter interval $M(\lambda)\ll H\lambda$ by convexity. Insert the sites of $I$ from right to left, translating the new site to zero each time. The log increment is at most

~~~math
        t Q(1)+t^2(1+Q(2))/4+O(t^3)\le t^2/4+O(t^3/H),
~~~

since $Q(2)\le M(\lambda)$ and $Q(1)\ll\lambda M(\lambda)$. This proves (4). The [marked product estimate and optimization](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#equal-lists) now apply directly, giving (2).

## Deletions from the grid

Here is an application of the error part of (3). Start with the triple weights on $q$-grid cells, now allowing the sizes of the three separated lists to be between $c_1 q$ and $q$ for fixed $c_1>0$. This only changes constants in (5) and the triple estimate. Give each occupied cell its total weight $w_b$, at most $C/q$. Select each cell independently with a fixed probability $\delta>0$ and renormalize the surviving weights. For $q\ge T^{5+4a}$, with probability tending to one the angle condition for the new weights holds with the same exponents. Thus (2) follows if conjugates as in (1) are present just at the retained cells.

Indeed, before renormalization the weighted Fourier coefficients differ from $\delta c_j$ by $O(\sqrt{\ln q/q})$ simultaneously at all residues $j$ with probability tending to one. This follows by the Hoeffding inequality on real and imaginary parts using $\sum w_b^2\ll1/q$, and a union bound. At zero this shows that the normalizing factor stays bounded away from zero. After normalization the difference from $c_j$ has supremum $O(\sqrt{\ln q/q})=O(T^{-2-2a})$ and bounded squared sum over each period by Parseval, since all the weights are $O(1/q)$. Use this difference for $e_j$ in (3).

The theorem does not show that an arbitrary unit of small positive log measure has such angles. It also does not give the required disjointness estimate throughout all $h=o(m)$.
