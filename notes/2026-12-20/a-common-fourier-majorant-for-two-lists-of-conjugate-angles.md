# A common Fourier majorant for two lists of conjugate angles

## A larger range of exponential suppression

Let $\beta$ be a nontorsion algebraic unit with sufficiently small log Mahler measure $H$. Put

~~~math
 T=\ln(e/H),\qquad J=\ln(eT),\qquad K=\frac{J}{\ln(eJ)} .
~~~

Use two lists of $q$ angles each, in turns, separated **within each list** by at least $c_0/q$ on the circle. Assume that for every pair $(s,t)$ from the lists some conjugate of $\beta$ is of the form

~~~math
              \exp(2\pi\mathrm i(s+t)+(g/q)(-1+d)),
              \qquad g\asymp H,\quad |d|\ll1/T.                     \tag{1}
~~~

The number $g$ is common to all pairs. The error $d$ may be complex and depend on the pair. Repeated use of the same conjugate is allowed. One may use $\beta^{-1}$ instead.

**Theorem.** Take any $m$ distinct nonnegative exponents. Draw two independent lists of $h$ exponents uniformly with replacement and condition on equality of their sums of powers of $\beta$. Let $L$ count the distinct exponents occurring in both lists. For $1\le h\le m$, $Y=h/(mH^2)$ and $0<\rho\le1$,

~~~math
 \boxed{\displaystyle
  \Pr(L\le(1-\rho)h\mid\text{equal sums})
        \le\left[C\max(Y^{1/3},Y K^2)^\rho\right]^h .}             \tag{2}
~~~

The constants may depend on the fixed bounds in the hypotheses. The estimate carries over to prime reductions whenever the equalities in question lift. The [transfer without individual lifts](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#transfer-to-prime-cycles-without-lifting-individual-returns) also applies, since the proof gives the required exponential moment estimate.

In particular, for some fixed $c>0$ the probability of disjointness is exponentially small in $h$ through

~~~math
               h\le c mH^2\frac{\ln^2(eJ)}{J^2}.
~~~

This gains a factor $\ln^2(eJ)$ in the length over the [two-list estimate](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#a-continuous-range-of-improvements). It retains the allowed error $O(1/T)$ in (1).

### The full exponent-one hypothesis

More generally, (2) holds under the absolute-sum hypothesis (1) at exponent one of that estimate. Write $e(x)=\exp(2\pi\mathrm i x)$. Suppose there are conjugates

~~~math
      z_b=e(\theta_b)\exp((g/q)(-1+d_b)),\qquad |d_b|\ll1/T,
~~~

with nonnegative weights $w_b$ summing to one. Assume each interval of length $1/q$ has weight $O(1/q)$ and

~~~math
       c_j=\sum_b w_b e(j\theta_b),\qquad
       \sup_{l\in\mathbb Z}\sum_{j=l}^{l+q-1}|c_j|\ll1.             \tag{3}
~~~

For (1), assign the uniform product weights to the pairs. The interval condition follows by fixing one entry at a time. The Fourier coefficients are products of those of the two lists, so Cauchy–Schwarz and the [block square bound (5)](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#three-lists-supply-the-weights) give (3).

The point of the proof is to change the weights and adjust the angles by $O(H/(qT))$. After this change the Fourier coefficients on every block are dominated by **the same list** of bounded total mass. This permits summation in the radial variable separately at each amplitude.

## Finding a progression carrying positive mass

Put $N=\lceil qT/H\rceil$. Spread the mass at $\theta_b$ linearly between the two bracketing bins of the grid $a/N$, $a\in\mathbb Z/N\mathbb Z$, giving probabilities $p_a$. More precisely the fraction assigned to $a$ is $`(1-N\|\theta_b-a/N\|)_+`$ with distance to the nearest integer. Define

~~~math
           P_j=\sum_{a\bmod N}p_a e(ja/N).
~~~

The elementary Fourier series of the triangular weight gives

~~~math
 P_j=\sum_{v\equiv j\bmod N}
           c_v\left(\frac{\sin(\pi v/N)}{\pi v/N}\right)^2,\qquad
                \sum_{j\bmod N}|P_j|\ll N/q .                      \tag{4}
~~~

Indeed the periodic tent centered at zero has coefficients $N^{-1}$ times these squared sinc values, using one for the ratio at zero, by convolution of two interval indicators. Sum its translates against $e(ja/N)$ for the identity. Each interval of $N$ consecutive indices contributes $O(N/q)$ in absolute $c_v$ by (3), and the multiplier decays quadratically in the block index.

The interval condition implies $p_a\ll1/q$. Also there are $O(q)$ occupied bins. Every distinct conjugate used has $-\ln|z_b|$ at least $g/(2q)$, and the sum of $-\ln|z_b|$ over distinct contracting conjugates is $H$ by the unit condition. All angles assigned to one conjugate differ from its argument in turns by $O(H/(qT))=O(1/N)$. Thus each conjugate contributes to boundedly many bins.

By Parseval and Hölder,

~~~math
     \sum_j |P_j|^2=N\sum_a p_a^2\gg N/q,\qquad
     \sum_j |P_j|^4
         \ge\frac{(\sum_j|P_j|^2)^3}{(\sum_j|P_j|)^2}\gg N/q.
~~~

Here the Fourier sums are over one period. Consequently

~~~math
         \sum_{a+b=c+d\bmod N}p_a p_b p_c p_d\gg1/q.
~~~

Restrict to bins of weight at least $\delta/q$ with sufficiently small fixed $\delta>0$. The discarded sum is at most $4\delta/q$, since fixing three entries determines the fourth. The ordinary additive energy of the remaining set is $\gg q^3$ by the upper bound on the individual weights.

By [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) there is a subset $A$ of these heavy bins with $|A|\gg q$ and $|A-A|\ll q$. The [small difference argument](../2026-12-18/from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) gives $|A+A|\ll q$. On lifting to integer representatives in $[0,N)$ the size of the sumset increases at most twofold. Hence [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) in the integers puts the bins of $A$ in a progression of bounded rank $r$, which we write modulo $N$ as

~~~math
       a(n)=a_0+\sum_{i=1}^r n_i v_i\bmod N,\qquad
        |n_i|\le L_i,\qquad L_i\ge1,\qquad \prod_i L_i\ll q.         \tag{5}
~~~

We can take the $L_i$ integral by enclosing the progression in a symmetric box about its offset. An extra coordinate of length one and generator zero is harmless in rank zero.

## Reweighting and the common majorant

For $n\in\mathbb Z^r$ put

~~~math
   b(n)=\prod_i(1-|n_i|/(2L_i))_+,\qquad
   W=\sum_n b(n)p_{a(n)},\qquad
   w'_n=b(n)p_{a(n)}/W.
~~~

Then $W\asymp1$. For the lower bound use one representation per element of $A$ in (5), on which $b(n)\ge2^{-r}$. For the upper bound, each bin has bounded multiplicity even in the enlarged box $|n_i|\le2L_i$. Indeed add all representatives there of one bin to the chosen representatives of $A$. For different elements of $A$ the resulting sums of vectors have distinct images modulo $N$, and for a fixed element translation is injective. All sums lie in $|n_i|\le3L_i$, of cardinality $O(q)$. Dividing by $|A|$ proves the claim.

Use the angles $a(n)/N$ with weights $w'_n$. Their measure still gives weight $O(1/q)$ to each interval of length $1/q$ by bounded multiplicity and the rounding error. At each occupied bin choose any conjugate that contributed to it, allowing repetitions. Changing the angle to the bin center costs $O(q/(Ng))=O(1/T)$ in the complex error $d_b$.

Write $\gamma=(v_i/N)_{i=1}^r$, and on the $r$-torus put

~~~math
        F(x)=\sum_n w'_n e(n\cdot x),\qquad
        \sum_n w'_n e(ja(n)/N)=e(ja_0/N) F(j\gamma).
~~~

Partition each coordinate circle into $C_r L_i$ equal intervals, with $C_r$ a sufficiently large integer depending only on $r$. For each product box $B$ put $a_B=\sup_{x\in B}|F(x)|$. We have

~~~math
             \boxed{\displaystyle\sum_B a_B\ll1.}                   \tag{6}
~~~

Indeed write $\mathcal K_m(t)=m^{-1}|\sum_{l=0}^{m-1} e(lt)|^2$. Fourier inversion for the bin weights gives

~~~math
       F(x)=\frac1{NW}\sum_{j\bmod N} P_j e(-ja_0/N)
                        \prod_i\mathcal K_{2L_i}(x_i-j\gamma_i).
~~~

For each coordinate the sum of suprema of any translate of $\mathcal K_{2L_i}$ over its intervals is $O_r(L_i)$, by the bound $`C L_i/(1+L_i^2\|t\|^2)`$. Multiply these estimates and use (4) and (5) to obtain (6).

Each block of $q$ successive integers $j$ visits any given box at most $O(1)$ times under $j\mapsto j\gamma$. Indeed fix one visit $j_0$. For every other visit the phases $e((j-j_0)a/N)$ for $a\in A$ are within $2\pi r/C_r$ of one common phase by (5). The Fourier coefficient of the uniform probability on $A/N$ at $j-j_0$ therefore has modulus at least $1/2$. That probability satisfies the interval condition since each of its bins has $p_a\ge\delta/q$ and $|A|\gg q$. The [block square bound (5)](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#three-lists-supply-the-weights) proves the visit bound.

Consequently for any integer translate of the new Fourier sequence and any increasing nonnegative function $\Phi$ on $[0,1]$,

~~~math
       \sum_{j=l}^{l+q-1}\Phi\big(|F((j+s)\gamma)|\big)
                     \ll\sum_B\Phi(a_B)\qquad(l,s\in\mathbb Z).      \tag{7}
~~~

The right hand side is independent of the block and the translate.

## The two radial sums

Use the [translated functionals and character means](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#bounding-all-translates-of-one-projection) with the new representation. Explicitly, $U_\psi(\xi)$ is the weighted mean of the corresponding embeddings of $\xi\in\mathbb Z[\beta]$, with each embedding multiplied by $\psi_n=e(sa(n)/N)$ for some integer $s$. The set of translates is finite. Set $R(\xi)=\max_\psi |U_\psi(\xi)|$. Then $R(1)=1$. Put $u_j=gj/q$ and $r_j=R(\beta^j)$. For each fixed $\psi$,

~~~math
     U_\psi(\beta^j)=e^{-u_j}B_j+E_j,\qquad
     |B_j|=|F((j+s)\gamma)|\quad(u_j\le10\ln T),
       \qquad H\sum_{j\ge0}|E_j|^2\ll T^{-2}.                       \tag{8}
~~~

Here $B_j$ is the translated Fourier coefficient, set to zero beyond the indicated cutoff. The squared error estimate is exactly [estimate (3)](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#bounding-all-translates-of-one-projection), applicable since (6)–(7) give the block bound with exponent one. Also $0\le r_j\le1$, and through the cutoff $r_j=r(u_j)\asymp e^{-u_j}$ with the negative log of $r$ increasing with slopes between $1/2$ and $2$.

Use the parameters

~~~math
    D=\frac1{T\sqrt K},\qquad \sigma=1-\frac{\ln(eK)}{3J},\qquad
             f(y)=\min(1,(D/y)^\sigma),\qquad f(0)=1 .
~~~

For sufficiently large $T$ we have $1/2\le\sigma<1$ and

~~~math
        (1-\sigma)^{-1}\ll K,\qquad
        D^{-(1-\sigma)}\ll\sqrt K,\qquad D^\sigma\ll1/T.              \tag{9}
~~~

Indeed $\ln(eK)\sim\ln(eJ)$ and $\ln(1/D)\sim J$. The choice of $D$ here changes the comparison function, while the squared error in (8) remains $O(T^{-2})=O(KD^2)$.

For $y>D$ put $\tau_j(y)=\min(1,e^{-2u_j}|B_j|^2/y^2)$. We claim

~~~math
 \boxed{\displaystyle
     H\sum_{j\ge0} \tau_j(y)
        \big(f(r_j)+f(|y-r_j|)\big)\ll K f(y).}                      \tag{10}
~~~

Only the sites up to the cutoff contribute.

### Different radii

On the sites $r_j<y/2$ or $r_j>2y$, the bracket is $O(f(r_j))$. For $kq\le j<(k+1)q$ put $z_k=e^{-kg}$, so $r_j\asymp z_k$ and $f(r_j)\ll f(y)(y/z_k)^\sigma$. Apply (7) on each block with $\Phi(a)=\min(1,(az_k/y)^2)$ and then sum in $k$ first for each $a=a_B$. The normalized contribution relative to $f(y)$ for that box is bounded up to constants by

~~~math
  H\sum_{k\ge0}\min(1,(a z_k/y)^2)(y/z_k)^\sigma
                          \ll a D^{\sigma-1}.                       \tag{11}
~~~

In fact for $a\ge y$, split at $z_k=y/a$. The two geometric sums cost $O(a^\sigma)$ since $g\asymp H$, $\sigma\ge1/2$ and $2-\sigma\ge1$. This is $O(a D^{\sigma-1})$. For $a<y$, the sum is $O(a^2 y^{\sigma-2})\ll a D^{\sigma-1}$. Summing (11) by (6) costs only $O(\sqrt K)$ by (9). A separate absolute sum bound for each block would not give (11).

### Comparable radii

For $y/2\le r_j\le2y$ the cap is $O(|B_j|^2)$ with bounded sum per block. There are $O(1/g)$ intersected blocks by the slope bound in (8). For $0<v\le1/2$,

~~~math
          H\sum_{|r_j-y|\le vy}\tau_j(y)\ll v+H
~~~

because $u_j$ ranges over an interval of length $O(v)$ and each block has length $g$ in this variable. Thus the $f(r_j)$ term and all terms where $|y-r_j|\ge y/2$ cost $O(f(y))$ after normalization by $H$. For the remaining terms integrate the superlevel sets of $f(|y-r_j|)$. Up to level $2^\sigma f(y)$ use the whole comparable range. Above that level use $v=(D/y)t^{-1/\sigma}$ at level $t$. This gives the upper bound

~~~math
       C\left(f(y)+H+\frac Dy\int_{f(y)}^1 t^{-1/\sigma}\,dt\right)
          \ll H+\frac{f(y)}{1-\sigma}\ll K f(y).
~~~

Here $y\le2$, so $H\ll f(y)$, and (9) controls the integral's loss. This proves (10).

## Closing the estimate on the overlap

For each finite set $I$ of positive integers use the Haar characters of $\mathbb Z[\beta]$ tilted by

~~~math
          \exp\left(t\sum_{j\in I}\cos y_{\beta^j}\right),
                         \qquad t=\lambda H ,
~~~

where $y_\xi$ is the character angle in radians at $\xi$. Write $Q(\xi)$ for the tilted cosine mean, $\mathcal P(t)$ for the limiting log integral per site on consecutive intervals, $p(\lambda)=\mathcal P(\lambda H)/H$ and $`M=p'_+(\lambda)`$. The [character and boundary bounds](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) give

~~~math
    0\le Q(\xi)\le M\le1\quad(\xi\ne0),\qquad
    p(\lambda)\le\lambda\sup_I Q(1)+H\lambda^2/2 .
~~~

Let $V$ be the largest of $M$, $HD^{-\sigma}$ and $\sup_{\xi\ne0}Q(\xi)/f(R(\xi))$. For $y=R(\xi)>0$ choose a maximizing translate $\psi$. With the rotated real part $\ell$ of $U_\psi$ satisfying $\ell(\xi)=y$, the [capped translation bound (5)](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#balancing-the-two-losses) gives

~~~math
 Q(\xi)\ll \lambda H \sum_{j\in I}\min(1,|\ell(\beta^j)/y|^2)
               \big[Q(\beta^j)+Q(\xi+\beta^j)+Q(\xi-\beta^j)\big].
~~~

In particular $V$ is finite since $I$ is finite and $\sigma<2$. Assume $y>D$. A zero neighbor can occur at most once by nontorsion and requires $y\le1$. Its cost $O(\lambda H)$ is therefore $O(\lambda V f(y))$. The cap is at most $2\tau_j(y)+2|E_j|^2/y^2$. For nonzero terms the error part costs

~~~math
        O(\lambda M T^{-2}/y^2)=O(\lambda K V f(y))
~~~

by (8) and $T^{-2}=KD^2$. Use $Q(\beta^j)\le V f(r_j)$ and the reverse triangle inequality $R(\xi\pm\beta^j)\ge|y-r_j|$ in the remaining terms. Estimate (10) now gives $Q(\xi)\ll\lambda K V f(y)$. For $y\le D$ and $\xi\ne0$ use $Q(\xi)\le M$. Taking $0<\lambda\le c/K$ with $c$ sufficiently small yields $V=\max(M,HD^{-\sigma})$. At $y=1$ we get by (9)

~~~math
       Q(1)\ll\lambda K(M/T+H),\qquad
       p(\lambda)\ll\lambda^2 K\big(p'_+(\lambda)/T+H\big).
~~~

These are the same inequalities used in [the passage from pressure to individual counts](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#from-pressure-to-individual-counts) with our smaller $K$. All its remaining inputs hold here, in particular $H\sum_{j\ge0}|\ell(\beta^j)|^2\ll1$ by (6)–(8). The integrating factor there gives $M\ll H$ up to a smaller constant times $1/K$. Inserting sites one at a time then gives the log integral bound $m(t^2/4+O(t^3/H))$ for $t\le c' H/K$, and the marked product estimate with $t$ proportional to $H\min(Y^{1/3},1/K)$ proves (2).

The comparison still loses an unbounded factor $K$ in the activity. Removing it at exponent one and treating arbitrary conjugate angles remain open.
