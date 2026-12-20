# Rounding in the projected torus for binary expansion

We compare the sumsets of two masks at the original digit caps. In particular the starting positions and the added positions can be disjoint. For a binary addition the numerator in the volume comparison uses the projected segments of the added mask. The denominator uses the starting mask and a small enlargement. This permits a bound even if the added mask by itself has deficient rank.

## A finite inequality

Let $p$ be prime and let $x_i\in\mathbb F_p$ for $1\le i\le n$. Assume an injective additive map $\phi$ into $\mathbb T=\mathbb R^d/\Gamma$, where $\Gamma$ is a full lattice, with $\phi(x_i)=a_i\bmod\Gamma$. Suppose the columns have the normalization

~~~math
       a_i=\omega_i u_i,\qquad \omega_i>0,\qquad
       \|u_i\|_2=1,\qquad \sum_i\omega_i u_i u_i^{\mathsf T}=I_d .
~~~

Write $\gamma=\max_i\omega_i$, $B_2$ for the Euclidean unit ball and $N(H)=|\Gamma\cap H|$. For nonnegative weights $v$ write

~~~math
       K_v=\sum_i[-v_i a_i/2,v_i a_i/2],\qquad K=K_{\mathbf1},\qquad
       J(v)=\left(\frac{\mathop{\mathrm{vol}}K_v}{\mathop{\mathrm{vol}}K}\right)^{1/d}.
~~~

Fix integers $b,j\ge1$ and integer caps $0\le b_i\le b$, $0\le c_i\le j$. Put $v_i=b_i/b$, $w_i=c_i/j$ and

~~~math
       A(v;b)=\sum_i[0,b_i]_{\mathbb Z}x_i,\qquad
       A(w;j)=\sum_i[0,c_i]_{\mathbb Z}x_i .
~~~

Let $h,l\ge1$ be integers with $p\nmid l$, and set $r=hj/b$, $R=lb$. Use parameters $\epsilon>0$, $\delta\ge0$, $\lambda\ge3\epsilon$ such that $\theta<1$, where

~~~math
     \theta=\frac{r\delta+\gamma/(2b)}{\epsilon},\qquad
     \eta=\frac1d\ln
        \frac{N\big(2R(K_v+rK_w+(3\epsilon+r\delta)K+
                                    \epsilon\sqrt d\,B_2)\big)}
             {N(2\epsilon R K)} .
~~~

**Theorem.** For every nonempty $Y\subseteq A(v;b)$, with an absolute constant $C$,

~~~math
 \boxed{\displaystyle
    \frac h d\ln\frac{|Y+A(w;j)|}{|Y|}
       \ge \ln\left(1+
             \frac{r J(w+\delta\mathbf1)}
                  {\exp(C(\epsilon/\lambda)^{2/3})J(v+\lambda\mathbf1)}\right)
               +\ln(1-\theta)-\eta .}                                 \tag{1}
~~~

In $\eta$ one may replace $K_v+rK_w$ by the larger $(1+r)K$. One can replace the denominator inside the logarithm of (1) by the more precise quantity

~~~math
         V=\left(\frac{\mathop{\mathrm{vol}}
               (K_v+3\epsilon K+\epsilon\sqrt d\,B_2)}
                             {\mathop{\mathrm{vol}}K}\right)^{1/d}.        \tag{2}
~~~

The positive weights in (1) allow the volumes to be estimated by [resampling a basis on a random mask](resampling-one-basis-to-control-volumes-on-random-masks.md#a-concentration-estimate-for-blocks). No randomness of the masks is used in the proof.

## A minimizing set and continuous translates

Write $B=A(w;j)$. Take a nonempty $Z\subseteq A(v;b)$ minimizing $\kappa=|Z+B|/|Z|$. Then $|Z'+B|\ge\kappa|Z'|$ for every $Z'\subseteq Z$. In $\mathbb T$ put $Z_0=l\cdot\phi(Z)$ and $B_0=l\cdot\phi(B)$, using the dot for scalar multiplication. This map from the prime field is injective, so the same minimal expansion property holds there.

Write $|S|_{\mathbb T}$ for volume on the torus and $h B_0$ for the sum of $h$ copies. For every compact $S$ in the torus,

~~~math
             |Z_0+S+hB_0|_{\mathbb T}
                             \le\kappa^h |Z_0+S|_{\mathbb T}.           \tag{3}
~~~

Indeed in any coset of the finite group $\phi(\mathbb F_p)$, the intersection with $Z_0+S$ is a finite union of translates of $Z_0$. Adding $B_0$ expands such a union by at most the factor $\kappa$. Adjoin the translates one at a time. If a part of size $s$ of the next translate is already covered then its enlargement, of size at least $\kappa s$, is already covered after addition. Thus the increase is at most $\kappa(|Z_0|-s)$. This proves the assertion on the coset. Integrate over cosets, equivalently average their counting functions against uniform torus measure. Iterating with $S+iB_0$ in place of $S$ proves (3).

## Rounding a point using at most d fractional digits

Let $\pi:\mathbb R^d\to\mathbb T$ be the quotient map. Consider the body
$Q=\sum_i[0,hc_i]a_i$.
At any point of $Q$ choose an extreme point of the compact polytope of digit representations satisfying $0\le t_i\le h c_i$. At most $d$ digits are strictly between their endpoints. Otherwise a nonzero linear dependence on those columns allows small motions in both directions.

Round every fractional digit independently to a neighboring integer, preserving its mean. The squared Euclidean error has expectation at most $`\sum_{i:t_i\notin\mathbb Z}\|a_i\|_2^2/4\le d\gamma^2/4`$ by independence. Some rounding therefore incurs norm error at most $\gamma\sqrt d/2$. Each rounded digit splits into $h$ integers in $[0,c_i]$, including when $c_i=0$. After multiplication by $l$, the body $lQ$ is a translate of $Rr K_w$ and every point maps within distance $R\gamma\sqrt d/(2b)$ of $hB_0$.

Put $`H=K+\sqrt d\,B_2`$ and define the two neighborhoods

~~~math
            S=\pi(\epsilon R H),\qquad
            S'=\pi((1-\theta)\epsilon R H).
~~~

The rounding error and an extra translate by any point of $Rr\delta K$ both fit in the lost width, since $r\delta+\gamma/(2b)=\epsilon\theta$. Consequently for some torus translation $z$,

~~~math
            z+\pi(Rr K_{w+\delta\mathbf1})+S'
                             \ \subseteq\ hB_0+S .                   \tag{4}
~~~

Also

~~~math
           |Z_0+S'|_{\mathbb T}
                      \ge (1-\theta)^d |Z_0+S|_{\mathbb T}.            \tag{5}
~~~

To prove (5) take all lifts of the finitely many centers in $Z_0$. Assign each point of $\mathbb R^d$ to its nearest center in the norm with unit ball $H$, choosing the lexicographically first center in a tie. These measurable cells are lattice periodic as a family and star-shaped about their respective centers. Indeed a closer competitor or earlier tie after contraction toward the chosen center would also win before contraction by the triangle inequality. Inside each cell contract the part within distance $\epsilon R$ by the factor $1-\theta$ about its center. The contracted sets are disjoint and this operation commutes with translation by $\Gamma$. Passing to the torus proves (5), including when the neighborhoods wrap around it.

## Controlling identifications in the torus

Write $W=Z_0+S'$. This set is contained in a translate of the image of
$R(K_v+\epsilon H)$.
Choose one measurable representative of each of its points within that translate in $\mathbb R^d$, for example by first using a half-open fundamental parallelepiped and then enumerating the lattice shifts. Add to this selection all lattice vectors in $2\epsilon R K$, obtaining a disjoint union $W'$ of volume $N(2\epsilon R K)|W|_{\mathbb T}$. It is contained in a translate of $`R(K_v+3\epsilon K+\epsilon\sqrt d\,B_2)`$, so its volume is at most $`R^d V^d\mathop{\mathrm{vol}}K`$ by (2).

Brunn–Minkowski gives

~~~math
      |W'+Rr K_{w+\delta\mathbf1}|
                    \ge |W'|\left(1+\frac{r J(w+\delta\mathbf1)}V\right)^d .
~~~

Here the bars denote Euclidean volume. One may use compact inner approximations of $W'$ tending to its volume. Two points of the enlarged set identified on the torus differ by a lattice vector in

~~~math
             2R(K_v+rK_w+(3\epsilon+r\delta)K+\epsilon\sqrt d\,B_2).
~~~

Thus the multiplicity is at most the numerator in $\eta$. By (4), the image after one translation lies in $Z_0+hB_0+S$. Now (3) and (5) give

~~~math
   \kappa^h\ge (1-\theta)^d e^{-d\eta}
                        \left(1+\frac{r J(w+\delta\mathbf1)}V\right)^d .
~~~

Taking logarithms proves the version with (2) for the minimizer and hence for every allowed $Y$.

Finally $K_v+3\epsilon K\subseteq K_{v+\lambda\mathbf1}$. The [volume estimate for a Euclidean neighborhood in the proof of (2)](resampling-one-basis-to-control-volumes-on-random-masks.md#how-much-changing-a-set-of-coordinates-can-cost) with lower weight $\lambda$ and radius $\epsilon\sqrt d$ gives

~~~math
          V\le \exp(C(\epsilon/\lambda)^{2/3}) J(v+\lambda\mathbf1).
~~~

This proves (1).

## Fixed parameters at a maximal Abel average

Suppose $p$ has bit length $n$, $x_i=x^{i-1}$ with $x\ne0$, $A$ is the full binary sumset, and for $m\to\infty$ with $\ln m=o(n)$ and $D=\ln p/\ln m$ we have

~~~math
       \frac1D\sum_{s\ge1}(s/m)e^{-s/m}
                      \ln\frac{|(s+1)A|}{|sA|}\to1 .
~~~

Use the [Lewis coordinates (4)–(6)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections) at $m$. They give $d\sim D$, $\gamma=o(1)$ and [an injective map](a-single-flow-for-every-choice-of-omitted-powers.md#a-bounded-flow-on-each-translate) $\phi$ for sufficiently large inputs.

Fix $C_0\ge1$. If $1\le b\le C_0m$ and $r=hj/b\le C_0$, choose $l=\max(1,\lfloor m/b\rfloor)$. This is prime to $p$ eventually since $m<p$. Then $m/2\le R\le C_0m$. For fixed sufficiently small $\epsilon>0$ let $\delta=\epsilon^2$ and $\lambda=\sqrt\epsilon$. The [multiplicity bound (8)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection) gives $\eta=o_\epsilon(1)$ uniformly. Indeed the denominator counts at least the points in $\epsilon mK$, and the numerator is bounded using fixed multiples of $mK$ and $`m\sqrt d\,B_2`$.

Since $\theta\le C_0\epsilon+o_\epsilon(1)$, (1) proves

~~~math
    \frac h d \ln\frac{|Y+A(w;j)|}{|Y|}
       \ge \ln\left(1+r\frac{J(w+\epsilon^2\mathbf1)}
                              {J(v+\sqrt\epsilon\,\mathbf1)}\right)
                     -O_{C_0}(\epsilon^{1/3})-o_\epsilon(1).           \tag{6}
~~~

This holds simultaneously for all choices of the masks, all allowed caps and every nonempty $Y\subseteq A(v;b)$.

For example suppose there are fixed constants $a_0,b_0>0$ such that

~~~math
     \lim_{\epsilon\downarrow0}\liminf J(w+\epsilon^2\mathbf1)\ge a_0,
         \qquad
     \lim_{\epsilon\downarrow0}\limsup J(v+\sqrt\epsilon\,\mathbf1)\le b_0 .
~~~

For $1\le b\le C_0m$ and $1\le j\le C_0 b$ this gives

~~~math
         \ln\frac{|Y+A(w;j)|}{|Y|}
             \ge D\left(\ln\left(1+\frac{j a_0}{b b_0}\right)
                                    -o(j/b)\right).                    \tag{7}
~~~

For $j/b$ bounded away from zero take $h=1$ and send $\epsilon$ to zero after the limit. Along any subsequence with $j/b\to0$ take $h=\lceil \alpha b/j\rceil$ at fixed $0<\alpha<1/2$. In (6) we have $r\to\alpha$. Divide by $r$, let $\epsilon$ decrease to zero after the limit, then let $\alpha$ decrease to zero. The lower limit of the log growth divided by $D j/b$ is at least $a_0/b_0$, proving (7).

In particular, two disjoint binary masks whose regularized volume ratios both tend to $1/2$ in this sense give expansion by at least $\exp((\ln2-o(1))D)$ from every nonempty subset of the first mask's sumset on adding the second. The proof uses no rank assumption on either mask separately.
