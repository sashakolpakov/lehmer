# Resampling one basis to control volumes on random masks

Let $v_i=\omega_i u_i$ be a list in $\mathbb R^d$ with $\omega_i>0$, $`\|u_i\|_2=1`$, and

~~~math
       \sum_i\omega_i u_i u_i^{\mathsf T}=I_d,
       \qquad \gamma=\max_i\omega_i,\qquad \sum_i\omega_i=d .
~~~

For nonnegative weights $w_i$ put

~~~math
   K_w=\sum_i[-w_i v_i/2,w_i v_i/2],\qquad K=K_{\mathbf1},\qquad
   Z(w)=\frac{\mathop{\mathrm{vol}}K_w}{\mathop{\mathrm{vol}}K},\qquad
   J(w)=Z(w)^{1/d}.
~~~

As in the [basis formula (2)](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions), let $T$ be a random $d$-subset with probabilities proportional to the absolute determinants of the corresponding columns. Then $Z(w)=\mathbb E_T\prod_{i\in T}w_i$. The results below require no bound on the number of columns in terms of $d$.

## A concentration estimate for blocks

Partition the positions into nonempty groups of size at most $a$. Independently assign to each group a random weight, the same at every position in the group. The laws may differ. Suppose the resulting vector $W$ has coordinates in $[l,h]$ with $0<l<h$. Write $\bar w=\mathbb E W$, $\lambda=h/l$. For absolute constants $c,C>0$,

~~~math
   \boxed{\displaystyle
     \Pr\left(\left|\ln\frac{J(W)}{J(\bar w)}\right|>t\right)
        \le 2\exp\left(-\frac{c\,t^{7/2} d}{\lambda a\gamma}\right)
      \quad\text{if }t\ge C(\lambda a\gamma)^{2/5}.}               \tag{1}
~~~

The groups can be separated intervals, residue classes, or arbitrary sets chosen before sampling. For example, retaining whole groups with probability $\theta$ gives $W_i=1$ on retained positions and $W_i=\epsilon$ elsewhere. Thus $J(\bar w)=\theta+(1-\theta)\epsilon$. Taking $\epsilon$ small allows estimates close to $\theta$. We will [remove the auxiliary positive weights from the growth bound](sharp-expansion-on-random-blocks-down-to-ordinary-subset-sums.md). An unweighted mask could have deficient rank and zero volume.

## How much changing a set of coordinates can cost

For deterministic $w,w'\in[l,h]^n$ differing on a set $S$,

~~~math
       \left|\ln\frac{J(w')}{J(w)}\right|
         \le C_1\left(\frac{\lambda\sum_{i\in S}\omega_i}{d}
                                           \right)^{2/5}.            \tag{2}
~~~

We use two volume estimates. First, write $B$ for the Euclidean unit ball. A sum $H$ of segments of total length $A$ can be covered by at most

~~~math
       \exp(C_2 A\sqrt d/z)                                          \tag{3}
~~~

translates of $zB$ for every $z>0$. Indeed choose a maximal family of points in $H$ at mutual distance greater than $z$, and put balls of radius $r=z/2$ around them. Their interiors are disjoint. By the [segment expansion of Euclidean neighborhoods](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric),

~~~math
   \frac{\mathop{\mathrm{vol}}(H+rB)}{\mathop{\mathrm{vol}}(rB)}
    \le \sum_{j=0}^d\frac{A^j}{j!}\frac{\kappa_{d-j}}{\kappa_d r^j}
    \le \exp(C_2 A\sqrt d/z),
~~~

where $\kappa_i$ is the volume of the $i$-dimensional unit ball. Each $j$-dimensional parallelotope has volume bounded by the product of its lengths, and slicing the unit ball on a central interval of length $1/\sqrt i$ gives $\kappa_{i-1}/\kappa_i\ll\sqrt i$.

Second, in the presence of the frame and a lower bound $w_i\ge l$, we have

~~~math
  \frac1d\ln\frac{\mathop{\mathrm{vol}}(K_w+zB)}{\mathop{\mathrm{vol}}K_w}
                      \le C_3\left(\frac{z}{l\sqrt d}\right)^{2/3}.    \tag{4}
~~~

For completeness let $V_j$ denote the sum of $j$-dimensional volumes of parallelotopes on $j$ distinct columns $w_i v_i$, with $V_0=1$. For each independent $j$-tuple with span $E$, the sum of distances of all columns to $E$ is at least

~~~math
             l\sum_i\omega_i\|\mathop{\mathrm{proj}}_{E^\perp}u_i\|^2
                          = l(d-j).
~~~

Counting extensions gives $(j+1)V_{j+1}\ge l(d-j)V_j$. Therefore $V_{d-r}\le\binom dr l^{-r}V_d$. By the [segment expansion of Euclidean neighborhoods](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric),

~~~math
   \frac{\mathop{\mathrm{vol}}(K_w+zB)}{\mathop{\mathrm{vol}} K_w}
      = \sum_{r=0}^d\frac{V_{d-r}}{V_d}\kappa_r z^r
      \le \sum_{r=0}^d\frac{(C_2 dz/l)^r}{(r!)^{3/2}}
      \le \exp\left(\tfrac32(C_2 dz/l)^{2/3}\right).
~~~

Here $\kappa_r\le C_2^r/\sqrt{r!}$ by the Gaussian integral, and the last inequality bounds the sum of the $3/2$ powers by the $3/2$ power of the sum. Taking logarithms proves (4).

Now $K_{w'}$ is contained in $K_w+H$ where the sum of the lengths in $H$ is at most $A=h\sum_{i\in S}\omega_i$. By (3) and (4),

~~~math
       \ln\frac{J(w')}{J(w)}\le C_2\frac{A}{z\sqrt d}
                               +C_3\left(\frac{z}{l\sqrt d}\right)^{2/3}.
~~~

Use $`z=l\sqrt d\,(A/(ld))^{3/5}`$ for $A>0$ and interchange the lists to get (2). The case $A=0$ is immediate.

## A coupling by changing only the groups hit by a basis

Write $\mathbb P$ for the product law on the group weights, and tilt it by $Z$,

~~~math
              d\mathbb P^*=\frac{Z(W)}{\mathbb E Z(W)}\,d\mathbb P .
~~~

There is a coupling of these two laws that changes at most $d$ groups. To see this, let $m_g(T)$ be the number of positions of the basis $T$ in group $g$, and write $W_g$ for its shared weight. Independently of the original sample choose a basis according to the probability proportional to

~~~math
              \Pr(T)\prod_g\mathbb E W_g^{m_g(T)} .
~~~

Keep unchanged every group outside the chosen basis. In each hit group replace the weight by an independent draw whose density relative to its original law is $W_g^{m_g(T)}/\mathbb E W_g^{m_g(T)}$. Summing these product laws over the bases gives precisely $`\mathbb P^*`$. This also works when several basis positions lie in one group.

Set $F=(\ln Z-\ln\mathbb E Z)/d$. We first compare the center to the one in (1). By Jensen in each group, $\mathbb E Z(W)\ge Z(\bar w)$. Also $\mathbb E\ln J(W)\le\ln J(\bar w)$ by Brunn–Minkowski and concavity of the logarithm. Jensen applied to $e^{-dF}$ under $`\mathbb P^*`$ gives $`\mathbb E^* F\ge0`$. The coupling and (2) now give

~~~math
           0\le\frac1d\ln\mathbb E Z(W)-\ln J(\bar w)
             \le-\mathbb E F\le C_1(\lambda a\gamma)^{2/5}.          \tag{5}
~~~

## Iterating a deviation event

Let $b=\lambda a\gamma$. Under the coupling, each step between the two laws changes at most $ad$ coordinates. After $j$ such steps the possible change in $F$ from the starting point is at most $C_1(bj)^{2/5}$ by (2). We use this fact for successive enlargements of an event. The couplings need not be iterated as random transitions.

Take $s\ge C_4 b^{2/5}$ and $r=\lfloor(s/(2C_1))^{5/2}/b\rfloor\gg s^{5/2}/b$, with $C_4$ large enough. For the event $`E=\{F\ge s\}`$ let $E_j$ be all weight vectors in the product of the closed group intervals that differ from a member of $E$ on at most $jd$ groups. These sets are compact, since they are finite unions of inverse images of compact coordinate projections. Throughout $E_j$ for $j\le r$ one has $F\ge s/2$. For $0\le j<r$,

~~~math
         \mathbb P(E_j)\le e^{-ds/2}\mathbb P^*(E_j)
                         \le e^{-ds/2}\mathbb P(E_{j+1}).
~~~

The first inequality uses the change of density and the second uses the coupling. Similarly, starting with $`E=\{F\le-s\}`$ gives $F\le-s/2$ on $E_r$, so

~~~math
        \mathbb P(E_j)\le\mathbb P^*(E_{j+1})
                         \le e^{-ds/2}\mathbb P(E_{j+1}).
~~~

In either case $\mathbb P(E)\le e^{-rds/2}$. Apply this with $s=t/2$ and use (5) to prove (1).

## Scale for consecutive powers

For the projected cube at a maximal Abel average of the powers, the [Lewis coordinates](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) have $d\sim D=\ln p/\ln m$ and $\gamma=o(1)$. In fact $\gamma\ll\sigma$ by the [full-width estimate (5)](shift-invariance-of-the-directional-profile-at-full-width.md#the-projection-and-the-parameter). Simultaneously changing coordinates by an invertible linear map does not affect $J$. For fixed $l,h,t$ and $a\gamma=o(1)$, (1) bounds the failure probability by $\exp(-c_{l,h,t}D/(a\gamma))$ for all sufficiently large inputs. The negative logarithm divided by $D$ tends to infinity.
