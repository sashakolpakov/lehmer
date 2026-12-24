# Admissible binary masks with holes throughout an interval

## A lower construction in the prime cycle

Let $p$ be prime, $`y\in\mathbb F_p^\times`$, and $m=\lfloor n/2\rfloor$. Write $`S_v`$ for the log number of distinct binary sums on the first $v$ powers of $y$, $`B_v`$ for their Shannon entropy under fair bits, and $`K_v`$ for minus the log collision probability. Use natural logs. As in the [overlap test](nearly-minimal-binary-sums-force-many-overlapping-translates.md#one-set-or-a-separated-family-in-the-original-prime), an $m$-set $A\subseteq[0,n)$ is admissible if the negative log collision probability on its powers is at most $`S_m`$. Set

~~~math
    R(A)=\tfrac12\min_{j\ge1}|A\triangle(A+j)|,\qquad
    k_*=\max\{0\le k\le n-m:K_{m+k}\le S_m\}.
~~~

All translates here are on the integer line. This definition uses only the binary counts at one multiplier. There is a direct lower bound

~~~math
  \boxed{\displaystyle
      k_*\ \ge\ \min\left(n-m,
             \left\lfloor\frac{m(S_m-B_m)}{B_m}\right\rfloor\right).}   \tag{1}
~~~

For **every** $`k\le k_*`$ every $m$-subset of $[0,m+k)$ is admissible. For $k\to\infty$, $k=o(m)$, this gives at least

~~~math
         (1-o(1))\binom{m-3k}{k}
             \quad\text{admissible sets with}\quad R(A)\ge(1-o(1))k. \tag{2}
~~~

This is optimal up to $o(k)$ **within that interval** since a unit shift there has at most $k+1$ components to move. The masks in (2) can be close to each other. The conclusion concerns the single-set test.

Indeed adding independent terms can only decrease the collision probability by convexity of the squared norm under averaging translates. The increments of $`B_v`$ are nonincreasing. The increment $`B_v-B_{v-1}`$ equals the information in the sum about the first bit since conditioning on it leaves a translated dilation of the shorter sum. Adding an independent last bit decreases this information. As $`K_v\le B_v`$, we have $`K_{m+k}\le(1+k/m)B_m`$. This proves (1).

To prove (2) remove a uniform $k$-set $D$ of holes from the interior $[2k,m-k)$ of $[0,m+k)$. For $1\le j\le 2k$,

~~~math
          |A\cap(A+j)|=m-k-j+|D\cap(D+j)|.
~~~

For $j\ge 2k$ the intersection is at most $m-k$ by the ambient interval. We show that $`\max_{1\le j\le2k}|D\cap(D+j)|=o(k)`$ with high probability. For any fixed $\epsilon>0$, at a shift with at least $\epsilon k$ pairs the graph of these pairs is a union of paths, so at least $r=\lfloor\epsilon k/2\rfloor$ disjoint pairs occur. Writing $u=m-3k$, the probability of such a shift is at most

~~~math
         2k\binom ur(k/u)^{2r}
          \le 2k\left(\frac{\mathrm e k^2}{ru}\right)^r=o(1).
~~~

This proves (2). Only the positions of the holes are random.

## A lower bound from the projected minors

Take the [ordinary comparison hypotheses (1)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) at length $n$ with $y=x$. They hold at the minimizing inputs on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure of uniform growth. Indeed at those inputs $`S_n`$ is the algebraic minimum, and with $J=\ln n$ the bound (5) there gives $`(2S_n-S_{2n})/S_n=o(1)`$ and $`(2S_n-S_{2n})J s^{1/3}/S_n\ll s^{1/12}`$.

Write $`s=S_n/n`$, $L=\ln(1/s)$, and let $P$ be the minimal polynomial of the fitted unit, of degree $d$ and log Mahler measure $H$. Put

~~~math
       X=S_n-nH,\qquad R=d+\sqrt{d XsL}+Xs .
~~~

Thus $H\sim s$, $`0<X=o(ns)`$, $d\ln n=o(ns)$ and $dL\ll Xs^{1/3}$. Let $`V_v`$ consist of the columns of the first $v$ powers in the integral power basis modulo $P$. Define

~~~math
    Z_v=\sum_{|I|=d}|\det (V_v)_I|,\quad
    F_v=\tfrac12\ln\det(V_v V_v^{\mathsf T}),\quad
    W_m=\ln Z_m-F_m .
~~~

For $`V_m`$ let $`\lambda_i`$ be the diagonal entries of the orthogonal projection onto its row space. Then

~~~math
 \boxed{\begin{aligned}
    k_* &\ge \left\lfloor
           \frac{(W_m-C R)_+}{(1+o(1))s}
                    \right\rfloor ,
    \\ W_m&\ge \tfrac12\sum_{i\lt m}\lambda_i\ln(1/\lambda_i)
                           \ge \tfrac d2(L-O(1)).
 \end{aligned}}                                                      \tag{3}
~~~

In particular, if $Xs=o(dL)$, there are admissible masks satisfying

~~~math
                 \min_{j\ge1}|A\triangle(A+j)|
                            \ge (1-o(1))\,\frac{dL}{s}.               \tag{4}
~~~

The condition on $X$ holds for example when $s\ln n=o(L)$ since $X\ll d\ln n$. The parameter $`W_m`$ uses all the minors, and (3) also gives a positive scale whenever $`W_m`$ dominates $R$.

## Comparing the two volumes

The [uniform alphabet estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for the identity image at $v=m$ gives

~~~math
                          S_m=\ln Z_m+O(R).                           \tag{5}
~~~

Indeed $m\gg X/s$ with ratio tending to infinity, the volume of the projected cube is the sum of the absolute minors, and the binary partition at $x$ lifts exactly through $n$ since $`d\ln n+nH<\ln p`$ eventually.

For $v\ge d$, $`F_v`$ is the log covolume of the integral lattice of fitting shifts of $P$. To see this, its basis rows are the coefficient vectors of $T^iP$ for $`0\le i<v-d`$ by monic division. If $`V_v=(I_d,U)`$ then another basis of this kernel has row matrix $`(-U^{\mathsf T},I_{v-d})`$. Its squared covolume is $\det(I+U^{\mathsf T}U)=\det(I+UU^{\mathsf T})$. By the [binary collision estimate (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group),

~~~math
                         K_v\le F_v+d\ln2.                            \tag{6}
~~~

Reduction only helps the inequality. Also $`F_d=0`$ and the increments of $`F_v`$ are nonnegative and nonincreasing. Indeed the Gram matrix gains a positive column outer product. In the kernel description each new increment is the log distance of the last shift from the span of the earlier ones. Shifting the trial for the preceding distance by one preserves its norm and gives an available trial.

By Cauchy–Binet, $`F_m\le\ln Z_m`$. Thus

~~~math
        \gamma=\frac{F_m}{m-d}
         \le\frac{S_m+O(R)}{m-d}
         \le\frac{mH+d\ln(6m)+O(R)}{m-d}
          \le (1+o(1))s .
~~~

The second inequality uses the ordinary embedding box, and $R=o(ns)$. By concavity $`F_{m+k}\le F_m+\gamma k`$. Combining (5) and (6) proves the first line of (3) by taking $C$ sufficiently large. The length restriction poses no obstruction since $`W_m\le\tfrac12\ln\binom md=o(ns)`$ by Cauchy–Schwarz and $d\ln n=o(ns)$.

## How the projection supplies the gain

For each site $i$, restrict a row-space vector to a subinterval having $i$ as an endpoint and length $w\ge m/2$. The squared norm of a coordinate functional can only increase on removing the other sites. The row space on this interval is the row space of $`V_w`$ because multiplying by a power of the fitted unit is invertible. At either endpoint its squared norm equals

~~~math
          1-e^{-2(F_w-F_{w-1})}.
~~~

Indeed deleting that column is a rank-one subtraction from the Gram matrix. The remaining determinant is $`\exp(2F_{w-1})`$ also when the first column is deleted, since multiplication by the fitted unit has determinant of absolute value one. Thus

~~~math
                 \lambda_i\le 2F_m/(w-d)\ll s .
~~~

Set $`U=(V_m V_m^{\mathsf T})^{-1/2}V_m`$. Cauchy–Binet gives a probability on the $d$-sets $I$ of columns with masses $`\pi_I=(\det U_I)^2`$. Its inclusion probabilities are exactly the $`\lambda_i`$, by deleting one column and applying the same rank-one determinant identity to $`UU^{\mathsf T}=I_d`$. Hadamard's inequality gives $`\pi_I\le\prod_{i\in I}\lambda_i`$. Therefore

~~~math
   W_m=\ln\sum_I\sqrt{\pi_I}
      \ge\tfrac12\sum_{\pi_I>0}\pi_I\ln(1/\pi_I)
      \ge\tfrac12\sum_{i\lt m}\lambda_i\ln(1/\lambda_i).
~~~

The first inequality is Jensen's inequality. Since $`\sum_i\lambda_i=d`$, this proves the other line of (3). Under $Xs=o(dL)$ we have $R=o(dL)$ and $dL/s=o(n)$, so (2) now proves (4).

## What is still needed

For the [averaged test (4)](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-smaller-threshold-on-average-over-widths) at the original multiplier, the sufficient scale for the symmetric difference is $ns^{1/3}/\sqrt L$. By (1)–(2), a Shannon deficit $`S_m-B_m\gg n s^{4/3}/\sqrt L`$ on a set of indices of positive upper logarithmic density would suffice, since $`B_m/m\le (1+o(1))s`$ and any fixed positive fraction of the sufficient scale gives a positive contribution in the averaged test. A corresponding lower bound on $`W_m-CR`$ would also suffice by (3). The construction is limited by the amount of room in a single interval. In fact (1) of the overlap estimate applied at length $`m+k_*`$ gives

~~~math
            k_*H\le S_m-mH+O(n\mathcal E(H))
                     \le d\ln(6n)+O(n\mathcal E(H)).
~~~

Thus the same weighted drop estimate bounds the logarithmic average attainable by enlarging the interval alone. In detail, on the retained bands $`d\ln(6n)/n\ll s^{4/3}jz_j/L`$ with the relative drop $`z_j`$ used in that test, and $\mathcal E(H)\ll s^2$. Therefore $`\sqrt L\, k_*/(ns^{1/3})\ll jz_j/\sqrt L+\sqrt L\,s^{2/3}`$, whose average with weights $1/j$ tends to zero there as in that proof. This construction leaves out individually admissible masks spread over a longer interval. The required lower bound remains open.
