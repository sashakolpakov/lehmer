# The growth of individual coefficients from linear constraints

Each coefficient of the binary collision polynomial admits a lower bound in terms of **all earlier coefficients**. For geometric powers, a lifting degree $d$ and small log support per site $h$ give growth through indices of order $d/h$. This adds a degree term to the lower bound for the width of the return transition.

## A finite coefficient inequality

Let $g_1,\ldots,g_w$ be a list in a finite abelian group. At a uniform character write $\chi(g_i)=e^{\mathrm i\theta_i}$ and put

~~~math
 A_i=\cos^2(\theta_i/2),\qquad D_i=\sin^2(\theta_i/2),\qquad
 F_i=A_i+rD_i,\qquad
 B_w(r)=\mathbb E\prod_i F_i=\sum_{k=0}^w b_k r^k.
~~~

Thus $b_k\ge0$, and $b_0$ is the collision probability of two independent fair binary sums. Take any real symmetric matrix $0\le R\le I$ whose range is orthogonal to every $`v\in\{0,\pm1\}^w`$ with $\sum_i v_i g_i=0$. Write

~~~math
        d=\mathop{\mathrm{tr}}R,\qquad \ell_i=R_{ii},\qquad
        \ell=\max_i\ell_i .
~~~

For an orthogonal projection $d$ is its rank. For **every** $0\le k<w$,

~~~math
 \boxed{\displaystyle
       (k+1)b_{k+1}\ge\sum_{j=0}^k(d/2-j\ell)b_j .}                    \tag{1}
~~~

In particular, when $d>0$ and $1\le k\le d/(4\ell)$,

~~~math
 \begin{aligned}
       \sum_{j=0}^k b_j
          &\ge b_0 e^{-2k\ell}
                \left(1+\frac{k}{1+d/2}\right)^{d/2},
       \\ b_k&\ge \frac d{4k}\sum_{j=0}^{k-1} b_j .
 \end{aligned}                                                        \tag{2}
~~~

### Keeping positivity at each degree

For $`S\subseteq\{1,\ldots,w\}`$ let $U_S=\prod_{i\in S} D_i\prod_{i\notin S} A_i$. Define a real vector $v_S$ by taking its $`i`$th entry zero for $i\in S$ and otherwise

~~~math
    (v_S)_i=\sin(\theta_i/2)
           \prod_{j\in S}\sin(\theta_j/2)
           \prod_{j\notin S,\ j\ne i}\cos(\theta_j/2).
~~~

The products work also at zeros of any sine or cosine. Changing one angle by $2\pi$ changes at most the overall sign. Put

~~~math
 T(r)=\sum_S r^{|S|}\mathbb E[v_S^{\mathsf T}R v_S],
 \qquad L(r)=\sum_i\ell_i\mathbb E\left[D_i\prod_{j\ne i}F_j\right].
~~~

For every $S$ we have $`0\le v_S^{\mathsf T}R v_S\le\|v_S\|^2=\sum_{i\notin S}U_{S\cup\{i\}}`$. Consequently

~~~math
       0\le [r^k]T\le(k+1)b_{k+1},\qquad
       0\le [r^{j-1}]L\le j\ell b_j\quad(1\le j\le w).
~~~

For any $u$ in the range of $R$, translating the angles by $s u$ preserves $\mathbb E\prod_i F_i$ for every real $s$. Indeed expansion into characters keeps only signed returns, and their inner products with $u$ vanish. Take the second derivative in $s$ at zero for each unit eigenvector of positive eigenvalue in an orthonormal eigenbasis, multiply by its eigenvalue and sum.

The pure second derivatives give $-(1-r)(dB_w-(1+r)L)/2$ since $\cos\theta_i=F_i-(1+r)D_i$. The mixed derivatives give $(1-r)^2(T-L)$. In fact the diagonal of the quadratic form defining $T$ contributes exactly $L$, and for $i\ne j$ the sum over $S$ of $`r^{|S|}(v_S)_i(v_S)_j`$ is

~~~math
      \sin(\theta_i/2)\cos(\theta_i/2)
      \sin(\theta_j/2)\cos(\theta_j/2)\prod_{a\ne i,j}F_a .
~~~

The derivatives sum to zero. Cancelling one polynomial factor gives

~~~math
              (1-r)T=\tfrac d2 B_w+\tfrac{1-3r}2 L .
~~~

Divide by $1-r$ as formal series. The coefficient of order $k$ on the right after division is

~~~math
        \tfrac d2\sum_{j=0}^k b_j
                -\sum_{j=1}^k [r^{j-1}]L+\tfrac12[r^k]L .
~~~

This proves (1) with the same matrix at every degree. For $0\le m<k\le d/(4\ell)$ the partial sum through $m$ grows at the next step by a factor at least

~~~math
       1+\frac{d/2-m\ell}{m+1}
          \ \ge\ e^{-2\ell}\left(1+\frac{d/2}{m+1}\right).
~~~

Indeed $m\ell/(m+1+d/2)$ is at most both $\ell$ and $1/2$. Multiply the factors and use $\ln(1+v)\ge v/(1+v)$ for $v\ge0$, comparing the resulting harmonic sum with its integral. This gives the first line of (2). The second follows directly from (1).

### One unit-circle root

If the list is $1,x,\ldots,x^{w-1}$ and every signed return polynomial vanishes at $e^{\mathrm i\theta}$, the matrix $R_{ij}=w^{-1}\cos((i-j)\theta)$ is positive semidefinite of trace one and satisfies the constraint. Its diagonal is constant. For each fixed $0<\delta<1/2$ this gives

~~~math
          b_k\gg_\delta b_0/\sqrt{k}
                 \qquad (1\le k\le(1/2-\delta)w).
~~~

Indeed the product estimate above still works through $m<w/2$ since $m\ell<1/2$. Then (1) gives $k b_k\ge\delta\sum_{j<k}b_j$. No such root is required below.

## Individual coefficients at the selected prime

Under failure of uniform growth use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). The prime has bit length $n=2^j$ and the list consists of the first $w$ powers of the selected multiplier, starting with one. Let $Y_w$ count its binary sums. Put

~~~math
 M=\ln Y_n,\qquad h=M/n,\qquad Q=2M-\ln Y_{2n},\qquad T_0=\ln(1/h).
~~~

Use the [lift and scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). The lifting unit has monic minimal polynomial $P$ of degree $d$ and log measure $H\sim h\to0$. We use

~~~math
   \frac{M}{j(\ln j)^2}\ll Q\ll M/j,\qquad Q\ll d\ln n,\qquad
   d\ln n=o(M),\qquad h\gg(\ln j/j)^3 .
~~~

In particular $T_0=o(d)$ and $d/h=o(n)$. Write $V_k$ for the log volume of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, with $V_0=0$. The same estimates give $V_n-nH=O(Q)$.

For **both** $w=n,2n$ every signed return vanishes at the unit. Otherwise its value has absolute norm at most $(2n)^d e^{2nH}<p$ but divisible by $p$. Thus projection off the real span of the $w-d$ fitting shifts of $P$ gives an admissible $R$ of rank $d$. These shifts are independent by their distinct leading degrees.

We check the [diagonal bound](the-projection-bound-for-conditional-intersections.md#the-selected-lift) in both widths. Each coordinate is an endpoint of a subinterval of length $a\ge n/2$. With $k=a-d$ the corresponding endpoint diagonal for the projection in this subinterval is

~~~math
                  1-\exp[-2(V_k-V_{k-1})].
~~~

Indeed the shift using that endpoint has extreme coefficient of absolute value one. Its residual after projecting off the other shifts has the same endpoint coefficient and length $\exp(V_k-V_{k-1})$, since the other shifts are consecutive. The endpoint vector is perpendicular to the other shifts, giving the stated formula. Extending shifts by zeros to the full list can only decrease the diagonal.

The increments $V_k-V_{k-1}$ decrease by orthogonalizing the last shift against more preceding rows. Each increment is at least $H$ by Parseval and Jensen on the residual, a monic real multiple of $P$. Hence for $k\ge n/2-d$, even when $k>n$,

~~~math
             V_k-V_{k-1}\le H+\frac{V_n-nH}{\min(k,n)}
                       =H+o(h),\qquad \ell\le (2+o(1))h .
~~~

For all sufficiently late inputs the individual bound (2) thus applies up to $k\le d/(12h)$. In particular at

~~~math
     k_*=\left\lfloor\frac{d}{12h T_0}\right\rfloor,\qquad
     \ln\frac{b_{k_*}}{b_0}\ge
                 \tfrac d2(T_0-\ln T_0-O(1)).                         \tag{3}
~~~

In the first line of (2) use $`k_*-1`$, then use the second line for $`k_*`$. Indeed $`k_*/(1+d/2)\sim1/(6hT_0)`$ and $`k_*\ell=O(d/T_0)`$. The log loss from $`d/(4k_*)`$ is $O(T_0)=o(d)$. In particular for every $0\le t\le h T_0$,

~~~math
          \ln\frac{B_w(e^{-2t})}{B_w(0)}
                \ge\tfrac d2(T_0-\ln T_0-O(1)),                        \tag{4}
~~~

since $`2t k_*\le d/6`$.

## An additive increase in the width

Take $w=n$ and use the [rational sum and integral](a-rational-sum-for-the-width-of-the-return-transition.md#the-integral-and-its-converse). Thus $F(t)=-n^{-1}\ln B_n(e^{-2t})$, $f=F'$, $\mu=F(\infty)$, and $W_n$ differs from $W=\int_0^\infty f(1-f)$ by at most $5/n$ by the [quadrature bound](a-rational-sum-for-the-width-of-the-return-transition.md#uniform-rational-quadrature). We have $0\le f(t)\le1-\tanh t$, $f$ nonincreasing and $\mu\le h$. Then

~~~math
   \boxed{\displaystyle
      W_n\ge e^\mu-1-\mu+
                (1/2-o(1))\,\frac{d\ln(1/h)}{n}-\frac5n .}           \tag{5}
~~~

Indeed the mass $R_0$ of $f$ on $[h T_0,\infty)$ is at least the right side of (4) divided by $n$. Throughout this interval $f(t)\le\mu/(hT_0)\le1/T_0$, so its contribution to $W$ is at least $(1-1/T_0)R_0$. On the preceding interval apply the same integral comparison to $f$ truncated to that interval. Any function between zero and $a(t)=1-\tanh t$ of mass $m$ has integral of its square at most $\int_0^u a^2$, where $\int_0^u a=m$. Indeed first bound its square by its product with $a$, then place the mass at the largest values of $a$. Thus the preceding interval contributes at least $e^{\mu-R_0}-1-(\mu-R_0)$. Adding and using $e^{-R_0}\ge1-R_0$ gives

~~~math
           W\ge e^\mu-1-\mu+(2-1/T_0-e^\mu)R_0 ,
~~~

which proves (5). For instance the new term is $\gg h\ln(1/h)/(j^2(\ln j)^2)$ by the degree and loss estimates. It dominates $h^2$ if $h$ is of order $(\ln j/j)^3$.

## A positive contribution to the critical Abel average

Write $Z_w(z)$ for the generating polynomial weighting each nonzero position of a signed return by $z$. Let $\mathcal A$ be the [Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) at $r=e^{-1/n}$. Then

~~~math
 \boxed{\displaystyle
   \mathcal A\ \ge
      \ \frac{\left[Q+\tfrac d2(T_0-O(1))
                         -2n(h-\ln(1+h))\right]_+}
           {(\mathrm e^2-1) M}.}                                     \tag{6}
~~~

Indeed at $`t=\mathop{\mathrm{arctanh}}h\le hT_0`$ one has $Z_{2n}(h/2)=(1+h)^{2n}B_{2n}(e^{-2t})$ by expanding in signed words. Repeat the proof of (4) with $k=\lfloor d/(12h)\rfloor$ at this particular $t$. Both $k\ell$ and $2tk$ are $O(d)$, and $k/(1+d/2)\asymp1/h$. Thus the lower bound in (4) here improves to $(d/2)(T_0-O(1))$. Use this and $B_{2n}(0)\ge 1/Y_{2n}$ to get the numerator as a lower bound on $\ln Z_{2n}(h/2)$, also using the all-zero word. At width $w$ one may concatenate $\lfloor w/(2n)\rfloor$ such returns with zero padding. Hence

~~~math
     \mathcal A\ge
       \frac{(1-r)r^{2n-1}}{h(1-r^{2n})}\ln Z_{2n}(h/2)
           \ge \frac{\ln Z_{2n}(h/2)}{(\mathrm e^2-1) M}.
~~~

For $h=o(1/(j(\ln j)^2))$ this yields $\mathcal A\gg Q/M\gg 1/(j(\ln j)^2)$, since $2n(h-\ln(1+h))\le nh^2=o(Q)$. The bound need not stay positive uniformly as the inputs grow, and (6) gives no gain when its bracket is nonpositive.
