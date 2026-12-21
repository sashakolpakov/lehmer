# The distance after a small prefix at one prime

## The extra length seen in one draw

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. For $u$ modulo $p$ put $Y_i=ux^i/p$ in turns, with distance $`\|Y_i\|`$ to the nearest integer. Write

~~~math
 m=\lceil n/4\rceil,\qquad Q=2^{\lceil n^{2/3}\rceil},
 \qquad w=\ln Q,\qquad \phi(y)=1-4\|y\|.
~~~

Use the [two integer counts](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#two-integer-counts)

~~~math
       V=\#\{u:Q\|Y_i\|\le1\ (0\le i\lt m)\},\qquad
       C=\#\left\{u:\sum_{i\lt n}\phi(Y_i)\ge n/4\right\}.
~~~

Take a sequence with $n\to\infty$ and $a=n^{-1}\ln(p/V)\to0$. Use the [unit supplied by the prefix](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision), with conjugates $z_1,\ldots,z_d$. Put

~~~math
            h_i=\ln|z_i|,\qquad H=\sum_i(h_i)_+,\qquad h=\max_i h_i .
~~~

Thus $0<h\le H=o(1)$, $d=O(a n^{1/3})$ and $d w=o(n)$. For the results on a typical draw assume

~~~math
                              d w=O(nH).                              \tag{1}
~~~

In particular this includes the remaining case $dw=o(nH)$ of the [fixed proportional gain question](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#splitting-the-gain-into-two-terms).

Choose $u$ uniformly among the $V$ starting points. For every fixed $A>0$, except with probability at most $n^{-A}$, simultaneously for all $0\le t\le n$,

~~~math
 \boxed{\displaystyle
   \sum_{i=0}^{m+t-1}\phi(Y_i)
       =m+\min(t,w/h)+
          O_A\left(\frac{d\ln(2n)}h+\sqrt{\frac{n\ln(2n)}h}\right).
 }                                                                    \tag{2}
~~~

Both errors are $o(w/h)$ since $d\ln(2n)=o(w)$ and $n h\ln(2n)=o(w^2)$. Also $w/h\le dw/H=O(n)$. In particular **at least $(1-n^{-A})V$ of the points counted by $V$ are counted by $C$** for all sufficiently large $n$. When $dw=o(nH)$, taking $t=n-m$ gives

~~~math
            \sum_{i\lt n}\phi(Y_i)-n/4=(1+o(1))w/h .
~~~

In this regime one conditional draw estimates the largest log modulus $h$ with relative error tending to zero. The number of points of $C$ outside this prefix event is a separate question. The inclusion estimate does not give the fixed proportional gain.

## Lifting the prefix without carries

Use real coordinates $y=(y_0,\ldots,y_{d-1})$ for a character on the power basis of the unit, before reducing modulo one. Let $L_i(y)$ be the real linear forms obtained by continuing these coordinates with its monic minimal polynomial $F$. This polynomial has coefficient sum in absolute value at most $2^d e^H=o(Q)$. Thus the prefix event on the torus is the injective image of the symmetric convex body

~~~math
               K=\{y:|L_i(y)|\le Q^{-1}\ (0\le i\lt m)\}.
~~~

Indeed on choosing the centered lifts of the phases, each recurrence expression within the prefix is integral and has absolute value below one. The same argument applies with $2/Q$ in place of $1/Q$. Haar measure on these bodies is ordinary volume.

We will transfer estimates for this body directly to the prime. The [prime grid coupling](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) partitions the torus into cells of measure $1/p$ whose phases through time $2n-1$ differ from their grid centers by at most

~~~math
            \epsilon=C_0d^2(e^{2nH}/p)^{1/d}\le \exp(-c n/d).
~~~

Indeed the scaled dual minimum there is at least $(pe^{-2nH})^{1/d}$, and passing from covering radius to turns costs at most $O(d)$. Put $\delta=Q\epsilon$. Since $dw=o(n)$, $d\delta$ is smaller than any inverse power of $n$. The union of cells for centers counted by $V$ contains $(1-\delta)K$ and lies in $(1+\delta)K$, read in the torus. Consequently upper probabilities for the conditional grid law follow from uniform measure on $(1+\delta)K$, allowing the phase error $\epsilon$ and a factor at most

~~~math
                 ((1+\delta)/(1-\delta))^d=1+O(d\delta).
~~~

This also works for a smaller event given by further phase bounds of radii at least $1/Q$, by enlarging and shrinking all radii simultaneously.

## Predicting each of the next phases

Here are two estimates for the real continuation. Under (1), $h\ge H/d\gg w/n$ and $d/h=o(m)$. For $1\le j\le n$ and every $y\in 2K$,

~~~math
      Q|L_{m-1+j}(y)|
          \le \exp\{jh+O(d\ln(2+jh/d))\}.                            \tag{3}
~~~

To prove this choose $k=\lfloor1/h\rfloor$ and $q=\lceil j/k\rceil$. On the progression of step $k$ ending at $m-1+j$, begin at index $m-1+j-(q+d-1)k$. The first $d$ indices are in the prefix. Multiply the values by $Q$ and divide the term at step $r$, starting with $r=0$, by $e^{rkh}$. The resulting sequence satisfies the recurrence with roots $\alpha_i=z_i^k e^{-kh}$ of modulus at most one. Repeated roots cause no problem, since the original sequence is a sum of exponentials. Its generating function has denominator $\prod_i(1-\alpha_i T)$ and numerator of degree below $d$ with each coefficient bounded by $2^{d+1}$ from the first $d$ terms. The reciprocal denominator has coefficients of modulus at most $\binom{r+d-1}{d-1}$ at index $r$. At $r=q+d-1$ this gives (3) by the binomial bound, since $rkh\le jh+d$ and $q\le2jh+1$.

For any real linear combination $L=\sum_i b_i L_i$ and any top conjugate $z$ with $|z|=e^h$, its support radius satisfies

~~~math
                 R_L=\max_{y\in K}|L(y)|
                    \ge Q^{-1}\left|\sum_i b_i z^{i-m+1}\right|.     \tag{4}
~~~

Indeed one can use the real parts of $Q^{-1}\xi z^{i-m+1}$ for a suitable unit complex scalar $\xi$. They satisfy the recurrence and all prefix bounds.

For uniform $y$ on $K$ or $(1+\delta)K$ and $R_L>0$ we have

~~~math
    \Pr(|L(y)|\le v)\le dv/R_L\quad(v\ge0),\qquad
    \left|\mathbb E e^{2\pi\mathrm i L(y)}\right|\le C_1 d/R_L .     \tag{5}
~~~

The density is even and unimodal by the Brunn–Minkowski inequality on parallel sections. Its peak is at most $d/(2R_L)$, by taking the two cones from the central section to the support endpoints. The second estimate follows by integration over the interval level sets of the density.

For example, let $\ell=\lceil n^{2/3}\rceil$. By (3) the real continuation is within $1/2$ of zero for $1\le j\le\ell$, since $\ell h+d\ln(2n)=o(w)$. By (4), (5), the cell comparison and a union bound, except with probability $n^{-A}$, simultaneously on those sites,

~~~math
 jh-O_A(\ln(2n))\le\ln(Q\|Y_{m-1+j}\|)
                      \le jh+O(d\ln(2+jh/d)).                       \tag{6}
~~~

To see uniformity, in (5) one can take $v=n^{-A-4}e^{jh}/Q$ since the grid error is smaller than this. In fact $\ell h/d\ge \ell H/d^2\gg n^{1/3}/d\to\infty$ by (1). Thus the errors in (6) are $o(\ell h)$ even if the largest exponent is only of order $H/d$.

## The part after the escape

Choose an absolute $C_2$ sufficiently large. For $1\le j\le n$ with $j\le (w-C_2 d\ln(2n))/h$, (3) gives $`\|Y_{m-1+j}\|\le n^{-3}`$ at every prefix point. The prefix itself contributes $m+O(n/Q)$ to (2). Allow a trivial error $O(d\ln(2n)/h)$ on the intervening sites before $j_0=\lceil w/h\rceil$.

For any interval of $N\ge1$ indices $j$ between $j_0$ and $n$, the conditional grid law satisfies

~~~math
      \Pr\left(\left|\sum_j\phi(Y_{m-1+j})\right|\ge v\right)
           \le C_3 d\exp(-c_3 h v^2/N)\qquad(0\le v\le N).          \tag{7}
~~~

Work first on $(1+\delta)K$ with the real forms reduced modulo one. Split the indices into residue classes of step $k=\lceil(\ln4)/h\rceil$. For one class of size $M$, let $j_i$ be its indices in increasing order, starting with $i=0$. For any nonempty signed sum of the forms in this class, with each coefficient in $`\{-1,0,1\}`$ and last nonzero term at $j_i$, (4) gives a support radius at least

~~~math
             \frac{2e^{h j_i}}{3Q}\ge \frac23\,4^i.
~~~

The earlier powers have total modulus at most a third of the last. This lower bound also applies after multiplying the form by any positive integer $b$.

Write $X_i=\cos(2\pi b L_{m-1+j_i}(y))$. For $|\lambda|\le1/2$, use $e^u\le(1+u)e^{u^2}$ for $|u|\le1/2$ and expand the product. Grouping terms by the last selected site, (5) yields

~~~math
 \mathbb E\exp\left(\lambda\sum_i X_i\right)
 \le e^{M\lambda^2}
      \left(1+C_4d\sum_{i\ge0}|\lambda|(1+|\lambda|)^i4^{-i}\right)
 \le (1+C_5d)e^{M\lambda^2}.
~~~

This estimate holds for $\phi$ in place of the cosine by Jensen over the [positive Fourier weights](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count), which sum to one. Hölder over the $k$ classes bounds the exponential moment for the entire interval at parameter $\lambda/k$ by $(1+C_5 d)e^{N\lambda^2/k}$. Take $\lambda=\pm v/(2N)$ to bound both tails. Passing to the grid changes the sum by at most $4N\epsilon$, absorbed by adjusting the absolute constants. This proves (7).

A union bound over the at most $n$ terminal indices, with $v=C_A\sqrt{n\ln(2n)/h}$ or the trivial bound when $v>N$, proves (2). The same argument gives an exit time estimate. For fixed $0<\eta<1/4$ let $\tau$ be the first $j\ge1$ with $`\|Y_{m-1+j}\|\ge\eta`$, allowing infinity. Before exit the observable is at least $1-4\eta$. Therefore

~~~math
      \Pr(\tau>j_0+t)\le C_3 d e^{-c_\eta h(t+1)}
                     \qquad(0\le t\le n-j_0,\ t\ \text{integral}).
~~~

Together with (3), this gives $\tau/(w/h)\to1$ in probability when $dw=o(nH)$.

## The continuation law for all expanding moduli

A single maximum on the next block determines a whole family of rates. For this statement (1) is unnecessary. For any $1\le l\le n$ with $lh\le w/2$, put

~~~math
      Z_l=\max_{1\le j\le l}Q\|Y_{m-1+j}\|.
~~~

Then, uniformly in $r\ge0$,

~~~math
       \boxed{\displaystyle
          -\ln\Pr(Z_l\le e^{rl})
                    =l\sum_{i=1}^d(h_i-r)_+ +O(d\ln(2d)).
       }                                                              \tag{8}
~~~

In particular $l=\lceil n^{2/3}\rceil$ always works eventually. For $1\le k\le d$, minimizing the left side divided by $l$, plus $kr$, over $r\ge0$ recovers the sum of the $k$ largest positive parts $(h_i)_+$ to additive error $O(d\ln(2d)/l)$. Indeed the corresponding piecewise linear function on the right is minimized at the $k$-th largest positive part.

To prove (8), use the proof of (3) with step one. It gives $Q|L_{m-1+j}|\le\exp(jh+O(d\ln(2n)))$ on $2K$ for $1\le j\le l$, which prevents wrapping. Let $K'$ be $K$ with the extra real inequalities $|L_{m-1+j}|\le e^{rl}/Q$ for these $j$. The grid probability equals $\mathrm{vol}(K')/\mathrm{vol}(K)$ up to a factor $1+O(d\delta)$ by the cell comparison.

Write $L_i=\sum_{\nu=1}^d v_\nu z_\nu^i$ in the real space of conjugate-symmetric vectors $v$ with its Euclidean metric. This is an invertible linear change of coordinates by the Vandermonde determinant, and the common Jacobian cancels. Set

~~~math
 B_\nu=\max(1,|z_\nu|^m,e^{-rl}|z_\nu|^{m+l}).
~~~

In the coordinates $b_\nu=B_\nu v_\nu$, the volume of $K'$ is $Q^{-d}\exp(O(d\ln(2d)))$. For the lower bound it contains the ball of radius $1/(dQ)$ by the triangle inequality. For the upper bound retain three blocks of $d$ forms starting at $t=0,m-d,m+l-d$, with multipliers $\lambda=1,1,e^{-rl}$ respectively. In the last block some sites may belong to the prefix, where the original condition is stronger. Each multiplied form is bounded in absolute value by $1/Q$.

Let $`T=(z_\nu^i)_{0\le i<d,\,1\le\nu\le d}`$. The map to the three blocks sends $b$ first to the stacked vectors

~~~math
                     (\lambda z_\nu^t b_\nu/B_\nu)_\nu
~~~

and then applies $T$ on each block. The first map multiplies $d$-volume by at least $e^{-dH}$, since for each coordinate the largest multiplier in modulus is at least $\max(1,|z_\nu|)^{-d}$. This calculation counts both real dimensions of a conjugate pair.

For the second map $|\det T|\ge1$ by the nonzero integral discriminant. All products of the largest $j$ singular values, $1\le j\le d$, are at most $\exp(O(d\ln(2d)))$. Indeed every $j$-rowed minor is at most $d^{j/2}e^{dH}$ by the column norm bound, and there are at most $4^d$ minors at each size. Take the Frobenius norm on the corresponding exterior power. The product of the singular values below one is consequently at least $\exp(-O(d\ln(2d)))$. These same singular values apply on the real conjugate-symmetric space, since an orthonormal real basis there is a unitary basis after complexification. Thus the three copies together shrink volume on any $d$-dimensional subspace by at most a factor $\exp(O(d\ln(2d)))$. The image lies in a ball of radius $\sqrt{3d}/Q$, proving the desired upper bound.

For $K$ alone the same calculation uses only the first two blocks and $B_\nu^0=\max(1,|z_\nu|^m)$. Taking the volume ratio in the original coordinates gives (8), since

~~~math
             \sum_\nu\ln(B_\nu/B_\nu^0)=l\sum_\nu(h_\nu-r)_+ .
~~~
