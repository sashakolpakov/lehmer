# Separated conjugates in a prescribed angular interval

Let $P$ be the minimal polynomial of a reciprocal nontorsion algebraic unit of degree $d$ and Mahler measure $M<1.177$. For a fixed interval $I\subset(0,\pi)$ of positive length, put $m=\lfloor d/\log(2d)\rfloor$. For all sufficiently large $d$ there are at least $c_I d/\log d$ conjugates $g$ with

~~~math
 \arg g\in I,\qquad 0\le\log|g|\le1/(10m),\qquad
 |\arg g-\arg g'|>12/m\quad(g\ne g').
~~~

For any fixed $b>0$ one interval of length at most $b/\log d$ inside $I$ contains at least $c_{I,b}d/(\log d)^2$ of these same separated conjugates. This follows by dividing $I$ into $\lceil |I|\log d/b\rceil$ equal intervals and taking the most occupied. The lower half-plane contains their complex conjugates.

Here is a version uniform in the interval and a positive integer $m$. Write $\ell=|I|$ in radians, $`D=|\mathop{\mathrm{disc}}P|`$, and

~~~math
    J=2+\log(dM^2/D^{1/d}).
~~~

We have $2\le J\le 2+\log d+2\log M$ by the Vandermonde determinant bound $D\le d^dM^{2d-2}$ and integrality. Suppose $\ell\ge10^6d^{-1/3}$, $m\ell\ge1000$, and $m\le\ell d/1000$. Then some subset of the conjugates with argument in $I$ has all pairwise angular distances greater than $12/m$, all log moduli in $[0,100/(\ell d)]\subseteq[0,1/(10m)]$, and cardinality at least

~~~math
        c\,\frac{\ell^2 d^2}{\ell d^2/m+dJ}                              \tag{1}
~~~

for an absolute constant $c>0$. In particular, for $\ell=\exp(-C\sqrt{\log d})$ with fixed $C>0$, taking $m=\lfloor\ell d/\log d\rfloor$ gives $\gg\ell^2 d/\log d$ separated conjugates in that prescribed interval. Taking $m=\lfloor\ell^2 d/(\log d)^2\rfloor$ gives $\gg\ell^3d/(\log d)^2$ conjugates with the larger separation $12/m$. The fixed-interval result also follows from (1).

## The discriminant bounds a smoothed angular energy

Write $\rho_i$ for all the roots. For $|\rho_i|\le1$ put $a_i=\rho_i$, and otherwise put $a_i=1/\overline{\rho_i}$. These points in the closed unit disk have the original arguments. For each pair,

~~~math
 |\rho_i-\rho_j|
 \le \max(1,|\rho_i|)\max(1,|\rho_j|)\,|1-a_i\overline{a_j}|.
~~~

For two points inside the disk this follows from $|1-z\bar w|^2-|z-w|^2=(1-|z|^2)(1-|w|^2)$. Reflection gives the case of two exterior roots, and opposite sides give equality. Multiplying over ordered distinct pairs gives

~~~math
 \sum_{i\ne j}-\log|1-a_i\overline{a_j}|\le 2(d-1)\log M-\log D .
~~~

Take $\lambda=e^{-1/d}$. On $|z|\le1$ one has $`|1-\lambda z|\ge\sqrt\lambda\,|1-z|`$. Thus replacing the summands by $-\log|1-\lambda a_i\overline{a_j}|$ costs at most $(d-1)/2$ in total. The diagonal terms cost at most $d\log(1/(1-\lambda))\le d\log(d+1)$. The power series for the logarithm now gives, with $s_k=\sum_i a_i^k$,

~~~math
 \sum_{k=1}^d\frac{|s_k|^2}{k}
 \le e\sum_{k\ge1}\lambda^k\frac{|s_k|^2}{k}
 =e\sum_{i,j}-\log|1-\lambda a_i\overline{a_j}|
 \le e dJ.                                                               \tag{2}
~~~

The last inequality uses $\log(d+1)\le\log d+1/d$. This estimate allows distinct roots to have the same argument.

## Selecting angles on the required scale

Baker and Masser's discrepancy theorem bounds the number of conjugates in $I$ below by $\ell d/(2\pi)-16000d^{2/3}$, allowing a factor of two for the interval endpoints and using $h=(\log M)/d<1/d$. This exceeds $\ell d/10$ under the stated hypothesis. Put $w=100/(\ell d)$. By reciprocity at most $2(\log M)/w$ conjugates fall outside the log-annulus $[-w,w]$. The involution $g\mapsto1/\bar g$ preserves both that annulus and the argument. Thus at least $c_0\ell d$ roots remain in $I$ with $0\le\log|g|\le w$, for an absolute $c_0>0$. Let $S$ be this set. [Baker and Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197)

For each $a_i$ take the Poisson probability measure $\mu_i$ on the circle, with a point mass for $|a_i|=1$. Its positive power moments are $a_i^k$. Write $\mu=\sum_i\mu_i$, use Haar probability on the circle, and let $F_K(\theta)=K^{-1}|\sum_{j=0}^{K-1}e^{ij\theta}|^2$ with $K=\lfloor m/100\rfloor$. The assumptions give $K\asymp m$ and $K\le d$. Put $`f=F_K*\mu`$. Its mean is $d$. The Fourier coefficients of $F_K$ have absolute value at most one and vanish for $|k|\ge K$. By Parseval and (2),

~~~math
     \int |f-d|^2\le2\sum_{k\lt K,\ k\ge1}|s_k|^2\le 2eKdJ .
~~~

Enlarge $I$ at each end by $1/m$ to $I^+$. Then $\int_{I^+}f^2\ll\ell d^2+mdJ$.

Each $g\in S$ has $1-|a_g|\le w\le1/(10m)$. Its Poisson probability in the angular interval of radius $1/m$ about its argument is bounded below by an absolute constant. Indeed, writing $b=1-|a_g|>0$, its density relative to angular Haar at displacement $t$ is at least $b/(b^2+t^2)$. Integrate on $[-b,b]$, with the boundary point-mass case immediate. On $|\theta|\le14/m$ the real part of every summand in $F_K$'s geometric sum is at least $\cos(14/100)>1/2$, hence $F_K\ge K/4$ there.

For $g,h\in S$ with angular distance at most $12/m$, the functions $`F_K*\mu_g`$ and $`F_K*\mu_h`$ are therefore each $\gg m$ on the interval of radius $1/m$ about $\arg g$. This interval lies in $I^+$. The integral of their product on $I^+$ is $\gg m$. The terms for all ordered pairs are nonnegative in the expansion of $f^2$. Thus the number $T$ of such ordered pairs, including each point paired with itself, is $O(\ell d^2/m+dJ)$. To select separated points, order $S$ uniformly at random and take each point preceding all its distinct neighbors within $12/m$. No two selected points are neighbors. By Cauchy–Schwarz the expected count is at least $|S|^2/T$, which proves (1).

The Fejér estimate with previously separated Salem conjugates bounds the conditioning of their evaluation matrix. Here the discriminant estimates how many suitably separated conjugates can first be selected from an arbitrary reciprocal polynomial. [Evaluation on separated unit-circle conjugates](../../research/lehmer-mahler-measure/neutral-conjugate-separation-and-finite-salem-volume.md#a-lower-bound-for-the-neutral-fourier-matrix)

The interval length hypothesis in (1) can alternatively be taken as $\ell\ge C\sqrt{J\log(2d)/d}$ with a sufficiently large absolute $C$. Indeed the unfolded power sum $\sum_i e^{ik\arg\rho_i}$ differs from $s_k$ by at most $k\sum_i|\log|\rho_i||=2k\log M$. Apply the Erdős–Turán discrepancy inequality at cutoff $\lfloor\sqrt d\rfloor$. Cauchy–Schwarz and (2) bound the sum of $|s_k|/k$ up to that cutoff by $O(\sqrt{dJ\log(2d)})$. The two other errors are $O(\sqrt d)$ from truncation and $`O(\sqrt d\,\log M)`$ from unfolding. Thus the required initial count still holds and the annular and separation arguments apply. [Erdős–Turán discrepancy inequality, Theorem 16.3](https://public.websites.umich.edu/hlm/math775/ch16.pdf#page=6)
