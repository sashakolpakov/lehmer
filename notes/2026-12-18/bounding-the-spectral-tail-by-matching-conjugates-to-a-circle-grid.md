# Bounding the spectral tail by matching conjugates to a circle grid

Let $Q$ be monic of degree $1\le d\le n$ with distinct nonzero roots of modulus at most two. Take the spans of the coefficient vectors of
~~~math
          Q,TQ,\ldots,T^{n-1}Q,\qquad
          T^n Q,T^{n+1}Q,\ldots,T^{2n-1}Q .
~~~
Write $t_1\ge\cdots\ge t_n$ for the negative logarithms of the sines of their principal angles. These are the [logarithmic spectral contributions (1)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates). Only the first $d$ can be positive.

Fix $0\le h<d$ and **retain any $l=d-h$ roots** $z_i$. Assign them injectively to any $l$ of the $d$ evenly spaced points $\xi_i$ on the unit circle, allowing a common rotation. Put
~~~math
 \begin{aligned}
      u_i &=4+d|\arg(z_i/\xi_i)|+d|\ln|z_i||,\qquad W=\sum_i u_i,
      \\ U_{ij}&=\max(u_i,u_j),\qquad
      b_{ij}=\frac d{2\pi}|\arg(\xi_i/\xi_j)|.
 \end{aligned}
~~~
Angles lie in $[-\pi,\pi]$. Thus $b_{ij}$ is the circular distance in grid steps. For every $R\ge0$ we prove
~~~math
 \boxed{\displaystyle
   \sum_{i>h}(t_i-R)_+
    \le \frac l2\ln(1+(n/d)e^{-2R})+C W+
    \sum_{\substack{i\lt j\\ b_{ij}\lt U_{ij}}}
        \ln_+\frac{U_{ij}}{d\max(|z_i-z_j|,U_{ij}/n)} .}               \tag{1}
~~~
Here $\ln_+ x=\max(0,\ln x)$ and $C$ is absolute. Only nearby assigned indices enter the pair sum. Even arbitrarily close roots cost at most $\ln(n/d)$ per pair. In particular
~~~math
               \sum_{i>h}t_i\ll W\ln(2n/d).                            \tag{2}
~~~
Indeed there are at most $2W$ pairs after charging each to its larger $u_i$. For an algebraic unit with log measure at most $\ln2$, the radial contribution to $W$ is at most $2d\ln2$ by the product formula. The estimates allow free removal of any $h$ conjugates at the cost of discarding the largest $h$ spectral terms.

## A determinant inequality for the retained roots

Use the $l$ by $s$ matrix $V_s=(z_i^a)_{i,0\le a<s}$, the diagonal matrix $Z=\mathrm{diag}(z_i)$, and put
~~~math
   K=V_d V_d^*,\qquad M=V_{n+d} V_{n+d}^*,\qquad D=I+\omega Z^n,
                        \qquad |\omega|=1 .
~~~
For every $\omega$ with $D$ invertible we claim
~~~math
          2\sum_{i>h}(t_i-R)_+
           \le \ln\frac{\det(DKD^*+6 e^{-2R} M)}
                          {|\det D|^2\det K}.                         \tag{3}
~~~
In this formula the matrices have only $l$ rows and columns. In particular (3) allows use of a ratio of two positive determinants before estimating root distances.

Let $P(T)=\prod_i(T-z_i)$ and enlarge the two spaces by replacing $Q$ by $P$ and taking $n+h$ shifts in each, keeping the starting exponents $0,n$. The original spaces are included by multiplication by $Q/P$. In their respective windows of $n+d$ coordinates the enlarged spaces are both $\ker V_{n+d}$. Their intersection consists exactly of multiples of $P$ supported in the common $d$ coordinates and has dimension $h$. The singular values of the cross matrix for the original spaces are bounded by those for the enlarged spaces at each index, by restriction and orthogonal projection. We can thus discard the first $h$ singular values of the enlarged matrix, all equal to one, and estimate the rest.

Project both enlarged spaces onto the common coordinates. The two restrictions of their orthogonal projectors to these coordinates are $I-X,I-Y$, where
~~~math
            X=V_d^* Z^{*n}M^{-1}Z^n V_d,\qquad
            Y=V_d^* M^{-1} V_d.
~~~
Indeed the last $d$ columns of the left evaluation matrix are $Z^n V_d$ and the first $d$ on the right are $V_d$. The cross matrix factors through the common coordinates. Its nonzero squared singular values are therefore the nonzero eigenvalues of
~~~math
                 (I-X)^{1/2}(I-Y)(I-X)^{1/2}.
~~~
This follows by factoring the cross matrix as $`L^*J`$, with $L,J$ the two restriction maps on orthonormal bases, so $`LL^*=I-X`$ and $`JJ^*=I-Y`$. The $h$ eigenvalues equal to one occur on $\ker V_d$. On its orthogonal complement $\mathcal U$ of dimension $l$, the squared sines are the eigenvalues of
~~~math
             S=X+(I-X)^{1/2}Y(I-X)^{1/2}\succeq (X+Y)/3 .
~~~
For the inequality use $`\|Y^{1/2}v\|\le\|Y^{1/2}(I-X)^{1/2}v\|+\|X^{1/2}v\|`$, since $0\preceq X,Y\preceq I$ and $(1-\sqrt{1-x})^2\le x$ on $[0,1]$. Extra zero singular values contribute zero to the logarithms.

Adding the two vectors $M^{-1/2}V_d v$ and $\omega M^{-1/2}Z^n V_d v$ gives
~~~math
           S\succeq \tfrac16 V_d^*D^*M^{-1}D V_d\quad\text{on }\mathcal U .
~~~
The map $V_d$ restricted to $\mathcal U$ is invertible onto the row-coordinate space. The log contribution above $R$ from a squared sine $s$ is at most $\frac12\ln(1+e^{-2R}/s)$. Sum over eigenvalues and use the last matrix inequality. Taking the determinant of the resulting identity plus inverse, or conjugating by $DV_d$ on $\mathcal U$, gives (3).

## Smoothing the numerator before estimating the discriminant

Put $\Delta(z)=\prod_{i<j}(z_i-z_j)$, $M_i=\max(1,|z_i|)$ and $H=\sum_i\ln M_i$. For fixed $\omega$ the numerator of (3) is the Gram determinant of the rows of
~~~math
                        [\,DV_d,\ \sqrt6 e^{-R}V_{n+d}\,].
~~~
Every maximal minor is alternating in the $z_i$, hence divisible by $\Delta(z)$ as a polynomial. Consequently
~~~math
       \tfrac12\ln\det(DKD^*+6e^{-2R}M)-\ln|\Delta(z)|
~~~
is the log Euclidean norm of a vector of polynomials by Cauchy–Binet. It is subharmonic separately in each root. Equivalently, one can choose a unit linear functional attaining this norm at the original roots and apply the scalar submean inequality to that polynomial.

Perturb $z_i$ independently by a point uniform on the circle of radius $u_i/n$ about zero, writing the perturbed roots as $w_i$. We have $\max(1,|w_i|)\le M_i e^{u_i/n}$. The squared norm of the $`i`$th row at the new points is bounded by
~~~math
       M_i^{2(n+d-1)} e^{4u_i}
                       (4d+6e^{-2R}(n+d)).
~~~
For the Vandermonde term the circle mean of a logarithm gives
~~~math
       \mathbb E\ln|w_i-w_j|\ge\ln\max(|z_i-z_j|,U_{ij}/n).
~~~
Indeed average first in the variable of larger radius and then in the other variable. The first mean is the maximum of the fixed log radius and the log distance to the other point. The second mean preserves both lower bounds. Applying Hadamard to the perturbed numerator and using $4d+6e^{-2R}(n+d)\le10d(1+e^{-2R}n/d)$ therefore gives
~~~math
 \begin{aligned}
 \tfrac12\ln\det(DKD^*+6e^{-2R}M)-\ln|\Delta(z)|
  &\le (n+d-1)H+O(W)+\tfrac l2\ln d
  \\ &\quad+\tfrac l2\ln(1+(n/d)e^{-2R})
  \\ &\quad-\sum_{i\lt j}\ln\max(|z_i-z_j|,U_{ij}/n).
 \end{aligned}                                                        \tag{4}
~~~
The bound is independent of $\omega$. On averaging (3) over the unit circle, the contribution of $\ln|\det D|$ is exactly $nH$ by Jensen. The finitely many singular phases have measure zero.

## A Fourier minor in the denominator

Rotate all the assigned grid points by the same angle $v$, uniform on $[-\pi/d,\pi/d]$, and write $y_i=e^{iv}\xi_i$. The rows of $d^{-1/2}V_d(y)$ are orthonormal. Hence $\sqrt{\det K}$ is at least the absolute determinant of $`d^{-1/2}V_d(z)V_d(y)^*`$. Its entries are geometric sums with the same numerator in each row, since $y_j^d$ is independent of $j$. The Cauchy determinant formula gives
~~~math
     \sqrt{\det K}\ \ge
       \ d^{-l/2}\prod_i|1-z_i^d\overline{y_1}^{\,d}|
        \frac{|\Delta(z)|\,|\Delta(\xi)|}{\prod_{i,j}|z_i-y_j|}.
~~~
Exceptional grid coincidences can be omitted when integrating. Take logs and average. The product in front contributes $dH$, and we get
~~~math
  \tfrac12\ln\det K-\ln|\Delta(z)|
      \ge -\tfrac l2\ln d+dH+\ln|\Delta(\xi)|
                             -\sum_{i,j}\mathbb E_v\ln|z_i-y_j|.      \tag{5}
~~~
In particular there is no small root separation left in (5).

Since $0<|z_i|\le2$, we have $||z_i|-1|\le(3/2)|\ln|z_i||$. Thus $|z_i-y_i|\le 3u_i/(2d)$. The diagonal terms of the last sum are at most $-l\ln d+O(W)$. Combining (3)–(5), including the mean $nH$, cancels all the $l\ln d$ terms and leaves $-H\le0$. To prove (1) it remains to bound the sum over pairs of the logs of
~~~math
              \frac{|z_i-y_j|\,|z_j-y_i|}
               {|y_i-y_j|\max(|z_i-z_j|,U_{ij}/n)} .                  \tag{6}
~~~

For a pair put $b=b_{ij}$ and $U=U_{ij}$. We have $4b/d\le|y_i-y_j|\le2\pi b/d$. If $b\ge U$, then $|z_i-z_j|\ge b/d$. The cross ratio identity
~~~math
     (z_i-y_j)(y_i-z_j)=(z_i-z_j)(y_i-y_j)+(z_i-y_i)(y_j-z_j)
~~~
bounds the log of (6) by $C u_i u_j/b^2$. Charge each pair to the index with larger $u_i$, breaking ties arbitrarily. There are at most two other indices at each grid distance, so all these charges at $i$ cost $O(u_i^2\sum_{b\ge u_i}b^{-2})=O(u_i)$.

When $b<U$, both numerator lengths are at most $8U/d$. Thus the log of (6) is at most
~~~math
               \ln(16U/b)+\ln_+\frac{U}{d\max(|z_i-z_j|,U/n)}.
~~~
The first terms cost $O(u_i)$ at each charged index by summing $\ln(16u_i/b)$ over positive integers below $u_i$. The second terms are exactly the pair cost in (1), proving the estimate.

## Angular displacement forced by small measure

The same estimate at $h=0$ gives a restriction on **every** algebraic unit of sufficiently small positive log measure $H$, taking $Q$ to be its minimal polynomial. For every matching to a rotated grid we have
~~~math
 \boxed{\displaystyle
              \frac1d\sum_{i=1}^d d|\arg(z_i/\xi_i)|\gg H^{-1/3}.}      \tag{7}
~~~
If each arc of angular length $1/d$ contains at most $A$ conjugates, counted by direction and with multiplicity, we have the additional inequality
~~~math
                 A\left(\frac Wd+\ln(1/H)\right)
                       \gg H^{-1/3}\ln(1/H).                           \tag{8}
~~~
For bounded $A$ this gives an additional logarithmic factor in (7).

Write $D(m)$ for the log volume of $m$ shifts of $Q$ and $G(m)=2D(m)-D(2m)$. By the [Gram limit and angle identity](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima),
~~~math
          D(m)-mH=\sum_{s\ge0}2^{-s-1}G(2^s m)
                         \ll W\ln(2m/d)\quad(m\ge d).
~~~
Here we telescoped and applied (2) at each doubled length. Take $m=\lfloor c d H^{-4/3}\ln(1/H)\rfloor$ with sufficiently small fixed $c>0$. The [degree-uniform fourth-root bound (2)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives
~~~math
           D(m)+d\gg c^{1/4}d H^{-1/3}\ln(1/H).
~~~
The implicit constant is absolute for sufficiently small $H$ after fixing $c$, since $\ln(m/d)\asymp\ln(1/H)$. Subtract $mH+d$ and divide by $\ln(2m/d)$ to obtain $W\gg d H^{-1/3}$, which proves (7) by the radial estimate.

For (8), all root moduli are at least $e^{-H}\ge1/2$. Thus $|z_i-z_j|\ge|\arg(z_i/z_j)|/\pi$. In (1) charge the final sum to the larger $u_i$ of each pair. For angular distance below $1/d$ there are at most $2A$ partners at $i$, each costing at most $\ln(n/d)$. For distances in $[b/d,(b+1)/d)$ with integer $b\ge1$, at most $2A$ partners each cost at most $\ln_+(\pi u_i/b)$. The sum over $b$ of this last expression is $O(u_i)$ by integral comparison. Consequently $G(n)\ll A(W+d\ln(2n/d))$. Telescope again at the chosen $m$ to get (8).

## Application to the dyadic minima

Use the [Gram minima and the two convergent sums (2)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#the-two-convergent-sums), with $n=2^j$, minimizing polynomial $Q_j$, degree $d_j$, rate $a_j$ and $k_j=\lfloor\sqrt n/j^{5/2}\rfloor$. At these minima $\ln M(Q_j)\le a_j<0.17$ eventually, so the hypotheses on the roots hold. Define $W_j$ as the least $W$ after deleting $k_j$ roots and matching the rest, or zero when $k_j\ge d_j$.

A sufficient condition for the uniform gap is
~~~math
                     \sum_j\frac{ W_j\ln j}{2^j a_j}<\infty.           \tag{9}
~~~
To see this let $G_j=\sum_i t_{j,i}$ and $\eta_j=(G_j+d_j\ln2)/(n a_j)$ as in the linked note. We may discard the indices $d_j<n/j^6$ from the sum of $\eta_j$. Indeed $G_j\ll d_j\ln n$ by the Gram bounds and integrality of the discriminant, and $a_j\gg(\ln j/j)^3$. On every other index $\ln(2n/d_j)\ll\ln j$. Now (2) controls all terms past $k_j$ and the sum of the normalized first $k_j$ terms converges by the linked result. The normalized degree costs are also summable there. The [comparison of consecutive minima (6)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) proves (9) suffices.

More explicitly, the following set of indices has **finite sum of $\eta_j$** for a sufficiently small absolute $c_0>0$.
~~~math
           W_j\ln j\le c_0 d_j a_j^{-1/3}\ln(1/a_j).                   \tag{10}
~~~
Indeed, outside the discarded degree range the right side of (2) is then at most $(G_j+d_j\ln2)/2$ by the [lower bound (7) for the full angle sum](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#discarding-the-bounded-part-of-each-logarithm), choosing $c_0$ small enough. Move that half to the left and use the same two convergent sums.

For instance if $a_j\ll(\ln j/j)^3$ eventually, the sum of $\eta_j$ diverges. Outside a set of finite $\eta_j$ sum we must have
~~~math
                         W_j/d_j\gg j/\ln j.
~~~
The radial contribution is only $O(d_j)$, so this forces large **mean angular displacement in grid steps**, even after deleting the allowed exceptional roots. The estimates do not preclude this displacement. Establishing the uniform gap remains open.
