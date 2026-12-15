# Exact binary growth from the arguments of the expanding conjugates

Let $x$ be a nontorsion algebraic unit. Let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and put $H=\log M(x)$, where $M(x)$ is its Mahler measure. Take the distinct arguments of the reciprocals of the expanding conjugates. Let $v$ be their number and $u$ the number of conjugate pairs of nonreal arguments, so $v\le 2u+2$. Define integers

~~~math
 b=2v,\qquad K=1+32(b-1)^2,\qquad T=200Kb,\qquad L=2KT^u .
~~~

**Theorem.** If $H\le 1/(100L^2)$, then

~~~math
 Y_n(x)\ge M(x)^n\quad(n\ge1),\qquad
 \lim_{n\to\infty}Y_n(x)^{1/n}=M(x).
~~~

The hypothesis allows arbitrarily many real expanding conjugates and arbitrarily many expanding conjugates on each of the selected rays. In particular, along a sequence with $H\to0$ for which the limiting growth rate is strictly less than $M(x)$, the number $u$ of distinct nonreal exterior argument pairs satisfies

~~~math
 u\ \ge\ c\,\frac{\log(1/H)}{\log\log(1/H)}
~~~

for an absolute $c>0$ and all sufficiently small $H$. Indeed $\log(100L^2)\le C(u+1)\log(u+2)$ using $v\le2u+2$, and failure implies $\log(1/H)<\log(100L^2)$. If all expanding conjugates are real, a separate argument gives the larger range $H<1/44$. [Markov–Newman bound on real exterior roots](real-expanding-conjugates-and-the-markov-newman-inequality.md)

## A double zero at each prescribed point on the circle

Write $\zeta_1,\ldots,\zeta_v$ for the distinct unit complex numbers specifying the reciprocal exterior rays. Write $`\|A\|_1`$ for the sum of absolute Taylor coefficients. The interpolation polynomial $F$ on the nodes $1+32j^2$, $0\le j<b$, has degree at most $K$, constant one, $`\|F-1\|_1<5/4`$ and a zero of multiplicity at least $b$ at one. Its coefficients after the constant term are the negatives of the Lagrange weights for evaluation at zero on those nodes. [Explicit coefficients and proof of the norm bound](binary-subset-sums-on-arbitrary-conjugates-close-to-the-unit-circle.md#a-rational-interpolation-polynomial)

There is an even integer $q\le 2T^u$ such that $|1-\zeta_i^q|\le 2\pi/T$ for all $i$. Use one angle from each nonreal conjugate pair and apply the pigeonhole principle to the first $T^u+1$ multiples, starting at zero, of the vector of doubled angles modulo $2\pi$. Two lie in the same one of $T^u$ equal boxes. Twice the difference of their indices works for the complex pairs and maps both real phases to one. For $u=0$ take $q=2$.

Put $D(z)=F(z)/(1-z)^b$ and set

~~~math
 \Phi(z)=D(z^q)\prod_{i=1}^v(1-\bar\zeta_i^{\,q}z^q)^2 .
~~~

It is real, has constant one, degree at most $L$ and double zeros at all the $\zeta_i$. To bound its norm, set $\delta=2\pi/T$ and expand the difference from $F(z^q)$ in the perturbations $`\bar\zeta_i^{\,q}-1`$, using each perturbation twice. In the terms of order $j$ the common polynomial factor before substitution is $F(z)/(1-z)^j$, times a monomial of modulus one on the unit circle. Its coefficient norm is at most $(9/4)\binom Kj$. Indeed it is a polynomial of degree at most $K-j$, and the first $K-j+1$ coefficients of $(1-z)^{-j}$ have sum $\binom Kj$ for $j\ge1$. Thus

~~~math
 \|\Phi-F(z^q)\|_1
 \le \tfrac94\sum_{j=1}^b\binom bj\delta^j\binom Kj
 \le \tfrac94\big(e^{bK\delta}-1\big)<\tfrac18 .
~~~

Here $bK\delta=2\pi/200<7/200$. Consequently $`\|\Phi-1\|_1<11/8`$ and $`\|\Phi\|_1<19/8`$.

## Putting all radial levels on their rays

List the reciprocals of all exterior conjugates as $w_j=r_j\xi_j$, with $0<r_j<1$ and each $\xi_j$ one of the $\zeta_i$. Put $h_j=-\log r_j$, so $\sum_j h_j=H$. In particular $r_j\ge1/2$ under the hypothesis. Define

~~~math
 b_j(z)=\frac{r_j-z/\xi_j}{1-r_jz/\xi_j},\qquad B(z)=\prod_j b_j(z).
~~~

Each factor has modulus one on the unit circle. The product has real coefficients, $B(0)=e^{-H}$ and $B(w_j)=0$ for every $j$. On the unit circle, writing $t_j=|z-\xi_j|>0$, one has

~~~math
 |1-b_j(z)|\le 3h_j/t_j,\qquad |b'_j(z)|\le 4h_j/t_j^2.
~~~

These follow from $|1-r_jz/\xi_j|^2=(1-r_j)^2+r_j t_j^2$ and $1-r_j\le h_j$. The double zero of $\Phi$ at $\xi_j$ gives $`|\Phi'(z)|\le L^2\|\Phi\|_1 t_j`$ and $`|\Phi(z)|\le L^2\|\Phi\|_1t_j^2/2`$ by integrating its second derivative along the chord. Telescoping on the circle gives $|B-1|\le\sum_j|b_j-1|$, and the product rule gives $|B'|\le\sum_j |b'_j|$. Combining these inequalities and using continuity at the phases yields

~~~math
 \|(\Phi(B-1))'\|_\infty\le 5L^2\|\Phi\|_1 H .
~~~

For any function $A$ analytic on a neighborhood of the closed disk, Parseval with normalized angular measure and Cauchy–Schwarz give $`\|A\|_1\le |A(0)|+(\pi/\sqrt6)\|A'\|_2`$. Applying this to $A=\Phi(B-1)$ yields $`\|A\|_1\le H+16L^2H`$. Since $e^H\le2$ and $e^H-1\le2H$ in the stated range, the normalized rational function $G=e^H\Phi B$ satisfies

~~~math
 G(0)=1,\qquad \|G-\Phi\|_1\le (e^H-1)\|\Phi\|_1+e^H\|A\|_1
 <39L^2H,\qquad \|G-1\|_1<11/8+39/100<2.
~~~

Write $G=N/E$ with real numerator and denominator coming from the displayed factors, both with constant one. All zeros of $E$ lie outside the closed unit disk. The Taylor truncations of $1/E$ therefore converge in the coefficient norm. Multiplying each truncation by $N$ preserves the constant one and every prescribed zero $w_j$. At a finite truncation this gives a real polynomial with coefficient tail strictly below two and a zero at every reciprocal exterior conjugate.

## Counting the binary words at every width

Apply the binary rounding and companion-block volume bound to this polynomial and the conjugation-closed list of all $s$ expanding conjugates. The last term of each geometric sum in that bound gives $Y_n(x)\ge c_x M(x)^n$ for all $n\ge2s$, with $c_x>0$ independent of $n$. At every fixed width $j$ concatenation gives $Y_j(x)^k\ge Y_{kj}(x)$. Taking $`k`$th roots and sending $k$ to infinity gives $Y_j(x)\ge M(x)^j$. Finally the lattice of embeddings of $\mathbb Z[x]$ gives $Y_n(x)\le C_x(1+n)^{\deg x}M(x)^n$, proving equality of the limiting rates. [Rounding and volume estimate](uniform-binary-rounding-and-volume-for-companion-blocks.md) · [Lattice upper bound](real-expanding-conjugates-and-the-markov-newman-inequality.md#counting-the-native-binary-words)

## A degree cutoff from the fraction of conjugates off the circle

Suppose now the minimal polynomial $P$ of $x$ is reciprocal and $1<M(x)<1.177$. Let $d=\deg P$ and let $t$ count all conjugates off the unit circle, including the contracting ones. With $v$ as above, put

~~~math
 J=2+\log\left(dM(x)^2/|\mathop{\mathrm{disc}}(P)|^{1/d}\right).
~~~

Then $t<200\sqrt{v dJ}$. In particular, fix an integer $V\ge1$ and $0<\gamma\le1$. For units with at most $V$ exterior rays and at least $\gamma d$ conjugates off the unit circle, put $A=40000V/\gamma^2$. Every such reciprocal unit of measure below $1.177$ has

~~~math
 d<4A\log(4A).
~~~

For the proof, fold each conjugate $g$ into the closed unit disk by taking $a_g=g$ if $|g|\le1$ and $a_g=1/\bar g$ otherwise. The fold preserves the argument and $-\log|a_g|=|\log|g||$. Reciprocity and conjugation put all $t$ off-circle conjugates on the same $v$ rays as the exterior conjugates. This set of rays is closed under conjugation and hence also equals the arguments of the exterior reciprocals. Since $\sum_g |\log |g||=2H<1/2$, at least $t/2$ off-circle conjugates have $-\log|a_g|\le1/t$.

Let $\mu$ be the sum of the Poisson probability measures of the folded points on the circle, using the point mass for a boundary point. All circle integrals use Haar probability. Write $F_t(\theta)=t^{-1}|\sum_{k=0}^{t-1}e^{ik\theta}|^2$ and $`f=F_t*\mu`$. Its mean is $d$. The discriminant energy bound gives

~~~math
 \|f-d\|_2^2\le 2\sum_{k=1}^{t-1}\left|\sum_g a_g^k\right|^2
 \le 2e t dJ,\qquad 2\le J\le 2+\log d+2H .
~~~

Here $t\le d$. Parseval and $|\widehat F_t(k)|\le1$ give the first inequality. The second follows by inserting the weight $1/k$ in the discriminant estimate. The bounds on $J$ follow from integrality of the nonzero discriminant and the Vandermonde determinant bound. [Discriminant energy for the folded conjugates, equation (2)](separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy)

Let $E$ be the union of angular intervals of radius $2/t$ around the $v$ rays. For a qualifying folded point of modulus $r<1$, put $b_0=1-r\le1/t$. Its Poisson density at angular displacement $s$ is at least $b_0/(b_0^2+s^2)$, by $2(1-\cos s)\le s^2$. Integrating over $|s|\le b_0$ gives mass at least $1/4$ within distance $1/t$ of the ray. Also $F_t(s)\ge t/4$ when $|s|\le1/t$, since every summand in its geometric sum has real part greater than $1/2$. The Fejér measure therefore assigns mass at least $1/(4\pi)$ to this interval centered at zero. Their convolution sends mass at least $1/(16\pi)$ into $E$ by the triangle inequality on the circle. Positivity of the other terms and the upper bound $|E|\le 2v/(\pi t)$ give

~~~math
 \frac{t}{32\pi}\le\int_E f
 \le d|E|+\sqrt{|E|}\,\|f-d\|_2
 \le \frac{2dv}{\pi t}+2\sqrt{e v dJ/\pi}.
~~~

If $t\ge200\sqrt{v dJ}$, multiplying by $32\pi$ bounds the right side by $(32/200+64\sqrt{\pi e})\sqrt{v dJ}<200\sqrt{v dJ}$, using $J\ge2$. This contradiction proves the stated bound. Thus $t\ge\gamma d$ and $v\le V$ imply $d<A(3+\log d)$. For $A\ge40000$ one has $4A\log(4A)>A(3+\log(4A\log(4A)))$, and $y/(3+\log y)$ increases for $y\ge1$. This proves the numerical cutoff.

It yields an effective positive exponential rate on this class at every width. For $M(x)\ge1.177$ the two-group estimate already gives $Y_n(x)\ge1.1768^n$ in every degree. Below $1.177$, enumerate the monic reciprocal irreducible nontorsion inputs up to the degree cutoff and the coefficient bounds $|P_j|\le1.177\binom dj$. From each polynomial on this finite list choose an exterior conjugate. By algebraic root isolation one can find a single integer $k\ge1$ for which every selected modulus raised to the $`k`$th power exceeds two. All binary sums of the original sites with exponents $0,k,2k,\ldots<n$ are then distinct by dominance of the last differing term. This gives $Y_n(x)\ge2^{\lceil n/k\rceil}$ on the finite list, completing the positive bound for the class. An empty list leaves only the large-measure estimate. Sequences with $t/d\to0$ lie outside this cutoff, including Salem numbers of unbounded degree with $t=2$. [Large-measure estimate and rational constants](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

One explicit choice valid for the entire class is $k=4\lceil4A\log(4A)\rceil$. Dimitrov's theorem and reciprocity give an exterior modulus at least $2^{1/(4d)}$ for every polynomial on the finite list, so its $`k`$th power exceeds two. The large-measure rate $1.1768$ also exceeds $2^{1/k}$, giving $Y_n(x)\ge 2^{n/k}$ for every member of the class at every width without running the enumeration. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)
