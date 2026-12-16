# The level needed for global weight-two accuracy after a first drop

Let $S$ be the finite set of indices whose first-drop score bit $(G_{64m^6}/1024)\bmod2$ equals one. Write $M$ for the first missing index prime to 31, $A=|S|$ and $D=\max S$. The score comparison gives $M\ge2$, includes every positive index below $M$ prime to 31, and puts $S\subset[1,(17/6)^{1/6}M)$ with all multiples of 31 excluded. In particular $A\asymp M$ and $D\asymp M$ with absolute constants. Set $C=5/4$, $q=e^{2\pi iz}$ and
~~~math
 L_S(z)=C+\sum_{m\in S}\frac{m q^m}{1-q^m},\qquad
 E_N(S)=\inf_{F\in M_2(\Gamma_1(N))}
       \sup_{x\in\mathbb R,\ y>0} y^2\big|L_S(x+iy)-F(x+iy)\big|.
~~~
For **every** $N=31^j$, $j\ge1$, after any first drop,
~~~math
          E_N(S)\ \asymp\ \min(1,M/N),                              \tag{1}
~~~
uniformly in the drop and the level. Thus a sufficiently small target error $\varepsilon$ requires and, on this tower up to an absolute factor, admits level of order $M/\varepsilon$. If the benchmark always wins, $L_S$ is itself the level-31 Eisenstein series, giving zero error throughout the tower. [Score bits and the length of their transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

One piece of the modular symmetry already holds for the unrestricted minimum. If $a_n=[q^n]L_S$ for $n\ge1$, then $a_n=\sum_{m\mid n,\ m\in S}m$. Since all permitted $m$ are coprime to 31, $a_{31n}=a_n$ for every $n$. Equivalently $U_{31}L_S=L_S$ in both branches, including the constant term. Here $G_k$ minimizes $2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion units, and $P^{[k]}$ raises each root to its $k$th power with multiplicity. This specifies which series the modular test concerns.

## A pair of points at the same height

The lower bound works for any integral-weight-two holomorphic form transforming with trivial multiplier on $\Gamma(N)$, even if its group is larger. For every positive multiple $k$ of $N$, the matrix with rows $(1,0),(k,1)$ sends $z_-=(-1+i)/k$ to $z_+=(1+i)/k$ with weight-two factor $(kz_-+1)^2=-1$. Thus $F(z_+)=-F(z_-)$. The real Fourier coefficients of $L_S$ give $L_S(z_-)=\overline{L_S(z_+)}$. If $\varepsilon$ denotes the global error of this form, addition and the triangle inequality give the exact finite test
~~~math
             \varepsilon\ \ge\ k^{-2}|\Re L_S((1+i)/k)|.             \tag{2}
~~~
For $k\ge4D$, expanding $1/(e^w-1)$ at $w=2\pi(1-i)m/k$ yields
~~~math
 \frac{\Re L_S((1+i)/k)}{k^2}
   =\frac{A}{4\pi k}
     +\frac{C-\tfrac12\sum_{m\in S}m}{k^2}
     +O\!\left(\frac{\sum_{m\in S}m^2}{k^3}\right).                \tag{3}
~~~
Indeed $1/(e^w-1)=1/w-1/2+O(|w|)$ uniformly on the indicated compact segment after removing the pole. In particular (2) at $k=N$ supplies the leading lower bound $(1-o(1))A/(4\pi N)$ whenever $N/D\to\infty$.

Uniformly over all levels, there is an absolute $K$ such that $\Re L_S((1+i)/k)\ge k A/(8\pi)$ whenever $k\ge KD$, since $C>0$ and $\sum m^t\le A D^t$ for $t=1,2$. Take the least positive multiple of $N$ at least $KD$. It is at most $KD+N$, so (2) gives $\varepsilon\ge A/(8\pi(KD+N))$. This proves the lower half of (1).

## Upper bound at both ends of the tower

At all levels of the tower take $F=(31E_2(31z)-E_2(z))/24$, whose constant is $C$. Its positive Lambert weights include every member of $S$. The absolute value of the missing tail, multiplied by $y^2$, is at most
~~~math
 y^2\sum_{m\ge1}\frac{m}{e^{2\pi my}-1}
 \ \le\ y^2\int_0^\infty\frac{t}{e^{2\pi ty}-1}\,dt=\frac1{24}.
~~~
The inequality uses the decrease of the summand in its real argument.

For $N$ larger than an absolute multiple of $1+D$, the even periodic construction on the units modulo $N$ gives a holomorphic weight-two Eisenstein form on $\Gamma_1(N)$ with the same constant and global error $O(A/N)$. It extends the weights from $S$ to their positive and negative residue classes and adjusts two further pairs near $N/3$ and $N/2$. The missing Lambert weights are then zero up to order $N/4$ and have absolute mass $O(A)$ in each interval of length $N$. Summing the decreasing kernel at that spacing gives the stated global bound. The two estimates imply the upper half of (1), also at intermediate levels by $D\asymp A\asymp M$. [Construction, including the prescribed constant term](the-critical-cusp-error-for-modular-approximation-of-the-first-drop.md#approximating-at-every-height)

The same proof applies at any fixed positive threshold $1<t\le2$ to $S_t=\{m:31\nmid m,\ G_m\ge t^m\}$. If a unit has measure below $t$, the set contains the eligible prefix before its first omission $M$ and has no element $\ge2M$, so the constants in (1) are again absolute. If all measures are at least $t$, the distance is zero at every tower level. For a first reaching width $w\ge2$ in an ordinary prime cycle, the truncated selector $1\le m<w$, $31\nmid m$, has the same order $\min(1,w/N)$ since $A,D\asymp w$. These level estimates determine the accuracy available in either branch. They leave open which branch holds for the unrestricted scores. [Ordinary-width persistence after the first omission](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#the-two-arithmetic-applications)

## Exact error on the original prime-level modular curve

For a prime $\ell$, set $C_\ell=(\ell-1)/24$ and $E_\ell(z)=(\ell E_2(\ell z)-E_2(z))/24$. Give $L_S$ the same constant $C_\ell$. For **every** finite subset $S\subset\{m\ge1:\ell\nmid m\}$ the exact best error with trivial character is
~~~math
 \inf_{F\in M_2(\Gamma_0(\ell))}
    \sup_{x\in\mathbb R,\ y>0} y^2|L_S(x+iy)-F(x+iy)|
     =\frac{\ell-1}{24\ell}.                                        \tag{4}
~~~
The infimum is attained by $E_\ell$. For the full infinite selector the distance is zero. In particular a finite first drop gives exactly $5/124$ on $\Gamma_0(31)$, independently of its location.

Indeed finite error forces the constant of $F$ at infinity to equal $C_\ell$. The differential $F(z)\,dz$ on $X_0(\ell)$ has possible poles only at its two cusps. Their widths at infinity and zero are $1$ and $\ell$. If $a_0$ denotes the constant of $z^{-2}F(-1/z)$ at infinity, the sum of residues gives $C_\ell+\ell a_0=0$, since a cusp of width $w$ and constant $a$ contributes $wa/(2\pi i)$. It follows that $y^2 F(iy)\to C_\ell/\ell$ as $y\downarrow0$. For finite $S$, $L_S(iy)=O_S(1+y^{-1})$, which proves the lower bound. [Cusp expansions and differentials on modular curves, Milne, §§2 and 4](https://www.jmilne.org/math/CourseNotes/MF.pdf)

For the upper bound take $F=E_\ell$. At height $y$ each missing Lambert term has absolute value at most $h_y(m)=m/(e^{2\pi my}-1)$. The function $h_y(t)$ is convex on $[0,\infty)$ by continuous extension at zero. Indeed the second derivative of $v/(e^v-1)$ has the sign of $(v-2)e^v+v+2$, which is nonnegative since it and its first derivative vanish at zero and its second derivative is $ve^v\ge0$.

On any interval $[a,a+\ell]$, the average of a convex function at the $\ell-1$ points $a+j$, $1\le j<\ell$, is at most its integral average over that interval. To see this, divide the interval into $\ell-1$ equal cells. Their midpoints contract towards the common center by the factor $(\ell-1)/\ell$ to give precisely the indicated points. Convexity bounds the contracted average by the midpoint average, which in turn is bounded by the integral average by Jensen's inequality. Apply this to successive intervals starting at $a=0,\ell,2\ell,\ldots$. Consequently, uniformly at all complex arguments of height $y$,
~~~math
 y^2|E_\ell(z)-L_S(z)|
 \le y^2\sum_{\ell\nmid m}h_y(m)
 \le \frac{\ell-1}{\ell}y^2\int_0^\infty h_y(t)\,dt
 =\frac{\ell-1}{24\ell}.
~~~
This completes (4). The Eisenstein coefficient formula gives the weight $1$ on the permitted Lambert terms. [Weight-two Eisenstein series, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

For the positive-gap problem, fix $1<t\le2$ and take just the odd indices with $G_m\ge t^m$. On $\Gamma_0(2)$ the corresponding exact distance is $0$ if every nontorsion unit has measure at least $t$, and $1/48$ otherwise. Indeed in the second case one fixed unit with measure $\mu<t$ makes $G_m\le4^d\mu^m<t^m$ for all sufficiently large $m$. The level is now fixed at two and the numerical threshold is independent of $t$. A **strict** bound below $1/48$ for one fixed $t>1$ would suffice. The non-strict bound holds for every selector by the convexity argument, including a finite one.

Since the missing Lambert terms have nonnegative weights, the largest error of the level-two approximant $F(z)=(2E_2(2z)-E_2(z))/24$ at each height is attained on the imaginary axis. Consequently the strict estimate can be stated without optimizing over any forms. It suffices to find $1<t\le2$ for which
~~~math
  \sup_{y>0}\ y^2
  \sum_{\substack{m\ge1\ {\rm odd}\\G_m<t^m}}
                  \frac{m}{e^{2\pi my}-1}<\frac1{48}.
~~~
A strict bound at each individual $y>0$ follows already from strict convexity. The uniform margin as $y\downarrow0$ is the missing arithmetic estimate.
