# The sign and angular distribution of the first-drop Lambert series

Fix the prime level $B=3$ or $31$ and let $C=(B-1)/24$. For $\Im z=y>0$ and $q=e^{2\pi i z}$ put
~~~math
 L(z)=C+\sum_{m\in S}m\frac{q^m}{1-q^m},\qquad
 E_B(z)=\frac{B E_2(Bz)-E_2(z)}{24}.
~~~
The set $S$ is taken from the actual unrestricted scores $G_m=\min_P2^{\deg P}\|P^{[m]}\|_1$. Here $P$ runs over minimal polynomials of nontorsion algebraic units and the $m$th powers of the roots retain multiplicity.

* At level three, fix $1<t\le2$ and take $S=\{m:3\nmid m,\ G_m\ge t^m\}$. If every unit has Mahler measure at least $t$, this is the full set of positive nonmultiples of three. If some unit has smaller measure, $S$ is finite and contains one. This follows from $M(P)^m\le\|P^{[m]}\|_1\le2^{\deg P}M(P)^m$. [Threshold and normalization](the-elliptic-fiber-of-the-level-three-threshold-product.md)
* At level 31 take $S=\{m:(G_{64m^6}/1024)\bmod2=1\}$. It consists of all positive nonmultiples of 31 if the degree-ten benchmark is optimal. A first drop gives a finite set containing one. [Arithmetic parity alternatives](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

In the full case $L=E_B$ is a weight-two modular form of trivial character on $\Gamma_0(B)$ by its Fourier expansion. The alternatives give a test involving the sign of one explicit real number on each visit to the same quadratic boundary point.

## One sign suffices

Let $\gamma=\left(\begin{smallmatrix}B+1&B+2\\ B&B+1\end{smallmatrix}\right)$, $z_j=\gamma^j i$ for integers $j\ge1$. Then the following are equivalent:
~~~math
       S\text{ is full}\quad\Longleftrightarrow\quad
       \Re L(z_j)>C\text{ for infinitely many }j.                       \tag{1}
~~~
Indeed $\gamma\in\Gamma_0(B)$. Write $(c_j,d_j)$ for the bottom row of $\gamma^j$ and $R=\sqrt{(B+2)/B}$. The top row is $(d_j,R^2 c_j)$, so $d_j^2-R^2 c_j^2=1$. At the full selector $E_B(i)>C$ by the positive Fourier coefficients. Modularity gives
~~~math
       \Re E_B(z_j)=(d_j^2-c_j^2)E_B(i)>C
~~~
for every $j$. On the other hand $z_j\to R$, the attracting fixed point, and $R$ is irrational because the valuation at $B$ of its square is $-1$. A finite selector therefore has a limit at $e^{2\pi iR}$ with no pole. For $|w|=1$, $w\ne1$, the real part of $w/(1-w)$ is $-1/2$. Thus $\Re L(z_j)\to C-\frac12\sum_{m\in S}m<C$. This proves (1). For example at level three the matrix has rows $(4,5)$ and $(3,4)$, and the sign tested is that of $\Re(L(z_j)-1/12)$. No size of positive excess is specified.

## Sharp approximation on one orbit with the level allowed to vary

The orbit also gives a fixed tolerance for approximate modularity. Write $h=L(i)>0$. Choose an integer $I\ge B+1$ and a starting depth $J\ge1$. For each subgroup $\Gamma\le\mathrm{SL}_2(\mathbb Z)$ of index at most $I$ and each holomorphic weight-two form $F$ on it with trivial character, measure the error by

~~~math
 \max\left\{\frac{|L(i)-F(i)|}{h},\
       \max_{J\le j<J+I}\frac{y_j|L(z_j)-F(z_j)|}{h}\right\},
 \qquad y_j=\Im z_j .
~~~

Let $d_{J,I}$ be the infimum. For the full selector it is zero for every such $J,I$. For a finite selector,

~~~math
                     d_{J,I}=\frac12+O_S(y_J)
                     \qquad (J\to\infty) .                             \tag{5}
~~~

The error bound is **uniform in $I$**. Thus even if the allowed indices grow arbitrarily and a different level and form are chosen for each block, a fixed tolerance strictly below $1/2$ along unbounded starting depths proves the full selector. The same conclusion holds with only congruence subgroups in the infimum.

To prove this, in the finite case put $\eta_J=\sup_{j\ge J}y_j|L(z_j)|/h$. The series has a finite limit at $R$ and $y_j$ decreases, so $\eta_J=O_S(y_J)$. The right action of $\gamma$ on the left cosets $\Gamma\backslash\mathrm{SL}_2(\mathbb Z)$ returns the identity coset after $k$ steps for some $1\le k\le I$. Each block of $I$ consecutive integers therefore has an index $j$ with $\gamma^j\in\Gamma$. At that index modularity gives the exact equality $y_j|F(z_j)|=|F(i)|$. If the measured error is $d$, the anchor gives $|F(i)|/h\ge1-d$, while the return gives $|F(i)|/h\le d+\eta_J$. Hence $d\ge(1-\eta_J)/2$. Conversely $F=hE_B/(2E_B(i))$ has anchor error $1/2$ and return-window error at most $1/2+\eta_J$ at every point, since $\gamma\in\Gamma_0(B)$. The index of $\Gamma_0(B)$ is $B+1$. This proves (5), including the upper bound in the congruence family. In the full case take $F=E_B$.

If the form is required to interpolate the single value $F(i)=h$, the limiting distance is instead exactly **one** after a drop. Use the same return for the lower bound and double the preceding comparison form for the upper bound. For the original fixed group $\Gamma_0(B)$ the optimal two-point error at $i,z_j$, without imposing interpolation, is exactly

~~~math
       \frac12\left|1-\frac{L(z_j)}{(c_j i+d_j)^2 L(i)}\right|.
~~~

After normalization the form has the same complex value at the two points. The midpoint of the two target values minimizes the larger error, and a scalar multiple of $E_B$ realizes it. This explains why a fixed tolerance is possible even on this single orbit.

## The heights at which a late drop changes the sign

Suppose the selector is finite and $M$ is its first missing positive index prime to $B$. It contains all eligible indices below $M$ and is supported below $2M$. For level $31$ the arithmetic transition bound is $(17/6)^{1/6}M$. At level three a challenger of degree $d$ with $2^d\|P^{[M]}\|_1<t^M$ has $M(P)<t2^{-d/M}$. Hence $2^d\|P^{[k]}\|_1\le4^d M(P)^k<t^k$ for every $k\ge2M$. In both cases $W=\sum_{m\in S}m\gg M^2$ for large $M$.

Write $y_j=\Im z_j=(c_j^2+d_j^2)^{-1}$. There are constants $K_B,k_B>0$ such that for every sufficiently large $M$,

~~~math
 \begin{aligned}
  y_j\ge K_B\ln M/M &\quad\Longrightarrow\quad \Re L(z_j)>C,\\
  y_j\le k_B/M^2 &\quad\Longrightarrow\quad \Re L(z_j)<C .
 \end{aligned}                                                        \tag{4}
~~~

For the first assertion, $\Re E_B(z_j)-C\gg_B1/y_j$ for $j\ge1$ because $d_j^2-c_j^2=1+(R^2-1)c_j^2$. Every missing term has index at least $M$. When $My_j\ge1$ their total magnitude is

~~~math
  \sum_{m\ge M}\frac{m}{e^{2\pi m y_j}-1}
       \ll y_j^{-2}(1+My_j)e^{-2\pi My_j}.
~~~

This is smaller than the benchmark margin throughout the stated range after choosing $K_B$ large.

For the second assertion set $\xi_j=\Re z_j$. The fixed-point identity gives $|z_j-R|=|i-R|/((d_j+Rc_j)|c_j i+d_j|)\ll_B y_j$. Quadratic irrationality gives $\|mR\|_{\mathbb R/\mathbb Z}\gg_B 1/m$ by comparing $R$ with the nearest fraction of denominator $m$ in $BR^2=B+2$. If $y_j\le k_B/M^2$, then $\|m\xi_j\|\ge\|mR\|/2$ for $1\le m\le 2M$ after decreasing $k_B$. The points $mR\bmod 1$ in this range, together with zero, are pairwise separated by $\gg_B1/M$. Sorting the distances to zero gives $\sum_{m\le2M}\|mR\|^{-2}\ll_B M^2$.

With $P_v(u)=(1-e^{-4\pi v})/|1-e^{-2\pi v+2\pi i u}|^2$ we have

~~~math
 2(\Re L(z_j)-C)=-W+\sum_{m\in S}mP_{my_j}(m\xi_j)
            \le -W+O_B(y_j M^4).
~~~

Indeed $P_v(u)\ll v/\|u\|^2$ for $0<v\le1$. The lower bound for $W$ proves strict negativity in (4). Thus the sign can agree with modularity through a growing initial sequence of visits. The recurrence in (1) concerns arbitrarily large depths.

## The proportions of angles above a threshold

For $A>0$ define
~~~math
 V_y(A)=\big|\{x\in\mathbb R/\mathbb Z:y|L(x+iy)|>A\}\big|,\qquad
 B_y=\big|\{x\in\mathbb R/\mathbb Z:\Re L(x+iy)>C\}\big|,
~~~
where the circle has length one. If $S$ is full then $B_y\to1/2$ and $V_y(A)\to P_B(A)>0$ at every fixed $A>0$. Here $P_B(A)$ is the normalized hyperbolic area on $\Gamma_0(B)\backslash\mathbb H$ of the set $\{(\Im z)|E_B(z)|>A\}$. Its large-threshold asymptotic is
~~~math
        \lim_{A\to\infty}A P_B(A)=\frac{B-1}{4\pi(B+1)}.              \tag{2}
~~~
If $S$ is finite, put $W=\sum_{m\in S}m$ and $k_c=\#\{m\in S:c\mid m\}$. The sums below run over $k_c>0$. Then for every fixed $A>0$,
~~~math
 \lim_{y\downarrow0}\frac{V_y(A)}y
 =2\sum_c\varphi(c)
              \sqrt{\max\{0,(k_c/(2\pi A))^2-1\}},
 \qquad
 \lim_{y\downarrow0}\frac{B_y}{\sqrt y}
 =\frac{2}{\sqrt{\pi W}}\sum_c\varphi(c)\sqrt{k_c}.                   \tag{3}
~~~
Consequently $\limsup_{y\downarrow0} V_y(A)/y=\infty$ at just one fixed $A>0$, or $\limsup_{y\downarrow0}B_y/\sqrt y=\infty$, suffices for the full selector. Either proportion in these tests can tend to zero along the chosen heights.

### The full selector on the modular surface

The function $(\Im z)|E_B(z)|$ is $\Gamma_0(B)$-invariant. Its positive level sets have area zero, by real analyticity of $(\Im z)^2|E_B(z)|^2$ and nonconstancy at the cusp. The group has finite covolume and width one at infinity. Expanding closed horocycles therefore give the stated limiting probability. One can first use compactly supported continuous tests and then cut off the cusps, since the limiting hyperbolic probability has total mass one. Positive area above every fixed threshold follows from the nonzero constant term at infinity. [Closed horocycles for congruence subgroups, Proposition 2.3](https://doi.org/10.1007/s00208-021-02267-7)

The prime level has two cusps and hyperbolic area $\pi(B+1)/3$ by the index $B+1$. At infinity the constant of $E_B$ is $C$. The width-one scaling matrix $W_B=\left(\begin{smallmatrix}0&-1/\sqrt B\\\sqrt B&0\end{smallmatrix}\right)$ at zero satisfies $E_B|_2 W_B=-E_B$, by substitution of the quasimodular transformation of $E_2$. Thus both width-normalized cusps have leading absolute value $C$. In a cusp coordinate of height $Y$, the invariant is $Y(C+O(e^{-2\pi Y}))$. Outside the two ends it is bounded. The hyperbolic area beyond $Y_0$ in a width-one end is $1/Y_0$, so the two ends contribute a total $(2C+o(1))/A$ before area normalization. This gives (2). [The weight-two Eisenstein transformation](https://mmasdeu.github.io/modularforms/1_modformslevelone.html)

For the sign, use the lift to $G=\mathrm{PSL}_2(\mathbb R)$ given by $g\mapsto j(g,i)^{-2}E_B(gi)$ with $j(g,i)=ci+d$ for the bottom row $(c,d)$. On the horocycle $g=\left(\begin{smallmatrix}1&x\\0&1\end{smallmatrix}\right)\left(\begin{smallmatrix}\sqrt y&0\\0&1/\sqrt y\end{smallmatrix}\right)$ this value is $y E_B(x+iy)$. In the normalized Haar limit the right rotation angle is uniform and multiplies the lifted form by the corresponding doubled-angle phase. The zeros of the form have area zero. Consequently the real part of its Haar value has no atom at zero and is positive with probability $1/2$. The condition for $B_y$ is that the real part exceed $yC\to0$. Sandwich between fixed thresholds tending to zero and apply equidistribution on the unit tangent bundle. [Lift of the horocycle result and Haar coordinates, Section 2](https://doi.org/10.1007/s00208-021-02267-7)

### The finite selector near each pole

At a reduced rational $x_0=a/c$ with $k_c>0$ the finite sum has expansion
~~~math
       L(x+iy)=\frac{k_c}{2\pi(y-i(x-x_0))}+O_S(1)
~~~
in a fixed neighborhood. Each $m$ divisible by $c$ contributes one to the pole multiplicity sum $k_c$, since its numerator has the factor $m$ and its denominator linearization has the same factor. The remaining arc has a uniform bound. For $V_y(A)$ rescale $x-x_0=uy$. The limiting inequality is $k_c/(2\pi\sqrt{1+u^2})>A$. The expansion confines all relevant $u$ to a fixed bounded interval, and the equality set has length zero even when the limiting maximum equals $A$. Integrating the indicators and summing the $\varphi(c)$ arcs proves the first part of (3).

For the sign let $P_y(v)=(1-e^{-4\pi y})/|1-e^{-2\pi y+2\pi iv}|^2$. Factoring $1-q^m$ into the $m$ linear factors at the $m$th roots gives the exact identity
~~~math
    2(\Re L(x+iy)-C)=-W+\sum_c k_c
                   \sum_{\substack{0\le a<c\\(a,c)=1}}P_y(x-a/c).
~~~
It also follows by expanding the Poisson kernels in Fourier series, including $a=0$ at $c=1$. In a fixed arc about one $x_0$ all other kernels are $O_S(y)$. The kernel at $x_0$ is $O(y/(y^2+|x-x_0|^2))$. Therefore positivity is confined to $|x-x_0|=O_S(\sqrt y)$. Upon setting $x-x_0=u\sqrt y$ the right side tends to $-W+k_c/(\pi u^2)$ for $u\ne0$. Integrating over the two sides of each pole proves the sign formula.

### A bound at a single height

For the finite selector and $|q|<1$ consider
~~~math
 K(q)=W^{-1}\sum_{m\in S}m\frac{1+q^m}{1-q^m}.
~~~
It satisfies $\Re K>0$, $K(0)=1$ and $L=C+(W/2)(K-1)$. For any $b>0$ the mean of $\Re(K/(K+b))$ on each circle is $1/(1+b)$ by harmonicity. It is nonnegative everywhere and at least $1/2$ wherever $|K|\ge b$. Thus the proportion with $|K|\ge b$ is at most $2/(1+b)$. With $t'=A/y$, if $t'\ge2(C+W)$ then $|L|>t'$ implies $|K|>t'/W$, and otherwise the trivial probability bound suffices. Hence at every height
~~~math
                    V_y(A)\le\min(1,\,2(C+W)y/A).
~~~
A measured positive angular fraction therefore gives a lower bound on the total selected index sum in the finite case. The single-angle sign recurrence (1) and the two angular tests in (3) each suffice to prove a uniform positive measure gap if established independently at one level-three threshold $t>1$. Determining that any such threshold passes these tests remains open.
