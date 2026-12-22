# Counting zeros on the annuli of the nullity jumps

## A finite polynomial at each bit length

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. For $m$ positions let $`R_m`$ be the nullity over $`\mathbb F_p`$ of all the rows

~~~math
        (c_0,\ldots,c_{m-1})\in\{-1,0,1\}^m,\qquad
                        \sum_{i\lt m} c_i x^i=0\pmod p .
~~~

Take $`N_s=2^{2^s}`$ for $s\ge 1$, and use prefix length $u=s$ for $`N_s\le n<N_{s+1}`$. Among the inputs with $`R_u<u`$, maximize the last length $m\ge u$ at which $`R_m=R_u`$. Put $`b_n`$ equal to the larger of 300 and the integer part of this maximum divided by $n$. Use 300 for empty or undefined maxima and the initial indices. To make each calculation finite, cap $m$ at $n^3$ throughout. This affects only finitely many indices by the [first decrease theorem](the-first-drop-of-binary-rank-in-one-prime-cycle.md#duration-and-the-abel-limit).

Mark $`N_s`$ if $`b_{N_s}>b_{N_s-1}`$. Define

~~~math
          F_X(z)=1+\sum_{\substack{N_s\le X\\N_s\ \mathrm{marked}}}z^{N_s},
          \qquad F(z)=\lim_{X\to\infty}F_X(z)\quad (|z|<1).
~~~

Only the **occurrence** of a jump is used. By the [integer threshold and radial samples](the-integer-part-of-the-last-constant-nullity-length.md#radial-samples-and-integer-jumps), all sufficiently late changes of $`b_n`$ are increases at the specified indices. Uniform exponential growth of the ordinary binary subset sums holds if and only if there are finitely many marks.

Fix $`0<a<b<\infty`$ and any arc $I$ of the circle of normalized length $\sigma>0$. Count zeros, with multiplicity, on the sector

~~~math
               e^{-b/N_s}<|z|\lt e^{-a/N_s},\qquad z/|z|\in I.          \tag{1}
~~~

**Sufficient finite estimate.** It would suffice to prove that the number of zeros of $`F_{N_s}`$ in (1) is

~~~math
                o\!\left(N_s\left(\frac{\ln\ln s}{\ln s}\right)^3\right)
                         \qquad(s\to\infty).                          \tag{2}
~~~

The estimate is open. The theorem below explains its scale and gives an alternative involving a convergent sum.

## The count at each marked index

List the marks as $`m_1<m_2<\cdots`$. If there are infinitely many, then at $`N_s=m_j`$ the number in (1), for **either** $`F_{m_j}`$ or $F$, is

~~~math
      \boxed{\displaystyle
        \left(\sigma(e^{-2a}-e^{-2b})+o(1)\right)\frac{m_j}{j}.}         \tag{3}
~~~

In fact (3) holds for preimages of any fixed complex value. For targets $`w_j`$ with $`w_j/\sqrt j\to w`$ the same formula holds with an extra factor $`e^{-|w|^2}`$ in the main term.

At a mark $`m_j=N_s`$, every sufficiently late jump adds at least one to $`b_n`$. Hence $`j\le b_{N_s}+O(1)\ll(\ln s/\ln\ln s)^3`$ by the [bound on the integer threshold](the-integer-part-of-the-last-constant-nullity-length.md#the-finite-statistic). Thus (3) contradicts (2). With finitely many marks the polynomials stabilize and (2) follows immediately. At the unmarked indices the degree can be at most $`N_{s-1}=\sqrt{N_s}`$, so a subsequence that misses the marks cannot give this conclusion.

A related equivalent condition is that for just one arc of positive length the zeros of $F$ obey the Blaschke condition there,

~~~math
              \sum_{\substack{F(z)=0,\ |z|<1\\ z/|z|\in I}}
                                  (1-|z|)<\infty .                    \tag{4}
~~~

Indeed the annuli for successive marks are eventually disjoint. Each contributes at least $(a\sigma(e^{-2a}-e^{-2b})+o(1))/j$ by (3), and the harmonic series diverges. In the finite case $F$ is a polynomial with $F(0)=1$. These tests require no boundary convergence of the original Abel average as a hypothesis.

## Local distribution on the angular grid

Assume infinitely many marks and write $`m_i=2^{\ell_i}`$, so $`m_{i+1}\ge m_i^2`$. Set $`m=m_j`$. For a uniform angle $\theta$ in the grid $`\{0,1/m,\ldots,(m-1)/m\}`$ put

~~~math
              S(\theta)=1+\sum_{i\lt j}e^{2\pi i m_i\theta}.
~~~

For each bounded Jordan measurable set $E$ in the plane we have

~~~math
   j\Pr\{e^{2\pi i\theta}\in I,\ w_j-S(\theta)\in E\}
        \longrightarrow \frac{\sigma}{\pi}e^{-|w|^2}
                                         \mathop{\mathrm{area}}(E).     \tag{5}
~~~

Here the grid restriction is important for the zero count.

To see this, write $\theta$ with $`\ell_j`$ fair independent binary digits. Put $h=\lceil\ln j\rceil$. Use only the first $`\ell_h`$ digits to decide arc membership and to evaluate the terms with $`i<h`$. The arc decision costs probability $`O(1/m_h)=o(1/j)`$, and truncating these terms costs at most $`2\pi h m_{h-1}/m_h=o(1)`$ in the sum. Given these first digits, for each $`h\le i<j`$ take the digits from $`\ell_i+1`$ through $`\ell_{i+1}`$ and append a fresh independent random tail. This replaces the remaining terms by $l=j-h$ independent uniform unit vectors, changing their sum by at most

~~~math
                    2\pi\sum_{i=h}^{j-1} m_i/m_{i+1}=o(1).
~~~

The conditional initial sum is uniformly $O(h)=o(\sqrt l)$.

The vector sum divided by $\sqrt l$ has density converging uniformly to $`\pi^{-1}e^{-|z|^2}`$. Indeed its characteristic function on $\mathbb R^2$ is $`\psi(|\xi|/\sqrt l)^l`$ with $\psi(t)$ the characteristic function of the cosine of a uniform angle. The [elementary estimate for this integral](the-integer-part-of-the-last-constant-nullity-length.md#a-bounded-projection-on-a-fraction-of-the-circle) gives $\psi(t)=1-t^2/4+O(t^4)$ at zero and $`|\psi(t)|\le(1+ct^2)^{-1/4}`$. Thus we have pointwise convergence to $`e^{-|\xi|^2/4}`$ with integrable majorant $`(1+c|\xi|^2/8)^{-2}`$ for $l\ge8$. Fourier inversion proves the claim. Undoing the scaling contributes $1/l$, and the density factor on the bounded target set converges uniformly after the allowed initial shifts. Sandwiching $E$ between its inner and outer neighborhoods accounts for the deterministic errors since its boundary has area zero. Averaging the initial digits proves (5).

## One turn in each angular cell

Use the coordinates

~~~math
             z=\exp(2\pi i\theta+v/m),\qquad
             -b<\Re v<-a,\quad 0\le\Im v<2\pi .
~~~

As $\theta$ runs through the grid, these cells partition the annulus. For either function $G=F$ or $`G=F_m`$ we have

~~~math
                  G(z)=S(\theta)+e^v+o(1)                             \tag{6}
~~~

uniformly, even on a fixed neighborhood of the closed rectangle. Indeed the earlier terms cost $`O(jm_{j-1}/m)`$ there. Keeping $`\Re v<-a/2`$, the terms after $j$ cost $`O(\exp(-a m_{j+1}/(2m)))`$. The derivative in $v$ of the error is also $o(1)$ by Cauchy's estimate.

Write $`c_\theta=w_j-S(\theta)`$ and consider the annulus $`e^{-b}<|c|<e^{-a}`$ slit along the positive real axis. Off a fixed small neighborhood of its boundary, Rouché's theorem applied on the rectangle shows that there is exactly one solution in the cell if $`c_\theta`$ lies in the slit annulus and none if it lies outside. Every cell has at most two solutions even near the boundary. In fact $e^v$ is bi-Lipschitz on each half rectangle of imaginary width $\pi$ by compactness, injectivity and its nonvanishing derivative. The derivative error in (6) preserves injectivity there by integration along segments, and the solutions are simple.

At most a bounded number of cells meet either endpoint of $I$. The remaining boundary errors, divided by $m/j$, can be made arbitrarily small by (5) applied to shrinking fixed neighborhoods in succession. The area of the slit annulus is $\pi(e^{-2a}-e^{-2b})$. Applying (5) to it proves (3).

## The accumulated mass with bounded error

Let $J=J(X)$ be the number of marks up to $X$. Write $Z(G,I;R)$ for the sum in (4) for a function $G$ over $`|z|<R`$. There is an absolute implied constant, uniform even in the arc, such that

~~~math
   \boxed{\displaystyle Z(F_X,I;1)=\frac{\sigma}{2}\ln(1+J)+O(1).}    \tag{7}
~~~

For the full series at $`R=e^{-1/m_J}`$ with $J\ge1$ the same estimate holds. Thus to establish growth it suffices to bound the mass of the **finite** polynomials along any unbounded sequence of cutoffs, even allowing the arc to move while keeping its length bounded below. Here cutoffs between marks still count the earlier zeros.

We give the quantitative details since the errors must be summable over the marks. In (5) take target zero and let $E$ be a circular annulus inside the unit disk. Uniformly in the two radii and the arc we have

~~~math
     \Pr\{e^{2\pi i\theta}\in I,\ -S(\theta)\in E\}
          =\frac{\sigma}{\pi j}\mathop{\mathrm{area}}(E)
                          +O((\ln j)^2/j^2).                        \tag{8}
~~~

Indeed the density approximation after scaling has uniform error $O(1/l)$. On $`|\xi|\le l^{1/8}`$, expansion of $\ln\psi$ gives error $`O(l^{-1}|\xi|^4 e^{-|\xi|^2/4})`$ for the characteristic functions. On the complement the earlier majorant with 8 replaced by 48 gives integral $O(l^{-2})$ for $l\ge48$. The shifted Gaussian at bounded targets differs from its value at zero by $O((1+h)^2/l)$, and $l=j-h$. The errors from the binary coupling are smaller than any fixed negative power of $j$, since $`m_h\ge 2^{2^h}`$. Annular boundary layers of thickness $\delta$ have area $O(\delta)$ uniformly. This proves (8). The same reasoning bounds the grid probability of a $\delta$-neighborhood of a radial slit inside the unit disk by $O(\delta/j+j^{-3})$ for $j^{-4}\le\delta\le1$.

Use now $`1/j\le a<b\le\ln j`$. Formula (6) holds with error and first derivative error smaller than any fixed power of $1/j$ even on these rectangles. Enlarge the rectangle by $1/(2j)$ before using Cauchy's estimate and bound the first tail by $`O(\exp(-m_{j+1}/(2jm_j)))`$. The lower Lipschitz constant of the exponential on each half rectangle is at least $c/j$ for an absolute $c>0$, by separating radial and angular differences. Thus the proof of (3), with boundary layers of thickness $j^{-4}$, gives uniformly

~~~math
 \frac{\#\{\text{zeros in (1) at }m_j\}}{m_j}
      =\frac{\sigma}{j}(e^{-2a}-e^{-2b})+O((\ln j)^2/j^2).             \tag{9}
~~~

This holds for the full series and for any truncation containing the $`j`$th mark, with either convention on the boundaries. The same estimates apply at the outer circle of radius $`e^{-1/(jm_j)}`$ since a layer may extend slightly outside the unit disk in the target plane.

Put $`t=-m_j\ln|z|`$. Integrating (9) on $1/j\le t\le\ln j$ against the weight $`m_j(1-e^{-t/m_j})`$ by partial summation shows that the mass from this annulus is

~~~math
     \frac{\sigma}{j}\int_{1/j}^{\ln j} 2t e^{-2t}\,dt
                  +O((\ln j)^3/j^2)
       = \frac{\sigma}{2j}+O((\ln j)^3/j^2).
~~~

Indeed the weight differs from $t$ by $`O((\ln j)^2/m_j)`$ and its total variation is at most $\ln j$. These annuli are disjoint for large $j$. Summing through $J-1$ proves the lower bound in (7) for both versions, since all these annuli then fit below $`e^{-1/m_J}`$.

For the polynomial, Jensen's formula on the unit circle and the arithmetic-geometric mean bound give total mass at most $\tfrac12\ln(1+J)$, using $`1-|z|\le-\ln|z|`$ and the squared circle norm $1+J$. For the series take $J\ge2$ and use Jensen at $`R'=e^{-1/(Jm_J)}`$. Its squared circle norm is at most $1+J+O(1)$ by the gaps. For $`|z|\le e^{-1/m_J}`$ we have

~~~math
                \ln(R'/|z|)\ge (1-1/J)(1-|z|).
~~~

This gives the same global upper bound up to $O(1)$, with the case $J=1$ following by using $`R'=e^{-1/(2m_1)}`$. Subtract the lower bound on the complementary arc to obtain (7). The proof uses only the separation of the marked indices after the arithmetic reduction. It gives no bound independent of $J$ for the total mass.
