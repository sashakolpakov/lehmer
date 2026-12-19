# The fourth moment from products of conjugates

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with $0<H=\ln M(\alpha)\le 1/2$. Suppose no quotient of two distinct conjugates is a root of unity. Write the conjugates as $\alpha_i=e^{s_i+i\theta_i}$, and set

~~~math
 h_i=|s_i|,\qquad t=H/d,\qquad
 \sigma_B=\frac1H\sum_{\substack{s_i<0\\ h_i>Bt}} h_i
 \qquad (B\ge1).
~~~

Both the expanding and the contracting conjugates have total absolute log modulus $H$. The quantity $\sigma_B$ is the fraction of the contracting mass above the cutoff $Bt$.

Let $\Pi$ project orthogonally onto the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of $(\alpha_i^j)_{j\ge0}$ for $s_i<0$. Put $v=\Pi e_0/(1-e^{-2H})$.

**Theorem.** With an absolute implied constant, for every $B\ge1$,

~~~math
 \boxed{\displaystyle
    \mathcal R=H\sum_{j\ge1}v_j^4
       \ll \frac{HB^3}{\ln(2B)}+\sigma_B^3.}                       \tag{1}
~~~

For example $\mathcal R\ll_C H$ if every contracting $h_i$ is at most $CH/d$ with $C$ fixed. Along a sequence with $H\to0$, if $\mathcal R$ stays bounded below by a positive constant then a positive fraction of $H$ lies on at most

~~~math
                    O\left(d\left(\frac{H}{\ln(1/H)}\right)^{1/3}\right)
~~~

contracting conjugates. The constants here can depend on the lower bound. Indeed take $B=\epsilon(\ln(1/H)/H)^{1/3}$ with $\epsilon>0$ sufficiently small. The first term on the right of (1) tends to $3\epsilon^3$, and at most $d/B$ conjugates occur in $\sigma_B$.

Thus the [full sparse pressure law](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) holds if every subset of that size carries $o(H)$ mass, for each fixed implied constant in the size bound. The last section gives a pressure estimate when only part of the mass satisfies the cutoff. The concentration case in (1) remains possible in this argument. For example, if there is only one contracting root, then $v_j=\alpha_i^j$ and $\mathcal R=H/(e^{4H}-1)$, which would tend to $1/4$ along such a sequence.

## A logarithmic energy bound for the whole set of conjugates

Use normalized Haar measure on the circle, with angles in radians. Write $P_u$ for the Poisson kernel at radius $e^{-u}$, so

~~~math
 P_u(x)=\frac{\sinh u}{\cosh u-\cos x},
 \qquad \widehat P_u(n)=e^{-u|n|}\qquad (u>0).
~~~

At $u=0$ use the point mass at zero for convolution. Define

~~~math
 S_n=\sum_{i=1}^d e^{-nh_i+in\theta_i}\quad(n\ge1),\qquad
 \xi_y(x)=\frac1d\sum_{i=1}^d P_{h_i+2y}(x-\theta_i)\quad(y>0).
~~~

We claim that

~~~math
                 \sum_{n\ge1}\frac{e^{-4tn}}n |S_n|^4\ll Hd^3.       \tag{2}
~~~

Let $D$ count ordered quadruples with $\alpha_i\alpha_j=\alpha_k\alpha_l$. The [transitive integral orbit bound (3)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#additive-energy-of-a-transitive-integral-orbit) gives $D\le C d^3\exp(-c\sqrt{\ln d})$. Indeed the classes of the conjugates in the group they generate modulo torsion are $d$ distinct nonzero elements of a free abelian group, permuted transitively by Galois automorphisms. Equality of products implies equality in this quotient.

The product of $\alpha_i\alpha_j-\alpha_k\alpha_l$ over all *unequal* ordered products is a nonzero rational integer. Each factor is an algebraic integer and the whole list is Galois invariant. For a quadruple put

~~~math
 Q=h_i+h_j+h_k+h_l+4t,\quad
 \Delta=\theta_i+\theta_j-\theta_k-\theta_l,\quad
 U=s_i+s_j,\quad V=s_k+s_l.
~~~

With $s^+=\max(0,s)$ we have

~~~math
 |\alpha_i\alpha_j-\alpha_k\alpha_l|
 \le e^{s_i^++s_j^++s_k^++s_l^++2t}
                |1-e^{-Q+i\Delta}|.
~~~

Indeed the squares of the two sides are respectively $2e^{U+V}$ times $\cosh(U-V)-\cos\Delta$ and $\cosh Q-\cos\Delta$. Sum the logarithms over unequal products, using that the log of the absolute integer product is nonnegative. The sum of the exponents in the upper bound is at most $4Hd^3+2td^4$. Restoring the equal products gives

~~~math
 -\sum_{i,j,k,l}\ln|1-e^{-Q+i\Delta}|
 \le 4Hd^3+2td^4+D\ln\frac1{1-e^{-4t}}\ll Hd^3 .
~~~

In the last step [Dobrowolski's bound in the form (4)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights) gives $H\gg 1/\ln^3(2d)$, so the last logarithm is $O(\ln(2d))$ and the exponential saving in $D$ suffices. Expanding each logarithm in its absolutely convergent series proves (2).

We will use (2) at all smoothing scales together. Define

~~~math
 E(y)=\|\xi_y*\xi_y-1\|_2^2
       =\frac2{d^4}\sum_{n\ge1}e^{-8yn}|S_n|^4 .
~~~

Since $n e^{-4tn}\ll 1/t$, and integrating each nonnegative term gives a factor $1/(8yn)$, we obtain

~~~math
                E(t)\ll1,\qquad
                \int_1^\infty E(Ay)\,dA\ll t/y\quad(y\ge t).          \tag{3}
~~~

## Passing to the contracting roots below a cutoff

For any list $J$ of contracting conjugates define the nonnegative function

~~~math
                f_J(x)=\frac1H\sum_{i\in J}
                          \sinh(h_i)P_{h_i}(x-\theta_i).
~~~

Its integral is $O(1)$ since $h_i\le H\le1/2$. Let $`I=\{i:s_i<0,\ h_i\le Bt\}`$. We prove

~~~math
                       \|f_I*f_I\|_2^2\ll B^3/\ln(2B).               \tag{4}
~~~

For $0<h\le s\le1$ we have $\sinh(h)P_h\ll sP_{h+2s}$. This follows from the formula for $P_h$ by comparing $h^2/(h^2+1-\cos x)$ to $s^2/(s^2+1-\cos x)$. Thus on the first list $h_i\le t$ we have $f_J\ll\xi_t$, and (3) bounds the squared convolution norm by an absolute constant.

Use dyadic lists $J\subset I$ with $s/2<h_i\le s$ and $s=bt$, $b=2,4,\ldots$. Empty lists can be dropped, so $s\le 2H\le1$. For one such list put $`q=f_J*f_J`$. We have $f_J\ll b\xi_s$. By the Poisson semigroup, for $A\ge1$,

~~~math
 q_A=P_{4(A-1)s}*q\ll b^2\,\xi_{As}*\xi_{As},\qquad
 \|q_A\|_1=\|f_J\|_1^2\ll1 .
~~~

Multiply the first bound by $q_A$ and integrate. Splitting the right side into the constant and the mean-zero part gives

~~~math
 \|q_A\|_2^2\le C b^2\left(1+\|q_A\|_2\sqrt{E(As)}\right)
               \le C b^2+\tfrac12 C^2 b^4 E(As)+\tfrac12\|q_A\|_2^2
~~~

for some absolute $C$. Absorbing the last term gives $`\|q_A\|_2^2\ll b^2+b^4 E(As)`$.

Conversely $P_{u+v}\ge (u/(u+v))P_u$ for $u>0$, $v\ge0$. The ratio is smallest at angle zero, where it equals $\tanh(u/2)/\tanh((u+v)/2)$, and $\tanh$ is concave on the positive axis. Each term of $q$ is a positive multiple of a translate of $P_u$ with $u>s$. Thus

~~~math
 \|q_A\|_2^2=\langle q,P_{8(A-1)s}*q\rangle
                     \ge \frac1{8A}\|q\|_2^2.
~~~

Integrate from $1$ to $b$ and apply (3). We get

~~~math
       (\ln b)\|q\|_2^2\ll b^3+b^4(t/s)\ll b^3 .
~~~

For any square-integrable function $f$ the quantity $`\|f*f\|_2^{1/2}`$ is the $\ell^4$ norm of its Fourier coefficients. Sum these norms over the lists, ending at $b\le2B$. The bounds $(b^3/\ln(2b))^{1/4}$ grow at least geometrically on successive powers of two. This proves (4), also for a last list cut short by $Bt$.

## From a sum of Poisson kernels to a Blaschke product

For the list $I$ write $f=f_I$ and define on the circle

~~~math
 b_i(x)=\frac{r_i-e^{i(x-\theta_i)}}{1-r_i e^{i(x-\theta_i)}},
 \qquad r_i=e^{-h_i},\qquad L=\prod_{i\in I} b_i,\qquad
 g=\frac{|1-L|^2}{H}.
~~~

These functions $b_i$ are boundary values of Blaschke factors positive at the origin. The list is invariant under complex conjugation, so $f,g$ are even. We claim

~~~math
                        \|g*g\|_2^2\ll\|f*f\|_2^2.                   \tag{5}
~~~

Let $\mathcal H$ be the circle Hilbert transform with multiplier $`-i\,\mathrm{sgn}(n)`$. Directly from the factors,

~~~math
 1-\Re b_i(x)\le 2\tanh(h_i/2) P_{h_i}(x-\theta_i),\qquad
 \Im b_i(x)=-\sinh(h_i)(\mathcal H P_{h_i})(x-\theta_i).
~~~

For a complex number $z$ of modulus one, $|z-e^{i\Im z}|\ll1-\Re z$ by the second-order remainder of the exponential and $(\Im z)^2\le 2(1-\Re z)$. Telescoping the products gives $|L-e^{-iH\mathcal H f}|\ll Hf$. This difference is also at most two. Squaring and using $|1-e^{iu}|\le\min(2,|u|)$ yields

~~~math
                  g\ll f+\min(H^{-1},H|\mathcal H f|^2).             \tag{6}
~~~

Let $M$ be the uncentered maximal operator over circle arcs, including the whole circle. If $w$ is a positive integrable weight with $Mw\le Cw$ almost everywhere, then

~~~math
 \lambda\int_{\{|\mathcal H f|>\lambda\}}w
                       \ll_C \int fw\qquad(\lambda>0).              \tag{7}
~~~

Here we use [Lerner, Ombrosi and Pérez, Theorem 1.2](https://www.criba.edu.ar/sheldy/papers/LOP1.pdf#page=4) for the line Hilbert transform. To see the transfer, extend $w$ periodically. On intervals of length at most $2\pi$ the maximal inequality follows from the circle one, and on longer intervals the average is at most twice the period average. Thus the line weight has bounded $A_1$ characteristic. Apply the line estimate to periodic $f$ restricted to $[-3\pi,3\pi]$. For $x\in[-\pi,\pi]$ compare the two principal values on $[x-\pi,x+\pi]$. The difference of the kernels $\cot(u/2)/(2\pi)$ and $1/(\pi u)$ is bounded there for $u=x-y$, and the rest of the line integral has $|u|\ge\pi$. Together these errors are $O(\int f)$ in normalized circle measure. Since the circle average of $w$ is at most $Cw$ almost everywhere, this uniform error also obeys (7).

Integrate (7) over levels of the minimum in (6). The integral of $\sqrt{H/y}$ from $0$ to $H^{-1}$ is two, so

~~~math
                             \int gw\ll_C\int fw.                   \tag{8}
~~~

We give the weight construction to keep the constant independent of degree. Put $`F=g*g`$, $`K=\|M\|_{2\to2}`$ and

~~~math
               U=\sum_{m\ge0}\frac{M^mF}{(2K)^m}.
~~~

Here $K$ is an absolute finite constant by the Hardy–Littlewood maximal theorem. The nonnegative series has $`\|U\|_2\le2\|F\|_2`$, $U\ge F$ and $MU\le2KU$. Unless $g=0$, when (5) is automatic, $`w=g*U`$ is positive and $`Mw\le g*(MU)\le2Kw`$ by translation invariance and averaging. Apply (8) and evenness to get

~~~math
 \|F\|_2^2=\int g(g*F)\le \int gw
       \ll\int fw=\int(f*g)U\le2\|f*g\|_2\|F\|_2 .
~~~

By Parseval and Cauchy–Schwarz, $`\|f*g\|_2^2\le\|f*f\|_2\|g*g\|_2`$. This proves (5).

## The column of the projection

Let $L'$ denote the product over the remaining contracting roots, and set $g'=|1-L'|^2/H$. The analytic product has value $\exp(-H\sigma_B)$ at zero and unimodular boundary values. Therefore

~~~math
 \|g'\|_1=2(1-e^{-H\sigma_B})/H\le2\sigma_B,\qquad
 \|g'\|_\infty\le4/H,\qquad
 \|g'*g'\|_2^2\le\|g'\|_1^3\|g'\|_\infty\ll\sigma_B^3/H.
~~~

Put $r=e^{-H}$. By the [Hardy space projection formula](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections), $\Pi e_0$ has generating function $1-rLL'$. Indeed the orthogonal complement of the complexified span is the Hardy space of functions vanishing at all the contracting roots, namely $(LL')H^2$. The projection of $1$ onto that space is $rLL'$ since $(LL')(0)=r$. The nonnegative function

~~~math
                 \mu=\frac{|1-rLL'|^2}{1-r^2}
~~~

has constant coefficient one and Fourier coefficients $v_{|j|}$ for $j\ne0$, by expanding the square and using reality of the Taylor coefficients. Since $\mu\ll H+g+g'$, positivity of convolution followed by the triangle inequality for the Fourier $\ell^4$ norm gives

~~~math
 1+\frac{2\mathcal R}H=\|\mu*\mu\|_2^2
         \ll H^4+\|g*g\|_2^2+\|g'*g'\|_2^2 .
~~~

Combining this with (4) and (5) proves (1).

## A pressure bound for the mass below the cutoff

Let $P(u)$ denote the limit of $n^{-1}\ln\int\exp(u\sum_{j<n}\cos y_j)$ on the character torus of $\mathbb Z[\alpha]$ with Haar probability, where $y_j$ is the character angle at $\alpha^j$. Suppose $H\to0$, $HB^3/\ln(2B)\to0$ and $1-\sigma_B\to\rho$. Then for each $\lambda\ge0$,

~~~math
               \limsup\frac{P(\lambda H)}H\le(\lambda-\rho)_+ .
~~~

For $\rho=0$ use $P(u)\le u$. Otherwise the selected conjugates have total contracting log mass $H_I=(1-\sigma_B)H\asymp H$. Use the corresponding projection $\Pi_I$ and its normalized column $v^I=\Pi_I e_0/(1-e^{-2H_I})$. The calculation with $\mu$ now uses only $L$ and replaces $r$ by $e^{-H_I}$. Equations (4) and (5) give

~~~math
 H_I\sum_{j\ge1}(v^I_j)^4\ll_\rho H B^3/\ln(2B)\to0 .
~~~

The upper bound in the [weighted projection argument](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#couplings-chosen-by-a-variational-problem) applies with $H_I$ in place of $H$. In detail, the fourth moment estimate for weighted projections uses just the Blaschke product of the selected list and its value $e^{-H_I}$ at zero. Every shift used in the contour integral is still a real linear combination of embeddings of the original unit. The means and their monotonicity remain on the original torus. The selected span is invariant under the left shift, whose determinant has absolute value $e^{-H_I}$ there, because the distinct geometric sequences give its complex eigenbasis. Thus the final trace inequality in that argument would give $1-e^{-2H_I}\le2u(1+\epsilon)(1+o(1))$ if $P(u)/u$ stayed positive for $u=\eta H_I$ with fixed $0<\eta<1$. Taking $\eta(1+\epsilon)<1$ excludes this. The 1-Lipschitz property of $P$ now gives the stated bound by letting $\eta$ tend to one.
