# Many small derivatives in one short arc

## A test for exponential growth in the prime cycle

Take an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Give one vote from each ordered pair of distinct binary words of length $n$ with equal sum to every distinct monic irreducible factor of their difference polynomial that vanishes at $x$ modulo $p$. Use [any factor with the most votes](the-negative-weights-of-an-integral-circle-quadrature.md#one-test-selected-by-binary-coincidences-in-the-prime-cycle).

Here is a sufficient condition for growth. The empty list and cyclotomic or nonreciprocal winners pass automatically. For a reciprocal nontorsion winner $P$ of degree $d$, take

* an integer $K\ge1$ and $0<\eta\le1$,
* any pair of distinct binary words of the same length at most $\lfloor d/2\rfloor+1$, with difference polynomial $A$ of actual degree $m$, and $q=d-m$,
* any set $J$ of at most $d^{1/4}$ roots of $P$.

For each root $z$ write $b_z=\max(1,|z|)$ and $a_z=z/b_z^2$. Give $z$ one unit of mass at its angle if $|z|=1$. Otherwise distribute one unit by the Poisson probability measure at $a_z$, with density

~~~math
            P_a(\zeta)=\frac{1-|a|^2}{|\zeta-a|^2}
~~~

relative to normalized arc length. Count only roots outside $J$ with

~~~math
       \frac{b_z^{q-2}|A(z)|}{|P'(z)|}\ge\frac1{d\eta}.              \tag{1}
~~~

The test passes if **every arc of length $(1+\eta)2\pi K/q$ has mass at most $K$** for this choice. Length is in radians, with multiplicity on the periodic lift for lengths beyond a turn. We take arcs closed.

Write $g$ for the negative log of the largest atom of the sum with independent fair bits, divided by $n$. For every passing input,

~~~math
 \boxed{\displaystyle
   \frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
             \ \ge\ g\ \gg\ \frac1{(K\ln(2/\eta))^3}.}             \tag{2}
~~~

The constant is absolute. In particular, bounded $K$ and $\eta$ bounded away from zero suffice. We have not established that such choices always exist.

For a Salem winner of sufficiently large degree, omit the two real roots. Taking $A=1$ makes (1) the condition $|P'(z)|\le d\eta$. The test then asks if one can avoid **$`K+1`$ such circle roots together** in the indicated length. With general words it asks about their differences at the same roots. The proof below also gives a stronger threshold and more erasures in terms of $H=\ln M(P)$.

## Concentration for every integral polynomial of smaller degree

Let $P$ be the monic minimal polynomial of any nontorsion algebraic unit of degree $d$. Take $H>0$ sufficiently small and put

~~~math
    U=H^{-1/3},\qquad 1\le L\le c_0 U,\qquad
    W=U\ln(U/L),\qquad \rho=e^{-L/d}.
~~~

Fix $0<\beta\le1$. The constant $c_0>0$ is absolute and small. There is a small $c>0$ depending only on $\beta$ such that the following holds for **every** nonzero $A\in\mathbb Z[X]$ of degree $m$ with $q=d-m\ge\beta d$. Choose

~~~math
 \begin{aligned}
    &e^{-cW}\le\delta\le1/2,\qquad h=|J|,
    \\ &h\le c\min\left(\sqrt{\frac{dW}{\ln d}},\sqrt{\delta dW}\right),
       \qquad h\ln\|A\|_1\le c dW,
 \end{aligned} \tag{3}
~~~

where $`\|A\|_1`$ is the sum of absolute coefficients. There is no height condition without erasures. Set

~~~math
    w_i=\frac{b_i^{q-2}|A(z_i)|}{|P'(z_i)|},\qquad
    S=\{i\notin J:d w_i\ge e^{cW}\},
~~~

using $z_i$ for the roots and $b_i,a_i$ for their normalizations above. Then

~~~math
       \boxed{\displaystyle
       \max_{|\zeta|=1}\sum_{i\in S}P_{\rho a_i}(\zeta)
                              >(1-\delta)q .}                       \tag{4}
~~~

For $A=1$ and reciprocal $P$, the quantity $1/w_i$ is the smaller derivative magnitude at $z_i$ and $1/\bar z_i$. This follows by differentiating reciprocity. The two indices count separately. Neither reciprocity nor any condition on quotients of roots is required in (4).

## From Poisson density to ordinary arcs

For a periodic positive measure $\nu$ of period $2\pi$, suppose every closed interval of length $\ell$ has mass at most $K$. At every $s>0$,

~~~math
    \int_{\mathbb R}\frac{2s}{s^2+(t-y)^2}\,d\nu(y)
                  \le\frac{2\pi K}{\ell}\coth\frac{\pi s}{\ell}.
                                                                         \tag{5}
~~~

For point masses of weight one and integer $K$ this follows by sorting the points and grouping every $`K`$th one. Each group has spacing at least $\ell$. For general nonzero $\nu$, let $y(u)$ be the increasing generalized inverse of its cumulative mass on the line, using a signed cumulative function to the left of zero. Lebesgue measure pushes forward to $\nu$. For any $K'>K$ we have $y(u+K')-y(u)\ge\ell$ since otherwise a closed interval of length $\ell$ would have mass at least $K'$. Group $u$ modulo $K'$ and integrate over $[0,K')$.

In each group the distances to $t$ can only decrease when one compresses to an $\ell$-spaced grid. Indeed if the first point on the right is at distance $b$, place it at distance $\min(b,\ell)$, then use the grid in both directions. The first distance on the left is at least $\max(0,\ell-b)$. The sum on any such grid is at most its value with a point at $t$, by the nonnegative Fourier coefficients $(2\pi/\ell)\exp(-2\pi s|j|/\ell)$ of the periodized kernel. Their sum gives (5) on letting $K'\downarrow K$.

Apply (5) to the periodic lift of the sum of the Poisson measures at $a_i$ for $i\in S$, with atoms on the boundary as above. For $s=L/d$ the left side is exactly the sum in (4) at $\zeta=e^{it}$, by the period $2\pi$ Fourier series and Poisson convolution. Take

~~~math
   \ell=(1+\eta)2\pi K/q,\qquad
   \delta=\frac{\eta}{2(1+\eta)},\qquad
   L\ge (1+\eta)\frac d q K\ln(1+4/\eta).                            \tag{6}
~~~

The right side of (5) is at most $q(1+\eta/2)/(1+\eta)=(1-\delta)q$. Thus whenever (3) and (6) hold, **some arc of length $\ell$ has mass strictly greater than $K$**.

For example, take $L=c_0 U$, $\beta=1/2$. There are absolute $c_1,c_2,c_3>0$ such that for every integer $1\le K\le c_1 U$ one may take $\eta=\exp(-c_2 U/K)$, with $d^{1/4}$ erasures and threshold $dw_i\ge\exp(c_3 U)$ for all binary differences of degree at most $d/2$. Indeed choose $c_1,c_2$ small in (6) and (3), using $W\ll\ln d$ proved below. In particular $c_2$ can be chosen so $\delta\ge d^{-1/4}$. When only unit roots remain, this gives $K+1$ roots at once. By successively erasing whole groups it also gives at least $\lfloor d^{1/4}/(K+1)\rfloor$ disjoint groups, provided the initially omitted off-circle roots plus all previously chosen points fit the allowance (3). For Salem polynomials this holds since the allowance exceeds $2d^{1/4}$ for large $d$. The arcs for different groups may overlap.

To prove (2), if it fails there is a sequence with $g(K\ln(2/\eta))^3\to0$. Necessarily $n\to\infty$ since the first fair bit gives $ng\ge\ln2$. The [vote and peak comparison](negative-weights-after-deleting-the-largest-terms.md#a-growth-test-on-the-original-roots) gives reciprocal nontorsion winners with $H\ll g$ and $H\to0$. Hence $K\ln(2/\eta)=o(U)$. With $L=c_0 U$, conditions (3) and (6) hold eventually since $\ln(1/\delta)=o(U)$, $U\ll\ln d$, and $`\|A\|_1\le d+1`$. The set $S$ is contained in (1), contradicting the passing test. The support bound follows by summing the atom probabilities.

## Energy at the chosen scale

Write

~~~math
          dF=\sum_{j\ge1}\frac{\rho^{2j}}j
                     \left|\sum_i a_i^j\right|^2 .
~~~

We need $F\gg W$ and $W\ll\ln d$. To see this, put $N=\lceil d H^{-9}\rceil$ and write $E_P(N)$ for the log volume of the first $N$ coefficient shifts of $P$ minus $NH$. The [fine scale estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives

~~~math
     U\ln(1/H)\ll 1+E_P(N)/d\ll\ln d
~~~

using the nonzero integral discriminant. In the [finite angular comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) use

~~~math
         k=\lfloor d\sqrt{U/L}\rfloor,\qquad B=\lfloor d/L\rfloor
~~~

with $B$ as the frequency cutoff on a cycle of length greater than $2B$. Taking $c_0$ small ensures the required lower bound on $k/d$. Completing squares bounds the finite maximum by $e^2 dF/2$ since $\rho^{2B}\ge e^{-2}$. As $k/(B+1)\le\sqrt{UL}$, the comparison gives

~~~math
       W\ll F+1+\sqrt{UL}.
~~~

Decrease $c_0$ so the last two terms can be absorbed for small $H$. This gives $F\gg W$ with an absolute constant. We may also arrange $L/F$ as small as needed since $L/W\le c_0/\ln(1/c_0)$.

For distinct indices define

~~~math
      D_{ij}=\frac{\rho |z_i-z_j|}
                   {b_i b_j |1-\rho^2\bar a_j a_i|},\qquad
      Y_i=\ln(d w_i)+\sum_{j\ne i}\ln D_{ij}.
~~~

We have $0<D_{ij}\le1$. In fact the normalized distance in the numerator before multiplying by $\rho$ equals $|a_i-a_j|$ for roots on the same side and $|1-\bar a_j a_i|$ on opposite sides. The former is at most the latter, and $|1-\rho^2 v|\ge\rho|1-v|$ for $|v|\le1$.

Since $P$ is monic, the derivative cancels exactly in

~~~math
 \begin{aligned}
   Y_i={}&\ln[d(1-\rho^2|a_i|^2)]+(d-1)\ln\rho-H
         \\ &+\ln |A(z_i)|-m\ln b_i+V_i,
   \\ V_i={}&-\sum_j\ln|1-\rho^2\bar a_j a_i|.
 \end{aligned}                                                       \tag{7}
~~~

The log series gives $\sum_i V_i=dF$ and $|V_i|\le\sqrt{dF\ln(1/(1-\rho^2))}\ll\sqrt{dF\ln d}$. The first log in (7) is nonnegative for large $d$. The product of $|A(z_i)|$ is at least one by the nonzero integral resultant. For omitted indices $`\ln|A(z_i)|-m\ln b_i\le\ln\|A\|_1`$. Thus

~~~math
   \sum_{i\notin J} Y_i
       \ge dF-d(L+2H)-h\ln\|A\|_1-O(h\sqrt{dF\ln d}).                \tag{8}
~~~

## Interpolating the marked roots

Suppose (4) fails. Reduce $c$ so $e^{-cW}\ge d^{-1/4}$. Then $\delta q\to\infty$ and $h=O(\sqrt d)$. We will construct polynomials $G_i$ of degree at most $q-2$, one for each $i\in S$, vanishing at every other index of $S\cup J$, with

~~~math
 \begin{aligned}
   \sup_{|\zeta|=1}\sum_{i\in S}|G_i(\zeta)|
       &\ll_\beta \delta^{-5/2}\exp(hD/(2d)),
   \\ \frac{|G_i(z_i)|}{b_i^{q-2}}
       &\ge (1+B_i)^{-7/2}e^{-e_i}
                   \prod_{j\in(S\cup J)\setminus\{i\}}D_{ij},
   \\ B_i&=L+d|\ln|z_i||,\qquad
   D=\frac{32dh}{\delta q},\qquad e_i\ge0,\qquad
                     \sum_{i\in S} e_i\le hD/2 .
 \end{aligned}                                                       \tag{9}
~~~

In particular, the extra total log cost from imposing the $h$ zeros is $O_\beta(h^2/\delta)$. The separate bound involving $\ln d$ in (3) comes from (8).

### A polynomial with prescribed values and derivatives

For $j\in I=S\cup J$ put

~~~math
       t_j=\begin{cases}1& j\in S,\\ e^{-D/d}& j\in J,\end{cases}
       \qquad \mu_j=\rho t_j a_j .
~~~

Here $D/d=o(1)$. Each erased index contributes at most $1+2d/D$ to the maximum of the sum of the Poisson densities if $h>0$. Thus, including them,

~~~math
                \sum_{j\in I}P_{\mu_j}\le(1-3\delta/4)q               \tag{10}
~~~

for large $d$, since $h=o(\delta q)$. We can assume $S$ nonempty for this construction.

Use the Hardy space on the disk with squared norm the sum of squared Taylor coefficients. Let $\mathcal K$ consist of the rational functions with denominator $\prod_{j\in I}(1-\bar\mu_j X)$ and numerator of degree below $|I|$. Write

~~~math
   b_\mu(X)=\frac{X-\mu}{1-\bar\mu X},\qquad
   B(X)=\prod_{j\in I} b_{\mu_j}(X).
~~~

For $f\in\mathcal K$, the function $`g(\zeta)=B(\zeta)\bar\zeta\,\overline{f(\zeta)}`$ on the circle also belongs to $\mathcal K$ by reversal of the numerator. Differentiate this relation in the angle, using the angular derivative of the argument of $b_\mu$ equal to $P_\mu$. Integration with normalized measure gives

~~~math
   \sum_{k\ge0}k(|f_k|^2+|g_k|^2)
      =\int\left(\sum_{j\in I}P_{\mu_j}-1\right)|f|^2
      \le(1-3\delta/4)q\|f\|_2^2 .
~~~

Consequently the projection $\Pi$ of $\mathcal K$ to the first $n_0=\lfloor(1-\delta/2)q\rfloor$ coefficients satisfies $`\|\Pi f\|_2^2\ge(\delta/8)\|f\|_2^2`$. Indeed the discarded squared norm is at most the displayed upper bound divided by $n_0$. Its adjoint, orthogonal projection from these polynomials to $\mathcal K$, has a right inverse of norm at most $\sqrt{8/\delta}$, given by $`\Pi(\Pi^*\Pi)^{-1}`$.

Apply this inverse to

~~~math
     f_i(X)=\frac{1-|\mu_i|^2}{1-\bar\mu_i X}
                        \prod_{j\in I\setminus\{i\}} b_{\mu_j}(X).
~~~

The resulting polynomial $H_i$ has degree below $n_0$ and

~~~math
      \|H_i\|_\infty\le
           \sqrt{8n_0(1-|\mu_i|^2)/\delta}\le4\sqrt{B_i/\delta}.
~~~

Here the first norm is on the unit circle and $`\|f_i\|_2^2=1-|\mu_i|^2`$. The difference $H_i-f_i$ vanishes at each node to its full multiplicity in $I$. Indeed the derivative evaluation kernels $k!X^k/(1-\bar\mu X)^{k+1}$ for $k$ below that multiplicity belong to $\mathcal K$. This also handles coincidences of folded roots.

### Restoring the original zeros

First take the target to be $a_i$. Divide $H_i(\rho X)$ by $`\prod_{j\in I\setminus\{i\}}(X-t_j a_j)`$, obtaining a polynomial. Its value at $a_i$ is

~~~math
        \prod_{j\in I\setminus\{i\}}
                      \frac{\rho}{1-\rho^2 t_j\bar a_j a_i},
~~~

by the multiplicity assertion and the formula for $f_i$. For every divided factor put back $X-a_j$ if $z_j$ is on the same side of the unit circle as $z_i$, and $1-\bar a_j X$ otherwise. Classify the unit circle as inside. Both factors have boundary modulus $|\zeta-a_j|$. Relative to the original factor the boundary increase is at most $t_j^{-1/2}$, since $|1-t_j v|\ge\sqrt{t_j}|1-v|$. Hence the total increase is at most $\exp(hD/(2d))$.

At $a_i$ the new factors have exactly the required normalized distances. The possible extra log loss for $j\in J$ is bounded by

~~~math
 \begin{aligned}
   \ln\frac{|1-\rho^2 t_j\bar a_j a_i|}{|1-\rho^2\bar a_j a_i|}
      &\le \frac12\int_{t_j}^1
        \frac{1-|u\rho^2\bar a_j a_i|^2}{|1-u\rho^2\bar a_j a_i|^2}
                                                          \frac{du}{u}.
 \end{aligned}
~~~

This follows by differentiating, with an omitted term $-1$ in the integrand before the factor $1/2$. Sum the right sides over $j\in J$ to define $e_i$. For fixed $j,u$, the sum of the integrands over $i\in S$ is the harmonic extension of $\sum_{i\in S}P_{\rho a_i}$ evaluated at $u\rho a_j$, hence at most $q\le d$. This proves the bound on $\sum e_i$ in (9).

### Bounding all interpolants together

Multiply the restored polynomial by

~~~math
     (1+B_i)^{-3/2}
     \left(\frac1M\sum_{k=0}^{M-1}(e^{-i\arg a_i}X)^k\right)^2,
               \qquad M=\lfloor\delta q/16\rfloor.
~~~

Its degree stays at most $q-2$. At $a_i$ the average in parentheses is at least $1/(1+M|\ln|z_i||)$ by the geometric sum and $1-e^{-x}\ge x/(1+x)$ for $x\ge0$, with the value at zero given by continuity. For an exterior target reverse the final polynomial by $G(X)\mapsto X^{q-2}\overline{G(1/\bar X)}$. This moves $a_i$ to $z_i$ and gives precisely the zeros $z_j$ required for $`j\in I\setminus\{i\}`$. It preserves the boundary modulus and gives the factor $b_i^{q-2}$ in (9).

At $\zeta$ of angular distance $\theta$ from $a_i$, the resulting polynomial satisfies

~~~math
 \begin{aligned}
    e^{-hD/(2d)}|G_i(\zeta)|
       &\ll \frac{\delta^{-1/2}}{1+B_i}
                      \min(1,(M\theta)^{-2})
       \\ &\ll_\beta \delta^{-5/2}
                    \frac{B_i}{B_i^2+d^2\theta^2}
        \ll_\beta \delta^{-5/2}\frac{P_{\rho a_i}(\zeta)}d .
 \end{aligned}
~~~

The last comparison uses $\rho|a_i|=e^{-B_i/d}$ and $1\le B_i\le L+dH=o(d)$. Summation proves (9).

## The final cancellation

For each $G_i$, polynomial interpolation at the roots of $P$ gives

~~~math
                \sum_j\frac{G_i(z_j)A(z_j)}{P'(z_j)}=0
~~~

by comparing the degree $d-1$ coefficient, since $\deg G_i A\le d-2$. At any complex $z$ the sum $\sum_{i\in S}|G_i(z)|/\max(1,|z|)^{q-2}$ has the same upper bound as on the circle. Apply the maximum principle to all linear combinations with unimodular coefficients, using reversal outside. The only terms that can cancel the $`i`$th one are outside $I$, where $d w_j< e^{cW}$. Therefore

~~~math
      \sum_{i\in S} w_i\frac{|G_i(z_i)|}{b_i^{q-2}}
                     \ll_\beta \delta^{-5/2}e^{cW+hD/(2d)} .         \tag{11}
~~~

All $D_{ij}\le1$, so the lower bound in (9) can include **every** $j\ne i$ in its product. For $s=|S|>0$, take logs using the arithmetic-geometric mean in (11). This yields

~~~math
   \sum_{i\in S}Y_i\le
        s\left(\ln(d/s)+O_\beta(1)+\tfrac52\ln(1/\delta)
                         +cW+\frac{hD}{2d}\right)
             +\frac72\sum_{i\in S}\ln(1+B_i)+\sum_{i\in S}e_i .
~~~

The same inequality holds with zero right side when $s=0$. For $i\notin I$ one has $Y_i\le cW$. Since $\sum_i|\ln|z_i||=2H$, concavity bounds the sum of the logs of $1+B_i$ by $d\ln(1+L+2H)$. In all,

~~~math
      \sum_{i\notin J} Y_i
         \ll_\beta d(1+cW+\ln(1+L))+h^2/\delta .                    \tag{12}
~~~

By (3) the last term is at most $c^2 dW$. In (8) the last error is $O(cd\sqrt{WF})$. Choose $c_0$ first so $L\le F/8$, then $c$ sufficiently small in terms of $\beta$. As $\ln(1+L)=o(W)$, the lower bound (8) exceeds $dF/2$ while (12) is smaller. This proves (4) and completes the proof of (2).

The unresolved case is a sequence on which all the word differences satisfy the concentration conclusion at once. The arc can depend on the word difference and on the erased set. The argument gives no uniform obstruction to that happening.
