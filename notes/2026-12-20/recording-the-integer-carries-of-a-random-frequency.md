# Recording the integer carries of a random frequency

## A sparse record for each individual word

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Put

~~~math
       d=\deg P,\qquad H=\ln M(P),\qquad
            A=d\ln(3d),\qquad W=\lceil A/H\rceil .
~~~

We take $H$ sufficiently small. Write $S$ for the forward shift. Consider words $u_0,\ldots,u_{n-1}$ in $[-1/2,1/2)$ such that $P(S)u$ is integral on every fitting row. Let

~~~math
            E_I(u)=\sum_{i\in I}u_i^2,\qquad E_n(u)=E_{[0,n)}(u).
~~~

For example take the centered lifts in turns of $\xi x^i/p$, where $x$ is a root of $P$ modulo a prime $p$ and $\xi$ is a frequency in $\mathbb F_p$. No hypothesis on the order of $x$ is needed.

**Theorem.** There is one deterministic rule, independent of the law of the word, for choosing lifts $t_i\equiv u_i\bmod1$ with $|t_i|\le3|u_i|$. The record consists of the ordinary carries on the first $\min(n,W)$ sites and integer corrections $Z_j$ at $W\le j<n$. It determines all the integer carries $P(S)t$ of the chosen lifts. The initial record takes at most $\exp(O(A))$ values. For every individual word,

~~~math
       \boxed{\displaystyle
           \sum_{a\le j\lt b}Z_j^2\ \ll
                 \ H E_{[a-W,b)}(u)\qquad (W\le a\lt b\le n).}             \tag{1}
~~~

In particular at most $O(H E_n(u))$ corrections are nonzero. A site with a nonzero correction needs energy $\gg1/H$ on that site and its preceding $W$ sites. When $E_n(u)\le nH$ there are at most $O(nH^2)$ corrections. Each fixed record places the vector $t$ in one affine space of dimension at most $d$.

For any probability law on the words, write $\overline E=\mathbb E E_n(u)$ and $\mathsf H$ for Shannon entropy in nats. With the value at zero defined by continuity, the **ordinary centered carries** satisfy

~~~math
     \boxed{\displaystyle
       \mathsf H(P(S)u)
            \ll A+H\overline E\ln\frac{en}{H\overline E}.}           \tag{2}
~~~

The same bound holds for the number of possible centered carry records in logarithms when $E_n(u)\le R$ pointwise, replacing $\overline E$ by $R$ for $0<R\le n/4$. All constants are absolute. Compare the [fixed-polynomial bound for random frequencies](../2026-12-09/how-much-entropy-the-integer-recurrence-carries-of-one-prime-frequency-retain.md). Here we keep the energy cost proportional to $H$ even when the coefficients of $P$ grow.

The proof uses least squares on the known carries with a box constraint at each site. Choosing the box for the next lift before seeing the next input lets us charge each unexpected integer directly to an increase in the minimum squared norm.

## The initial record

For $m=\min(n,W)$ use the centered lifts $t_i=u_i$ on $[0,m)$. If $m\le d$ there is nothing to record there. Otherwise write $\beta$ for a root of $P$ and $v_i$ for the integral power-basis column of $\beta^i$. The phases are $v_i^{\mathsf T}y$ modulo one, with $y$ in the $d$-torus. Indeed choose $y$ from the first $d$ entries and use the recurrence modulo one.

Cut the torus by the $m$ level sets $v_i^{\mathsf T}y=1/2\bmod1$. We may perturb the levels into generic position while preserving every attainable carry vector on at least one open chamber. To see this, take one witnessing word per vector, a finite list by boundedness. Move each level slightly downwards, using the corresponding shifted interval of length one for lifting. This puts even a witness at $-1/2$ in the interior and keeps all the witness lifts unchanged. Avoid the finitely many incidence conditions on the levels that would allow dependent rows to meet. On an open chamber the integer carries of the lifts are constant by continuity.

The first $d$ cuts give a box in the covering space, so each chamber has a vertex. Every vertex meets just $d$ cuts and is incident to at most $2^d$ chambers. The number of intersections of a given independent $d$-tuple of cuts is the absolute determinant of the corresponding columns. This is at most $d^{d/2}e^{mH}$ by passing to all embeddings, using Hadamard on the rows and dividing by the absolute Vandermonde determinant, which is at least one. The number of initial records is thus at most

~~~math
                   2^d\binom md d^{d/2}e^{mH}=\exp(O(A)).
~~~

Here $WH=O(A)$ and $d\ln W=O(A)$ since $\ln(1/H)=O(\ln(3d))$ by the [degree estimate](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence).

## A weighted prediction estimate

Fix $\tau=H/d$ and $\rho=e^{-2\tau}$. For $j\ge W$ let $v_0,\ldots,v_j$ be a real solution of $P(S)v=0$ on the fitting rows. Then

~~~math
             |v_j|^2\le C H\sum_{i\lt j}\rho^{j-i}|v_i|^2.              \tag{3}
~~~

Indeed the sequence $e^{\tau(i-j)}v_i$ solves the monic polynomial $Q(X)=e^{d\tau}P(e^{-\tau}X)$, whose log measure is at most $H+d\tau=2H$. Also $|\mathrm{disc}(Q)|=e^{d(d-1)\tau}|\mathrm{disc}(P)|\ge1$.

Write $T_Q(k)$ for the volume of the first $k$ coefficient shifts. By the [complementary minor computation (3)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#comparing-the-two-determinants),

~~~math
                       \ln T_Q(j-d)\le 2jH+(d/2)\ln j .
~~~

The computation applies to this real polynomial since its shifts have a unit minor by monicity, and its discriminant has the required bound. The log increments decrease by shifting a monic minimizer. Consequently

~~~math
            \ln\frac{T_Q(j+1-d)}{T_Q(j-d)}
                 \le\frac{2jH+(d/2)\ln j}{j-d}\ll H
~~~

uniformly for $j\ge W$. By the [endpoint projection identity](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#extending-the-recurrence-in-two-steps), the squared norm of prediction from the preceding entries is the square of this volume ratio minus one. Only the leading coefficient needs to be one at the right endpoint. This proves (3).

## Choosing the lifts and charging a correction

Write $P(X)=X^d+\sum_{i<d}P_i X^i$. Suppose we have processed $j\ge W$ sites. The decoder knows the carries of the lifts on this prefix and the closed intervals of length one used for lifting, initially $[-1/2,1/2]$. Let $\mathcal C_j$ be the intersection of these boxes with the affine space defined by the carries. It is convex, compact and contains the actual prefix. Let $v$ be the unique minimizer of

~~~math
       D_j=\min_{w\in\mathcal C_j}\sum_{i\lt j}\rho^{j-i}w_i^2.
~~~

For a prefix $w$ let $y(w)=-\sum_{i<d}P_i w_{j-d+i}$ be its next prediction. Set

~~~math
             \mu=y(v),\qquad k=\lfloor\mu+1/2\rfloor,\qquad
                             c=(\mu-k)/2 .
~~~

These quantities use only the record so far. Lift $u_j$ into $[c-1/2,c+1/2)$, obtaining $t_j$. Use the closed interval for the new constraint. Since $|c|\le1/4$, a change of lift is possible only for $|u_j|\ge1/4$, and $|t_j|\le3|u_j|$. With $t_{<j}$ the actual prefix, record the integer

~~~math
                        Z_j=y(t_{\lt j})-t_j-k.
~~~

Indeed the new carry is $-k-Z_j$ by monicity and integrality modulo one. Thus the decoder can continue. All words with the same record have the same lifted carries, giving the asserted affine space.

For any point of $\mathcal C_{j+1}$ let $w$ be its first $j$ entries and $h$ its last entry. Then

~~~math
             y(w)-y(v)=Z_j+(h-c)-c .
~~~

If $Z_j\ne0$ the absolute value is at least $|Z_j|-3/4\ge |Z_j|/4$. The difference $w-v$ satisfies $P$ exactly, so (3) bounds this same absolute value squared by $C H\sum_{i<j}\rho^{j-i}(w_i-v_i)^2$. By minimality of $v$ on the segment from $v$ to $w$ the weighted inner product of $v$ with $w-v$ is nonnegative. Expanding the square and minimizing at the next step therefore gives

~~~math
                     D_{j+1}\ge \rho D_j+
                                      \frac{\rho Z_j^2}{16 C H}.       \tag{4}
~~~

This also holds for $Z_j=0$ by inclusion of the restricted prefix.

For comparison put $L_j=\sum_{i<j}\rho^{j-i}t_i^2$, so $D_j\le L_j$ and $L_{j+1}=\rho L_j+\rho t_j^2$. Sum (4) from $a$ through $b-1$ to obtain

~~~math
 \begin{aligned}
    \frac{\rho}{16CH}\sum_{a\le j\lt b} Z_j^2
       &\le D_b+(1-\rho)\sum_{a\lt j\lt b}D_j-\rho D_a
       \\ &\le L_b+(1-\rho)\sum_{a\lt j\lt b}L_j
        =\rho L_a+\rho\sum_{a\le j\lt b}t_j^2 .
 \end{aligned}                                                       \tag{5}
~~~

In $L_a$ the terms with $i<a-W$ contribute at most $\rho^W/(1-\rho)$ since $|t_i|\le3/4$. After multiplication by $16CH$ this is $O(d e^{-2HW/d})=O(1/d)$, below $1/2$ for sufficiently small $H$. Here $d\to\infty$ as $H\to0$ by the degree estimate. The left sum of squares is integral, so the error is absorbed by doubling the remaining bound. This proves (1).

## Entropy and the ordinary centered carries

Write $\mathcal K$ for the entire adaptive record. For $V=H\overline E>0$ set $s=\ln(en/V)\ge1$. Comparing the law of the vector of corrections with the product probability proportional to $\exp(-s\sum_j Z_j^2)$ gives

~~~math
       \mathsf H(\mathcal K)\le O(A)+s\,\mathbb E\sum_j Z_j^2+
                         n\ln\sum_{k\in\mathbb Z}e^{-s k^2}
                     \ll A+V\ln(en/V).                              \tag{6}
~~~

Indeed (1) bounds the expected sum by $O(V)$, and the last term is $O(ne^{-s})$. If $V=0$ the word vanishes almost surely. With a pointwise bound $E_n(u)\le R$ the same estimate for the log number of records follows either by counting the integer vectors with the same weights or by taking the uniform law on one witness per record.

Here is how to recover the ordinary centered carries with little extra information. For any fixed record and energy bound $E_n(u)\le R$, the lifted $t$ lie in an affine space $a+V_0$ of dimension at most $d$, with $a\perp V_0$ and $`\|t\|_2\le3\sqrt R`$. If this set is nonempty, $`\|a\|_2\le3\sqrt R`$ as well. Put $\Pi$ equal to the orthogonal projection onto $V_0$. A coordinate at which any such $t$ can have $|t_i|\ge1/2$ must satisfy

~~~math
                |a_i|\ge1/4
                     \quad\text{or}\quad
                3\sqrt R\,\|\Pi e_i\|_2\ge1/4 .
~~~

There are $O(dR)$ such coordinates by the bound on $`\|a\|_2`$ and $`\sum_i\|\Pi e_i\|_2^2\le d`$. The signs, including equality, at the hyperplanes $t_i=\pm1/2$ there determine the vector $t-u$, hence $P(S)u$. There are at most $\sum_{k=0}^d 2^k\binom{m}{k}$ sign patterns for $m$ affine hyperplanes in dimension at most $d$. Indeed adding one hyperplane increases the count by at most twice the count restricted to that hyperplane, by convexity of each old region. With $m=O(dR)$ the log count is $O(d\ln(2+R))$.

For a random energy first specify $J=\lceil\ln(1+E_n(u))\rceil$. Its mean is at most $1+\ln(1+\overline E)$, and comparison with probabilities $2^{-j-1}$ bounds its entropy by $(1+\mathbb E J)\ln2$. Given $J$, use the preceding bound at $R=e^J$. Thus

~~~math
              \mathsf H(P(S)u\mid\mathcal K)
                         \ll d\ln(2+\overline E)
                         \ll A+H\overline E .                         \tag{7}
~~~

The last inequality follows from $\ln(1/H)=O(\ln(3d))$ and $\ln(1+H\overline E/d)\le H\overline E/d$. Together (6) and (7) give (2). Applying (2) to one equally weighted witness per ordinary record proves its counting version.

## Frequencies at every energy scale

Assume now that $H\to0$ and $A=o(\ln p)$. For any root $x$ modulo $p$ use the prime word above and write

~~~math
   B_n(R)=\#\{\xi\in\mathbb F_p:E_n(u)\le R\},\qquad
   U(n)=nH+\tfrac12\sum_{P(z)=0}\ln\min\{n,1/|\ln|z||\},
~~~

using $n$ for the minimum at roots on the unit circle. For **every law of the frequency**, with $\overline E$ its mean energy,

~~~math
       \boxed{\displaystyle
             \mathsf H(\xi)\le (\ln p-U(n))_+
                       +O\!\left(A+H\overline E
                                  \ln\frac{en}{H\overline E}\right).} \tag{8}
~~~

To see this, condition on the ordinary carries and $J$ above. The centered words are in a ball of radius $e^{J/2}$ in an affine space of dimension at most $d$. A maximal $1/2$-separated subset, by disjoint balls of radius $1/4$ in this space, has at most $(1+4e^{J/2})^d$ elements and its balls of radius $1/2$ cover the set. Within each ball subtract one frequency from the others, including itself. The differences have energy at most one since reduction modulo one only decreases the distance. This bounds the number in each ball by $B_n(1)$. The [window theorem (10)](the-window-for-a-small-frequency-in-a-prime-cycle.md#counting-the-near-maximal-exponential-sums) gives $\ln B_n(1)\le(\ln p-U(n))_++O(A)$. The chain rule, (2) and the same averaging over $J$ as in (7) prove (8).

In particular uniformly for $1\le R\le n/4$,

~~~math
     \boxed{\displaystyle
         \ln B_n(R)=(\ln p-U(n))_+
                           +O\!\left(A+HR\ln\frac{en}{HR}\right).}     \tag{9}
~~~

The upper bound follows by using the uniform law on this set. For the lower bound the [ellipsoid in the window argument](the-window-for-a-small-frequency-in-a-prime-cycle.md#existence-below-the-threshold) of radius $1/4$ has volume at least $\exp(-U(n)-O(A))$. By averaging, some point lies in at least $p$ times this volume many translates. Subtract one label from all the labels there and use the zero frequency as a further trivial lower bound. For $n<d$ use width $d$, with $U(d)=O(A)$.

The same estimate (9) holds for the count of frequencies such that

~~~math
                  \left|\sum_{j\lt n}e^{2\pi\mathrm i\xi x^j/p}\right|
                                       \ge n-R .
~~~

Indeed use the ellipsoid of radius $1/16$ for the lower bound. For the upper bound the [first-difference argument](the-window-for-a-small-frequency-in-a-prime-cycle.md#counting-the-near-maximal-exponential-sums) bounds the count by $B_{n-1}(R/2)$ since $x\ne1$ eventually, and $U(n)-U(n-1)=O(d)$. The upper estimate in (8) applies also when $R/2<1$.

At $R=nH$ the error is $O(A+nH^2\ln(1/H))$. The logarithm here comes from the possible locations of the sparse corrections in (6). The estimate allows $H$ to tend to zero and does not establish a uniform positive exponent for ordinary binary sums.
