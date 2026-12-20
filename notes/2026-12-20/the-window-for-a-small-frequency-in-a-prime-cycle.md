# The window for a small frequency in a prime cycle

## Two bounds at the same length

Let $\beta$ be a nontorsion algebraic unit, $P$ its monic irreducible polynomial, $d=\deg P$, $H=\ln M(P)$ and $A=d\ln(3d)$. For a conjugate $z$ set $a_z=|\ln |z||$. Define

~~~math
     T_z(n)=\min(n,1/a_z),\qquad
     U(n)=nH+\frac12\sum_{P(z)=0}\ln T_z(n),
~~~

where $T_z(n)=n$ on the unit circle. At any prime $p$ and root $x$ of $P$ modulo $p$ put

~~~math
         E_n(\xi)=\sum_{j=0}^{n-1}
                      \left\|\frac{\xi x^j}{p}\right\|^2,\qquad
                    E_n^*=\min_{\xi\ne0\bmod p}E_n(\xi).
~~~

The norm is distance to the nearest integer. There is no condition on the multiplicative order.

**Theorem.** Along every sequence with $H\to0$ and $A=o(\ln p)$, for every fixed $C>0$,

~~~math
 \boxed{\begin{aligned}
     U(n)\le\ln p-K A&\quad\Longrightarrow\quad E_n^*\le1/4,
     \\ H E_n^*\le C&\quad\Longrightarrow\quad U(n)\le\ln p+O_C(A).
 \end{aligned}}                                                       \tag{1}
~~~

Here $K$ is absolute. In particular, if $n_C$ is the last length with $`H E_{n_C}^*\le C`$, then

~~~math
                       U(n_C)=\ln p+O_C(A).                           \tag{2}
~~~

Indeed $U$ increases by at least $H$ and by at most $H+d/(2n)$ in one step. The lower threshold in (1) is eventually positive and tends to infinity. The last length exists since the nonzero frequencies never hit zero.

For a Salem number $\beta>1$ there are two nonzero $a_z$, both equal to $H$. Once $nH\ge1$,

~~~math
              U(n)=nH+\frac{d-2}{2}\ln n+\ln(1/H).                    \tag{3}
~~~

Thus at $n=\lceil(\ln p)/H\rceil$ we get $`H E_n^*\to\infty`$ if $\ln n/\ln d\to\infty$ in this case. More generally the same conclusion holds whenever $(U(n)-\ln p)/A\to\infty$. This identifies a correction to the length $\ln p/H$ that can exceed the whole error in (2). The estimates allow $n$ to grow arbitrarily fast compared with the degree.

## Existence below the threshold

For $n\ge d$ let $B_n$ have the coordinates of $1,\beta,\ldots,\beta^{n-1}$ in the power basis as columns. Multiplying it on the left by the square Vandermonde matrix gives the full evaluation rows. Factoring $\max(1,|z|)^{n-1}$ out of each row leaves squared norm at most $2T_z(n)$ for small $H$, by summing a geometric series. Here $a_z\le H$ since $\beta$ is a unit. As the absolute discriminant is at least one, Hadamard gives

~~~math
                      \tfrac12\ln\det(B_n B_n^{\mathsf T})
                                    \le U(n)+O(d).
~~~

In the character torus $\mathbb R^d/\mathbb Z^d$ of $\mathbb Z[\beta]$, the ellipsoid $`\|B_n^{\mathsf T}v\|_2<1/4`$ projects injectively since the first $d$ columns are the identity. Its volume is at least $\exp(-U(n)-O(A))$ by the determinant bound and the inscribed cube in a Euclidean ball. The $p$ distinct characters obtained by reduction and multiplication by the frequencies translate this ellipsoid. Under the first hypothesis in (1) two translates overlap for large enough $K$. The difference gives a nonzero frequency of squared norm at most $1/4$ after centering. For $n<d$ use the same argument at $d$ since $U(d)=O(A)=o(\ln p)$.

## One small multiple acting on every interval

Suppose the second assertion of (1) fails. Pass to a sequence with $H E_n(\xi)\le C$ for some nonzero $\xi$ and

~~~math
                J=(U(n)-\ln p)/A\longrightarrow\infty .
~~~

We have $nH/A\to\infty$. Otherwise on a bounded subsequence $n\ll A/H$, and $d\ln n=O(A)$ by the [degree bound (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence), which gives $\ln(1/H)=O(\ln(3d))$. This contradicts the choice of $J$. Take $b\to\infty$ so slowly that $b\le d$, $b=o(J)$ and $bA=o(\min(nH,\ln p))$, and put

~~~math
                         W=\lceil bA/H\rceil .
~~~

Use the centered lifts $t_i$ of $\xi x^i/p$ in turns. On every interval of length at least $W$ with energy at most $1/(10H)$ they satisfy the **same** real recurrence $F=P Q$ of degree $f=O(A)$ with $H_Q=o(H)$. Indeed apply [the finite recurrence (2)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#statement) at length $W$ and slide it along the interval. In particular $P\nmid Q$.

We need one integer polynomial $G$ satisfying

~~~math
 \boxed{\quad F\mid G,\quad P^2\nmid G,\quad
               g=\deg G\le W/2,\quad B=\|G\|_1\le W^{O(1)} .\quad}   \tag{4}
~~~

The simple root is important when isolating the amplitudes. Merely taking a short vector in the lattice of multiples of $F$ need not preserve it.

As in the proof of the finite recurrence, take $F$ to be the least common multiple of $P$ and the minimal rational annihilators of the low-energy extensions of length $W$. This choice is possible by the finite recurrence theorem, or by replacing its polynomial by this divisor. Write $T_R(k)$ for the volume of the first $k$ coefficient shifts of a polynomial $R$. For $W/5\le v\le W/2$, [the comparison of determinants (3)–(4)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#comparing-the-two-determinants) gives

~~~math
        \ln T_F(v-f)
             \le vH+\tfrac f2\ln(1/H)+O(A).                          \tag{5}
~~~

The proof of that comparison uses only the first $f$ offsets of length $v$, which still fit since $v+f\le W$. Here $d\ln W=O(A)$ by the choice of $b$.

For $v$ from $\lceil W/5\rceil$ to $\lfloor W/2\rfloor$, minimize $`4(v-\mathop{\mathrm{rank}} M)+\ln\det M`$ over sublattices of the multiples of $F$ of degree below $v$. Use covolume in the span, and take maximal rank at a tie. The full lattice and (5) bound the cost above by

~~~math
                    vH+\tfrac f2\ln(1/H)+O(A)=o(W).                   \tag{6}
~~~

As in [the short interval construction](the-determinant-cost-of-extra-modes-in-a-finite-character.md#from-a-short-interval-to-the-full-word), the codimensions decrease weakly and are $o(W)$. At a width with the same minimizing codimension as the next, the minimizing lattice is generated by all fitting shifts of one primitive polynomial $R$ of degree $r=o(W)$ with $F\mid R$. Its endpoints are nonzero, and $(v-r)\ln M(R)\le\ln T_R(v-r)=o(W)$ makes both endpoints units. Choose it monic.

If $P^2\mid R$, then $\ln M(R)\ge2H$. Put $l=\lfloor v/(4r)\rfloor$. By [the disjoint block lower bound (5)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#comparing-the-two-determinants),

~~~math
       \ln T_R(v-r)\ge \tfrac32 vH+\tfrac r2\ln l
                     \ge \tfrac32 vH+\tfrac f2\ln(1/H).
~~~

Indeed $r\ln(v/(8r))$ is increasing between $f$ and $r$ since $r=o(v)$, and $v/(8f)\ge1/H$ eventually. This contradicts (6) since $vH/A\to\infty$. Finally the minimizing lattice has a basis of lengths $O(v)$ by [successive projection and integer size reduction](the-size-of-the-group-generated-by-a-periodic-character.md#a-short-multiple-preserving-the-simple-root). Some basis element is not a multiple of $P^2$ because $R$ is not. It gives (4).

## Joining the intervals at all scales

Set $k=\lceil10C\rceil+2$. At each length $l_j=8\cdot 2^j W$ with $k l_j\le n$, at least one of the first $k$ disjoint intervals of that length has energy at most $1/(10H)$. Choose one. Make the same choice from the right. There is at least one scale since $W=o(n)$.

On each chosen interval extend by the real recurrence $F$ to both sides. The extension splits uniquely into solutions of $P$ and $Q$. **The $P$ part is the same bilateral solution at every chosen interval**, with indices always in the original coordinates.

Here are details ensuring uniformity even for arbitrarily many scales. Link consecutive lengths on each side and link the two intervals at the largest length. For each link use equal length $l$ given by the smaller length, truncating the longer interval if necessary. Its extension is unchanged by uniqueness. The hull has length at most $2kl$ since the largest length is greater than $n/(2k)$. If the intervals overlap in at least $f$ sites the extensions agree. Otherwise form the Laurent polynomial of the integer rows of $F(S)t$ on this hull, in local coordinates,

~~~math
               V(X)=\sum_{i=0}^{s-f-1}(F(S)t)_i X^{-i},
~~~

where $s$ is the hull length. Its row support lies in $[l-f,s-l-1]$. As in [agreement between separated intervals](the-determinant-cost-of-extra-modes-in-a-finite-character.md#agreement-between-separated-intervals), the rows for $G$ are represented by $(G/F)V$, with support in $[l-g,s-l-1]$. Take $w=\lfloor l/4\rfloor$, $N=s-w+1$. This support lies in $[w-1,N-g-1]$ since $g\le W/2$. If $P\nmid V$, the rows for $G$ have $P$-multiplicity zero. The [finite character obstruction with two boundary blocks (10)](a-bessel-lower-bound-from-the-integer-carries-of-a-finite-character.md#a-boundary-estimate-using-one-hasse-derivative) would then imply that $H$ times the energy on this hull tends to infinity. Indeed $w-2g\gg_C N$ by $l\ge 8W$, the multiplicity in that bound is zero and $d\ln(NB)=o(NH)$ uniformly for $N\gg W$ since $d\ln W=O(A)=o(WH)$ and $B\le W^{O(1)}$.

Thus $P\mid V$. Dividing by $P$ leaves a row vector supported in $[l-f+d,s-l-1]$. Subtract this vector from $Q(S)t$ on the hull to get an exact $P$ solution agreeing with $Q(S)t$ on the rows fitting inside either chosen interval. Since $Q(S)$ acts invertibly on $P$ solutions, the two $P$ components agree. If even one link failed along a subsequence we could use that link for the obstruction, with the same bounds. This proves simultaneous agreement.

## A norm bounded from the two ends

Write $G=P R_1$. Since $P\nmid R_1$ and $Q\mid R_1$, applying $R_1(S)$ to any of the extensions gives a single bilateral real $P$ solution $y$ by the preceding agreement. It is rational because the entries of each extension are rational. In particular

~~~math
                    y_i=\mathop{\mathrm{Tr}}(c\beta^i)
                        \quad (i\in\mathbb Z)
~~~

for a field element $c$, by the nondegenerate trace pairing on the first $d$ positions and the recurrence. Modulo one we have $y_i=\xi R_1(x)x^i/p$ on fitting rows of each chosen interval, hence everywhere by propagation. In fact $R_1(x)\ne0\bmod p$. To see this, at each root $z$ of $P$ divide $G$ by $X-z$ starting at the leading term for $|z|\le1$ and at the constant term otherwise. Each quotient coefficient is bounded by $B$, so

~~~math
       |P'(z)R_1(z)|=|G'(z)|\le gB\max(1,|z|)^g .
~~~

Since the norm of $P'(\beta)$ is a nonzero integer,

~~~math
              0\le\ln|\mathop{\mathrm{Norm}}R_1(\beta)|
                                \le gH+d\ln(gB)\ll b A .
~~~

By our choice $bA=o(\ln p)$. Vanishing modulo $p$ would make the nonzero norm divisible by $p$. Thus $c\ne0$.

Let $I$ be the kernel of reduction $\mathbb Z[\beta]\to\mathbb F_p$ at $x$, an ideal of index $p$. Then $P'(\beta)cI\subseteq\mathbb Z[\beta]$. Indeed for $a\in I$, every $`\mathop{\mathrm{Tr}}(ca\beta^i)`$ is integral by the congruence for $y$. Applying the coefficients of $P(X)/(X-\beta)$ to the first $d$ such integers isolates $P'(\beta)ca$ and the coefficients lie in $\mathbb Z[\beta]$. Comparing covolumes gives

~~~math
                        |\mathop{\mathrm{Norm}}(P'(\beta)c)|\ge1/p.       \tag{7}
~~~

For the upper bound take any root $z$ of $P$, and let $c_z$ be the conjugate value of $c$. On each selected interval $I_j$, for every offset $i$ at which the $g$ entries fit,

~~~math
               P'(z)c_z z^i=\left(\frac{G(X)}{X-z}\right)(S)t_i .
~~~

This follows by applying $P(X)/(X-z)$ to $y$. The quotient has coefficient sum in modulus at most $gB$. The triangle inequality for the Euclidean norm over the fitting offsets gives

~~~math
     |P'(z)c_z|^2
       \sum_{[i,i+g)\subseteq I_j}|z|^{2i}\le(gB)^2 C/H .             \tag{8}
~~~

Choose the left intervals for $|z|\le1$ and the right intervals otherwise. Use the largest available length $l$ not exceeding $T_z(n)$, or the smallest length if even that exceeds $T_z(n)$. We have $l\gg_C T_z(n)$ since the largest available length exceeds $n/(2k)$. The fitting indices are within $kl$ of the chosen endpoint, and there are at least $l/2$ of them. Moreover $a_z l\le1+8Wa_z$. Thus the sum in (8) is at least

~~~math
        c_C T_z(n)\max(1,|z|)^{2n}
                                  \exp(-O_C(1+Wa_z)).
~~~

Multiply (8) over the roots. Since $\sum_z a_z=2H$ and $d\ln(gB/\sqrt H)=O(A)$, we obtain

~~~math
           \ln|\mathop{\mathrm{Norm}}(P'(\beta)c)|
                        \le -U(n)+O_C(A+WH).
~~~

Together with (7) this gives $J=O_C(b)$, contradicting $b=o(J)$. This proves (1) and (2).

The result locates the transition conditional on $H\to0$. At a fixed multiple of the bit length, the first line of (1) is compatible with arbitrarily small $H$. Proving uniform exponential growth of ordinary subset sums still requires excluding that possibility.

## Counting the near-maximal exponential sums

The norm argument also estimates the whole count. Under the hypotheses of (1) let $C>0$ be fixed and $1\le R\le C/H$. Put

~~~math
    N_n(R)=\#\left\{\xi\bmod p:
      \left|\sum_{j=0}^{n-1}e^{2\pi\mathrm i \xi x^j/p}\right|
                                      \ge n-R\right\}.
~~~

Uniformly in $n$ and $R$,

~~~math
  \boxed{\displaystyle
          \ln N_n(R)=(\ln p-U(n))_++O_C(d\ln(3d)).}                   \tag{9}
~~~

Thus the same formula holds at the [original tolerance of one](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) and at a tolerance growing as $1/H$. The error can be larger than the main decay when the number of positions is short compared with the degree.

For the lower bound use the ellipsoid in the existence proof with radius $1/16$. Some point belongs to at least $p\exp(-U(n)-O(A))$ translates by averaging. Subtract one of their frequency labels from the others, including itself. The resulting frequencies all satisfy $E_n(\xi)\le 1/64$, hence the real part of the sum is at least $n-2\pi^2/64>n-1$. For $n<d$ use width $d$ as before. The trivial frequency always counts.

For the upper bound it suffices to prove

~~~math
      \ln\#\{\xi\bmod p:H E_n(\xi)\le C\}\le(\ln p-U(n))_++O_C(A).    \tag{10}
~~~

Indeed write $u_j=e^{2\pi\mathrm i \xi x^j/p}$ and choose a unit complex number $v$ in the direction of the sum, arbitrary when the sum is zero. The condition for $N_n(R)$ gives $\sum_j|u_j-v|^2\le2R$. Thus

~~~math
      16 E_{n-1}((x-1)\xi)
                  \le\sum_{j\lt n-1}|u_{j+1}-u_j|^2\le 8R .
~~~

Here $x\ne1$ eventually because $0<|P(1)|\le2^d e^H<p$. The map $\xi\mapsto(x-1)\xi$ is a permutation. Apply (10) at $n-1$ and use $U(n)-U(n-1)=O(d)$, handling $n=1$ directly.

If (10) failed, the excess over the positive part divided by $A$ would tend to infinity on a subsequence. Take this quotient as $J$ in the preceding proof. Again $nH/A\to\infty$, since otherwise $U(n)=O(A)$ on a subsequence and even the trivial upper bound $p$ suffices. The choices of $b,W,F,G$ are common to all the counted frequencies. All links work simultaneously since any failure would select one violating word and one link along a subsequence. Assign to each frequency the value $a_\xi=P'(\beta)c$ obtained above, using zero at frequency zero. Distinct labels have

~~~math
            |\mathop{\mathrm{Norm}}(a_\xi-a_{\xi'})|\ge 1/p .
~~~

Indeed the same ideal inclusion as in (7) applies to their difference, which is nonzero by the congruences for $y$ since $R_1(x)\ne0$.

By (8) the embeddings of these values lie in disks or intervals of radii $M_z$ independent of the frequency with $\prod_z M_z\le\exp(-U(n)+O_C(A+WH))$. Take the same radius on both members of each complex pair. Subdivide each real coordinate, with two coordinates per complex pair, into

~~~math
             h=\left\lceil 4\max\left(1,(p\prod_z M_z)^{1/d}\right)
                           \right\rceil
~~~

equal pieces. In one product cell the difference at embedding $z$ has modulus at most $3M_z/h$, so the norm of a difference would be strictly below $1/p$. There are at most $h^d$ labels. Taking logarithms gives (10) with error $O_C(A+WH)$ on this sequence, contradicting $b=o(J)$. This proves (9).

## Arbitrarily small tolerances

For $n\ge d+1$ there is a version uniform all the way down to zero tolerance, with zero itself excluded. Under the same sequence hypotheses, for $0<R\le C/H$,

~~~math
  \boxed{\displaystyle
      \ln N_n(R)=\left(\ln p-U(n)+\tfrac d2\ln R\right)_++O_C(A).}    \tag{11}
~~~

For $R\ge1$ this follows from (9) since $d\ln(1/H)=O(A)$. For $R<1$ use the ellipsoid with radius $\sqrt R/16$ in the lower bound. This adds exactly $\tfrac d2\ln R$ to its log volume.

For the upper bound we may work at width $m=n-1\ge d$ and count frequencies with $E_m(\xi)\le R/2$ by the same differencing argument. If (11) fails from above by a factor tending to infinity in the error term, pass to a subsequence with either $mH/A\to\infty$ or $mH/A$ bounded.

In the first case take $J$ to be the excess in log count divided by $A$, using the positive part in (11). Carry out the argument for (10) at length $m$. The change from $U(n)$ to $U(m)$ is $O(d)$. The energy in (8) can now be bounded by $R/2$ in place of $C/H$. Thus we may use radii with

~~~math
              \ln\prod_z M_z\le -U(m)+\tfrac d2\ln R+O_C(A+WH).
~~~

The packing proof then contradicts $b=o(J)$ as before.

In the bounded case $U(n)=O(A)$. The first $d$ centered coordinates give distinct points in the Euclidean ball of radius $\sqrt R$ in the lattice

~~~math
          \Lambda=\mathbb Z^d+
                     \tfrac1p(1,x,\ldots,x^{d-1})\mathbb Z
~~~

of covolume $1/p$. Here integer lifts of the powers may be used. A nonzero point $v$ of the dual lattice gives a polynomial of degree below $d$ vanishing at $x$ modulo $p$. Its value at $\beta$ is nonzero, so

~~~math
      p\le|\mathop{\mathrm{Norm}}v(\beta)|
                        \le(\sqrt d\|v\|_2)^d e^{(d-1)H}.
~~~

Thus distinct dual points are separated by at least $h=p^{1/d}e^{-H}/\sqrt d$. Put $s=\max(\sqrt R,2\sqrt d/h)$. Gaussian Poisson summation gives

~~~math
     \#(\Lambda\cap B_{\sqrt R})\le
          e^\pi p s^d\sum_{v\in\Lambda^*} e^{-\pi s^2\|v\|^2}
                                         \le 2e^\pi p s^d .
~~~

Indeed balls of radius $h/2$ give at most $(2j+3)^d$ dual points with norm in $[jh,(j+1)h)$ for $j\ge1$. Their total Gaussian weight is at most $\sum_{j\ge1}(2j+3)^d e^{-4\pi d j^2}<1$. The log count is therefore at most $(\ln p+\tfrac d2\ln R)_++O(A)$, a contradiction in this case too. This proves (11).

## Abelian summation and a Tauberian converse

Let $n\ge d+1$. Set $M_j$ equal to the probability that two independent lists of $j$ uniform choices from $1,x,\ldots,x^{n-1}$, with replacement, have equal sums modulo $p$. With

~~~math
           T=\min(\ln p,U(n)),\qquad t=2j/n,
~~~

the following estimate holds for every positive integer $j$ with $t\ge 2HT$,

~~~math
    \boxed{\displaystyle
          -\ln M_j=\min\big(\ln p,U(n)+\tfrac d2\ln t\big)+O(A).}    \tag{12}
~~~

In particular a polynomial time in the number of positions suffices, since $U(n)\le nH+(d/2)\ln n$. The range need not reach the first factorial crossing.

**Abelian direction.** Let $s_\xi$ be $n$ minus the modulus of the exponential sum. Orthogonality gives

~~~math
              p M_j=\sum_\xi(1-s_\xi/n)^{2j}.
~~~

For a lower bound take $s_\xi\le R_0=\min(1/4,1/(4t))$. Each summand there is at least $e^{-1/2}$ by $\ln(1-y)\ge-2y$ for $0\le y\le1/2$. Apply (11) at $R_0$. When $t<1$, $|\ln t|\ll\ln(3d)$ since $t\ge2HT$, $T\ge1$ eventually and $\ln(1/H)=O(\ln(3d))$. Thus the loss from replacing $\ln R_0$ by $-\ln t$ costs $O(A)$ in the logarithm.

For the upper bound use $(1-s_\xi/n)^{2j}\le e^{-ts_\xi}$. Integrate the count from zero to infinity, using the trivial bound $p$ above $1/H$. By (11),

~~~math
 \begin{aligned}
        p M_j
          &\le \int_0^\infty t e^{-tR}N_n(R)\,dR
          \\ &\le e^{O(A)}\left(1+p e^{-U(n)} t^{-d/2}\Gamma(1+d/2)\right)
                                       +p e^{-t/H}.
 \end{aligned}
~~~

Stirling gives $\ln\Gamma(1+d/2)=O(A)$. If $T=\ln p$ the last term is below one. Otherwise $t/H\ge2U(n)$ and $(d/2)\ln t\le t/(2H)+O(A)$ by maximizing the difference, so this term is covered as well. This proves (12).

**Tauberian direction.** Conversely, (12) alone recovers (11) up to $O(A)$ for

~~~math
             0\lt R\le\min(1/H,A/(HT)).
~~~

In fact choose an integer $j=\lceil K n A/R\rceil$ with $K$ sufficiently large and put $i=\lfloor j/2\rfloor$. Both times satisfy the hypothesis of (12), and $M_i/M_j\le e^{O(A)}$ with the constant independent of $K$, since $j/i\le3$ eventually. Here $nH\to\infty$ by the degree lower bound and $n\ge d$. Splitting the sum at $R$ gives

~~~math
           pM_j-pM_i e^{-2(j-i)R/n}
                            \le N_n(R)\le pM_j e^{4jR/n}.
~~~

On the left we used the extra $2(j-i)$ powers outside the interval. On the right each summand inside is at least $e^{-4jR/n}$ since $R/n=o(1)$. Choose $K$ so the subtracted term is at most $p M_j/2$. Then $\ln N_n(R)=\ln(pM_j)+O(A)$, and $\ln(2j/n)=-\ln R+O(\ln(3d))$, giving (11) in this range.

In particular, the transform and its inversion preserve the correction from the conjugates. They permit the leading coefficient $H$ of $n$ in $U(n)$ to be arbitrarily small. The desired uniform positive coefficient remains open.
