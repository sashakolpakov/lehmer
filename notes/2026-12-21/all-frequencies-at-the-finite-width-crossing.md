# All frequencies at the finite width crossing

## Uniformity of the sets attaining the first slope

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ that retains degree under every positive power. Write $H=\ln M(\alpha)$. Work on sequences with $n>d$, $F=[0,n)\cap\mathbb Z$ and first slope $t\to0$ at width $n$. For integer positions $I$ write $\Lambda_I$ for the lattice of integer relations on the powers $\alpha^i$ with $i\in I$. Use Euclidean covolume in the span and $\det 0=1$. The parameters are

~~~math
  t=\min_{0\ne M\subseteq\Lambda_F}
               \frac{\ln\det M}{\mathop{\mathrm{rank}}M},\qquad
  K(I)=\min_{M\subseteq\Lambda_I}
    \{\ln\det M+\sqrt H(|I|-\mathop{\mathrm{rank}}M)\},
  \qquad R(I)=K(I)-H|I|.
~~~

Write $R(j)$ for the value on an interval of $j$ consecutive sites. Assume

~~~math
  \begin{aligned}
     &Y=n(t-H)\gg nt,\qquad
         R(\lfloor\delta n\rfloor)=Y+o(Y)
                         &&\text{for every fixed }0<\delta\le1,
     \\ &\limsup t\left(\frac{\ln n}{\ln\ln n}\right)^3<18 .
  \end{aligned}                                                       \tag{1}
~~~

**Theorem.** Suppose $U\subseteq F$ satisfies $K(U)\le t|U|+o(nt)$ and let $\mu=|U|/n$. Then

~~~math
   \boxed{\displaystyle
      \sup_{\theta\in\mathbb R}
      \frac1n\left|\sum_{i\in F}(\mathbf1_U(i)-\mu)e(i\theta)\right|
         =o(1),\qquad
        \|\mathbf1_U-\mu\|_{U^r(\mathbb Z/n\mathbb Z)}=o(1)
                     \quad(r\ge2\text{ fixed}),}                      \tag{2}
~~~

where $e(s)=\exp(2\pi\mathrm i s)$ and the Gowers norms use probability measure. The centering in (2) uses just the density.

The hypothesis on $U$ holds if the negative log probability of a binary coincidence on $U$ is at most $t|U|+o(nt)$. Indeed the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/H\rfloor$ bounds that negative log below by $(1-o(1))K(U)$, using $\cos^2(y/2)\le\exp(-(1-\cos y)/2)$. The same criterion works at any reduction to an $n$-bit prime if all binary equalities lift.

The contribution $Y$ from the finite width is a positive fraction of $nt$. It forces uniform density on macroscopic intervals. We give an [application at the lower degree bound](#application-at-the-lower-degree-bound) below.

## A common cost for all macroscopic intervals

Set $`c_*=12^{-1/3}`$ and $E_t=t^{-1/3}\ln(1/t)$. We first record

~~~math
                 t=O(H),\qquad \ln n\le (2c_*-\eta) E_t              \tag{3}
~~~

for some fixed $\eta>0$. Indeed $H\le t$ by the echelon estimate for relation lattices. By the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $d\to\infty$ and $H(\ln d/\ln\ln d)^3\ge9/4-o(1)$. Since $n>d$, the same lower estimate holds with $n$ in place of $d$. This gives the first assertion of (3) and $\ln(1/t)\sim3\ln\ln n$. The second assertion follows from (1) and $`27(2c_*)^3=18`$. In particular $\sqrt H>t$ eventually.

We use the [submodularity and extreme position estimates](averaging-the-active-positions-over-translated-intervals.md#the-interval-where-the-excess-reaches-its-final-value). The function $R$ is translation invariant, nonnegative and submodular on the integer line. It cannot increase upon clipping a set to an interval. Indeed on adjoining an extreme site the cost $K$ increases by at least $H$, either from the inactive site penalty or from the quotient by the kernel of that coordinate. In the latter case the orthogonal residual still has a nonzero integer extreme coefficient and is divisible over the reals by the minimal polynomial, so Jensen and Parseval give the bound. In particular $R(j)$ is nondecreasing and (1) holds uniformly over $\delta$ in compact subsets of $(0,1]$.

For an interval $J$ of length comparable to $n$ and at most $n$, call $V\subseteq J$ tight on $J$ if

~~~math
                  R(V)\le \frac{|V|}{|J|}Y+o(Y).
~~~

Thus $U$ is tight on $F$. Uniformly for all $V\subseteq J$,

~~~math
       R(V)\ge \frac{|V|}{|J|}Y-o(Y).                                \tag{4}
~~~

Moreover for tight $V$ and every subinterval $I\subseteq J$,

~~~math
                 |V\cap I|=\frac{|V|}{|J|}|I|+o(n).                   \tag{5}
~~~

To see this take $m=\lfloor\delta n\rfloor$ for small fixed $\delta>0$ and put $z_j=R(j+1)-R(j)\ge0$ for $0\le j<m$. For every integer $s$,

~~~math
      \sum_{0\le j\lt m}z_j\mathbf1_V(s+j)
                \le R(V\cap[s,s+m))\le R(V).
~~~

The first inequality adds the retained positions in increasing order and uses submodularity. Sum over the at most $|I|+m$ starts whose intervals meet $I$. Each site of $V\cap I$ contributes $R(m)$, giving

~~~math
                     |V\cap I|R(m)\le(|I|+m) R(V).
~~~

Use $I=J$ and then let $\delta$ decrease for (4). For tight $V$ the same calculation gives the upper bound in (5) and the complementary intervals give the reverse bound.

Consequently clipping to a subinterval of comparable length preserves tightness, by (5) and the clipping inequality. Intersections and unions of two tight sets on the same interval are tight there by submodularity and (4), since their sizes add to the original total. These statements are uniform for any fixed number of operations when the interval lengths are bounded below by a fixed positive fraction of $n$.

## A large Fourier coefficient has constant amplitude after a small frequency change

We prove the Fourier assertion for $V$ tight on any interval $J$ of length $N\ge(1-\delta_0)n$ and at most $n$, where $\delta_0>0$ is sufficiently small and fixed. Translate $J$ to $[0,N)$. Put $\rho=|V|/N$ and

~~~math
         t'=H+Y/N,\qquad E'= (t')^{-1/3}\ln(1/t').
~~~

Choose $\delta_0$ so that (3) gives $`\ln n\le(2c_*-\eta/2)E'`$. This is possible since $t\le t'\le t/(1-\delta_0)$.

At frequencies with $`N\|\theta\|`$ bounded, (5) gives a centered Fourier sum $o(N)$ by approximation with step functions. Here $`\|\theta\|`$ is distance to the nearest integer. Suppose instead that $`N\|\theta\|\to\infty`$ and the centered sum divided by $N$ stays bounded away from zero in modulus. The contribution of the constant density tends to zero by the geometric sum. Pass to a subsequence on which the measures

~~~math
             \frac1N\sum_{i\in V} e(i\theta)\delta_{i/N}
~~~

converge on intervals to $`f(x)\,dx`$ with $|f|\le1$ and nonzero total integral. This follows by compactness of the cumulative sums linearly interpolated on the grid, with Lipschitz constant one. Convergence of the interval integrals is uniform in both endpoints.

Write $`f(A)=\int_A f(x)\,dx`$ for an interval $A$. For any two intervals $A,B$ strictly inside $(0,1)$, and any simultaneous shift $s$ keeping both strictly inside, we have

~~~math
                    f(A+s)\overline{f(B+s)}
                           =f(A)\overline{f(B)} .                    \tag{6}
~~~

Indeed take the corresponding integer intervals and translate both by the same nearest integer to $Ns$. In the product of the two sums group pairs by their difference $j$. Their phase depends only on $j$. The count is that of $V\cap(V+j)$ on the intersection of the first interval with the second shifted by $j$. After the common translation this intersection is itself translated. Whenever the count can contribute, $|j|\le(1-\delta)N$ for some fixed $\delta>0$ by the interior endpoints. Both intersections lie in $J\cap(J+j)$, where $V\cap(V+j)$ is tight by the preceding section. Thus the counts differ by $o(N)$ uniformly by (5). Sum over $O(N)$ differences and divide by $N^2$.

Take a fixed interior $B$ with $f(B)\ne0$. For all sufficiently small $s$, (6) implies that $f(A+s)=\chi(s)f(A)$ whenever both intervals are interior, with $\chi(s)=f(B+s)/f(B)$ of modulus one. Using $B$ and its small translates gives $\chi(s+t)=\chi(s)\chi(t)$ locally. By continuity $\chi(s)=e(\lambda s)$ locally for some real $\lambda$, as follows by taking a continuous argument near zero and using additivity. Therefore $f(x)=c e(\lambda x)$ almost everywhere with $c\ne0$. Indeed the interval identity gives this translation law for the density almost everywhere for each small shift. The integrals of $f(x)e(-\lambda x)$ on interior intervals are invariant under small shifts, hence depend only on length.

Change the frequency to $\theta-\lambda/N$, then approximate it within $N^{-3}$ by a reduced fraction $h/q$ with $q>N^3$. Such fractions exist by taking arbitrarily large prime denominators. Write $\omega=h/q$. We have $`N\|\omega\|\to\infty`$, and uniformly over all intervals $I\subseteq J$,

~~~math
             \sum_{i\in V\cap I} e(i\omega)=c|I|+o(N).                \tag{7}
~~~

This follows from uniform convergence of the cumulative sums by partial summation against $e(-\lambda x)$.

## Extracting a narrow arc at the original cost per site

Choose $D=\lfloor\delta N\rfloor$ with $0<\delta<1/4$ fixed for now and use the common interior $J_0=[D,N-D)$. On this interval average the sets $(V+s)\cap J_0$ with weights

~~~math
             a_s=\frac{1+\cos(2\pi\omega s+\phi)}{2D+1},
                             \qquad -D\le s\le D.
~~~

For the resulting function $g$, by (5) and (7),

~~~math
       g(i)=\sum_s a_s\mathbf1_{V+s}(i)
                  =\rho+|c|\cos(2\pi\omega i+\psi)+o(1)
                  \qquad (i\in J_0).                                 \tag{8}
~~~

Indeed each sum is over $V\cap[i-D,i+D]$. The phase $\psi$ can be prescribed by choosing $\phi$, and the errors are uniform in the site and phase. Also $\sum_s a_s=1+o(1)$ by $`N\|\omega\|\to\infty`$. The mean of $g$ on $J_0$ is $\rho+o(1)$.

Put $`I_u=\{i\in J_0:g(i)>u\}`$. The [submodular level estimate (3)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#from-one-frequency-to-a-short-arc) and the clipping inequality give

~~~math
         \int_0^\infty R(I_u)\,du\le\sum_s a_s R(V)
                                      \le \rho Y+o(Y).
~~~

On the other hand (4) gives $R(I_u)\ge Y|I_u|/|J_0|-o(Y)$ uniformly. The integral of $|I_u|/|J_0|$ is $\rho+o(1)$, and $g$ is bounded by two eventually. Hence

~~~math
              \int_0^\infty
                  (R(I_u)-Y|I_u|/|J_0|)_+\,du=o(Y).                  \tag{9}
~~~

We may let $\delta\to0$ sufficiently slowly that all estimates still hold. Next choose $\epsilon\to0$ slowly enough that the error in (8) is $o(\epsilon^2)$ and the integral in (9) is $o(\epsilon^3Y)$. Choose $\psi$ by averaging so at least $\epsilon|J_0|$ sites have $`\|\omega i+\psi/(2\pi)\|\le\epsilon/2`$. Use levels between $\rho+|c|\cos(2\pi\epsilon)$ and $\rho+|c|\cos(3\pi\epsilon/2)$. Every level set contains those sites and lies in $`\|\omega i+\psi/(2\pi)\|\le2\epsilon`$. The level interval has length $\gg\epsilon^2$. Therefore some level gives a nonempty $I$ with

~~~math
          K(I)\le H|I|+(1+o(1))Y|I|/N=(1+o(1))t'|I|.                 \tag{10}
~~~

This is where using a common interior avoids charging the full interval excess twice.

## The polynomial at the finite width

Write $r'$ for the inverse of $h$ modulo $q$, chosen in $[1,q)$. The occupied residue classes of $I$ lie in an interval of $o(q)$ rows in the order with step $r'$. Choose $v=(1+o(1))t'$ strictly above $K(I)/|I|$ and below $\sqrt H$. Thus the minimizing lattice at threshold $v$ is nonzero. Apply the [row recurrence and polynomial construction](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#a-recurrence-on-the-rows). We detail the changes since $v/H$ need not tend to one.

* We have $v=O(H)$ by (3). The one-row obstruction still holds since $qH>v$. For the chosen rectangle of $m=o(q)$ rows we have $mv<qH$, as needed in the cofactor projection. The rank estimate there gives row codimension $O(mv/\ln(1/v))=o(qH/\ln(1/H))$.
* Consequently there is a primitive irreducible factor $G(T,X)$ through $(\alpha^q,\alpha^{r'})$ with $k=\deg_X G=o(qH/\ln(1/H))$. All vectors of the minimizing lattices on that rectangle at large time widths are divisible by $G$. They include a translate of a nonzero original relation. Thus the width of $qa+r'b$ on the exponent pairs $(a,b)$ of $G$ is below $N$ by specialization.
* For its log Mahler measure $g$ the volume and circle preimage estimates give $H-(k/q)\ln2\le g\le v$. In particular $g>0$ and $g\le(1+o(1))t'$.

If the exponent pairs are noncollinear, every nonzero integral linear form on the pairs has width at least $`\exp((c_*-o(1))E')`$. Indeed apply the [one-variable degree bound (7)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#a-degree-bound-in-just-one-variable) to a minimizing primitive form as in the [local Fourier argument](local-fourier-bounds-and-translation-invariance-in-gowers-norms.md#frequencies-near-rationals). The lower bound uses only $0<g\le(1+o(1))t'$.

Take $M=\lceil\sqrt{N\ln(1/H)/H}\rceil$. By pigeonholing multiples of $h/q$ on the circle there is an integer $1\le j\le M$ and a representative $b_0\equiv jh\bmod q$ with $|b_0|/q\le1/M$. The integral form

~~~math
                 \frac{b_0}{q}(qa+r'b)-\frac{j}{q}b
~~~

is nonzero even when $b_0=0$. Its width is at most $N/M+Mk/q\ll\sqrt N$, contradicting $`\ln N\le(2c_*-\eta/2)E'`$.

In the collinear case, up to a monomial, $G=P(T^uX^w)$ for a primitive direction $(u,w)$ with $1\le |w|\le k$ and an irreducible one-variable polynomial $P$. Put $j=qu+r'w$. It is nonzero, and $P$ vanishes at $\alpha^j$. Since degrees are preserved, $g=|j|H$, giving only $|j|=O(1)$ so far. In fact we need to treat powers other than one as well.

Write $s=|j|$, a bounded positive integer. We show first that $s=1$. Use the **original** nonzero minimizing lattice on $I$ at threshold $v$. Its translate into the row rectangle has every vector divisible by $G$. Split the monomials into lines parallel to $(u,w)$. On each line, multiplication by $P(T^uX^w)$ is univariate multiplication by $P$. Hence the projection of every vector to a line gives a scalar relation at $\alpha^j$, with the coordinate along the line used as exponent. All original sites fit into a time interval of length $N$ under the map $(a,b)\mapsto qa+r'b$, which changes by $j$ at every step along the line. Thus each projection fits in at most $M=\lceil N/s\rceil$ consecutive positions in the line coordinate.

Project onto one line, then repeat on the kernel using the remaining lines. The original log covolume is at least the sum of the projected log covolumes, by contraction of each orthogonal quotient under coordinate projection. The ranks add. Since the lattice has log covolume at most $v$ times rank, the first slope at $\alpha^s$ at width $M$ is at most $v$, reversing line coordinates for a negative $j$.

Let $Q$ be the first-slope gcd there. By the [interval theorem (1)](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem), all fitting shifts of $Q$ at width $M$ have log covolume at most $Mt'+o(nt)$. Its degree is $o(nt)$ by the [degree estimate at the first slope](the-first-slope-on-an-arbitrary-set-of-active-positions.md#shifting-the-minimizing-lattice). Moreover $\ln M(Q)\ge sH$ since $Q(\alpha^s)=0$. At width $M'=\lfloor N/(2s)\rfloor$ the fitting shifts have log covolume at most

~~~math
                Mt'-(M-M')sH+o(nt).
~~~

Indeed each removed shift in reverse order contributed at least $\ln M(Q)$ by Jensen on its monic residual. Use $s$ disjoint copies of the shorter lattice on the $s$ residue classes modulo $s$ at the original unit. The unused positions and codimensions cost $o(nt)$, since $s$ is bounded and $nt\to\infty$ by (3) and the degree lower bound. We obtain

~~~math
       K(\lfloor N/2\rfloor)\le Nt'-NsH/2+o(nt).
~~~

But by (1) the left hand side equals $Nt'-NH/2+o(nt)$, impossible if $s\ge2$ since $H\asymp t$.

We now have $|qu+r'w|=1$ and $w\equiv\pm h\bmod q$. Apply the same line projection to the **whole** minimizing lattice of the rectangle at large time width. The row coordinates lie in $[0,m)$, so now each line fits into $M_0=\lceil m/|w|\rceil$ positions. Thus the first slope at $\alpha$ at width $M_0$ is at most $v$. Necessarily $M_0>\lfloor N/2\rfloor$ eventually. Otherwise the first slope at $\lfloor N/2\rfloor$ would be at most $v$ by padding, and the same interval theorem would give

~~~math
             K(\lfloor N/2\rfloor)\le Nt'/2+o(nt),
~~~

contradicting (1) by $Y/2+o(nt)$. Consequently $`N\|\omega\|\le N|w|/q=O(m/q)=o(1)`$, again a contradiction. This proves the Fourier assertion on every stated $J$.

## Higher orders using short shifts

Use the [Gowers norms with normalized counting measure](local-fourier-bounds-and-translation-invariance-in-gowers-norms.md#an-abel-average-of-translations). For each fixed $r\ge2$ we prove

~~~math
      \|f\|_{U^r}=o(1),\qquad
      f=\mathbf1_V-\rho\mathbf1_J,
      \qquad \rho=|V|/|J|,                                          \tag{11}
~~~

for $V$ tight on any ordinary interval $J\subseteq F$ of length at least $(1-\delta_r)n$, where $\delta_r=2^{2-r}\delta_0$. Extend $f$ by zero on the rest of the cycle. For $r=2$, the fourth power of the norm is the sum of the fourth powers of the absolute normalized Fourier coefficients, so the Fourier assertion and Parseval suffice.

For $r\ge2$ let $\Delta_h f(x)=f(x)\overline{f(x+h)}$ on the cycle. Fix $0<\delta<\delta_{r+1}$. Let $\nu$ be the law of the difference of two independent uniform elements of $[0,\lfloor\delta n\rfloor)$. Then

~~~math
        \|f\|_{U^{r+1}}^{2^{r+1}}
                \le\mathbb E_{h\sim\nu}\|\Delta_h f\|_{U^r}^{2^r}.  \tag{12}
~~~

Indeed for each choice of the other $r$ shifts the integrand before averaging those shifts is a correlation $\mathbb E_x g(x)\overline{g(x+h)}$ with $g$ the corresponding $r$-fold difference. Its Fourier coefficients as a function of $h$ are nonnegative, and averaging against $\nu$ keeps the constant term and adds only nonnegative terms. Also

~~~math
      \mathbb E_{h\sim\nu}|\mathbb E_x\Delta_h f(x)|^2
                       \ll\delta^{-1}\|f\|_{U^2}^4=o(1)              \tag{13}
~~~

by the maximum mass of $\nu$, at fixed $\delta$.

Assume (11) at order $r$ and take $J$ as required for order $r+1$. For $|h|\le\delta n$ the ordinary intersection $J_h=J\cap(J-h)$ has length at least $(1-\delta_r)n$. On $J_h$ the derivative is a linear combination with bounded coefficients of at most four indicators of tight sets there, by clipping and intersection. Center each indicator by its density on $J_h$ and extend by zero. These centered terms have $U^r$ norm $o(1)$ uniformly by induction. Outside $J_h$ only the wrap around the cycle may contribute, on at most $\delta n$ sites. This error has $U^r$ norm at most $\delta^{1/2^r}$ by bounding the cube product by its first vertex in modulus. The remaining constant on $J_h$ has modulus $O(|\mathbb E_x\Delta_h f(x)|+\delta)$. The triangle inequality, (12) and (13) give $`\limsup\|f\|_{U^{r+1}}^{2^{r+1}}\ll_r\delta`$. Let $\delta$ decrease to zero to prove (11). Taking $J=F$ gives (2).

## Application at the lower degree bound

Take strict degree records with $H(\ln d/\ln\ln d)^3\to9/4$ and

~~~math
              X=d\ln d,\qquad n=\lceil AX/H\rceil,
                   \qquad A>1/14\text{ fixed}.
~~~

Their existence is unknown. Every power preserves degree by the [record argument](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). At every fixed positive fraction of $n$, the [finite width estimate (1)](the-binary-generating-function-at-the-lower-degree-bound.md#a-finite-correction-at-every-fixed-fraction-of-the-width) gives

~~~math
            K(\lfloor\delta n\rfloor)
                       =\delta nH+X/2+o(X).
~~~

The first slope is at most $K(n)/n$ since $K(n)<n\sqrt H$. It tends to zero, so the [interval theorem (1)](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) gives $nt=K(n)+o(nt)$. Thus $Y\sim X/2$ and

~~~math
        t\left(\frac{\ln n}{\ln\ln n}\right)^3
                \longrightarrow \frac94\left(1+\frac1{2A}\right)<18.
~~~

All of (1) holds, so (2) applies. At any $n$-bit prime with a reduction, all binary equalities lift since a nonzero difference has absolute norm at most $n^d e^{nH}=\exp(O_A(X))<p$ eventually. This gives the same conclusion for sets meeting the collision criterion at that prime. We do not prove that a proper positive-density set cannot meet that criterion.
